"""Follow-up to tnf-driven-nfkb-crossover: does the coupled structural step — load-driven
TNF + reversible polarization — reproduce Marino 2015 Fig 4A's late R_GP crossover?

tnf-driven-nfkb-crossover showed the dynamic TNF→NF-κB drive was live but still did not
reorder the outcome classes, and localized why: in this model high bacterial load did not
drive high TNF (disseminating lesions were M2-dominated with few TNF sources) and
polarization was a one-way early commitment, so the load → TNF → NF-κB → R_GP chain broke
at its FIRST link. This study supplies the two coupled structural pieces it identified:

  load_driven_tnf          — a macrophage's TNF output scales with its intracellular
                             bacterial burden (tnf_prod *= 1 + intra/ref, ref = chronic
                             burden scale 10), so a failing high-load lesion inflames more.
  reversible_polarization  — bidirectional macrophage plasticity: an already-polarized mac
                             re-evaluates the local drives each tick and can flip M2↔M1
                             (rate repol_prob = activate_prob), so an M2-committed lesion
                             whose NF-κB later rises can repolarize M2→M1.

Both run with the three earlier documented mechanisms (tnf_driven_nfkb + il10_feedback +
caseation). All five at NEUTRAL, non-tuned parameters (provided-mechanisms-only). Same
sweep/classification as the three base studies: NF-κB 0.3–0.7 × 12 seeds at
carrying_capacity=220 (60 granulomas), classify by final load (contained <100,
disseminating ≥100), average R_GP(t), M1 fraction and effective-NF-κB(t) per class, and
test honestly for the resolution and the crossover (contained < disseminating late).

Whatever the ensemble gives is the result — no knob is tuned to the target curve.

Run:  python sims/ensemble.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from process_bigraph import Composite, gather_emitter_results
from viva_gransim.core import build_core
from viva_gransim.composites.granuloma import granuloma_abm

NFKB = [0.3, 0.4, 0.5, 0.6, 0.7]
SEEDS = list(range(1, 13))
T = 60
INTERVAL = 60.0
CONTAIN = 100.0


def main():
    core = build_core()
    rows = []
    for nf in NFKB:
        for s in SEEDS:
            doc = granuloma_abm(core=core, grid_size=30, seed=s, nfkb_activation=nf,
                                carrying_capacity=220.0, interval=INTERVAL,
                                il10_feedback=True, caseation=True, tnf_driven_nfkb=True,
                                load_driven_tnf=True, reversible_polarization=True)
            sim = Composite({"state": doc}, core=core); sim.run(INTERVAL * T)
            r = gather_emitter_results(sim)[("emitter",)]
            g = lambda k, dv=0.0: [float(x.get(k, dv)) for x in r if "rgp" in x]
            rows.append({"nfkb": nf, "seed": s,
                         "rgp": g("rgp"), "il10": g("il10_total"), "tnf": g("tnf_total"),
                         "nfkb_eff": [float(x.get("nfkb_eff_mean", nf)) for x in r if "rgp" in x],
                         "m1f": g("m1_fraction"), "cas": g("caseous_fraction"),
                         "final_load": [float(x["bacterial_load"]) for x in r if "bacterial_load" in x][-1],
                         "caseous_final": g("caseous_fraction")[-1]})

    L = min(len(x["rgp"]) for x in rows)
    def avg(sel, key="rgp"):
        return np.array([x[key][:L] for x in sel]).mean(axis=0).tolist() if sel else None

    contained = [x for x in rows if x["final_load"] < CONTAIN]
    dissem = [x for x in rows if x["final_load"] >= CONTAIN]
    rc, rd = avg(contained), avg(dissem)
    early, late = slice(1, L // 4), slice(3 * L // 4, L)

    resolution_drop = (float(np.mean(rc[early]) - np.mean(rc[late]))) if rc else None
    crossed = bool(rc and rd and np.mean(rc[late]) < np.mean(rd[late]))
    crossover_ticks = [t for t in range(1, L) if rc and rd and rc[t - 1] >= rd[t - 1] and rc[t] < rd[t]]

    def mlate(sel, key):
        return float(np.mean(avg(sel, key)[late])) if sel else None

    # Fig 4B late TNF/IL-10 ratio per class (Marino: higher in disseminating)
    def ratio_late(sel):
        if not sel:
            return None
        return float(np.mean(avg(sel, "tnf")[late]) / (np.mean(avg(sel, "il10")[late]) + 1e-9))

    # Over-inflammation disseminator: disseminating rows whose late R_GP is M1-biased (>1)
    def late_mean(x):
        return float(np.mean(x["rgp"][3 * L // 4:L]))
    overinfl = [x for x in dissem if late_mean(x) > 1.0]

    out = {
        "n_total": len(rows), "n_contained": len(contained), "n_dissem": len(dissem),
        "time_points": L, "contain_threshold": CONTAIN, "nfkb_sweep": NFKB, "seeds": SEEDS,
        "mechanisms": {"tnf_driven_nfkb": True, "il10_feedback": True, "caseation": True,
                       "load_driven_tnf": True, "reversible_polarization": True, "tuned": False},
        "rgp_contained_t": rc, "rgp_dissem_t": rd,
        "nfkb_eff_contained_t": avg(contained, "nfkb_eff"), "nfkb_eff_dissem_t": avg(dissem, "nfkb_eff"),
        "m1f_contained_t": avg(contained, "m1f"), "m1f_dissem_t": avg(dissem, "m1f"),
        "il10_contained_t": avg(contained, "il10"), "il10_dissem_t": avg(dissem, "il10"),
        "tnf_contained_t": avg(contained, "tnf"), "tnf_dissem_t": avg(dissem, "tnf"),
        "rgp_contained_early": float(np.mean(rc[early])) if rc else None,
        "rgp_contained_late": float(np.mean(rc[late])) if rc else None,
        "rgp_dissem_early": float(np.mean(rd[early])) if rd else None,
        "rgp_dissem_late": float(np.mean(rd[late])) if rd else None,
        "contained_resolution_drop": resolution_drop,
        "crossover_observed": crossed, "crossover_ticks": crossover_ticks,
        "nfkb_eff_contained_late": mlate(contained, "nfkb_eff"),
        "nfkb_eff_dissem_late": mlate(dissem, "nfkb_eff"),
        "m1f_contained_late": mlate(contained, "m1f"), "m1f_dissem_late": mlate(dissem, "m1f"),
        "tnf_il10_ratio_contained_late": ratio_late(contained),
        "tnf_il10_ratio_dissem_late": ratio_late(dissem),
        "n_overinflamed_dissem": len(overinfl),
        "overinflamed_dissem_rgp_late": float(np.mean([late_mean(x) for x in overinfl])) if overinfl else None,
        "mean_caseous_contained": float(np.mean([x["caseous_final"] for x in contained])) if contained else None,
        "mean_caseous_dissem": float(np.mean([x["caseous_final"] for x in dissem])) if dissem else None,
        "rows": rows,
    }
    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(json.dumps(out, indent=1))
    print(f"n={len(rows)} contained={len(contained)} dissem={len(dissem)} (over-inflamed dissem={len(overinfl)})")
    if rc and rd:
        print(f"contained R_GP early={np.mean(rc[early]):.2f} late={np.mean(rc[late]):.2f} (drop {resolution_drop:.2f})")
        print(f"dissem    R_GP early={np.mean(rd[early]):.2f} late={np.mean(rd[late]):.2f}")
        print(f"crossover observed: {crossed}  ticks={crossover_ticks[:3] or 'none'}")
        print(f"M1 frac late: contained {out['m1f_contained_late']:.2f} dissem {out['m1f_dissem_late']:.2f}")
        print(f"nfkb_eff late: contained {out['nfkb_eff_contained_late']:.2f} dissem {out['nfkb_eff_dissem_late']:.2f}")
        print(f"TNF/IL-10 late: contained {out['tnf_il10_ratio_contained_late']:.2f} dissem {out['tnf_il10_ratio_dissem_late']:.2f} (Marino: dissem higher)")
        print(f"over-inflamed dissem: {len(overinfl)}/{len(dissem)} with late R_GP>1 (mean {out['overinflamed_dissem_rgp_late'] or 0:.2f})")
        print(f"caseous: contained {out['mean_caseous_contained']:.3f} dissem {out['mean_caseous_dissem']:.3f}")


if __name__ == "__main__":
    main()
