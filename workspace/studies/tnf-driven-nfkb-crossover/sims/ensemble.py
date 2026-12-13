"""Follow-up to macro-rgp-crossover: does a dynamic TNF→NF-κB drive reproduce
Marino 2015 Fig 4A's late R_GP crossover?

macro-rgp-crossover localized precisely why the crossover did not emerge even with the
IL-10 resolution arm and caseation on: nfkb_activation was a FIXED external per-granuloma
magnitude that gates polarization, so disseminating lesions were low-NF-κB / low-R_GP by
construction — the opposite sign from Marino's disseminating lesions, which sustain a HIGH
pro-inflammatory state late (high load → high TNF → high NF-κB → sustained high R_GP).

This study supplies the structurally-missing piece: the documented TNF→TNFR1→NF-κB
autocrine/paracrine feedback (viva-gransim tnf_driven_nfkb). Local TNF now raises the
EFFECTIVE NF-κB per compartment toward 1, so nfkb_activation is a baseline/floor and the
lesion's own TNF modulates it — nfkb_eff = nfkb + (1-nfkb)·TNF/(TNF+k), k = the model's
existing high-TNF scale (3.0), neutral, NOT fit to a curve. All three documented late
mechanisms run together (tnf_driven_nfkb + il10_feedback + caseation).

Same sweep/classification as the two base studies for direct comparison: NF-κB signal
0.3–0.7 × 12 seeds at carrying_capacity=220 (60 granulomas), classify by final load
(contained <100, disseminating ≥100), average R_GP(t) and effective-NF-κB(t) per class,
and test honestly for the resolution and the crossover (contained < disseminating late).

Provided-mechanisms-only: parameters are neutral defaults; whatever the ensemble gives is
the result — the crossover is not forced by tuning any knob to the target curve.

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
                                il10_feedback=True, caseation=True,
                                tnf_driven_nfkb=True)
            sim = Composite({"state": doc}, core=core); sim.run(INTERVAL * T)
            r = gather_emitter_results(sim)[("emitter",)]
            rgp = [float(x["rgp"]) for x in r if "rgp" in x]
            load = [float(x["bacterial_load"]) for x in r if "bacterial_load" in x]
            il10 = [float(x.get("il10_total", 0.0)) for x in r if "rgp" in x]
            tnf = [float(x.get("tnf_total", 0.0)) for x in r if "rgp" in x]
            cas = [float(x.get("caseous_fraction", 0.0)) for x in r if "rgp" in x]
            eff = [float(x.get("nfkb_eff_mean", nf)) for x in r if "rgp" in x]
            rows.append({"nfkb": nf, "seed": s, "rgp": rgp, "il10": il10, "tnf": tnf,
                         "nfkb_eff": eff, "final_load": load[-1], "caseous_final": cas[-1]})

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

    # did the dynamic drive actually lift effective NF-κB above the fixed baseline?
    eff_c_late = float(np.mean(avg(contained, "nfkb_eff")[late])) if contained else None
    eff_d_late = float(np.mean(avg(dissem, "nfkb_eff")[late])) if dissem else None
    # mean baseline (external) nfkb per class, to show the lift
    base_c = float(np.mean([x["nfkb"] for x in contained])) if contained else None
    base_d = float(np.mean([x["nfkb"] for x in dissem])) if dissem else None

    # Fig 4B: late TNF/IL-10 ratio per class (Marino: higher in disseminating late)
    def ratio_late(sel):
        if not sel:
            return None
        tnf_l = np.mean(avg(sel, "tnf")[late]); il_l = np.mean(avg(sel, "il10")[late])
        return float(tnf_l / (il_l + 1e-9))

    out = {
        "n_total": len(rows), "n_contained": len(contained), "n_dissem": len(dissem),
        "time_points": L, "contain_threshold": CONTAIN, "nfkb_sweep": NFKB, "seeds": SEEDS,
        "mechanisms": {"tnf_driven_nfkb": True, "il10_feedback": True, "caseation": True, "tuned": False},
        "rgp_contained_t": rc, "rgp_dissem_t": rd,
        "nfkb_eff_contained_t": avg(contained, "nfkb_eff"), "nfkb_eff_dissem_t": avg(dissem, "nfkb_eff"),
        "il10_contained_t": avg(contained, "il10"), "il10_dissem_t": avg(dissem, "il10"),
        "tnf_contained_t": avg(contained, "tnf"), "tnf_dissem_t": avg(dissem, "tnf"),
        "rgp_contained_early": float(np.mean(rc[early])) if rc else None,
        "rgp_contained_late": float(np.mean(rc[late])) if rc else None,
        "rgp_dissem_early": float(np.mean(rd[early])) if rd else None,
        "rgp_dissem_late": float(np.mean(rd[late])) if rd else None,
        "contained_resolution_drop": resolution_drop,
        "crossover_observed": crossed,
        "crossover_ticks": crossover_ticks,
        "nfkb_eff_contained_late": eff_c_late, "nfkb_eff_dissem_late": eff_d_late,
        "nfkb_baseline_contained": base_c, "nfkb_baseline_dissem": base_d,
        "tnf_il10_ratio_contained_late": ratio_late(contained),
        "tnf_il10_ratio_dissem_late": ratio_late(dissem),
        "mean_caseous_contained": float(np.mean([x["caseous_final"] for x in contained])) if contained else None,
        "mean_caseous_dissem": float(np.mean([x["caseous_final"] for x in dissem])) if dissem else None,
        "rows": rows,
    }
    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(json.dumps(out, indent=1))
    print(f"n={len(rows)} contained={len(contained)} dissem={len(dissem)}")
    if rc and rd:
        print(f"contained R_GP early={np.mean(rc[early]):.2f} late={np.mean(rc[late]):.2f} "
              f"(resolution drop {resolution_drop:.2f})")
        print(f"dissem    R_GP early={np.mean(rd[early]):.2f} late={np.mean(rd[late]):.2f}")
        print(f"crossover observed: {crossed}  ticks={crossover_ticks[:3] or 'none'}")
        print(f"nfkb_eff late: contained {eff_c_late:.2f} (base {base_c:.2f}) "
              f"dissem {eff_d_late:.2f} (base {base_d:.2f})")
        print(f"TNF/IL-10 late: contained {out['tnf_il10_ratio_contained_late']:.2f} "
              f"dissem {out['tnf_il10_ratio_dissem_late']:.2f}  (Marino: dissem higher)")
        print(f"mean caseous frac: contained {out['mean_caseous_contained']:.3f} dissem {out['mean_caseous_dissem']:.3f}")


if __name__ == "__main__":
    main()
