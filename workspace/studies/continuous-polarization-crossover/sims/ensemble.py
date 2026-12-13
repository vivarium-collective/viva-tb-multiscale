"""Follow-up to load-driven-tnf-reversible-polarization: does a continuous, history-dependent
polarization state with stimulus-withdrawal resolution reproduce Marino 2015 Fig 4A's late
R_GP crossover?

The four prior studies localized the crossover's remaining requirement to a model-class step:
the discrete gate-and-flip (even made reversible) reproduces the contained-lesion resolution OR
the over-inflammation disseminator but never both, because a binary M1/M2 label has no memory and
cannot resolve smoothly. This study supplies that step — viva-gransim `continuous_polarization`:
each macrophage carries a CONTINUOUS R_MP that relaxes each tick toward an antigen-gated target
(a reduced analog of Marino's ODE macrophage),

  r_drive  = m1_drive / m2_drive          (same drives the model uses)
  antigen  = local extracellular Mtb + the cell's intracellular load
  s        = antigen / (antigen + polar_stim_k)     (the stimulus that WITHDRAWS on clearance)
  r_target = 1 + (r_drive - 1)·s          (polarization maintained only under antigen; returns
                                           toward rest when the bacterial stimulus clears)
  p       += (r_target - p)·polar_relax   (history-dependent relaxation; memory)

The discrete M1/M2 label is thresholded from p (with a small rest band so resolved cells count as
unpolarized), and R_GP is the mean of p over polarized macrophages. Run with load_driven_tnf +
il10_feedback + caseation (NOT tnf_driven_nfkb, which double-couples TNF and saturates the ratio).
All parameters neutral (polar_stim_k = one-infected-macrophage scale; polar_relax ~ few-tick memory;
rest band 0.1) — NOT fit to the crossover.

Same sweep/classification as the four base studies: NF-κB 0.3–0.7 × 12 seeds at carrying_capacity=220
(60 granulomas), classify by final load (contained <100, disseminating ≥100), average R_GP(t) per
class, and test for the resolution and the crossover (contained < disseminating late). Whatever the
ensemble gives is the result.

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
                                il10_feedback=True, caseation=True, load_driven_tnf=True,
                                continuous_polarization=True)
            sim = Composite({"state": doc}, core=core); sim.run(INTERVAL * T)
            r = gather_emitter_results(sim)[("emitter",)]
            g = lambda k, dv=0.0: [float(x.get(k, dv)) for x in r if "rgp" in x]
            rows.append({"nfkb": nf, "seed": s, "rgp": g("rgp"), "m1f": g("m1_fraction"),
                         "tnf": g("tnf_total"), "il10": g("il10_total"),
                         "final_load": [float(x["bacterial_load"]) for x in r if "bacterial_load" in x][-1]})

    L = min(len(x["rgp"]) for x in rows)
    def avg(sel, key="rgp"):
        return np.array([x[key][:L] for x in sel]).mean(axis=0).tolist() if sel else None

    contained = [x for x in rows if x["final_load"] < CONTAIN]
    dissem = [x for x in rows if x["final_load"] >= CONTAIN]
    rc, rd = avg(contained), avg(dissem)
    early, late = slice(1, L // 4), slice(3 * L // 4, L)

    resolution_drop = (float(np.mean(rc[early]) - np.mean(rc[late]))) if rc else None
    late_ordering_dissem_above = bool(rc and rd and np.mean(rd[late]) > np.mean(rc[late]))
    early_assoc_contained_above = bool(rc and rd and np.mean(rc[early]) > np.mean(rd[early]))
    crossover_ticks = [t for t in range(1, L) if rc and rd and rc[t - 1] >= rd[t - 1] and rc[t] < rd[t]]
    # the FULL Fig 4A crossover = contained starts above AND ends below disseminating
    full_crossover = bool(early_assoc_contained_above and late_ordering_dissem_above)

    def late_mean(x):
        return float(np.mean(x["rgp"][3 * L // 4:L]))
    overinfl = [x for x in dissem if late_mean(x) > 1.0]

    def ratio_late(sel):
        # guard: a resolved (contained) class has ~0 IL-10 and ~0 TNF, so the ratio is
        # ill-defined (0/0); report None rather than a divide-by-near-zero artifact.
        if not sel:
            return None
        il = np.mean(avg(sel, "il10")[late])
        if il < 1.0:
            return None
        return float(np.mean(avg(sel, "tnf")[late]) / il)

    out = {
        "n_total": len(rows), "n_contained": len(contained), "n_dissem": len(dissem),
        "time_points": L, "contain_threshold": CONTAIN, "nfkb_sweep": NFKB, "seeds": SEEDS,
        "mechanisms": {"continuous_polarization": True, "load_driven_tnf": True,
                       "il10_feedback": True, "caseation": True, "tnf_driven_nfkb": False, "tuned": False},
        "rgp_contained_t": rc, "rgp_dissem_t": rd,
        "m1f_contained_t": avg(contained, "m1f"), "m1f_dissem_t": avg(dissem, "m1f"),
        "rgp_contained_early": float(np.mean(rc[early])) if rc else None,
        "rgp_contained_late": float(np.mean(rc[late])) if rc else None,
        "rgp_dissem_early": float(np.mean(rd[early])) if rd else None,
        "rgp_dissem_late": float(np.mean(rd[late])) if rd else None,
        "contained_resolution_drop": resolution_drop,
        "late_ordering_dissem_above_contained": late_ordering_dissem_above,
        "early_assoc_contained_above_dissem": early_assoc_contained_above,
        "full_fig4a_crossover": full_crossover,
        "crossover_ticks": crossover_ticks,
        "n_overinflamed_dissem": len(overinfl),
        "overinflamed_dissem_rgp_late": float(np.mean([late_mean(x) for x in overinfl])) if overinfl else None,
        "tnf_il10_ratio_contained_late": ratio_late(contained),
        "tnf_il10_ratio_dissem_late": ratio_late(dissem),
        "contain_by_nfkb": {str(nf): int(sum(1 for x in rows if x["nfkb"] == nf and x["final_load"] < CONTAIN))
                            for nf in NFKB},
        "rows": rows,
    }
    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(json.dumps(out, indent=1))
    print(f"n={len(rows)} contained={len(contained)} dissem={len(dissem)} (over-inflamed dissem={len(overinfl)})")
    if rc and rd:
        print(f"contained R_GP early={np.mean(rc[early]):.2f} late={np.mean(rc[late]):.2f}")
        print(f"dissem    R_GP early={np.mean(rd[early]):.2f} late={np.mean(rd[late]):.2f}")
        print(f"late ordering dissem>contained: {late_ordering_dissem_above}  "
              f"early assoc contained>dissem: {early_assoc_contained_above}  "
              f"FULL Fig4A crossover: {full_crossover}")
        print(f"TNF/IL-10 late: contained {out['tnf_il10_ratio_contained_late']} "
              f"dissem {out['tnf_il10_ratio_dissem_late']:.2f} (Marino: dissem higher; contained None = resolved, ~0 IL-10)")
        print(f"containment by nfkb: {out['contain_by_nfkb']}")


if __name__ == "__main__":
    main()
