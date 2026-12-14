"""Follow-up to macro-rgp-dynamics: can the documented over-inflammation cost reproduce
Marino 2015 Fig 4A's late R_GP CROSSOVER?

The base study reproduced Fig 4A's association (contained lesions carry a higher, M1-biased
R_GP) but not two features: the contained-group R_GP never resolved downward, and the two
outcome groups' trajectories never crossed (Marino: after ~day 170 contained granulomas drop
BELOW disseminating, "excessive inflammation ... may be detrimental"). This study turns on the
two documented mechanisms behind that late behaviour and tests, honestly, whether the crossover
emerges:

  il10_feedback  — IL-10/STAT3 anti-inflammatory resolution arm (Marino Fig 4B): M2 macrophages
                   secrete IL-10 that raises the anti-inflammatory drive and suppresses TNF, so a
                   contained lesion that clears bacteria resolves its R_GP downward.
  caseation      — the immunopathology COST of sustained inflammation (GranSim; Marino): sustained
                   high TNF + bursting turns a compartment caseous (necrotic, no killing → Mtb
                   reservoir), making hyper-inflammation detrimental.

Both run at NEUTRAL, non-tuned parameters (provided-mechanisms-only). Same sweep as the base
study: NF-κB signal 0.3–0.7 × 12 seeds at carrying_capacity=220, classify by final load
(contained <100, disseminating ≥100), average R_GP(t) within each class, and test for the
crossover (contained < disseminating late).

Run:  python sims/ensemble.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu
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
                                il10_feedback=True, caseation=True)
            sim = Composite({"state": doc}, core=core); sim.run(INTERVAL * T)
            r = gather_emitter_results(sim)[("emitter",)]
            rgp = [float(x["rgp"]) for x in r if "rgp" in x]
            load = [float(x["bacterial_load"]) for x in r if "bacterial_load" in x]
            il10 = [float(x.get("il10_total", 0.0)) for x in r if "rgp" in x]
            tnf = [float(x.get("tnf_total", 0.0)) for x in r if "rgp" in x]
            cas = [float(x.get("caseous_fraction", 0.0)) for x in r if "rgp" in x]
            rows.append({"nfkb": nf, "seed": s, "rgp": rgp, "il10": il10, "tnf": tnf,
                         "final_load": load[-1], "caseous_final": cas[-1]})

    L = min(len(x["rgp"]) for x in rows)
    def avg(sel, key="rgp"):
        return np.array([x[key][:L] for x in sel]).mean(axis=0).tolist() if sel else None

    contained = [x for x in rows if x["final_load"] < CONTAIN]
    dissem = [x for x in rows if x["final_load"] >= CONTAIN]
    rc, rd = avg(contained), avg(dissem)
    early, late = slice(1, L // 4), slice(3 * L // 4, L)

    # resolution magnitude: does the contained group's R_GP fall from early to late?
    resolution_drop = (float(np.mean(rc[early]) - np.mean(rc[late]))) if rc else None
    crossed = bool(rc and rd and np.mean(rc[late]) < np.mean(rd[late]))
    crossover_ticks = [t for t in range(1, L) if rc and rd and rc[t - 1] >= rd[t - 1] and rc[t] < rd[t]]

    out = {
        "n_total": len(rows), "n_contained": len(contained), "n_dissem": len(dissem),
        "time_points": L, "contain_threshold": CONTAIN, "nfkb_sweep": NFKB, "seeds": SEEDS,
        "mechanisms": {"il10_feedback": True, "caseation": True, "tuned": False},
        "rgp_contained_t": rc, "rgp_dissem_t": rd,
        "il10_contained_t": avg(contained, "il10"), "il10_dissem_t": avg(dissem, "il10"),
        "tnf_contained_t": avg(contained, "tnf"), "tnf_dissem_t": avg(dissem, "tnf"),
        "rgp_contained_early": float(np.mean(rc[early])) if rc else None,
        "rgp_contained_late": float(np.mean(rc[late])) if rc else None,
        "rgp_dissem_early": float(np.mean(rd[early])) if rd else None,
        "rgp_dissem_late": float(np.mean(rd[late])) if rd else None,
        "contained_resolution_drop": resolution_drop,
        "crossover_observed": crossed,
        "crossover_ticks": crossover_ticks,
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
        print(f"mean caseous frac: contained {out['mean_caseous_contained']:.3f} dissem {out['mean_caseous_dissem']:.3f}")


if __name__ == "__main__":
    main()
