"""Reproducing Marino 2015 Fig 4A — granuloma polarization ratio (R_GP) dynamics.

Marino et al. define R_GP as the granuloma-wide mean of the per-macrophage polarization
ratio R_MP = (STAT1_R + NFκB_R)/(2·STAT3_R), and show (Fig 4A) that contained granulomas
carry a polarization ratio biased more strongly toward M1 — i.e. a higher R_GP — early in
infection, the two outcome classes' average R_GP trajectories crossing later (contained
dropping below disseminating after ~day 170, where sustained M1 bias becomes detrimental).

This study reproduces that in the viva-gransim ABM, whose rgp readout is the faithful
analog (R_MP = pro-drive/anti-drive, mean over polarized M1+M2 macrophages). We sweep the
NF-κB signal (nfkb_activation, the analog of Marino's varied signal-activation interval δ)
× seeds at carrying_capacity=220, record R_GP(t) and bacterial load per granuloma, classify
each at the end of the run as contained (final load < 100) or disseminating (≥ 100), and
average R_GP(t) within each class. Model time is uncalibrated, so the comparison is
qualitative (shape, ordering), as in the paper's own in-silico validation.

Run:  python sims/ensemble.py   (writes ensemble.json next to this study)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu
from process_bigraph import Composite, gather_emitter_results
from viva_gransim.core import build_core
from viva_gransim.composites.granuloma import granuloma_abm

NFKB = [0.3, 0.4, 0.5, 0.6, 0.7]   # swept signal (analog of Marino's δ)
SEEDS = list(range(1, 13))
T = 60                              # time points (ticks)
INTERVAL = 60.0
CONTAIN = 100.0                     # final load < CONTAIN => contained


def main():
    core = build_core()
    rows = []
    for nf in NFKB:
        for s in SEEDS:
            doc = granuloma_abm(core=core, grid_size=30, seed=s, nfkb_activation=nf,
                                carrying_capacity=220.0, interval=INTERVAL)
            sim = Composite({"state": doc}, core=core); sim.run(INTERVAL * T)
            r = gather_emitter_results(sim)[("emitter",)]
            rgp = [float(x["rgp"]) for x in r if "rgp" in x]
            load = [float(x["bacterial_load"]) for x in r if "bacterial_load" in x]
            rows.append({"nfkb": nf, "seed": s, "rgp": rgp,
                         "final_load": load[-1], "peak_load": float(max(load))})

    L = min(len(x["rgp"]) for x in rows)
    def avg(sel):
        return np.array([x["rgp"][:L] for x in sel]).mean(axis=0).tolist() if sel else None

    contained = [x for x in rows if x["final_load"] < CONTAIN]
    dissem = [x for x in rows if x["final_load"] >= CONTAIN]
    rc, rd = avg(contained), avg(dissem)
    early = slice(0, L // 4)

    # within-fixed-signal control: does R_GP predict outcome at nfkb=0.5?
    mid = [x for x in rows if x["nfkb"] == 0.5]
    mc = [x for x in mid if x["final_load"] < CONTAIN]
    md = [x for x in mid if x["final_load"] >= CONTAIN]
    meanrgp = lambda g: float(np.mean([np.mean(x["rgp"]) for x in g])) if g else None

    # pooled test: do contained granulomas carry a higher mean R_GP than disseminating?
    pooled_c = [float(np.mean(x["rgp"])) for x in contained]
    pooled_d = [float(np.mean(x["rgp"])) for x in dissem]
    U, p_pool = mannwhitneyu(pooled_c, pooled_d, alternative="greater")
    # within-fixed-signal control: same test restricted to nfkb=0.5
    fc = [float(np.mean(x["rgp"])) for x in mc]
    fd = [float(np.mean(x["rgp"])) for x in md]
    p_fixed = float(mannwhitneyu(fc, fd, alternative="greater").pvalue) if (fc and fd) else None

    out = {
        "n_total": len(rows), "n_contained": len(contained), "n_dissem": len(dissem),
        "time_points": L, "contain_threshold": CONTAIN, "nfkb_sweep": NFKB, "seeds": SEEDS,
        "rgp_contained_t": rc, "rgp_dissem_t": rd,
        "rgp_contained_early_mean": float(np.mean(rc[early])) if rc else None,
        "rgp_dissem_early_mean": float(np.mean(rd[early])) if rd else None,
        "early_contained_over_dissem": (float(np.mean(rc[early]) / np.mean(rd[early]))
                                        if rc and rd else None),
        "pooled_mwu_U": float(U), "pooled_mwu_p": float(p_pool),
        "pooled_contained_median": float(np.median(pooled_c)),
        "pooled_dissem_median": float(np.median(pooled_d)),
        "fixed_signal_nfkb": 0.5,
        "fixed_signal_contained_meanrgp": meanrgp(mc), "fixed_signal_contained_n": len(mc),
        "fixed_signal_dissem_meanrgp": meanrgp(md), "fixed_signal_dissem_n": len(md),
        "fixed_signal_mwu_p": p_fixed,
        "rows": rows,
    }
    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(json.dumps(out, indent=1))
    print(f"n={len(rows)} contained={len(contained)} dissem={len(dissem)}")
    if rc and rd:
        print(f"R_GP contained early={np.mean(rc[early]):.2f} end={rc[-1]:.2f} | "
              f"dissem early={np.mean(rd[early]):.2f} end={rd[-1]:.2f} | "
              f"early ratio={np.mean(rc[early])/np.mean(rd[early]):.2f}x")
    print(f"pooled MWU contained>dissem: U={U:.0f} p={p_pool:.2e} (median {np.median(pooled_c):.2f} vs {np.median(pooled_d):.2f})")
    print(f"fixed nfkb=0.5: contained R_GP={meanrgp(mc):.2f} (n={len(mc)}) vs dissem {meanrgp(md):.2f} (n={len(md)}) | MWU p={p_fixed}")


if __name__ == "__main__":
    main()
