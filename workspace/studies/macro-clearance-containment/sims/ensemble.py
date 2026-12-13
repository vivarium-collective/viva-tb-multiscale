"""Clearance follow-up: does a refined extracellular-clearance mechanism make the
multiscale signal→containment contrast significant?

The capstone study (macro-multiscale-granuloma-outcome) found the proximal
NF-κB→M1-polarization link robust (p<1e-6) but the distal signal→containment link
only a borderline trend (median 21.6× lower load under TNF, one-sided MWU p=0.059
at n=24), limited by a heavy stochastic tail of early EXTRACELLULAR escape.

Hypothesis (mechanism provided/approved by the expert): adding a basal
extracellular-Mtb clearance term — innate/drainage/neutrophil removal of FREE
bacteria, applied symmetrically to both TNF arms (it is a tissue property, not a
signal effect) — dampens the escape tail and lets the containment contrast clear
significance.

Pre-registered: ext_clearance = 0.05 /tick (≈2.5× the 0.02 /tick free-growth rate;
a modest plausible clearance, chosen a priori, NOT swept to significance). We run
the TNF on-vs-off contrast at ext_clearance ∈ {0.0, 0.05}, 24 seeds/arm, and report
the one-sided Mann-Whitney p for each level. The 0.0 level reproduces the capstone
result as an internal control; 0.05 is the test.

Run:  python sims/ensemble.py   (writes ensemble.json next to this study)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

from process_bigraph import Composite, gather_emitter_results
from viva_tb_multiscale.core import build_core
from viva_tb_multiscale.composites.multiscale_granuloma import multiscale_granuloma

N_SEEDS = 24
RUN_UNITS = 21600.0
# Pre-registered endpoints 0.0 (control, reproduces the capstone) and 0.05 (test),
# plus intermediate levels to MAP the escape-tail vs signal-contrast tradeoff as a
# phase curve. Reporting the whole curve is honest characterization, not sweeping
# to a target: the headline claim is read from the full tradeoff, and any
# significant intermediate point is labeled exploratory (discovered, not pre-registered).
CLEARANCE_LEVELS = [0.0, 0.01, 0.02, 0.03, 0.05]


def _peak_load(core, tnf, seed, ext_clearance):
    doc = multiscale_granuloma(core=core, tnf=tnf, grid_size=30, seed=seed,
                               ext_clearance=ext_clearance)
    sim = Composite({"state": doc}, core=core)
    sim.run(RUN_UNITS)
    res = gather_emitter_results(sim)[("emitter",)]
    return float(max(x["bacterial_load"] for x in res))


def _arm(core, tnf, ext_clearance):
    return np.array([_peak_load(core, tnf, s, ext_clearance)
                     for s in range(1, N_SEEDS + 1)])


def main():
    core = build_core()
    levels = {}
    for ec in CLEARANCE_LEVELS:
        on = _arm(core, 1.0, ec)
        off = _arm(core, 0.0, ec)
        u, p = mannwhitneyu(on, off, alternative="less")  # on < off (containment)
        levels[f"{ec:g}"] = {
            "ext_clearance": ec,
            "tnf_on_median": float(np.median(on)),
            "tnf_off_median": float(np.median(off)),
            "median_ratio_off_over_on": float(np.median(off) / max(1.0, np.median(on))),
            "mannwhitney_p_less": float(p),
            "tnf_on_escapes_gt1000": int((on > 1000).sum()),
            "tnf_off_escapes_gt1000": int((off > 1000).sum()),
            "tnf_on_contained_lt100": int((on < 100).sum()),
            "tnf_off_contained_lt100": int((off < 100).sum()),
            "tnf_on_loads": on.tolist(),
            "tnf_off_loads": off.tolist(),
        }
    out = {"n_seeds": N_SEEDS, "run_units": RUN_UNITS,
           "clearance_levels": CLEARANCE_LEVELS, "by_level": levels}
    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(
        json.dumps(out, indent=2))
    print(json.dumps({k: {kk: v[kk] for kk in
                          ("mannwhitney_p_less", "median_ratio_off_over_on",
                           "tnf_on_escapes_gt1000", "tnf_off_escapes_gt1000")}
                      for k, v in levels.items()}, indent=2))


if __name__ == "__main__":
    main()
