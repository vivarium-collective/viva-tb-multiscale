"""Carrying-capacity follow-up: does GranSim's per-compartment Mtb carrying capacity
(the documented mechanism our reproduction omitted) resolve the capstone's borderline
signal→containment link?

Background. macro-multiscale-granuloma-outcome found the distal NF-κB-signal→granuloma-
containment link only a borderline trend (one-sided MWU p=0.059 at n=24), limited by a
heavy tail of stochastic early extracellular escape (loads ~24–32k). The follow-up
macro-clearance-containment showed an ad-hoc global clearance term REMOVES the tail but
masks the signal (contains both arms). Reading the GranSim literature (Sershen 2016
Table 2 K≈220, Eq 5; Segovia-Juárez 2004) identified the actual missing mechanism: a
PER-COMPARTMENT CARRYING CAPACITY with logistic growth and dispersal of excess — which
bounds the tail WITHOUT removing bacteria globally, so M1 killing keeps its lever.

This study runs the capstone TNF on-vs-off contrast at carrying_capacity ∈ {0 (off,
reproduces the capstone), 220 (the GranSim value)}, n=40 seeds/arm, and asks:
(1) does the cap bound the escape tail? and (2) does removing that artifact push the
signal→containment contrast to significance?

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

N_SEEDS = 40
RUN_UNITS = 21600.0
CAPS = [0.0, 220.0]


def _arm(core, tnf, K):
    loads, m1s = [], []
    for s in range(1, N_SEEDS + 1):
        doc = multiscale_granuloma(core=core, tnf=tnf, grid_size=30, seed=s, carrying_capacity=K)
        sim = Composite({"state": doc}, core=core)
        sim.run(RUN_UNITS)
        r = gather_emitter_results(sim)[("emitter",)]
        loads.append(float(max(x["bacterial_load"] for x in r)))
        m1s.append(float(r[-1]["m1_fraction"]))
    return np.array(loads), np.array(m1s)


def main():
    core = build_core()
    by_cap = {}
    for K in CAPS:
        on_l, on_m = _arm(core, 1.0, K)
        off_l, off_m = _arm(core, 0.0, K)
        _, p_load = mannwhitneyu(on_l, off_l, alternative="less")      # containment: on < off
        _, p_m1 = mannwhitneyu(on_m, off_m, alternative="greater")     # polarization: on > off
        by_cap[f"{K:g}"] = {
            "carrying_capacity": K,
            "p_load_one_sided": float(p_load),
            "p_m1_one_sided": float(p_m1),
            "on_median": float(np.median(on_l)), "off_median": float(np.median(off_l)),
            "median_ratio_off_over_on": float(np.median(off_l) / max(1.0, np.median(on_l))),
            "on_max": float(on_l.max()), "off_max": float(off_l.max()),
            "escapes_gt1000_on": int((on_l > 1000).sum()), "escapes_gt1000_off": int((off_l > 1000).sum()),
            "contained_lt100_on": int((on_l < 100).sum()), "contained_lt100_off": int((off_l < 100).sum()),
            "m1_on_mean": float(on_m.mean()), "m1_on_std": float(on_m.std()),
            "m1_off_mean": float(off_m.mean()), "m1_off_std": float(off_m.std()),
            "on_loads": on_l.tolist(), "off_loads": off_l.tolist(),
        }
    out = {"n_seeds": N_SEEDS, "run_units": RUN_UNITS, "caps": CAPS, "by_cap": by_cap}
    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(json.dumps(out, indent=2))
    for k, v in by_cap.items():
        print(f"K={k}: p_load={v['p_load_one_sided']:.4f} ratio={v['median_ratio_off_over_on']:.1f}x "
              f"on_med={v['on_median']:.0f} off_med={v['off_median']:.0f} max={v['on_max']:.0f}/{v['off_max']:.0f} "
              f"cont={v['contained_lt100_on']}/{v['contained_lt100_off']} p_m1={v['p_m1_one_sided']:.1e}")


if __name__ == "__main__":
    main()
