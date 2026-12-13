"""Reproducible 10-seed ensemble for the multiscale granuloma study.

Runs the multiscale_granuloma composite (Lipniacki NF-κB → adapter → GranSim ABM)
for TNF-on vs TNF-off across N seeds and records, per seed, the peak bacterial
load and the final M1 fraction. Gates the study's claim on the ENSEMBLE statistic
(Mann-Whitney U), never a single flagship seed.

Run:  python sims/ensemble.py   (from the study dir; writes ensemble.json here)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

from process_bigraph import Composite, gather_emitter_results
from viva_tb_multiscale.core import build_core
from viva_tb_multiscale.composites.multiscale_granuloma import multiscale_granuloma

N_SEEDS = 10
RUN_UNITS = 21600.0


def _metrics(core, tnf, seed):
    doc = multiscale_granuloma(core=core, tnf=tnf, grid_size=30, seed=seed)
    sim = Composite({"state": doc}, core=core)
    sim.run(RUN_UNITS)
    res = gather_emitter_results(sim)[("emitter",)]
    peak_load = max(x["bacterial_load"] for x in res)
    final_m1 = res[-1]["m1_fraction"]
    return float(peak_load), float(final_m1)


def main():
    core = build_core()
    seeds = list(range(1, N_SEEDS + 1))
    on = [_metrics(core, 1.0, s) for s in seeds]
    off = [_metrics(core, 0.0, s) for s in seeds]
    on_load, on_m1 = np.array([x[0] for x in on]), np.array([x[1] for x in on])
    off_load, off_m1 = np.array([x[0] for x in off]), np.array([x[1] for x in off])

    u_m1, p_m1 = mannwhitneyu(on_m1, off_m1, alternative="greater")
    u_load, p_load = mannwhitneyu(on_load, off_load, alternative="less")

    out = {
        "n_seeds": N_SEEDS,
        "run_units": RUN_UNITS,
        "m1_fraction": {
            "tnf_on_mean": float(on_m1.mean()), "tnf_on_std": float(on_m1.std()),
            "tnf_off_mean": float(off_m1.mean()), "tnf_off_std": float(off_m1.std()),
            "mannwhitney_p_greater": float(p_m1),
            "no_overlap": bool(on_m1.min() > off_m1.max()),
        },
        "peak_bacterial_load": {
            "tnf_on_median": float(np.median(on_load)),
            "tnf_off_median": float(np.median(off_load)),
            "median_ratio_off_over_on": float(np.median(off_load) / max(1.0, np.median(on_load))),
            "mannwhitney_p_less": float(p_load),
            "tnf_on_loads": on_load.tolist(),
            "tnf_off_loads": off_load.tolist(),
        },
    }
    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(
        json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
