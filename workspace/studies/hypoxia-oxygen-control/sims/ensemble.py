"""Reproducible oxygen-control ensemble for the hypoxia granuloma study.

Reproduces the central claim of Sershen et al. (2016): hypoxia impairs
granuloma bacterial control. The granuloma_abm ABM (a clean-room GranSim
reproduction, viva-gransim) scales M1 macrophage killing by tissue oxygen
via kill_p = kill_prob_m1 * (0.4 + 0.6 * oxygen); as oxygen falls, M1
bactericidal capacity drops and bacterial load should rise.

Two pieces:
  1. Primary 2-arm contrast: normoxic oxygen=1.0 vs hypoxic oxygen=0.2,
     24 seeds/arm, peak bacterial load. One-sided Mann-Whitney U testing
     hypoxic > normoxic peak load.
  2. Dose-response phase curve over oxygen in {1.0, 0.8, 0.6, 0.4, 0.2},
     24 seeds each; median peak load + median m1_fraction per level.

Gates the study's claim on the ENSEMBLE statistic, never a single seed.

Run:  python sims/ensemble.py   (writes ensemble.json next to the study)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

from process_bigraph import Composite, gather_emitter_results
from viva_tb_multiscale.core import build_core
from viva_gransim.composites.granuloma import granuloma_abm

N_SEEDS = 24
RUN_TICKS = 60
INTERVAL = 60.0
RUN_UNITS = INTERVAL * RUN_TICKS  # 3600 model-time units = 60 granuloma ticks
GRID_SIZE = 30
NFKB_ACTIVATION = 0.5
DOSE_LEVELS = [1.0, 0.8, 0.6, 0.4, 0.2]


def _metrics(core, oxygen, seed):
    doc = granuloma_abm(
        core=core, grid_size=GRID_SIZE, seed=seed,
        nfkb_activation=NFKB_ACTIVATION, oxygen=oxygen,
        drug_kill=0.0, interval=INTERVAL,
    )
    sim = Composite({"state": doc}, core=core)
    sim.run(RUN_UNITS)
    res = gather_emitter_results(sim)[("emitter",)]
    peak_load = max(x["bacterial_load"] for x in res)
    final_m1 = res[-1]["m1_fraction"]
    return float(peak_load), float(final_m1)


def _arm(core, oxygen, seeds):
    loads, m1s = [], []
    for s in seeds:
        pl, m1 = _metrics(core, oxygen, s)
        loads.append(pl)
        m1s.append(m1)
    return np.array(loads), np.array(m1s)


def main():
    core = build_core()
    seeds = list(range(1, N_SEEDS + 1))

    # Primary 2-arm contrast: normoxic (1.0) vs hypoxic (0.2).
    normoxic_load, normoxic_m1 = _arm(core, 1.0, seeds)
    hypoxic_load, hypoxic_m1 = _arm(core, 0.2, seeds)

    # One-sided test: hypoxic peak load > normoxic peak load (hypoxia impairs control).
    u_load, p_load = mannwhitneyu(hypoxic_load, normoxic_load, alternative="greater")

    # Dose-response phase curve.
    dose = {}
    for o2 in DOSE_LEVELS:
        if o2 == 1.0:
            dl, dm = normoxic_load, normoxic_m1
        elif o2 == 0.2:
            dl, dm = hypoxic_load, hypoxic_m1
        else:
            dl, dm = _arm(core, o2, seeds)
        dose[f"{o2:.1f}"] = {
            "oxygen": o2,
            "median_peak_load": float(np.median(dl)),
            "median_m1_fraction": float(np.median(dm)),
            "peak_loads": dl.tolist(),
            "m1_fractions": dm.tolist(),
        }

    out = {
        "n_seeds": N_SEEDS,
        "seeds": seeds,
        "run_ticks": RUN_TICKS,
        "run_units": RUN_UNITS,
        "grid_size": GRID_SIZE,
        "nfkb_activation": NFKB_ACTIVATION,
        "primary_contrast": {
            "normoxic_oxygen": 1.0,
            "hypoxic_oxygen": 0.2,
            "normoxic_median_peak_load": float(np.median(normoxic_load)),
            "hypoxic_median_peak_load": float(np.median(hypoxic_load)),
            "median_ratio_hypoxic_over_normoxic": float(
                np.median(hypoxic_load) / max(1e-9, np.median(normoxic_load))),
            "normoxic_mean_peak_load": float(normoxic_load.mean()),
            "hypoxic_mean_peak_load": float(hypoxic_load.mean()),
            "normoxic_median_m1": float(np.median(normoxic_m1)),
            "hypoxic_median_m1": float(np.median(hypoxic_m1)),
            "mannwhitney_u": float(u_load),
            "mannwhitney_p_hypoxic_greater": float(p_load),
            "normoxic_peak_loads": normoxic_load.tolist(),
            "hypoxic_peak_loads": hypoxic_load.tolist(),
        },
        "dose_response": dose,
    }

    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(
        json.dumps(out, indent=2))

    pc = out["primary_contrast"]
    print("=== hypoxia-oxygen-control ensemble ===")
    print(f"n_seeds/arm: {N_SEEDS}  run_units: {RUN_UNITS}  grid: {GRID_SIZE}")
    print(f"normoxic (O2=1.0) median peak load: {pc['normoxic_median_peak_load']:.2f}")
    print(f"hypoxic  (O2=0.2) median peak load: {pc['hypoxic_median_peak_load']:.2f}")
    print(f"ratio hypoxic/normoxic: {pc['median_ratio_hypoxic_over_normoxic']:.2f}x")
    print(f"one-sided MWU (hypoxic > normoxic) p = {pc['mannwhitney_p_hypoxic_greater']:.4g}")
    print("dose-response (oxygen -> median peak load / median m1):")
    for k in [f"{o:.1f}" for o in DOSE_LEVELS]:
        d = dose[k]
        print(f"  O2={d['oxygen']:.1f}: peak_load={d['median_peak_load']:.2f}  m1={d['median_m1_fraction']:.3f}")


if __name__ == "__main__":
    main()
