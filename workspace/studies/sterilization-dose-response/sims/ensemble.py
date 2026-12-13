"""Reproducible ensemble for the antibiotic-sterilization dose-response study.

Runs the granuloma_abm composite (viva-gransim) with a lumped `drug_kill`
antibiotic-effect input and asks whether drug killing drives dose-dependent
Mtb sterilization of the granuloma (Pienaar et al. 2016, qualitative).

Two layers, both gated on the ENSEMBLE, never a single seed:

  1. Primary 2-arm contrast: no-drug (drug_kill=0.0) vs treated (drug_kill=0.3),
     24 seeds/arm (seeds 1..24). Endpoint = FINAL bacterial load. One-sided
     Mann-Whitney U for treated < no-drug. Sterilization fraction per arm =
     fraction of seeds with final load < 1.0 (effectively cleared).

  2. Dose-response phase curve: drug_kill in {0.0, 0.1, 0.2, 0.3, 0.5},
     24 seeds each; median final load + sterilization fraction per level.

Run:  python sims/ensemble.py   (writes ensemble.json next to study.yaml)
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
GRID_SIZE = 30
INTERVAL = 60.0
RUN_UNITS = INTERVAL * 60  # 60 ticks
STERILE_THRESHOLD = 1.0  # final load < this => effectively cleared
NO_DRUG = 0.0
TREATED = 0.3
DOSES = [0.0, 0.1, 0.2, 0.3, 0.5]


def _final_load(core, drug_kill, seed):
    doc = granuloma_abm(
        core=core, grid_size=GRID_SIZE, seed=seed,
        nfkb_activation=0.5, oxygen=1.0, drug_kill=drug_kill, interval=INTERVAL,
    )
    sim = Composite({"state": doc}, core=core)
    sim.run(RUN_UNITS)
    res = gather_emitter_results(sim)[("emitter",)]
    peak_load = max(x["bacterial_load"] for x in res)
    final_load = res[-1]["bacterial_load"]
    return float(final_load), float(peak_load)


def _sterile_fraction(final_loads):
    arr = np.asarray(final_loads)
    return float((arr < STERILE_THRESHOLD).mean())


def main():
    core = build_core()
    seeds = list(range(1, N_SEEDS + 1))

    # --- Primary 2-arm contrast ---------------------------------------------
    nodrug = [_final_load(core, NO_DRUG, s) for s in seeds]
    treated = [_final_load(core, TREATED, s) for s in seeds]
    nodrug_final = np.array([x[0] for x in nodrug])
    treated_final = np.array([x[0] for x in treated])

    u_stat, p_less = mannwhitneyu(treated_final, nodrug_final, alternative="less")

    primary = {
        "no_drug_drug_kill": NO_DRUG,
        "treated_drug_kill": TREATED,
        "no_drug_final_median": float(np.median(nodrug_final)),
        "treated_final_median": float(np.median(treated_final)),
        "no_drug_final_mean": float(nodrug_final.mean()),
        "treated_final_mean": float(treated_final.mean()),
        "no_drug_sterilization_fraction": _sterile_fraction(nodrug_final),
        "treated_sterilization_fraction": _sterile_fraction(treated_final),
        "mannwhitney_u": float(u_stat),
        "mannwhitney_p_less": float(p_less),
        "no_drug_final_loads": nodrug_final.tolist(),
        "treated_final_loads": treated_final.tolist(),
    }

    # --- Dose-response phase curve ------------------------------------------
    dose_response = []
    dose_final = {}
    for d in DOSES:
        # reuse the already-run arms where the dose matches
        if d == NO_DRUG:
            finals = nodrug_final
        elif d == TREATED:
            finals = treated_final
        else:
            finals = np.array([_final_load(core, d, s)[0] for s in seeds])
        dose_final[d] = finals
        dose_response.append({
            "drug_kill": d,
            "median_final_load": float(np.median(finals)),
            "mean_final_load": float(finals.mean()),
            "sterilization_fraction": _sterile_fraction(finals),
            "final_loads": finals.tolist(),
        })

    # monotonicity check on the median curve
    medians = [row["median_final_load"] for row in dose_response]
    sterile_fracs = [row["sterilization_fraction"] for row in dose_response]
    monotone_down = all(medians[i] >= medians[i + 1] for i in range(len(medians) - 1))
    sterile_monotone_up = all(
        sterile_fracs[i] <= sterile_fracs[i + 1] for i in range(len(sterile_fracs) - 1)
    )

    out = {
        "n_seeds": N_SEEDS,
        "grid_size": GRID_SIZE,
        "interval": INTERVAL,
        "run_units": RUN_UNITS,
        "ticks": 60,
        "sterile_threshold": STERILE_THRESHOLD,
        "endpoint": "final_bacterial_load",
        "seeds": seeds,
        "primary_contrast": primary,
        "dose_response": dose_response,
        "dose_median_curve": medians,
        "dose_sterilization_curve": sterile_fracs,
        "median_curve_monotone_decreasing": bool(monotone_down),
        "sterilization_curve_monotone_increasing": bool(sterile_monotone_up),
    }

    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(
        json.dumps(out, indent=2))

    # compact summary
    print("=== primary 2-arm contrast (final bacterial load) ===")
    print(f"  no-drug (drug_kill=0.0): median={primary['no_drug_final_median']:.3f} "
          f"sterilized={primary['no_drug_sterilization_fraction']:.3f}")
    print(f"  treated (drug_kill=0.3): median={primary['treated_final_median']:.3f} "
          f"sterilized={primary['treated_sterilization_fraction']:.3f}")
    print(f"  Mann-Whitney U one-sided (treated<no-drug): p={primary['mannwhitney_p_less']:.3e}")
    print("=== dose-response (drug_kill -> median final load, sterilization fraction) ===")
    for row in dose_response:
        print(f"  drug_kill={row['drug_kill']:.1f}: "
              f"median={row['median_final_load']:.3f}  "
              f"sterilized={row['sterilization_fraction']:.3f}")
    print(f"median curve monotone decreasing: {monotone_down}")
    print(f"sterilization curve monotone increasing: {sterile_monotone_up}")


if __name__ == "__main__":
    main()
