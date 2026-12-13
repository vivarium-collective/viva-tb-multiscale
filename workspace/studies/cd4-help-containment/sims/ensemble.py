"""Reproducible seeded ensemble for the CD4+ T-cell help → containment study.

Reproduction of the Wertheim et al. (2021) CD4+ T-cell platform claim at the
granuloma scale: conventional TB biology holds that CD4+ T-cell help is REQUIRED
for containment (HIV/CD4-depletion -> reactivation). In this granuloma_abm
reproduction, CD4 help is modeled by pro-inflammatory Tgam T cells that AMPLIFY
M1 polarization; `tcell_arrival_tick` sets when adaptive immunity begins
recruiting T cells. Setting it beyond the run length models CD4 depletion.

This runner gates the study's claim on the ENSEMBLE statistic (Mann-Whitney U),
never a single flagship seed, because the containment outcome is heavy-tailed
(stochastic early extracellular escape). It reports BOTH the one-sided MWU in the
biologically-expected direction (CD4-replete < CD4-depleted peak load) AND the
two-sided p with both medians, so the honest direction is unambiguous even if
the effect is reversed.

Run:  python sims/ensemble.py   (from the study dir; writes ensemble.json here)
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
SEEDS = list(range(1, N_SEEDS + 1))
RUN_TICKS = 60                      # 60 granuloma readouts
RUN_UNITS = 60.0 * RUN_TICKS        # interval=60.0 -> 3600 model-time units
REPLETE_TICK = 30                   # adaptive immunity arrives mid-run
DEPLETED_TICK = 100000             # never arrives within the run (CD4 depletion)
SWEEP_TICKS = [10, 30, 60, 100000]  # arrival-timing sweep


def _metrics(core, tcell_arrival_tick, seed):
    """Run one granuloma_abm seed; return (peak_load, final_load, final_m1, tcell_count)."""
    doc = granuloma_abm(
        core=core, grid_size=30, seed=seed, nfkb_activation=0.5, oxygen=1.0,
        drug_kill=0.0, tcell_arrival_tick=tcell_arrival_tick, interval=60.0,
    )
    sim = Composite({"state": doc}, core=core)
    sim.run(RUN_UNITS)
    res = gather_emitter_results(sim)[("emitter",)]
    peak_load = max(x["bacterial_load"] for x in res)
    final_load = res[-1]["bacterial_load"]
    final_m1 = res[-1]["m1_fraction"]
    tcell_count = res[-1]["tcell_count"]
    return float(peak_load), float(final_load), float(final_m1), float(tcell_count)


def _arm(core, tcell_arrival_tick):
    peak, final, m1, tcell = [], [], [], []
    for s in SEEDS:
        p, f, m, t = _metrics(core, tcell_arrival_tick, s)
        peak.append(p); final.append(f); m1.append(m); tcell.append(t)
    return (np.array(peak), np.array(final), np.array(m1), np.array(tcell))


def main():
    core = build_core()

    # --- Primary 2-arm contrast: CD4-replete vs CD4-depleted ---
    rep_peak, rep_final, rep_m1, rep_tcell = _arm(core, REPLETE_TICK)
    dep_peak, dep_final, dep_m1, dep_tcell = _arm(core, DEPLETED_TICK)

    # One-sided in the biologically-expected direction: replete contains better
    # (lower peak load) than depleted.
    u_one, p_one = mannwhitneyu(rep_peak, dep_peak, alternative="less")
    # Two-sided, so the honest direction is unambiguous even if reversed.
    u_two, p_two = mannwhitneyu(rep_peak, dep_peak, alternative="two-sided")

    rep_med, dep_med = float(np.median(rep_peak)), float(np.median(dep_peak))
    expected_protective = rep_med < dep_med

    # --- Arrival-timing sweep ---
    sweep = {}
    for tick in SWEEP_TICKS:
        if tick == REPLETE_TICK:
            peak = rep_peak
        elif tick == DEPLETED_TICK:
            peak = dep_peak
        else:
            peak, _f, _m, _t = _arm(core, tick)
        sweep[str(tick)] = {
            "median_peak_load": float(np.median(peak)),
            "mean_peak_load": float(peak.mean()),
            "peak_loads": peak.tolist(),
        }

    out = {
        "n_seeds": N_SEEDS,
        "seeds": SEEDS,
        "run_ticks": RUN_TICKS,
        "run_units": RUN_UNITS,
        "arms": {
            "cd4_replete": {"tcell_arrival_tick": REPLETE_TICK},
            "cd4_depleted": {"tcell_arrival_tick": DEPLETED_TICK},
        },
        "primary_contrast": {
            "endpoint": "peak_bacterial_load",
            "cd4_replete_median": rep_med,
            "cd4_depleted_median": dep_med,
            "median_ratio_depleted_over_replete": dep_med / max(1.0, rep_med),
            "mannwhitney_u_one_sided_replete_less": float(u_one),
            "mannwhitney_p_one_sided_replete_less": float(p_one),
            "mannwhitney_p_two_sided": float(p_two),
            "expected_protective_direction": bool(expected_protective),
            "cd4_replete_peak_loads": rep_peak.tolist(),
            "cd4_depleted_peak_loads": dep_peak.tolist(),
        },
        "mechanism_check": {
            # Depleted arm should have ~0 T cells; replete arm should have T cells
            # present -> confirms the T-cell recruitment is actually wired.
            "cd4_replete_final_m1_mean": float(rep_m1.mean()),
            "cd4_replete_final_m1_std": float(rep_m1.std()),
            "cd4_depleted_final_m1_mean": float(dep_m1.mean()),
            "cd4_depleted_final_m1_std": float(dep_m1.std()),
            "cd4_replete_tcell_count_mean": float(rep_tcell.mean()),
            "cd4_replete_tcell_count_median": float(np.median(rep_tcell)),
            "cd4_depleted_tcell_count_mean": float(dep_tcell.mean()),
            "cd4_depleted_tcell_count_median": float(np.median(dep_tcell)),
            "cd4_replete_final_loads": rep_final.tolist(),
            "cd4_depleted_final_loads": dep_final.tolist(),
            "cd4_replete_tcell_counts": rep_tcell.tolist(),
            "cd4_depleted_tcell_counts": dep_tcell.tolist(),
        },
        "arrival_timing_sweep": sweep,
    }

    Path(__file__).resolve().parent.parent.joinpath("ensemble.json").write_text(
        json.dumps(out, indent=2))

    # --- Compact summary ---
    print("=== CD4 help -> containment ensemble (n=%d/arm) ===" % N_SEEDS)
    print("PRIMARY: peak bacterial load, CD4-replete (arrival=%d) vs CD4-depleted (arrival=%d)"
          % (REPLETE_TICK, DEPLETED_TICK))
    print("  replete  median peak = %.1f" % rep_med)
    print("  depleted median peak = %.1f" % dep_med)
    print("  ratio depleted/replete = %.2fx" % (dep_med / max(1.0, rep_med)))
    print("  MWU one-sided (replete<depleted, protective) p = %.4f" % p_one)
    print("  MWU two-sided p = %.4f" % p_two)
    print("  expected protective direction (replete<depleted)? %s" % expected_protective)
    print("MECHANISM wiring check (final tcell_count):")
    print("  replete  tcell_count mean=%.1f median=%.1f" % (rep_tcell.mean(), np.median(rep_tcell)))
    print("  depleted tcell_count mean=%.1f median=%.1f" % (dep_tcell.mean(), np.median(dep_tcell)))
    print("  replete  final m1 = %.3f +/- %.3f" % (rep_m1.mean(), rep_m1.std()))
    print("  depleted final m1 = %.3f +/- %.3f" % (dep_m1.mean(), dep_m1.std()))
    print("ARRIVAL-TIMING SWEEP (median peak load):")
    for tick in SWEEP_TICKS:
        print("  arrival=%6d -> median peak = %.1f" % (tick, sweep[str(tick)]["median_peak_load"]))


if __name__ == "__main__":
    main()
