"""Calibration study (explicitly a FIT, with provenance and held-out validation) — can the
continuous-polarization model's full Marino Fig 4A trajectory be recovered by calibrating its
parameters, after adding the one principled missing knob (activation-persistence / hysteresis)?

This is DELIBERATELY NOT a provided-mechanisms-only study. continuous-polarization-crossover
reproduced Fig 4A's late ordering (disseminating R_GP above contained) for the first time, but a
neutral parameterization overshot: contained lesions resolved so completely they lost the high
EARLY R_GP, so the full contained-above-then-crossover shape was reproduced in direction only. The
arc named the next step as a calibration: fit the resolution timescale and an activation-persistence
term to Fig 4A, with held-out validation, and see whether the full shape is reachable.

The target (what a FULL Fig 4A reproduction requires), stated BEFORE the grid is run:
  (1) early association   — contained lesions carry a HIGHER R_GP than disseminating ones early,
  (2) late flip           — disseminating carry a higher R_GP than contained late,
  (3) interior crossover  — the two trajectories cross in the interior (not at tick ~2), and
  (4) recovered containment — more than the un-fit 10/60 lesions contain.
A cell PASSES only if all four hold. (Marino's absolute crossover DAY is not a target: model time is
uncalibrated to days, so only the ORDERING shape is gradeable.)

The calibration space (the principled knobs; NOT outcome-conditional, NOT per-figure hand-tuning):
  polar_relax       — how fast polarization tracks its target,
  polar_stim_k      — antigen half-saturation of the stimulus gate (burden- vs drive-dominated R_GP),
  polar_decay_frac  — NEW hysteresis knob: downward relaxation = polar_relax * this (<1 = sticky).
Sweep the grid × (NF-κB 0.3–0.7 × 12 seeds = 60 granulomas) per cell; score each cell's 60-granuloma
ensemble against the 4-part target. Train on seeds 1–6, validate the selected best cell on held-out
seeds 7–12. Report whatever the grid gives — including, honestly, that no cell passes.

Run:  python sims/ensemble.py
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
from process_bigraph import Composite, gather_emitter_results
from viva_gransim.core import build_core
from viva_gransim.composites.granuloma import granuloma_abm

NFKB = [0.3, 0.4, 0.5, 0.6, 0.7]
SEEDS = list(range(1, 13))
TRAIN = set(range(1, 7))          # seeds 1–6 select the best cell
HOLDOUT = set(range(7, 13))       # seeds 7–12 validate it
T = 60
INTERVAL = 60.0
CONTAIN = 100.0
UNFIT_CONTAINED = 10              # continuous-polarization-crossover's containment (10/60)

# the principled calibration grid
RELAX = [0.2, 0.3, 0.5]
STIMK = [0.5, 2.0, 5.0]
DECAY = [1.0, 0.3, 0.1]


def run_cell(core, relax, stimk, decay, seeds):
    rows = []
    for nf in NFKB:
        for s in seeds:
            doc = granuloma_abm(core=core, grid_size=30, seed=s, nfkb_activation=nf,
                                carrying_capacity=220.0, interval=INTERVAL,
                                il10_feedback=True, caseation=True, load_driven_tnf=True,
                                continuous_polarization=True, polar_relax=relax,
                                polar_stim_k=stimk, polar_decay_frac=decay)
            sim = Composite({"state": doc}, core=core); sim.run(INTERVAL * T)
            r = gather_emitter_results(sim)[("emitter",)]
            rgp = [float(x["rgp"]) for x in r if "rgp" in x]
            load = [float(x["bacterial_load"]) for x in r if "bacterial_load" in x][-1]
            rows.append({"rgp": rgp, "load": load})
    return rows


def score(rows):
    cont = [x for x in rows if x["load"] < CONTAIN]
    diss = [x for x in rows if x["load"] >= CONTAIN]
    if not cont or not diss:
        return {"n_contained": len(cont), "n_dissem": len(diss), "degenerate": True,
                "early_assoc": False, "late_flip": False, "interior_crossover": False,
                "containment_recovered": len(cont) > UNFIT_CONTAINED, "passes": False}
    L = min(len(x["rgp"]) for x in rows)
    rc = np.array([x["rgp"][:L] for x in cont]).mean(axis=0)
    rd = np.array([x["rgp"][:L] for x in diss]).mean(axis=0)
    e, late = slice(1, L // 4), slice(3 * L // 4, L)
    ce, cl, de, dl = float(rc[e].mean()), float(rc[late].mean()), float(rd[e].mean()), float(rd[late].mean())
    ticks = [t for t in range(1, L) if rc[t - 1] >= rd[t - 1] and rc[t] < rd[t]]
    early_assoc = ce > de
    late_flip = dl > cl
    interior = bool(ticks) and (L // 5) < ticks[0] < (4 * L // 5)
    cont_recovered = len(cont) > UNFIT_CONTAINED
    return {"n_contained": len(cont), "n_dissem": len(diss), "degenerate": False,
            "rgp_contained_early": ce, "rgp_contained_late": cl,
            "rgp_dissem_early": de, "rgp_dissem_late": dl,
            "crossover_tick": ticks[0] if ticks else None, "time_points": L,
            "early_assoc": early_assoc, "late_flip": late_flip,
            "interior_crossover": interior, "containment_recovered": cont_recovered,
            "passes": bool(early_assoc and late_flip and interior and cont_recovered),
            "rgp_contained_t": rc.tolist(), "rgp_dissem_t": rd.tolist()}


def main():
    core = build_core()
    cells = []
    for relax, stimk, decay in itertools.product(RELAX, STIMK, DECAY):
        rows = run_cell(core, relax, stimk, decay, SEEDS)
        full = score(rows)
        train = score([r for r, (nf, s) in zip(rows, itertools.product(NFKB, SEEDS)) if s in TRAIN])
        cells.append({"relax": relax, "stim_k": stimk, "decay_frac": decay,
                      "full": full, "train": train})
        print(f"relax={relax} k={stimk} decay={decay}: "
              f"cont={full['n_contained']} earlyAssoc={full['early_assoc']} lateFlip={full['late_flip']} "
              f"cross={full.get('crossover_tick')} PASS={full['passes']}")

    any_pass = [c for c in cells if c["full"]["passes"]]
    # selection is on TRAIN seeds only (held-out seeds never used to pick)
    def train_shape_score(c):
        t = c["train"]
        return (int(t["early_assoc"]) + int(t["late_flip"]) + int(t["interior_crossover"]) + int(t["containment_recovered"]))
    best = max(cells, key=lambda c: (train_shape_score(c), c["train"].get("n_contained", 0)))
    # validate the best (train-selected) cell on held-out seeds
    rows_hold = run_cell(core, best["relax"], best["stim_k"], best["decay_frac"], sorted(HOLDOUT))
    best_holdout = score(rows_hold)

    out = {
        "is_calibration_fit": True, "provided_mechanisms_only": False,
        "target": {"early_assoc": "contained R_GP > disseminating early",
                   "late_flip": "disseminating R_GP > contained late",
                   "interior_crossover": "trajectories cross in the interior (not tick ~2)",
                   "containment_recovered": f"more than {UNFIT_CONTAINED}/60 lesions contain",
                   "note": "absolute crossover DAY not targeted (model time uncalibrated)"},
        "grid": {"polar_relax": RELAX, "polar_stim_k": STIMK, "polar_decay_frac": DECAY},
        "nfkb_sweep": NFKB, "seeds": SEEDS, "train_seeds": sorted(TRAIN), "holdout_seeds": sorted(HOLDOUT),
        "n_cells": len(cells), "n_cells_pass": len(any_pass),
        "any_cell_passes": bool(any_pass),
        "cells": cells,
        "best_cell": {"relax": best["relax"], "stim_k": best["stim_k"], "decay_frac": best["decay_frac"],
                      "train": best["train"], "full": best["full"], "holdout": best_holdout},
    }
    sd = Path(__file__).resolve().parent.parent
    sd.joinpath("ensemble.json").write_text(json.dumps(out, indent=1))
    # a compact phase-map grid artifact (one row per cell, the 4 criteria + pass)
    import csv
    with sd.joinpath("grid", "phase_map.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["polar_relax", "polar_stim_k", "polar_decay_frac", "n_contained",
                    "early_assoc", "late_flip", "interior_crossover", "containment_recovered", "passes"])
        for c in cells:
            f = c["full"]
            w.writerow([c["relax"], c["stim_k"], c["decay_frac"], f["n_contained"],
                        f["early_assoc"], f["late_flip"], f["interior_crossover"],
                        f["containment_recovered"], f["passes"]])
    print(f"\n{len(any_pass)}/{len(cells)} cells pass the full Fig 4A target.")
    print(f"best (train-selected) cell: relax={best['relax']} k={best['stim_k']} decay={best['decay_frac']}")
    bt, bh = best["train"], best_holdout
    print(f"  train:   earlyAssoc={bt['early_assoc']} lateFlip={bt['late_flip']} "
          f"interior={bt['interior_crossover']} contRecovered={bt['containment_recovered']} passes={bt['passes']}")
    print(f"  holdout: earlyAssoc={bh['early_assoc']} lateFlip={bh['late_flip']} "
          f"interior={bh['interior_crossover']} contRecovered={bh['containment_recovered']} passes={bh['passes']}")


if __name__ == "__main__":
    main()
