"""multiscale_granuloma composite — the Marino 2015 Fig 7 reproduction ACROSS SCALES.

Couples two scales through a shared store, so the signaling scale drives the
tissue scale:

  signaling   TelluriumProcess (Lipniacki NF-κB SBML, viva-tellurium)
              → nuclear NF-κB concentration  [species_store.NFKB_nuc]
  adapter     NfkbActivationStep  → 0..1 macrophage-activation signal  [nfkb_activation]
  granuloma   GranSimReproductionProcess (viva-gransim)  reads nfkb_activation,
              which tips the M1/M2 polarization balance → containment vs dissemination.

This realizes Marino Fig 7 as a genuine multiscale statement: the NF-κB
signal-activation level at the molecular scale sets the granuloma outcome at the
tissue scale. The ``tnf`` parameter is the single upstream driver — with TNF on,
NF-κB activates, macrophages polarize M1, and the lesion is contained; with TNF
off, NF-κB stays at rest, macrophages skew M2, and the infection disseminates.

Reuses: viva-tellurium (ODE/CVODE) + viva-gransim (GranSim reproduction) +
the workspace's own NfkbActivationStep. No new simulator.
"""

from __future__ import annotations

from ._decorator import composite_generator
from .nfkb_signaling import _XML, _SPECIES

_EMIT = {
    "nfkb_nuc": "float",
    "nfkb_activation": "float",
    "bacterial_load": "float",
    "m1_fraction": "float",
    "rgp": "float",
    "granuloma_radius": "float",
    "tnf_total": "float",
    "macrophage_counts": "map[float]",
}


@composite_generator(
    name="multiscale_granuloma",
    description=(
        "Marino 2015 Fig 7 ACROSS SCALES: Lipniacki NF-κB signaling (viva-tellurium) "
        "→ activation adapter → GranSim granuloma ABM (viva-gransim). TNF drives NF-κB "
        "activation, which tips M1/M2 polarization and decides containment vs "
        "dissemination. Reuse-only coupling; no new simulator."
    ),
    parameters={
        "tnf": {"type": "float", "default": 1.0,
                "description": "TNF stimulus to NF-κB (SBML TNF_R); 0.0 none, 1.0 on. The single upstream driver."},
        "grid_size": {"type": "integer", "default": 30, "description": "Granuloma lattice edge (compartments)"},
        "seed": {"type": "integer", "default": 1, "description": "Granuloma RNG seed"},
        "oxygen": {"type": "float", "default": 1.0, "description": "Tissue oxygen 1 normoxic..0 anoxic"},
        "drug_kill": {"type": "float", "default": 0.0, "description": "Lumped antibiotic kill 0..1/tick"},
        "nfkb_interval": {"type": "float", "default": 180.0,
                          "description": "NF-κB signaling step (shared model-time units). The Lipniacki "
                                         "NF-κB model needs ~2e4 units to reach its activated plateau, so "
                                         "run the composite for ~21600 units."},
        "gran_interval": {"type": "float", "default": 360.0,
                          "description": "Granuloma readout step (shared model-time units); ~60 readouts over a 21600-unit run"},
        "abm_steps_per_tick": {"type": "integer", "default": 6,
                               "description": "ABM micro-steps advanced per granuloma readout. Timescale "
                                              "separation: ~360 ABM steps over the 21600-unit signaling run, "
                                              "the window where the M1/M2 balance decides the outcome."},
        "ext_clearance": {"type": "float", "default": 0.0,
                          "description": "Basal per-tick clearance of free extracellular Mtb (0 = off). "
                                         "Dampens the stochastic early-escape tail; used by the clearance "
                                         "follow-up study to test whether signal→containment becomes significant."},
        "carrying_capacity": {"type": "float", "default": 0.0,
                              "description": "Per-compartment extracellular-Mtb carrying capacity (GranSim; "
                                             "Sershen 2016 K≈220). 0 = off. >0 bounds the stochastic-escape "
                                             "tail via logistic growth while preserving the M1-killing lever."},
        "fixed_count_killing": {"type": "boolean", "default": False,
                                "description": "GranSim fixed-count killing (Sershen 2016 Table 2: M1 ≤10, "
                                               "resting ≤2 bacteria/tick). False = fractional. True makes "
                                               "containment density-dependent on M1 count."},
    },
)
def multiscale_granuloma(core=None, *, tnf=1.0, grid_size=30, seed=1, oxygen=1.0,
                         drug_kill=0.0, nfkb_interval=180.0, gran_interval=360.0,
                         abm_steps_per_tick=6, ext_clearance=0.0, carrying_capacity=0.0,
                         fixed_count_killing=False):
    # timescale separation: each granuloma fire advances only abm_steps_per_tick
    # ABM micro-steps, so the long signaling run (needed for NF-κB to activate)
    # maps to the ABM's natural ~360-step resolution window rather than thousands
    # of steps (which would let extracellular Mtb grow unboundedly).
    gran_dt_min = float(gran_interval) / max(1, int(abm_steps_per_tick))
    return {
        # ── signaling scale: Lipniacki NF-κB (reused) ──
        "nfkb": {
            "_type": "process",
            "address": "local:viva_tellurium.processes.TelluriumProcess",
            "config": {
                "model_file": _XML,
                "species_overrides": _SPECIES,
                "parameter_overrides": {"TNF_R": float(tnf)},
                "bulk_species": False,
            },
            "interval": float(nfkb_interval),
            "outputs": {"species": ["species_store"], "time": ["time_store"]},
        },
        # ── adapter: nuclear NF-κB → 0..1 activation ──
        "activation_adapter": {
            "_type": "step",
            "address": "local:NfkbActivationStep",
            "config": {},
            "inputs": {"nuclear_nfkb": ["species_store", "NFKB_nuc"]},
            "outputs": {"activation": ["nfkb_activation"]},
        },
        # ── granuloma scale: GranSim reproduction (reused) ──
        "gransim": {
            "_type": "process",
            "address": "local:GranSimReproductionProcess",
            "config": {"grid_size": int(grid_size), "seed": int(seed), "dt_min": gran_dt_min,
                       "ext_clearance": float(ext_clearance),
                       "carrying_capacity": float(carrying_capacity),
                       "fixed_count_killing": bool(fixed_count_killing)},
            "interval": float(gran_interval),
            "inputs": {
                "nfkb_activation": ["nfkb_activation"],
                "oxygen": ["oxygen"],
                "drug_kill": ["drug_kill"],
            },
            "outputs": {
                "bacterial_load": ["bacterial_load"],
                "macrophage_counts": ["macrophage_counts"],
                "tcell_count": ["tcell_count"],
                "granuloma_radius": ["granuloma_radius"],
                "tnf_total": ["tnf_total"],
                "m1_fraction": ["m1_fraction"],
                "rgp": ["rgp"],
                "grid": ["grid"],
            },
        },
        # ── shared stores ──
        "nfkb_activation": 0.0,
        "oxygen": float(oxygen),
        "drug_kill": float(drug_kill),
        # ── emitter: track the whole cascade ──
        "emitter": {
            "_type": "step",
            "address": "local:RAMEmitter",
            "config": {"emit": _EMIT},
            "inputs": {
                "nfkb_nuc": ["species_store", "NFKB_nuc"],
                "nfkb_activation": ["nfkb_activation"],
                "bacterial_load": ["bacterial_load"],
                "m1_fraction": ["m1_fraction"],
                "rgp": ["rgp"],
                "granuloma_radius": ["granuloma_radius"],
                "tnf_total": ["tnf_total"],
                "macrophage_counts": ["macrophage_counts"],
            },
        },
    }
