"""nfkb_signaling composite — reused Lipniacki 2004 NF-kB signaling, driven by TNF.

Reuse-only wedge for the `repro-macrophage-polarization` investigation
(Marino et al. 2015). Marino's **Fig 7** shows that the NF-kB *signal activation
interval* — not its strength — separates contained from disseminating granulomas.
That interval is a property of the NF-kB nuclear-translocation dynamics, which we
reproduce here at the signaling scale with an EXISTING catalog simulator:

- **viva-tellurium** (`TelluriumProcess`, libRoadRunner/CVODE) runs the
  **Lipniacki 2004** NF-kB SBML (`data/lipniacki2004_driven.xml`, reused from
  viva-multiscale-nfkb), started from its pre-equilibrated steady state and driven
  by the `TNF_R` parameter (the TNF stimulus).

No new module and no Boolean/ABM layer are needed for this observable: with TNF
off nuclear NF-kB stays at baseline; with TNF on it rises and oscillates in damped
waves, and the interval between those activation events is the quantity Marino's
Fig 7 maps to granuloma outcome. The full granuloma-scale figure (Fig 4/Fig 3
R_GP over a lattice) still awaits the GranSim-style ABM module — see
`workspace/notes/reuse-and-new-modules.md`.

Emits `species_store` (all 15 Lipniacki species, incl. `NFKB_nuc`) and
`time_store` each interval.
"""
from __future__ import annotations

import json
from pathlib import Path

from ._decorator import composite_generator

_DATA = Path(__file__).resolve().parent / "data"
_XML = str(_DATA / "lipniacki2004_driven.xml")
_STEADY = json.loads((_DATA / "lipniacki2004_steady_state.json").read_text())
_SPECIES = _STEADY["species"]  # pre-equilibrated initial state (TNF_R = 0)

_EMIT = {"species_store": "map[float]", "time_store": "float"}


@composite_generator(
    name="nfkb_signaling",
    description=(
        "Reused Lipniacki 2004 NF-kB signaling (viva-tellurium) driven by TNF: "
        "nuclear NF-kB activation dynamics underlying Marino 2015 Fig 7 "
        "(NF-kB signal activation interval -> granuloma outcome). Reuse-only; no new module."
    ),
    parameters={
        "tnf": {
            "type": "float",
            "default": 1.0,
            "description": "TNF stimulus (the SBML's TNF_R parameter); 0.0 = none, 1.0 = on.",
        },
        "interval": {
            "type": "float",
            "default": 180.0,
            "description": "Emit/step interval in seconds.",
        },
    },
)
def build_nfkb_signaling_document(*, tnf: float = 1.0, interval: float = 180.0, core=None, **_) -> dict:
    """Return the process-bigraph state document for one TNF-driven NF-kB cell.

    Accepts (and ignores) ``core`` and any extra kwargs the generator framework
    passes — the document is static and needs no core at build time.
    """
    return {
        "nfkb": {
            "_type": "process",
            "address": "local:viva_tellurium.processes.TelluriumProcess",
            "config": {
                "model_file": _XML,
                "species_overrides": _SPECIES,
                "parameter_overrides": {"TNF_R": float(tnf)},
                "bulk_species": False,
            },
            "interval": float(interval),
            # Standalone (non-coupled): wire outputs to stores whose names DIFFER
            # from the port names, so the process's own maybe[map] `species` input
            # port is not auto-wired by name to the overwrite[map] output store
            # (which makes realization fail with a Maybe-vs-Overwrite wrapping clash).
            "outputs": {"species": ["species_store"], "time": ["time_store"]},
        },
        "emitter": {
            "_type": "step",
            "address": "local:RAMEmitter",
            "config": {"emit": _EMIT},
            "inputs": {"species_store": ["species_store"], "time_store": ["time_store"]},
        },
    }
