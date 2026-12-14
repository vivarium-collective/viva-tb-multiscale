"""Workspace processes for viva-tb-multiscale.

Currently one small cross-scale adapter that converts the signaling-scale NF-κB
readout (nuclear NF-κB concentration, from the Lipniacki model via viva-tellurium)
into the dimensionless 0..1 activation signal the granuloma-scale ABM
(viva-gransim ``GranSimReproductionProcess``) reads on its ``nfkb_activation``
port. This is the seam that makes Marino 2015 Fig 7 a *multiscale* statement:
the NF-κB signal-activation level at the signaling scale tips the M1/M2
macrophage-polarization balance at the granuloma scale, which decides outcome.
"""

from __future__ import annotations

from process_bigraph import Step


class NfkbActivationStep(Step):
    """Map nuclear NF-κB concentration → a 0..1 macrophage-activation signal.

    A stateless rescale: ``activation = clip((nuclear_nfkb - rest)/(sat - rest), 0, 1)``.
    With the Lipniacki model the resting nuclear NF-κB sits near ``rest`` and the
    TNF-driven activated level approaches ``sat``, so TNF-off → activation ≈ 0
    (M2-skewed, permissive) and TNF-on → activation ≈ 1 (M1-dominant, containing).
    """

    config_schema = {
        "rest": {"_type": "float", "_default": 0.0023},        # resting nuclear NF-κB
        "saturation": {"_type": "float", "_default": 0.05},    # ~activated plateau
    }

    def inputs(self):
        return {"nuclear_nfkb": "float"}

    def outputs(self):
        return {"activation": "overwrite[float]"}

    def describe(self):
        return {
            "summary": "Cross-scale adapter: nuclear NF-κB concentration → 0..1 "
                       "macrophage-activation signal for the granuloma ABM.",
            "description": (
                "Rescales the signaling-scale nuclear NF-κB readout (Lipniacki model, "
                "viva-tellurium) to the dimensionless 0..1 activation the granuloma-scale "
                "GranSimReproductionProcess reads, clamping to [0,1] between a resting "
                "and a saturating level. This is the coupling seam of the Marino 2015 "
                "Fig 7 multiscale reproduction."
            ),
            "ports": {
                "nuclear_nfkb": "nuclear NF-κB concentration (Lipniacki model units)",
                "activation": "macrophage-activation signal 0..1 (dimensionless)",
            },
        }

    def update(self, state, interval=None):
        nfkb = float(state.get("nuclear_nfkb") or 0.0)
        rest = float(self.config["rest"])
        sat = float(self.config["saturation"])
        span = max(sat - rest, 1e-9)
        activation = (nfkb - rest) / span
        activation = min(1.0, max(0.0, activation))
        return {"activation": activation}
