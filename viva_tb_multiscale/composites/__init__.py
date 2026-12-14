"""Composite generators for viva-tb-multiscale.

Importing this package fires the `@composite_generator` decorators so the
generators are discoverable via
`pbg_superpowers.composite_generator.discover_generators()`.
"""
from . import nfkb_signaling  # noqa: F401  (fires generator decorator)
from . import multiscale_granuloma  # noqa: F401  (fires generator decorator)

__all__ = ["nfkb_signaling", "multiscale_granuloma"]
