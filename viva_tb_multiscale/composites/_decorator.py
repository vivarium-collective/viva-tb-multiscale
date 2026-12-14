"""Shared `@composite_generator` import with a no-op fallback for
environments where pbg-superpowers isn't installed (e.g. CI).
"""

try:
    from pbg_superpowers.composite_generator import composite_generator
    HAS_PBG_SUPERPOWERS = True
except Exception:  # pragma: no cover
    HAS_PBG_SUPERPOWERS = False

    def composite_generator(**_kwargs):  # type: ignore[no-redef]
        def _decorate(fn):
            return fn
        return _decorate


__all__ = ['composite_generator', 'HAS_PBG_SUPERPOWERS']
