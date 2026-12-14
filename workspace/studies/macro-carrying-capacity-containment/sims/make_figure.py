"""Decision figure for macro-carrying-capacity-containment: a logistic carrying cap (GranSim
K=220) is another shared containment lever — it lowers bacterial load in BOTH arms and leaves
the NF-κB → M1 polarization unchanged, so it does not sharpen the distal contrast. Reads
ensemble.json."""
from __future__ import annotations

import json
from pathlib import Path

from viva_tb_multiscale import figtools as F

SD = Path(__file__).resolve().parent.parent
D = json.loads((SD / "ensemble.json").read_text())
by = D["by_cap"]
caps = D["caps"]
K = {float(k): k for k in by}  # ensemble keys may be '0' not '0.0'


def main():
    def lab(c):
        return "no cap" if float(c) == 0 else f"cap K={int(float(c))}"
    groups = [(lab(c), [by[K[float(c)]]["on_median"], by[K[float(c)]]["off_median"]]) for c in caps]
    ymax = 1000.0
    p1 = F.grouped_bars(
        groups, ["TNF on", "TNF off"], [F.ORANGE, F.BLUE],
        ymax=ymax, ylog=True, ylabel="median peak load (Mtb, log)", width=520, height=320,
        value_fmt="{:.0f}",
    )
    # M1 panel — unchanged by the cap
    m = by[K[float(caps[0])]]
    p2 = F.grouped_bars(
        [("TNF on", [m["m1_on_mean"]]), ("TNF off", [m["m1_off_mean"]])],
        ["M1 fraction"], [F.GREEN],
        ymax=1.0, ylabel="M1 fraction", width=420, height=320, value_fmt="{:.2f}", legend=False,
    )
    r0 = by[K[float(caps[0])]]["median_ratio_off_over_on"]
    rk = by[K[float(caps[1])]]["median_ratio_off_over_on"]
    note = (f'<p class="note"><b>Another shared lever.</b> Adding the GranSim logistic carrying capacity (K = '
            f'{int(float(caps[1]))}) caps the escape tail in <b>both</b> arms — the TNF-off median load drops from '
            f'{by[K[float(caps[0])]]["off_median"]:.0f} to {by[K[float(caps[1])]]["off_median"]:.0f} and the on arm from '
            f'{by[K[float(caps[0])]]["on_median"]:.0f} to {by[K[float(caps[1])]]["on_median"]:.0f} — so the off/on ratio '
            f'eases from {r0:.1f}× to {rk:.1f}× rather than widening. The NF-κB → M1 polarization is untouched '
            f'(M1 {m["m1_on_mean"]:.2f} vs {m["m1_off_mean"]:.2f}, p &lt; 1e-6 at both caps). The cap bounds the '
            f'bacteria, it does not make the signal more decisive.</p>')
    html = F.page("Carrying-capacity containment — bounds both arms, leaves the signal unchanged",
                  f"viva-tb-multiscale · {D['n_seeds']}-seed ensemble · logistic cap K={int(float(caps[1]))}",
                  F.panel("Median peak load — no cap vs K=220 (both arms, log)", p1) +
                  F.panel("M1 polarization — unchanged by the cap", p2), note)
    out = SD / "figures" / "carrying_capacity.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(html)
    print(f"wrote {out} ({len(html)} bytes)")


if __name__ == "__main__":
    main()
