"""Decision figure for macro-fixed-count-killing-coupling: fixed-count killing is a third shared
containment lever — switching it on contains BOTH arms and WEAKENS the signal → outcome contrast
(the off/on load ratio and its p-value both soften), while M1 polarization is unchanged. Reads
ensemble.json."""
from __future__ import annotations

import json
from pathlib import Path

from viva_tb_multiscale import figtools as F

SD = Path(__file__).resolve().parent.parent
D = json.loads((SD / "ensemble.json").read_text())
off = D["fck=False"]
on = D["fck=True"]


def main():
    groups = [("FCK off", [off["on_med"], off["off_med"]]),
              ("FCK on", [on["on_med"], on["off_med"]])]
    p1 = F.grouped_bars(
        groups, ["TNF on", "TNF off"], [F.ORANGE, F.BLUE],
        ymax=1000.0, ylog=True, ylabel="median peak load (Mtb, log)", width=520, height=320,
        value_fmt="{:.0f}",
    )
    p2 = F.grouped_bars(
        [("TNF on", [off["m1_on"]]), ("TNF off", [off["m1_off"]])],
        ["M1 fraction"], [F.GREEN],
        ymax=1.0, ylabel="M1 fraction", width=420, height=320, value_fmt="{:.2f}", legend=False,
    )
    note = (f'<p class="note"><b>A third shared lever that blunts the contrast.</b> Turning on fixed-count killing '
            f'contains <b>both</b> arms and <i>narrows</i> the gap: the off/on median-load ratio falls from '
            f'{off["ratio"]:.1f}× (FCK off) to {on["ratio"]:.1f}× (FCK on), and the signal → load test weakens from '
            f'p ≈ {off["p_load"]:.2f} to p ≈ {on["p_load"]:.2f}. M1 polarization is unchanged (M1 {off["m1_on"]:.2f} '
            f'vs {off["m1_off"]:.2f}, p &lt; 1e-6). Like clearance and the carrying cap, fixed-count killing helps '
            f'the failing arm too — so none of the three provided containment mechanisms sharpens the distal '
            f'NF-κB → outcome step; its borderline-ness is intrinsic to the coupling, a modeling choice.</p>')
    html = F.page("Fixed-count killing — contains both arms, weakens the contrast",
                  "viva-tb-multiscale · 40-seed ensemble · fixed-count killing off vs on",
                  F.panel("Median peak load — FCK off vs on (both arms, log)", p1) +
                  F.panel("M1 polarization — unchanged", p2), note)
    out = SD / "figures" / "fixed_count_killing.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(html)
    print(f"wrote {out} ({len(html)} bytes)")


if __name__ == "__main__":
    main()
