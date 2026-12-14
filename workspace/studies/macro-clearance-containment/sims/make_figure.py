"""Decision figure for macro-clearance-containment: extracellular clearance is a shared
containment mechanism — raising it contains BOTH the TNF-on and TNF-off arms, collapsing the
signal → outcome contrast rather than sharpening it. Reads ensemble.json."""
from __future__ import annotations

import json
from pathlib import Path

from viva_tb_multiscale import figtools as F

SD = Path(__file__).resolve().parent.parent
D = json.loads((SD / "ensemble.json").read_text())
levels = D["clearance_levels"]
by = D["by_level"]
K = {float(k): k for k in by}  # ensemble keys may be '0' not '0.0'


def main():
    on = [(lv, by[K[float(lv)]]["tnf_on_median"]) for lv in levels]
    off = [(lv, by[K[float(lv)]]["tnf_off_median"]) for lv in levels]
    xmax = max(levels)
    ymax = 1000.0
    svg = F.line_chart(
        [("TNF off", F.BLUE, off), ("TNF on", F.ORANGE, on)],
        ymax=ymax, ylog=True, xmax=xmax, ylabel="median peak load (Mtb, log)",
        xlabel="extracellular clearance rate", width=640, height=330,
        thresholds=[(100.0, "containment (<100)")],
        legend=[("TNF off", F.BLUE), ("TNF on", F.ORANGE)],
    )
    r0 = by[K[float(levels[0])]]["median_ratio_off_over_on"]
    rhi = by[K[float(levels[-1])]]["median_ratio_off_over_on"]
    note = (f'<p class="note"><b>A shared containment lever, not a signal amplifier.</b> With no clearance the two '
            f'arms are far apart (off/on median-load ratio {r0:.1f}×), but raising extracellular clearance pulls '
            f'<b>both</b> arms down to containment: by rate {levels[2]} every lesion in both arms is contained '
            f'(&lt;100), and the ratio collapses to {rhi:.2f}× by rate {levels[-1]}. Clearance helps the failing '
            f'(TNF-off) arm at least as much as the TNF-on arm, so it does not sharpen the NF-κB signal → outcome '
            f'contrast — the borderline-ness of the distal Fig 7 step is intrinsic, not a missing clearance term.</p>')
    html = F.page("Clearance containment — a shared lever that contains both arms",
                  f"viva-tb-multiscale · {D['n_seeds']}-seed ensemble · median peak load vs extracellular clearance",
                  F.panel("Median peak load vs clearance rate — both arms converge to containment", svg), note)
    out = SD / "figures" / "clearance_doseresponse.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(html)
    print(f"wrote {out} ({len(html)} bytes)")


if __name__ == "__main__":
    main()
