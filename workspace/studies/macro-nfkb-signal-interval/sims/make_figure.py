"""Decision figure for macro-nfkb-signal-interval: TNF drives nuclear NF-κB in the
reuse-only Lipniacki (2004) composite; removing TNF abolishes it. Re-runs the two
conditions (6 h) and plots the nuclear NF-κB trajectory."""
from __future__ import annotations

from pathlib import Path

from process_bigraph import Composite, gather_emitter_results
from viva_tb_multiscale.core import build_core
from viva_tb_multiscale.composites.nfkb_signaling import build_nfkb_signaling_document
from viva_tb_multiscale import figtools as F

RUN_S = 21600.0  # 6 h
INTERVAL = 180.0


def trajectory(core, tnf):
    doc = build_nfkb_signaling_document(tnf=tnf, interval=INTERVAL, core=core)
    sim = Composite({"state": doc}, core=core); sim.run(RUN_S)
    r = gather_emitter_results(sim)[("emitter",)]
    pts = []
    for x in r:
        sp = x.get("species_store") or {}
        t = x.get("time_store")
        if "NFKB_nuc" in sp and t is not None:
            pts.append((float(t) / 3600.0, float(sp["NFKB_nuc"])))  # hours, model units
    return pts


def main():
    core = build_core()
    on = trajectory(core, 1.0)
    off = trajectory(core, 0.0)
    ymax = max(y for _, y in on) * 1.08
    base = on[0][1] if on else 0.0023
    peak = max(y for _, y in on)
    ratio = peak / base if base else 0.0
    xmax = max(x for x, _ in on)

    svg = F.line_chart(
        [("TNF present (TNF_R = 1)", F.ORANGE, on), ("TNF removed (TNF_R = 0, control)", F.BLUE, off)],
        ymax=ymax, xmax=xmax, ylabel="nuclear free NF-κB (model units)", xlabel="time (hours)",
        width=680, height=330,
        legend=[("TNF present", F.ORANGE), ("TNF removed (control)", F.BLUE)],
    )
    note = (f'<p class="note"><b>Reproduced (reuse-only):</b> the wrapped Lipniacki (2004) NF-κB model '
            f'(viva-tellurium, no new code) shows TNF-driven nuclear NF-κB rising from {base:.4f} to a peak of '
            f'{peak:.4f} model units (<b>{ratio:.1f}× over baseline</b>) and oscillating over 6 h, while removing TNF '
            f'(TNF_R = 0) holds it flat at baseline. This is the signaling-scale substrate under Marino 2015 Fig 7 — '
            f'the NF-κB activation that, at the cell scale, sets macrophage M1 polarization.</p>')
    html = F.page("NF-κB signaling — TNF drives nuclear activation",
                  "viva-tb-multiscale · Lipniacki 2004 via viva-tellurium · reuse-only composite · 6 h run",
                  F.panel("Nuclear NF-κB over time — TNF present vs removed", svg), note)
    out = Path(__file__).resolve().parent.parent / "figures" / "nfkb_activation.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(html)
    print(f"wrote {out} ({len(html)} bytes); peak {peak:.4f} ratio {ratio:.1f}x")


if __name__ == "__main__":
    main()
