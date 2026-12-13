"""Render the continuous-polarization-calibration decision figure from ensemble.json.

Two panels: (1) the 27-cell calibration phase map — every cell FAILS the full Fig 4A target;
the early-association criterion fails in all 27, so the PASS region is empty. (2) the best
(train-selected) cell's contained-vs-disseminating R_GP(t), showing disseminating above from the
start — the burden-coupled sign no parameter flips."""
from __future__ import annotations

import json
from pathlib import Path

SD = Path(__file__).resolve().parent.parent
D = json.loads((SD / "ensemble.json").read_text())

RELAX = D["grid"]["polar_relax"]
STIMK = D["grid"]["polar_stim_k"]
DECAY = D["grid"]["polar_decay_frac"]
cells = {(c["relax"], c["stim_k"], c["decay_frac"]): c["full"] for c in D["cells"]}

# ---- panel 1: phase map (rows = relax×stim_k, cols = decay) ----
rows = [(r, k) for r in RELAX for k in STIMK]
CW, CH, X0, Y0 = 92, 34, 150, 70
pm_w = X0 + len(DECAY) * CW + 30
pm_h = Y0 + len(rows) * CH + 60
rects = []
# column headers (decay)
for j, dc in enumerate(DECAY):
    cx = X0 + j * CW + CW / 2
    lab = f"decay={dc}" + (" (un-fit)" if dc == 1.0 else "")
    rects.append(f'<text x="{cx:.0f}" y="{Y0-12}" text-anchor="middle" class="hd">{lab}</text>')
for i, (r, k) in enumerate(rows):
    ry = Y0 + i * CH
    rects.append(f'<text x="{X0-10}" y="{ry+CH/2+4:.0f}" text-anchor="end" class="rl">relax={r} · k={k}</text>')
    for j, dc in enumerate(DECAY):
        f = cells[(r, k, dc)]
        rx = X0 + j * CW
        # all cells fail; shade by how many of the 4 criteria passed (late flip passes everywhere)
        n_ok = int(f["early_assoc"]) + int(f["late_flip"]) + int(f["interior_crossover"]) + int(f["containment_recovered"])
        fill = {4: "#1a7f37", 3: "#d4a017", 2: "#c75b39", 1: "#a33", 0: "#822"}[n_ok]
        mark = "PASS" if f["passes"] else f"{n_ok}/4"
        rects.append(f'<rect x="{rx+3}" y="{ry+3}" width="{CW-6}" height="{CH-6}" rx="4" fill="{fill}" opacity="0.85"/>')
        rects.append(f'<text x="{rx+CW/2:.0f}" y="{ry+CH/2+4:.0f}" text-anchor="middle" class="cm">{mark} · c{f["n_contained"]}</text>')
phase_map = f'<svg viewBox="0 0 {pm_w} {pm_h}" width="100%" style="max-width:{pm_w}px">{"".join(rects)}</svg>'

# ---- panel 2: best-cell R_GP(t), contained vs disseminating ----
best = D["best_cell"]["full"]
rc, rd = best["rgp_contained_t"], best["rgp_dissem_t"]
L = len(rc)
ymax = max(max(rc), max(rd)) * 1.05
PW, PH, PX, PY = 560, 300, 60, 30
def pts(series):
    return " ".join(f"{PX + (t/(L-1))*(PW-PX-20):.1f},{PH-PY - (v/ymax)*(PH-PY-20):.1f}" for t, v in enumerate(series))
gridlines = []
for gy in range(0, int(ymax) + 1, max(1, int(ymax) // 5)):
    yy = PH - PY - (gy / ymax) * (PH - PY - 20)
    gridlines.append(f'<line x1="{PX}" y1="{yy:.1f}" x2="{PW-20}" y2="{yy:.1f}" class="gl"/><text x="{PX-6}" y="{yy+4:.1f}" text-anchor="end" class="ax">{gy}</text>')
y_thresh = PH - PY - (1.0 / ymax) * (PH - PY - 20)
line_chart = f'''<svg viewBox="0 0 {PW} {PH}" width="100%" style="max-width:{PW}px">
  {"".join(gridlines)}
  <line x1="{PX}" y1="{y_thresh:.1f}" x2="{PW-20}" y2="{y_thresh:.1f}" class="thr"/>
  <text x="{PW-24}" y="{y_thresh-5:.1f}" text-anchor="end" class="thrl">R_GP = 1 (rest)</text>
  <polyline points="{pts(rd)}" fill="none" stroke="#c75b39" stroke-width="2.5"/>
  <polyline points="{pts(rc)}" fill="none" stroke="#2f6f9f" stroke-width="2.5"/>
  <line x1="{PX}" y1="{PH-PY}" x2="{PW-20}" y2="{PH-PY}" class="axl"/>
  <text x="{(PX+PW)/2:.0f}" y="{PH-4}" text-anchor="middle" class="ax">granuloma interval (model time, uncalibrated)</text>
  <text x="{PX+12}" y="22" class="lgd"><tspan fill="#c75b39">■</tspan> disseminating &nbsp; <tspan fill="#2f6f9f">■</tspan> contained</text>
</svg>'''

html = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Marino 2015 Fig 4A — calibration phase map</title>
<style>
  body{{font:14px/1.5 -apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;color:#1a1a1a;max-width:1180px;margin:0 auto;padding:24px}}
  h1{{font-size:20px;margin:0 0 2px}} .sub{{color:#555;margin:0 0 18px}}
  .grid{{display:grid;grid-template-columns:1fr 1fr;gap:28px;align-items:start}}
  .ptitle{{font-weight:600;margin:0 0 10px;font-size:14px}}
  .hd{{font-size:11px;fill:#444;font-weight:600}} .rl{{font-size:11px;fill:#444}}
  .cm{{font-size:10px;fill:#fff;font-weight:600}}
  .gl{{stroke:#eee;stroke-width:1}} .axl{{stroke:#bbb;stroke-width:1}} .ax{{font-size:10px;fill:#777}}
  .thr{{stroke:#999;stroke-dasharray:4 3;stroke-width:1}} .thrl{{font-size:10px;fill:#999}}
  .lgd{{font-size:12px;fill:#333}}
  .note{{background:#f7f7f8;border-left:3px solid #c75b39;padding:12px 16px;margin-top:22px;border-radius:0 6px 6px 0;font-size:13px;color:#333}}
  @media(max-width:860px){{.grid{{grid-template-columns:1fr}}}}
</style></head><body>
<h1>Calibration cannot recover the full Fig 4A trajectory</h1>
<p class="sub">viva-gransim · continuous polarization + hysteresis · {D['n_cells']}-cell grid × {len(D['seeds'])} seeds × NF-κB 0.3–0.7 · held-out validated · <b>{D['n_cells_pass']}/{D['n_cells']} cells pass</b></p>
<div class="grid">
  <div><p class="ptitle">Phase map — every cell fails the four-part target (PASS region empty; the early-association criterion fails in all {D['n_cells']})</p>{phase_map}</div>
  <div><p class="ptitle">Best (train-selected) cell: relax={D['best_cell']['relax']}, k={D['best_cell']['stim_k']}, decay={D['best_cell']['decay_frac']} — disseminating is above from the start</p>{line_chart}</div>
</div>
<p class="note"><b>Refuted (held-out validated):</b> 0 of {D['n_cells']} principled calibration cells reproduce the full Fig 4A shape. Every cell flips the late ordering (disseminating &gt; contained late) but <b>none</b> recovers the early association — disseminating lesions read a higher R_GP than contained ones from tick ~2 in all {D['n_cells']} cells, and the best train-selected cell fails identically on held-out seeds (contained early {best['rgp_contained_early']:.2f} vs disseminating {best['rgp_dissem_early']:.2f}). Hysteresis recovers containment (contained count climbs as decay drops) but cannot flip the ordering. The gap is <b>structural, not parametric</b>: the load → TNF → drive coupling that produces the late over-inflammation makes failing lesions read a high R_GP from the start, so R_GP is burden-coupled — the opposite sign of Marino's early association. Closing it needs a model redesign (R_GP driven by the signaling state, not bacterial burden), beyond parameter fitting.</p>
</body></html>"""

out = SD / "figures" / "calibration_phase_map.html"
out.write_text(html)
print(f"wrote {out} ({len(html)} bytes)")
