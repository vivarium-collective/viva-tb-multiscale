"""Render the continuous-polarization-crossover decision figure from ensemble.json.

Two panels: R_GP(t) and M1-fraction(t) for contained vs disseminating lesions. With the
continuous polarization state on, disseminating lesions now rise ABOVE contained late (the
ordering flip, first time in the arc) while contained lesions resolve toward rest — but the
early association is lost (contained never peaks high early), so the full Fig 4A crossover
shape is reproduced in direction, not in full."""
from __future__ import annotations

import json
from pathlib import Path

D = json.loads(Path(__file__).resolve().parent.parent.joinpath("ensemble.json").read_text())

W, H = 820, 360
PADL, PADR, PADT, PADB = 56, 16, 28, 40


def _poly(series, ymin, ymax):
    n = len(series)
    pts = []
    for i, y in enumerate(series):
        x = PADL + (W - PADL - PADR) * (i / max(1, n - 1))
        yy = PADT + (H - PADT - PADB) * (1 - (y - ymin) / (ymax - ymin + 1e-9))
        pts.append(f"{x:.1f},{yy:.1f}")
    return " ".join(pts)


def _panel(title, ylabel, cont, diss, ymin, ymax, yticks, thr=None):
    n = len(cont)
    parts = [f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="{title}">']
    for v in yticks:
        yy = PADT + (H - PADT - PADB) * (1 - (v - ymin) / (ymax - ymin + 1e-9))
        parts.append(f'<line x1="{PADL}" y1="{yy:.1f}" x2="{W-PADR}" y2="{yy:.1f}" stroke="var(--grid)"/>')
        parts.append(f'<text class="ax" x="{PADL-8}" y="{yy+4:.1f}" text-anchor="end">{v:g}</text>')
    if thr is not None and ymin <= thr <= ymax:
        yy = PADT + (H - PADT - PADB) * (1 - (thr - ymin) / (ymax - ymin + 1e-9))
        parts.append(f'<line x1="{PADL}" y1="{yy:.1f}" x2="{W-PADR}" y2="{yy:.1f}" stroke="var(--thr)" stroke-dasharray="2 4"/>')
        parts.append(f'<text class="ax" x="{W-PADR}" y="{yy-4:.1f}" text-anchor="end" fill="var(--thr)">R_GP = 1</text>')
    for frac, lab in [(0, "0"), (0.5, str(n // 2)), (1.0, str(n - 1))]:
        x = PADL + (W - PADL - PADR) * frac
        parts.append(f'<text class="ax" x="{x:.1f}" y="{H-PADB+16}" text-anchor="middle">{lab}</text>')
    parts.append(f'<text class="ax" x="{(PADL+W-PADR)/2:.1f}" y="{H-6}" text-anchor="middle">model tick</text>')
    parts.append(f'<text class="ax" transform="translate(14,{(PADT+H-PADB)/2:.1f}) rotate(-90)" text-anchor="middle">{ylabel}</text>')
    parts.append(f'<polyline fill="none" stroke="var(--cont)" stroke-width="2.4" points="{_poly(cont, ymin, ymax)}"/>')
    parts.append(f'<polyline fill="none" stroke="var(--diss)" stroke-width="2.4" points="{_poly(diss, ymin, ymax)}"/>')
    parts.append(f'<text class="ttl" x="{PADL}" y="16">{title}</text>')
    parts.append("</svg>")
    return "".join(parts)


rc, rd = D["rgp_contained_t"], D["rgp_dissem_t"]
mc, md = D["m1f_contained_t"], D["m1f_dissem_t"]
n = len(rc)
rmax = max(max(rc), max(rd)) * 1.12

rgp_panel = _panel("R_GP over time — disseminating now rises ABOVE contained (the late ordering, first time)",
                   "R_GP (ratio)", rc, rd, 0, rmax, [0, 2, 4, 6, int(rmax)], thr=1.0)
m1_panel = _panel("M1 fraction — thresholded from the continuous polarization state",
                  "M1 / (M1+M2)", mc, md, 0, 1.0, [0, 0.25, 0.5, 0.75, 1.0])

html = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Marino 2015 Fig 4A — continuous polarization state</title>
<style>
 :root{{--bg:#0f1117;--fg:#e8eaed;--mut:#9aa0ab;--grid:#262b36;--cont:#4caf7d;--diss:#d06b9c;--thr:#c7b05a}}
 @media(prefers-color-scheme:light){{:root{{--bg:#fff;--fg:#1a1d24;--mut:#5b616b;--grid:#e6e8ec;--cont:#1f8a5b;--diss:#b84a84;--thr:#9a842e}}}}
 html,body{{margin:0;background:var(--bg);color:var(--fg);font:15px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif}}
 .wrap{{max-width:880px;margin:0 auto;padding:28px 20px 48px}}
 h1{{font-size:19px;margin:0 0 2px}} .sub{{color:var(--mut);font-size:13px;margin:0 0 18px}}
 .card{{background:color-mix(in srgb,var(--fg) 4%,transparent);border:1px solid var(--grid);border-radius:12px;padding:18px;margin-bottom:16px}}
 svg{{width:100%;height:auto;display:block}} .ax{{fill:var(--mut);font-size:11px}} .ttl{{fill:var(--fg);font-size:13px;font-weight:600}}
 .leg{{display:flex;gap:18px;flex-wrap:wrap;margin:12px 2px 0;font-size:13px}}
 .leg span{{display:inline-flex;align-items:center;gap:7px}} .sw{{width:18px;height:3px;border-radius:2px}}
 .note{{margin-top:4px;font-size:13px;color:var(--mut)}} .note b{{color:var(--fg)}}
</style></head><body><div class="wrap">
 <h1>Continuous history-dependent polarization on the Fig 4A sweep</h1>
 <p class="sub">viva-gransim &middot; Marino 2015 Fig 4A follow-up &middot; {D['n_contained']} contained vs {D['n_dissem']} disseminating &middot;
  NF-κB 0.3&ndash;0.7 &times; {len(D['seeds'])} seeds, K=220 &middot; continuous state + load-driven TNF + IL-10 + caseation on (neutral params) &middot; model time</p>
 <div class="card">{rgp_panel}
  <div class="leg">
   <span><span class="sw" style="background:var(--cont)"></span>contained &lang;R_GP&rang;</span>
   <span><span class="sw" style="background:var(--diss)"></span>disseminating &lang;R_GP&rang;</span>
   <span><span class="sw" style="background:var(--thr)"></span>M1/M2 threshold</span>
  </div></div>
 <div class="card">{m1_panel}
  <div class="leg">
   <span><span class="sw" style="background:var(--cont)"></span>contained M1 fraction</span>
   <span><span class="sw" style="background:var(--diss)"></span>disseminating M1 fraction</span>
  </div></div>
 <p class="note"><b>Reproduced (first time in the arc):</b> the late ordering \u2014 disseminating lesions carry a HIGHER late R_GP than contained ones
  (late {D['rgp_dissem_late']:.2f} vs {D['rgp_contained_late']:.2f}; {D['n_overinflamed_dissem']}/{D['n_dissem']} disseminating granulomas over-inflamed), and the Fig 4B TNF/IL-10 direction is right
  (disseminating {D['tnf_il10_ratio_dissem_late']:.1f}; contained resolved to ~0 IL-10). No binary mechanism could flip this ordering \u2014 the continuous, history-dependent state does,
  because a cleared lesion resolves toward rest (antigen withdrawn) while a failing one over-inflames.
  <b>Not reproduced (overshoot):</b> the FULL Fig 4A shape \u2014 contained lesions resolve so completely they lose the high EARLY R_GP
  (contained early {D['rgp_contained_early']:.2f} vs disseminating {D['rgp_dissem_early']:.2f}), so the trajectories do not cross from contained-above to disseminating-above; the ordering holds from the start.
  Containment also weakens ({D['n_contained']}/{D['n_total']}, still signal-monotone). The continuous state is necessary for the ordering flip but a neutral parameterization overshoots the full trajectory.</p></p>
</div></body></html>"""

out = Path(__file__).resolve().parent.parent / "figures" / "continuous_crossover.html"
out.write_text(html)
print("wrote", out, f"({len(html)} bytes)")
