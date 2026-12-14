"""Small dependency-free SVG helpers for the study decision figures.

Produces self-contained HTML (inline SVG, no JS, no external libs) in the same
clean style as the R_GP-arc figures: a titled page, one or two panels, a caption
note. Used by the macro-* studies' sims/make_figure.py.
"""
from __future__ import annotations

import math

# a small, colour-blind-safe palette (blue / warm-orange / grey / green)
BLUE = "#2f6f9f"
ORANGE = "#c75b39"
GREY = "#8a8f98"
GREEN = "#2f8f5b"


def page(title: str, subtitle: str, panels_html: str, note_html: str) -> str:
    return f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title}</title>
<style>
  body{{font:14px/1.5 -apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;color:#1a1a1a;max-width:1120px;margin:0 auto;padding:24px}}
  h1{{font-size:20px;margin:0 0 2px}} .sub{{color:#555;margin:0 0 18px}}
  .grid{{display:grid;gap:26px;align-items:start}} .g2{{grid-template-columns:1fr 1fr}} .g1{{grid-template-columns:1fr}}
  .ptitle{{font-weight:600;margin:0 0 8px;font-size:14px}}
  .ax{{font-size:10px;fill:#777}} .axl{{stroke:#bbb;stroke-width:1}} .gl{{stroke:#eee;stroke-width:1}}
  .lgd{{font-size:12px;fill:#333}} .val{{font-size:11px;fill:#333;font-weight:600}}
  .note{{background:#f7f7f8;border-left:3px solid {BLUE};padding:12px 16px;margin-top:22px;border-radius:0 6px 6px 0;font-size:13px;color:#333}}
  @media(max-width:820px){{.g2{{grid-template-columns:1fr}}}}
</style></head><body>
<h1>{title}</h1>
<p class="sub">{subtitle}</p>
<div class="grid {'g2' if panels_html.count('<svg')>1 else 'g1'}">{panels_html}</div>
{note_html}
</body></html>"""


def _axes(x0, y0, w, h, ymax, ylog, yticks, lo):
    # scale gridlines exactly as _y scales data (same lo/ymax), so they never diverge
    g = []
    for gy in yticks:
        yy = _y(gy, y0, h, ymax, ylog, lo)
        g.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+w}" y2="{yy:.1f}" class="gl"/>'
                 f'<text x="{x0-6}" y="{yy+4:.1f}" text-anchor="end" class="ax">{_fmt(gy)}</text>')
    g.append(f'<line x1="{x0}" y1="{y0+h}" x2="{x0+w}" y2="{y0+h}" class="axl"/>')
    return "".join(g)


def _fmt(v):
    if v == 0:
        return "0"
    if v >= 1000:
        return f"{v/1000:.0f}k" if v % 1000 == 0 else f"{v:.0f}"
    if v >= 10:
        return f"{v:.0f}"
    if v >= 1:
        return f"{v:.0f}"
    return f"{v:g}"


def _y(v, y0, h, ymax, ylog, lo):
    if ylog:
        v = max(v, lo)
        frac = math.log10(v / lo) / math.log10(ymax / lo)
    else:
        frac = v / ymax
    return y0 + h - frac * h


def panel(title: str, svg: str) -> str:
    return f'<div><p class="ptitle">{title}</p>{svg}</div>'


def line_chart(series, *, ymax, ylog=False, ylabel="", xlabel="", xmax=1.0,
               width=520, height=300, thresholds=None, legend=None):
    """series: list of (label, color, [(x,y),...]).  x in [0,xmax]."""
    PX, PY, PT, PR = 54, 40, 24, 16
    w, h = width - PX - PR, height - PY - PT
    lo = _log_floor(min(min(y for _, y in pts if y > 0) for _, _, pts in series)) if ylog else 0
    yticks = _log_ticks(lo, ymax) if ylog else _lin_ticks(ymax)
    out = [f'<svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px">']
    out.append(_axes(PX, PT, w, h, ymax, ylog, yticks, lo))
    for lab, col, pts in series:
        pp = " ".join(f"{PX + (x/xmax)*w:.1f},{_y(y,PT,h,ymax,ylog,lo):.1f}" for x, y in pts)
        out.append(f'<polyline points="{pp}" fill="none" stroke="{col}" stroke-width="2.5"/>')
    for t in (thresholds or []):
        yy = _y(t[0], PT, h, ymax, ylog, lo)
        out.append(f'<line x1="{PX}" y1="{yy:.1f}" x2="{PX+w}" y2="{yy:.1f}" stroke="#999" stroke-dasharray="4 3" stroke-width="1"/>'
                   f'<text x="{PX+w-4}" y="{yy-4:.1f}" text-anchor="end" class="ax">{t[1]}</text>')
    if ylabel:
        out.append(f'<text transform="translate(14,{PT+h/2}) rotate(-90)" text-anchor="middle" class="ax">{ylabel}</text>')
    if xlabel:
        out.append(f'<text x="{PX+w/2}" y="{height-6}" text-anchor="middle" class="ax">{xlabel}</text>')
    if legend:
        lx = PX + 10
        parts = " &nbsp; ".join(f'<tspan fill="{c}">■</tspan> {l}' for l, c in legend)
        out.append(f'<text x="{lx}" y="{PT+14}" class="lgd">{parts}</text>')
    out.append("</svg>")
    return "".join(out)


def grouped_bars(groups, series_labels, colors, *, ymax, ylog=False, ylabel="",
                 width=520, height=300, value_fmt="{:.0f}", legend=True, annotations=None):
    """groups: list of (group_label, [v_for_each_series]).  series_labels/colors align to inner values."""
    PX, PY, PT, PR = 54, 48, 26, 16
    w, h = width - PX - PR, height - PY - PT
    lo = 1.0
    yticks = _log_ticks(lo, ymax) if ylog else _lin_ticks(ymax)
    ng, ns = len(groups), len(series_labels)
    gw = w / ng
    bw = gw * 0.72 / ns
    out = [f'<svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px">']
    out.append(_axes(PX, PT, w, h, ymax, ylog, yticks, lo))
    for i, (glab, vals) in enumerate(groups):
        gx = PX + i * gw + gw * 0.14
        for j, v in enumerate(vals):
            x = gx + j * bw
            yv = _y(v, PT, h, ymax, ylog, lo)
            out.append(f'<rect x="{x:.1f}" y="{yv:.1f}" width="{bw*0.86:.1f}" height="{PT+h-yv:.1f}" rx="2" fill="{colors[j]}" opacity="0.88"/>')
            out.append(f'<text x="{x+bw*0.43:.1f}" y="{yv-4:.1f}" text-anchor="middle" class="val">{value_fmt.format(v)}</text>')
        out.append(f'<text x="{PX + i*gw + gw/2:.1f}" y="{PT+h+16:.1f}" text-anchor="middle" class="ax">{glab}</text>')
    for a in (annotations or []):
        out.append(a)
    if ylabel:
        out.append(f'<text transform="translate(14,{PT+h/2}) rotate(-90)" text-anchor="middle" class="ax">{ylabel}</text>')
    if legend:
        parts = " &nbsp; ".join(f'<tspan fill="{colors[j]}">■</tspan> {series_labels[j]}' for j in range(ns))
        out.append(f'<text x="{PX+10}" y="{PT+12}" class="lgd">{parts}</text>')
    out.append("</svg>")
    return "".join(out)


def strip(groups, colors, *, ymax, ylog=True, ylabel="", width=520, height=300, medians=None):
    """groups: list of (label, [values]).  a jittered strip per group with a median bar."""
    import random
    PX, PY, PT, PR = 54, 44, 26, 16
    w, h = width - PX - PR, height - PY - PT
    lo = _log_floor(min(min(v for v in vs if v > 0) for _, vs in groups)) if ylog else 0
    yticks = _log_ticks(lo, ymax) if ylog else _lin_ticks(ymax)
    ng = len(groups)
    gw = w / ng
    rng = random.Random(7)
    out = [f'<svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px">']
    out.append(_axes(PX, PT, w, h, ymax, ylog, yticks, lo))
    for i, (lab, vs) in enumerate(groups):
        cx = PX + i * gw + gw / 2
        for v in vs:
            jx = cx + (rng.random() - 0.5) * gw * 0.5
            yv = _y(v, PT, h, ymax, ylog, lo)
            out.append(f'<circle cx="{jx:.1f}" cy="{yv:.1f}" r="3" fill="{colors[i]}" opacity="0.5"/>')
        if medians:
            mv = medians[i]
            my = _y(mv, PT, h, ymax, ylog, lo)
            out.append(f'<line x1="{cx-gw*0.3:.1f}" y1="{my:.1f}" x2="{cx+gw*0.3:.1f}" y2="{my:.1f}" stroke="{colors[i]}" stroke-width="3"/>')
            out.append(f'<text x="{cx:.1f}" y="{my-6:.1f}" text-anchor="middle" class="val">{mv:.0f}</text>')
        out.append(f'<text x="{cx:.1f}" y="{PT+h+16:.1f}" text-anchor="middle" class="ax">{lab}</text>')
    if ylabel:
        out.append(f'<text transform="translate(14,{PT+h/2}) rotate(-90)" text-anchor="middle" class="ax">{ylabel}</text>')
    out.append("</svg>")
    return "".join(out)


def _lin_ticks(ymax):
    step = ymax / 5
    return [round(step * i, 6) for i in range(6)]


def _log_floor(v):
    """Largest power of 10 not exceeding v (min 1), so a log axis starts on a clean decade."""
    if v <= 1:
        return 1.0
    return 10.0 ** math.floor(math.log10(v))


def _log_ticks(lo, hi):
    lo = _log_floor(lo)
    ticks, v = [], lo
    while v <= hi * 1.0001:
        ticks.append(v)
        v *= 10
    if len(ticks) < 2:
        ticks = [lo, hi]
    return ticks
