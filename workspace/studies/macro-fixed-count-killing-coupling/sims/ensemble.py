"""Fixed-count-killing follow-up: does GranSim fixed-count killing (Sershen 2016
Table 2: M1 <=10, resting <=2 bacteria/tick) sharpen the distal signal->containment
link that the carrying capacity left borderline? Runs the capstone TNF on/off contrast
at carrying_capacity=220 with fixed_count_killing off vs on, 40 seeds/arm.

Run:  python sims/ensemble.py   (writes ensemble.json next to this study)
"""
from pathlib import Path
import json
import numpy as np
from scipy.stats import mannwhitneyu
from process_bigraph import Composite, gather_emitter_results
from viva_tb_multiscale.core import build_core
from viva_tb_multiscale.composites.multiscale_granuloma import multiscale_granuloma

N, RUN, K = 40, 21600.0, 220.0

def arm(core, tnf, fck):
    loads, m1s = [], []
    for s in range(1, N + 1):
        doc = multiscale_granuloma(core=core, tnf=tnf, grid_size=30, seed=s,
                                   carrying_capacity=K, fixed_count_killing=fck)
        sim = Composite({"state": doc}, core=core); sim.run(RUN)
        r = gather_emitter_results(sim)[("emitter",)]
        loads.append(float(max(x["bacterial_load"] for x in r))); m1s.append(float(r[-1]["m1_fraction"]))
    return np.array(loads), np.array(m1s)

core = build_core()
out = {}
for fck in (False, True):
    on_l, on_m = arm(core, 1.0, fck)
    off_l, off_m = arm(core, 0.0, fck)
    _, p = mannwhitneyu(on_l, off_l, alternative="less")
    _, pm = mannwhitneyu(on_m, off_m, alternative="greater")
    out[f"fck={fck}"] = dict(
        fixed_count_killing=fck, p_load=float(p), p_m1=float(pm),
        on_med=float(np.median(on_l)), off_med=float(np.median(off_l)),
        ratio=float(np.median(off_l) / max(1.0, np.median(on_l))),
        on_max=float(on_l.max()), off_max=float(off_l.max()),
        cont_on=int((on_l < 100).sum()), cont_off=int((off_l < 100).sum()),
        esc_on=int((on_l > 1000).sum()), esc_off=int((off_l > 1000).sum()),
        m1_on=float(on_m.mean()), m1_off=float(off_m.mean()),
        on_loads=on_l.tolist(), off_loads=off_l.tolist())
json.dump(out, open(str(Path(__file__).resolve().parent.parent / "ensemble.json"), "w"), indent=2)
for k, v in out.items():
    print(f"{k}: p_load={v['p_load']:.4f} ratio={v['ratio']:.1f}x on_med={v['on_med']:.0f} off_med={v['off_med']:.0f} "
          f"cont={v['cont_on']}/{v['cont_off']} esc={v['esc_on']}/{v['esc_off']} max={v['on_max']:.0f}/{v['off_max']:.0f} "
          f"m1={v['m1_on']:.3f}/{v['m1_off']:.3f} p_m1={v['p_m1']:.1e}")
