"""Directed check of the degree-nine source in class 23, equation 15."""

import json
import sys
from pathlib import Path

import b565_descent_zeros as bz
import e16b_couplings_zeros as ez
import higher_couplings_mc as mc
import m12_higher_zero as hz
import numpy as np

root = Path(__file__).resolve().parents[1]
ids = json.loads((root / "force_terms.json").read_text())["ids"]
term = json.loads((root / "force_source.json").read_text())["9"][0]
fields = sorted(ids[i] for i in [15, *term])
amp, at, osc = bz.amplitude(sys.argv[1])
assert not osc.intersection(fields)
q = [at[i] for i in fields]
tw = [i for i in q if amp.al.tw[i]]
ev = [i for i in q if not amp.al.tw[i]]
assert len(tw) == 2 and len(ev) == 7
out = {"fields": fields, "picture_zero": bool(ez.Closure(amp).zero(tuple(sorted(q)))), "checks": []}
for k in (0, 1):
    r = ev.copy()
    order = (*tw, r.pop(k), *r)
    acc = {key: w for key, w in mc.pieces(amp, order)[0].items() if abs(w) > 1e-12}
    margin = float(mc.margin(acc, 6, True))
    assert margin > 0.1
    vals = hz.cover(acc, 6, points=3, seed=5 + k)
    ratios = np.abs(vals[:, 0]) / vals[:, 1].real
    row = dict(order=order, margin=margin, ratios=ratios.tolist(), integrals=[])
    for seed in (71, 83):
        val, err, _, _ = mc.amplitude(amp, order, 200000, seed=seed + 100 * k)
        row["integrals"].append([float(val.real), float(val.imag), float(err)])
        print(row, flush=True)
    out["checks"].append(row)
(root / "source_amplitude.json").write_text(json.dumps(out, indent=2) + "\n")
