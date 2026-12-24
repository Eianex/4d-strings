"""Odd net Q outside SU(5) at det 768, N = 1: exact engine against the lattice count.

Picks from the output of parity_q_parts.py one model per wanted (N, k), content N (1,1,1,1,1) +
k (0,-1,1,-2,1), and compares all charges sector by sector.
Run: python FILE FILE.json OUT.json
"""
import json
import sys
from pathlib import Path

import e6_z6i_models as mo
import e6_z6i_scan as sc
import numpy as np

WANT = [(1, 4), (1, -2), (3, 6), (3, -2), (5, 2), (2, 0)]
types = json.loads((Path(__file__).parents[1] / "data/e6_z6i_class.json").read_text())[
    "invariant lattices"]
rows = [r for r in json.load(open(sys.argv[1]))          # the engine takes delta of prime order
        if (types[r[0]]["case A"] or types[r[0]]["case B"])[1] != 6]
out = []
for want in WANT:
    for tt, only, row, _, hh in rows:
        t, h, r = tt, hh, np.array(row) / 2
        tot = r.sum(0)
        n, k = round(tot[0]), round(tot[2] - tot[0])
        kp = round((r[0] + r[1])[2] - (r[0] + r[1])[0]) // 3
        if only and (n, k) == want and (want != (2, 0) or kp % 2):
            break
    else:
        print(want, "absent")
        continue
    case, p, c = types[t]["case A"] or types[t]["case B"]
    lat = sc.Lattice(sc.space(case), np.array(c), p)
    m = {"case": case, "p": p, "216 h": h,
         "216 delta": np.round(216 * lat.delta).astype(int).tolist()}
    m["group"] = " x ".join(f"{sc.label(*x[:2])}_{x[2]}" for x in
                            sc.components(sc.unbroken(lat, np.array(h) / 216)))
    diff = mo.engine(m)
    out.append({"N, k": want, "type": t, **m, "U+T2, T1, T3 of Q u d L e": [
        (r[0] + r[1]).tolist(), r[2].tolist(), r[3].tolist()],
        "engine minus lattice": diff})
    print(want, t, m["group"], tot.tolist(), "engine minus lattice", diff, flush=True)
Path(sys.argv[2]).write_text(json.dumps(out) + chr(10))
