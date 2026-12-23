"""S5c: the 18 terms of order 4 of W among the 40 even neutral fields, with the method of R6121.

They are all the terms of that order. Six have a value at the locus of the light Higgs pair (kind
J); twelve vanish there and grow with the plane-3 moduli (kind 0: the slope along the four moduli).
W = I/(2 pi) g_st^2 sqrt(alpha'). Each line of data/e6_v21.json: fields, kind, |I| or |slope|,
the slope along the basis, and the closure error of the integral.
Run: python .../e6_v21_quartics.py ORB5 FIELDS LOCUS          (caches of e6_model_s5.py, 2 minutes)
"""

import json
import pickle
import sys
from pathlib import Path

import e6_charm_s5c as ch
import e6_model_s5 as s5
import e6_susy_shifts as ss
import e6_top_s5c as t5
import numpy as np
from e6_v21 import ROOT


def groups():
    a = [(17, (4, 20, 40)), (17, (5, 16, 40)), (17, (6, 15, 40)),
         (27, (3, 20, 40)), (27, (5, 11, 40)), (27, (6, 10, 40))]
    for off, one, two in ((38, 19, 29), (39, 18, 28)):
        a += [(off, (one, *x)) for x in ((4, 20), (5, 16), (6, 15))]
        a += [(off, (two, *x)) for x in ((3, 20), (5, 11), (6, 10))]
    # the engine wants: theta, theta, its partner, theta^3
    return [(v[0], v[1], j, v[2]) if j in (17, 27) else (v[1], v[2], v[0], j) for j, v in a]


def main(orb, fields, ham):
    st = ss.Start(orb)
    data = pickle.loads(Path(fields).read_bytes())["S5c"]
    h = next(v[1] for k, v in pickle.loads(Path(ham).read_bytes()).items() if k[0] == "S5c")
    p = s5.Point(st, "S5c", data, h)
    lat = t5.Lattice(st)
    lat.gi = np.array(st.gi, float)
    e, free, _ = ch.frame_of(lat, st, p)
    sing = json.loads((ROOT / "e6_v21_fields.json").read_text())["singlets"]
    out = []
    for ids in groups():
        z = [p.fields[sing[i]] for i in ids]
        kind, val, err = ch.four(lat, e, z, n=(6, 12), at=3) or ch.four(lat, e, z, n=(6, 12), at=2)
        val = np.atleast_1d(val) if kind == "J" else free @ np.asarray(val)[:, 1]
        out.append({"fields": list(ids), "kind": kind, "size": round(float(np.linalg.norm(val)), 3),
                    "value": [[round(float(x.real), 3), round(float(x.imag), 3)] for x in val],
                    "closure": float(f"{err:.0e}")})
        print(out[-1], flush=True)
    path = ROOT / "e6_v21.json"
    old = json.loads(path.read_text()) if path.exists() else {}
    path.write_text(json.dumps(old | {"quartics": out}, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])
