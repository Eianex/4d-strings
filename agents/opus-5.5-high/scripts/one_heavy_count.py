# ruff: noqa: E501, E741
r"""How often is one up family alone at the top, B - L broken or not  (task one-heavy-lowky, step 2)

Rows of the screens with D = 0: the parity with most fields on, the family rule of one_heavy_screen.py, and whether a U(1) is left on the known matter.  Counts by content (k_Y, hidden algebra, extra pairs).
Run: python one_heavy_count.py OUT.json TAG SCREEN.json [TAG SCREEN.json ...]
"""
import json
import sys
from collections import Counter

import numpy as np
from low_ky_pass import left
from one_heavy_screen import families
from sixth_lattices_tests import model
from sixth_susy_parity import Even, parities

if __name__ == "__main__":
    out, a = {}, sys.argv[2:]
    for tag, path in zip(a[::2], a[1::2], strict=True):
        c, seen = Counter(), set()
        for o in json.load(open(path)):
            k = (round(o["kY"], 4), o["hidden"], *[o[x] for x in ("Qb", "xu", "xd", "xe", "Hu", "frac", "chirals")])
            if not o.get("with D = 0") or k in seen:
                continue
            seen.add(k)
            M = model(tag, o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
            _, X, Z = parities(M)
            N = M.at["N"]
            for z in sorted(Z, key=lambda z: int((X[N] @ z % 2).sum())):
                odd = (X @ z % 2).astype(bool)
                v = Even(M, odd, [])
                if len(v.p) and v.solvable():
                    break
            v.prepare()
            f = families(M, odd, [int(i) for q in v.i for i in v.kinds[q]])["up"]
            u = "B - L broken" if left(v)[1] == 0 else "U(1) left"
            s = "no up up to three values" if not f else "one alone for some H_u" if any(x[0][0] < x[0][1] for x in f.values()) else "two copies equal" if all(x[1] for x in f.values()) else "two at the same order, not copies"
            c[f"{u}: {s}"] += 1
        out[path.split("/")[-1]] = dict(c)
        print(path, dict(c), flush=True)
        json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"))
