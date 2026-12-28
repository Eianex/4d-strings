# ruff: noqa: E501
"""Charges of the h scalars that become tachyons along the neutral one-line directions of the seven strings  (task nosusy-fall).

They come from vectors of norm 7/3 in the h sector with part 2/3 in the plane of the three charges.  Only for neutral directions: there the charges are those of the part outside the plane.   Run: python FILE
"""
from collections import Counter

import nosusy_fall_strings as fs
import numpy as np
from nosusy_e6_engine import vec
from nosusy_e6_masses import M6, fields
from nosusy_e6_scan import orient
from nosusy_fall_lattice import L6
from nosusy_fall_review import left
from nosusy_z3_class import algebra

if __name__ == "__main__":
    for V, x in fs.seven().items():
        s = fs.setup(V, x)
        st = fields(M6(L6, V))[1]
        al, k = algebra(st["roots"]), st["fe"][2][:, 0] > 0
        a = al[x["w"]][1]
        c, _ = orient(st["fe"][1][k], al[x["c"]][1], a)
        H, Y = np.vstack([al[f][1] for f in x["H"]]), np.array(x["Y"])
        for key, (t, neutral, _) in fs.triples(s).items():
            if not neutral:
                continue
            u, n = np.linalg.svd(t)[2][:2], Counter()
            for j in (1, 2):
                p = left(vec(L6, V), 3, j, 7 / 3)
                q = p - (p @ u.T) @ u
                q = np.unique(np.round(q[np.abs((q * q).sum(1) - 5 / 3) < 1e-5], 5), axis=0)
                for z in q:
                    n["colour" if np.abs(z @ c.T).max() > .5 else "", "weak" if abs(z @ a[0]) > .5 else "", "H" if np.abs(z @ H.T).max() > .5 else "", f"|Y| = {abs(z @ Y):.2f}"] += 1
            print(V, key, "group left", "".join(sorted(m for m, _ in algebra(st["roots"][np.abs(st["roots"] @ t.T).max(1) < 1e-6]))), {" ".join(filter(None, i)): m for i, m in n.items()}, flush=True)
