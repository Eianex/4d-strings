# ruff: noqa: E501, E741
r"""Class of -l for every component of a table of one_heavy_children.py  (task m46-children, step 2)

d and -d generate the same group of order 3, with torsion k and -k, and one_heavy_child.cpp runs over the three k: one class of every pair (l, -l) is enough.
Run: python m46_neg.py PARENTS.json INDEX TABLE.json OUT.neg
"""
import json
import sys

import numpy as np
from one_heavy_shifts import E, code
from sixth_lattices_engine import SCAN

if __name__ == "__main__":
    o = json.load(open(sys.argv[1]))[int(sys.argv[2])]
    L, ids = E.Left(SCAN.NAME[o["tag"]]), json.load(open(sys.argv[3]))["ids"]
    F = [open(sys.argv[4], "w")]
    tab = open(sys.argv[3].removesuffix(".json")).read().split("\n")
    p = 4 + int(tab[0].split()[1])
    p += 2                                                              # colour and weak, number of unused roots
    for i, t in enumerate(L.types):
        n, G = map(int, tab[p].split())
        p, reps = p + 1, []
        for _ in range(n):
            _, m = map(int, tab[p].split())
            p += 1
            for k in range(m):
                if not k:
                    reps.append(np.array(ids[i][int(tab[p].split()[0])]))
                p += 1
                for _ in range(18 * G):
                    p += 1 + int(tab[p])
        V, R = E.comp(t)[4][o["V"][i]][1], E.comp(t)[0]
        q = R @ V if len(R) else np.zeros(0)
        R = R[np.abs(q - np.round(q)) < 1e-6] if len(R) else R
        f = lambda x, t=t: tuple(code(t, x[None], 3)[0].tolist())       # noqa: E731
        at, out = {f(x): j for j, x in enumerate(reps)}, []
        for x in reps:
            new, seen = [-x], {f(-x)}
            while not seen & at.keys():
                y = new.pop()
                for a in R:
                    z = y - (y @ a) * a
                    if f(z) not in seen:
                        seen.add(f(z))
                        new.append(z)
            out.append(at[next(iter(seen & at.keys()))])
        assert all(out[out[j]] == j for j in range(n))
        print(*out, file=F[0])
        print(i, n, "fixed", sum(out[j] == j for j in range(n)))
