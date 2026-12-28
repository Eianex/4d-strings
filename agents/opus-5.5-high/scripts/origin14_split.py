# ruff: noqa: E501
r"""Families from the planes and from the fixed points, apart (task origin-14): symmetric Z3 orbifolds of E8 x E8 with a level-1 SO(10), complete list of origin3_families.z3_e8.

N = 3 a + b: a = net 16s of the untwisted sector (each comes once per plane, three planes), b = net 16s at the 27 fixed points.  z3_e8 stores only |N|; here the pair (a, b) up to a common sign.
Also the number of 16 and 16bar fixed points apart, to see if the twisted sector is empty of 16s or only balanced.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import itertools
from collections import Counter

import numpy as np
import origin3_families as of


def split():
    pts = of.coords()
    keys = [of.key(x) for x in pts]
    k3 = np.array(keys)
    plus, minus = {of.key(-e) for e in of.LAM}, {of.key(e) for e in of.LAM}
    half, norm = (pts @ pts.T) % 3, ((pts**2).sum(1) // 2) % 3
    subs, ok, out, ex = of.kernels(), {}, Counter(), {}
    reps = {}
    for v in range(27):
        reps.setdefault(min(tuple(sorted(s * x % 3 for x in keys[v])) for s in (1, 2)), v)
    for v in reps.values():
        for al in itertools.combinations_with_replacement(range(27), 3):
            idx = (v, *al)
            gram, q = half[np.ix_(idx, idx)], norm[list(idx)]
            un = [int(k) for j, k in enumerate(k3[v]) if all(k3[i][j] == 0 for i in al)]
            a = un.count(1) - un.count(2)
            sig = (gram.tobytes(), q.tobytes())
            if sig not in ok:
                ok[sig] = [z for z in subs if all(not (gram @ t % 3).any() and (sum(q[i] * t[i] ** 2 for i in range(4)) + sum(gram[i, j] * t[i] * t[j] for i in range(4) for j in range(i))) % 3 == 0 for t in z[0])]
            for _, zero in ok[sig]:
                n1 = n2 = 0
                for f in zero:
                    x = tuple(((k3[v] + f[0] * k3[al[0]] + f[1] * k3[al[1]] + f[2] * k3[al[2]]) % 3).tolist())
                    n1 += x in plus
                    n2 += x in minus
                s = -1 if (3 * a + n1 - n2 or a or n1 - n2) < 0 else 1
                r = (s * a, s * (n1 - n2), *((n1, n2) if s > 0 else (n2, n1)))
                out[r] += 1
                ex.setdefault(r, (pts[v].tolist(), [pts[i].tolist() for i in al]))
    return out, ex


if __name__ == "__main__":
    o, ex = split()
    t = Counter()
    for (a, b, _, _), m in o.items():
        t[a, b] += m
    print("(a, b): N = 3a + b, number of data (not of models)")
    for (a, b), m in sorted(t.items(), key=lambda x: (3 * x[0][0] + x[0][1], x[0])):
        print((a, b), 3 * a + b, m, "fixed points with 16, 16bar:", sorted({r[2:] for r in o if r[:2] == (a, b)}))
    print("example planes only:", [(r, e) for r, e in ex.items() if r[0] and not r[2] and not r[3]][:3])
