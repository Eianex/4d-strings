"""All order-3 symmetries of the E6 witness that forbid u d d and allow L H e (used by R6020).

The charge vectors (u(1)^12, family weights, Z3 R-charge, twist) of all components generate a
lattice of rank 12. Its characters of order 3 are enumerated. For those that forbid the 45 u d d and
allow L H e and quark Yukawas, `support` is the largest D-flat set of neutral fields with charge 0,
and the same terms are tested again with the full symmetry that this set leaves.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_z3_scan.py (canonical shift)
"""

import itertools
from collections import Counter

import e6_proton_lepton_lock as pl
import numpy as np
import sympy as sp
from scipy.optimize import linprog
from sympy.matrices.normalforms import smith_normal_decomp


def components(lock):
    """{(field, family direction): charge vector}; the trifundamentals carry a family index."""
    out, mo = {}, lock.prog.model
    for f in mo.fs:
        sign = {"T3": 1, "T1": 1, "Tb": -1, "X2": -1}.get(f.name[:2])
        for g in range(3) if sign else [None]:
            v = lock.d.vec(f)
            if sign:
                e = [sign * (i == g) for i in range(3)]
                v[12], v[13] = e[0] - e[1], e[1] - e[2]
            out[f.name, g] = v
    return out


def support(on, weights):
    a, n = np.array([weights[x] for x in on]).T, len(on)
    z = np.zeros((14, n))
    s = linprog(np.r_[np.zeros(n), -np.ones(n)], A_eq=np.c_[a, z], b_eq=np.zeros(14),
                A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n),
                bounds=[(0, None)] * n + [(0, 1)] * n)
    return [x for x, y in zip(on, s.x[n:], strict=True) if y > .5]


def main():
    lock = pl.Lock()
    prog, comp = lock.prog, components(lock)
    k, names = prog.model.kinds(), list(comp)
    g = sp.Matrix([*comp.values(), [0] * 14 + [1, 0], [0] * 14 + [3, 0], [0] * 14 + [0, 6]])
    d, _, v = smith_normal_decomp(g, domain=sp.ZZ)
    r = sum(1 for i in range(16) if d[i, i] != 0)
    c = np.array((g * v)[:, :r]).astype(int) // np.array([abs(int(d[i, i])) for i in range(r)])
    hom = np.array(list(itertools.product(range(3), repeat=r)))
    hom = hom[((hom @ c[-2:].T) % 3 == 0).all(axis=1)]
    val = hom @ c.T % 3
    print("lattice rank", r, "characters of order 3:", len(val))
    w, ix = val[:, len(names)], {x: i for i, x in enumerate(names)}

    def singles(ts):
        return [[(n, None) for n in t] for t in ts]

    def yuk(cs, ws):
        return [[(t, i), (a, None), (b, None)] for t in ("T3", "T1") for i in range(3)
                for a in k[cs] for b in k[ws]]

    terms = {"udd": singles(lock.udd), "LHe": singles(lock.lhe), "QuH": yuk("C_u", "W_u"),
             "QdH": yuk("C_d", "W_d")}
    n = {x: sum((val[:, [ix[y] for y in t]].sum(axis=1) % 3 == w).astype(int) for t in ts)
         for x, ts in terms.items()}
    a = (n["udd"] == 0) & (n["LHe"] > 0)
    b = a & (n["QuH"] > 0) & (n["QdH"] > 0)
    print("forbid u d d:", int((n["udd"] == 0).sum()), "and allow L H e:", int(a.sum()),
          "and quark Yukawas:", int(b.sum()), "of them with W neutral:", int((w[b] == 0).sum()))
    weights = {x: prog.w[:, i] for i, x in enumerate(prog.lab)}
    ons = {tuple(x for x in prog.lab if val[s, ix[x]] == 0) for s in np.where(b)[0]}
    out = Counter()
    for on in ons:
        q = pl.lv.Discrete(prog, support(on, weights))
        cl = {x: q.reduce(y) for x, y in comp.items()}
        out[tuple((x, sum(q.add(*[cl[y] for y in t]) == q.w for t in ts))
                  for x, ts in terms.items())] += 1
    print("sets of neutral fields:", len(ons), "terms allowed on their D-flat support:", dict(out))


if __name__ == "__main__":
    main()
