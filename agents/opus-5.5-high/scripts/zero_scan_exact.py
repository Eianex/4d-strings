# ruff: noqa: E501
"""Exact certificates for the sets of zero_scan.py (whole numbers and fractions only).

For a set of vevs: a whole-number covector (y, n) for each L that forbids H_u L (y.v >= 0 on the set, > 0 on the pair, W included); fractions
|v|^2 > 0 for D = 0 (Cartan part, Fayet-Iliopoulos term); one explicit product of vevs for each entry of a complete matching of every matrix.
Run: python FILE CACHE.jsonl SETS.jsonl OUT.jsonl [KEY,KEY,...]
"""

import json
import sys
from fractions import Fraction as Fr
from math import lcm

import numpy as np
import zero_scan as zs
from scipy.optimize import linprog


def echelon(rows, n):
    """Reduced rows over the fractions and their pivots (first n columns)."""
    base, piv = [], []
    for r in rows:
        v = [Fr(int(x)) for x in r]
        for b, p in zip(base, piv, strict=True):
            if v[p]:
                k = v[p]
                v = [x - k * w for x, w in zip(v, b, strict=True)]
        p = next((k for k in range(n) if v[k]), None)
        if p is None:
            continue
        v = [x / v[p] for x in v]
        for j, b in enumerate(base):
            if b[p]:
                k = b[p]
                base[j] = [x - k * w for x, w in zip(b, v, strict=True)]
        base.append(v)
        piv.append(p)
    return base, piv


def snap(x, base, piv, last=None):
    """Fractions near x that solve base.x = last exactly."""
    n = len(x)
    for den in (1, 2, 6, 10**2, 10**4, 10**6, 10**8):
        y = [Fr(0)] * n
        for k in range(n):
            if k not in piv:
                y[k] = Fr(float(x[k])).limit_denominator(den)
        for b, p in zip(base, piv, strict=True):
            y[p] = (b[n] if last else Fr(0)) - sum((b[k] * y[k] for k in range(n) if k not in piv and b[k]), Fr(0))
        yield y


def covector(c, on, ids):
    """Whole numbers (y; n), n >= 0, with y.q + n.(6 r) >= 0 on the vevs and y.(q1 + q2) + n.(6 r1 + 6 r2 + 6) > 0."""
    a = np.c_[c.qi, c.ri][on].astype(object)
    e = [*map(int, c.qi[list(ids)].sum(0)), *(int(x) + 6 for x in c.ri[list(ids)].sum(0))]
    _, y = c.cone(c.target(ids), on)
    if y is None:
        return None
    k = len(e) - 3
    y0 = np.r_[y[:k] / 12.0, y[k:] / 6.0]
    y0 = y0 / np.abs(y0).max()
    val = a.astype(float) @ y0
    zero = [list(a[i]) for i in np.flatnonzero(np.abs(val) < 1e-7)] + [[int(j == k + i) for j in range(k + 3)] for i in range(3) if y0[k + i] < 1e-7]
    base, piv = echelon(zero, k + 3)
    for y in snap(y0, base, piv):
        d = lcm(*(x.denominator for x in y))
        w = np.array([int(x * d) for x in y], object)
        if min(w[-3:]) >= 0 and min(a @ w) >= 0 and sum(p * q for p, q in zip(w, e, strict=True)) > 0:
            return [int(x) for x in w]
    return False


def fractions(c, on):
    """|v|^2 > 0 with sum |v|^2 q + t = 0 on every charge, as fractions."""
    n, q = len(on), c.qi[on]
    a = q.T / 12.0
    z = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[a, np.zeros(len(a))], b_eq=-c.ti / 12.0, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(None, 1)], method="highs")
    if z.status or z.x[-1] <= 1e-9:
        return None
    base, piv = echelon([[*map(int, q[:, k]), -int(c.ti[k])] for k in range(q.shape[1])], n)
    for x in snap(z.x[:n], base, piv, True):
        if min(x) > 0 and all(sum((int(q[i, k]) * x[i] for i in range(n)), Fr(0)) == -int(c.ti[k]) for k in range(q.shape[1])):
            return x
    return None


def holds(c, ids, p):
    """Charges, torsion and m_i >= 0 of the term ids x product, with whole numbers. Returns (m1, m2, m3) or None."""
    f = [*ids, *(i for i, k in p.items() for _ in range(k))]
    if any(c.qi[f].sum(0)) or any(int(a) % d for a, d in zip(c.co[f].sum(0) - c.w, c.div, strict=True)):
        return None
    m = [-int(x) - 6 for x in c.ri[f].sum(0)]
    return None if min(m) < 0 or any(x % 6 for x in m) else [x // 6 for x in m]


def matched(c, h, hd, on, short=True):
    """{matrix: [rank wanted, [(fields, product, m)]]} with explicit products; each entry checked by `holds`."""
    memo, out = {}, {}
    zs.ranks(c, h, hd, on, memo)
    for tag, (rows, cols, term, want) in c.matrices(h, hd).items():
        ok = np.array([[(t := term(a, b)) is not None and memo.get(tuple(sorted(t)), False) for b in cols] for a in rows], bool).reshape(len(rows), len(cols))
        mr, _ = zs.matching(ok)
        got = []
        for i, j in enumerate(mr):
            if j < 0:
                continue
            ids = tuple(sorted(term(rows[i], cols[j])))
            p = c.product(ids, on, np.ones(len(on)) if short else None, 10)
            if p is None or p is False:
                p = c.product(ids, on, None, 10)
            m = holds(c, ids, p)
            assert m is not None, (tag, ids)
            got.append([[c.name[k] for k in ids], {c.name[k]: n for k, n in p.items()}, m])
        out[tag] = [want, got]
    return out


def certify(c, r):
    at = {n: i for i, n in enumerate(c.name)}
    on, h, hd = [at[x] for x in r["names"]], at[r["H_u"]], at[r["H_d"]]
    cov = {c.name[j]: covector(c, on, (h, j)) for j in c.st(zs.L)}
    x, m = fractions(c, on), matched(c, h, hd, on)
    res = {"key": c.key, "H_u": r["H_u"], "H_d": r["H_d"], "vevs": len(on), "one component of each multiplet": len({c.mult[i] for i in on}) == len(on),
           "H_u L forbidden for every L": all(cov.values()), "different covectors": len({tuple(v) for v in cov.values() if v}), "D = 0 (Cartan)": x is not None,
           "every charge broken": int(np.linalg.matrix_rank(c.qi[on].astype(float), tol=1e-7)) == c.full,
           "ranks": {t: [len(g), w, sorted(sum(p.values()) for _, p, _ in g)] for t, (w, g) in m.items()}}  # fmt: skip
    s = zs.score(c.matrices(h, hd), {t: min(w, len(g)) for t, (w, g) in m.items()})
    return res | {"M": s[0], "massless": s[3], "light ranks": s[4], "names": r["names"], "|v|^2": [str(v) for v in x] if x else None, "covectors": cov, "products": {t: g for t, (_, g) in m.items()}}


def main(cache, sets, out, keys=""):
    rows = [json.loads(x) for x in open(sets, encoding="utf8")]
    for r in rows:
        if "M" not in r or keys and r["key"] not in keys.split(","):
            continue
        z = certify(next(zs.cache(cache, {r["key"]})), r)
        with open(out, "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(z) + "\n")
        print(json.dumps({k: v for k, v in z.items() if k not in ("names", "|v|^2", "covectors", "products")}), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
