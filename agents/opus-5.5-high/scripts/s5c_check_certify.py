"""Exact proof that a set of fields has no term of W at any order (second method: integer lattice).

For a set S the terms are the solutions of A n = b with some unknowns >= 0. Proof in two steps:
  1. linear: rational y with y.A >= 0 on the unknowns that are >= 0, = 0 on the free ones and
     y.b < 0 excludes everything; with y.b = 0 it forces to zero every unknown with y.A > 0;
  2. lattice: on the unknowns left, A n = b has no integer solution (triangular reduction).
Every y is made rational and checked with integers. Run: python FILE   (reads s5c_check_exact.json)
"""

import json
from collections import Counter
from fractions import Fraction as F

import numpy as np
from s5c_check_exact import OUT, subset, table, maximal
from s5c_check_rules import E24, FIELDS, SING, Rules, allowed
from scipy.optimize import linprog


def in_lattice(cols, b):
    """Is the integer vector b an integer combination of the columns?"""
    rows, b = [[int(x) for x in c] for c in cols], [int(x) for x in b]
    for c in range(len(b)):
        piv = [r for r in rows if r[c]]
        rows = [r for r in rows if not r[c]]
        while len(piv) > 1:
            piv.sort(key=lambda r: abs(r[c]))
            p = piv[0]
            new = [p]
            for r in piv[1:]:
                k = r[c] // p[c]
                r = [x - k * y for x, y in zip(r, p, strict=True)]
                (new if r[c] else rows).append(r)
            piv = new
        if not piv:
            if b[c]:
                return False
            continue
        if b[c] % piv[0][c]:
            return False
        k = b[c] // piv[0][c]
        b = [x - k * y for x, y in zip(b, piv[0], strict=True)]
    return not any(b)


def dual(a, b, pos, fixed):
    """Rational y with y.a >= 0 on pos, 0 elsewhere, y.b = fixed; maximal support on pos."""
    m, free = a.shape[0], ~pos
    n = int(pos.sum())
    c = np.r_[np.zeros(m), -np.ones(n)]
    s = linprog(c, A_ub=np.c_[-a[:, pos].T, np.eye(n)], b_ub=np.zeros(n),
                A_eq=np.r_[np.c_[a[:, free].T, np.zeros((int(free.sum()), n))],
                           np.r_[b, np.zeros(n)][None]], b_eq=np.r_[np.zeros(int(free.sum())), fixed],
                bounds=[(-50, 50)] * m + [(0, 1)] * n)
    if s.status:
        return None
    for den in (720, 5040, 10**5, 10**7):
        y = [F(float(t)).limit_denominator(den) for t in s.x[:m]]
        v = [sum(p * int(q) for p, q in zip(y, a[:, j], strict=True) if q) for j in range(a.shape[1])]
        if sum(p * int(q) for p, q in zip(y, b, strict=True)) == fixed and all(
                x >= 0 if k else x == 0 for x, k in zip(v, pos, strict=True)):
            return v
    return None


def independent_rows(a, b):
    m = np.c_[a, b].astype(object)
    keep, red = [], []
    for i, r in enumerate(m.tolist()):
        r = [F(x) for x in r]
        for p, q in red:
            if r[p]:
                k = r[p] / q[p]
                r = [x - k * y for x, y in zip(r, q, strict=True)]
        if any(r):
            red.append((next(j for j, x in enumerate(r) if x), r))
            keep.append(i)
    return keep


def proof(rules, off=()):
    """'linear', 'lattice', 'face + lattice', or None if these arguments do not decide."""
    done = []
    for need in rules.cases(off):
        a, b = rules.a, rules.base(off)
        pos = rules.lo == 0
        use = ~((rules.lo == 0) & (rules.hi == 0))
        a, pos = a[:, use], pos[use]
        rows = independent_rows(a, b)
        a, b = a[rows], b[rows]
        if not in_lattice(a.T, b):
            done.append("lattice")
            continue
        if dual(a, b, pos, -1) is not None:
            done.append("linear")
            continue
        v = dual(a, b, pos, 0)
        if v is None:
            return None
        keep = np.array([x == 0 for x in v])
        if need and any(not (keep[:rules.n] & (rules.kinds[j] > 0)).any() for j in need):
            done.append("linear")
            continue
        if in_lattice(a[:, keep].T, b):
            return None
        done.append("face + lattice")
    return done[0] if len(set(done)) == 1 else " / ".join(done)


def main():
    e = [SING[i] for i in E24]
    for name, x in json.loads(OUT.read_text()).items():
        strict, n2 = name.startswith("strict"), "no N=2" not in name
        bits = []
        for t in x["terms"]:
            f = [SING[i] for i in t]
            assert allowed(f, strict, n2), t
            bits.append(sum(1 << E24.index(i) for i in set(t)))
        assert maximal(table(bits)) == x["maximal"]
        assert not any(a != b and a & b == a for a in bits for b in bits)
        how = Counter(str(proof(Rules([e[j] for j in subset(b)], strict, n2)))
                      for b in x["maximal"])
        print(name, len(bits), "terms checked,", len(x["maximal"]), "subsets:", dict(how),
              flush=True)


if __name__ == "__main__":
    assert FIELDS
    main()
