# ruff: noqa: E501
r"""D = 0 against the cubic F equations on the neutral fields that an exact discrete symmetry of a model leaves invariant (task m13, step 3).

A field with a phase has no vev and its F is zero by the symmetry, so only the invariant fields count.  Cubic part of W on them: monomials x y z.  A zero of every cubic F at general coefficients has a support in
which each F_j has no monomial or two or more.  All the largest supports of that kind are listed; D = 0 in the Cartan charges, sum p q = - trace / 48 pi^2 with p >= 0, is decided on each by a linear programme.
No solution comes with a certificate: a charge y with y.q >= 0 on every field of the support and y.trace > 0 (Farkas), rounded to whole numbers and checked exactly.
Fields whose cubics share the components of a hidden doublet are treated component by component, which only makes the F conditions weaker for "two or more" (they may then cancel).
Run: python FILE LABELS.pkl OUT.json [all]      all: every class of discrete symmetries of the file, else class 0; the subsets of cubics that are enough are listed for class 0
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction

import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count
from scipy.optimize import linprog


def cubics(ct, pos):
    """Allowed cubic monomials among the neutral components of the positions POS, with an invariant of the hidden group."""
    c, neu = ct.m.c, ct.neu
    h = c.h
    js, out = [int(neu[i]) for i in pos], []
    at = {j: i for i, j in zip(pos, js, strict=True)}
    by = {}
    with np.errstate(over="ignore"):
        for j in js:
            by.setdefault(int(h[j]), []).append(j)
        for a, b in itertools.combinations_with_replacement(js, 2):
            for k in by.get(int(-(h[a] + h[b])), []):
                if k >= b and c.allowed([a, b, k]) and c.exists([a, b, k]):
                    out.append((at[a], at[b], at[k]))
    return out


def feeds(w):
    f = {}
    for r in w:
        for j in set(r):
            q = list(r)
            q.remove(j)
            f.setdefault(j, set()).add(tuple(sorted(set(q))))
    return f


def supports(pos, w):
    """Largest subsets of POS on which no F_j has exactly one monomial (branch and bound on the first broken equation)."""
    f = feeds(w)
    best, seen, todo = [], set(), [frozenset(pos)]
    while todo:
        s = todo.pop()
        if s in seen or any(s <= b for b in best):
            continue
        seen.add(s)
        bad = next(([*v] for v in f.values() if sum(set(q) <= s for q in v) == 1), None)
        if bad is None:
            best = [b for b in best if not b < s] + [s]
            continue
        one = next(q for q in bad if set(q) <= s)
        todo += [s - {i} for i in set(one)]
    return best


def flat(q, d):
    """(None) if sum p q = d has no solution p >= 0, else p."""
    o = linprog(np.zeros(len(q)), A_eq=q.T, b_eq=d, bounds=(0, None), method="highs")
    return o.x if o.status == 0 else None


def certificate(q, d):
    """Whole numbers y with q.y >= 0 on every row and d.y < 0, checked exactly.  q, d: whole numbers."""
    n, big = q.shape[1], q.astype(object)
    a = np.r_[-q, d[None]].astype(float)
    for cost, method in itertools.product((np.zeros(2 * n), np.ones(2 * n)), ("highs-ds", "highs-ipm")):     # y = u - v; the second cost asks for a short y
        o = linprog(cost, A_ub=np.c_[a, -a], b_ub=np.r_[np.zeros(len(q)), -1.0], bounds=(0, None), method=method)
        if o.status != 0:
            continue
        y0 = o.x[:n] - o.x[n:]
        for scale in (np.abs(y0).max(), np.abs(y0[np.abs(y0) > 1e-9]).min(), 1.0):
            for top in (12, 60, 1000, 10**5):
                f = [Fraction(float(v / scale)).limit_denominator(top) for v in y0]
                k = 1
                for z in f:
                    k = k * z.denominator // np.gcd(k, z.denominator)
                y = np.array([int(z * int(k)) for z in f], dtype=object)
                if all(v >= 0 for v in big @ y) and d.astype(object) @ y < 0:
                    return [int(v) for v in y]
    return None


def verdict(ct, pos, w):
    q = ct.m.c.q[ct.neu].astype(np.int64)
    d = -np.rint(np.array(ct.m.c.d["trace"], float)).astype(np.int64)
    assert np.abs(np.array(ct.m.c.d["trace"], float) + d).max() < 1e-6
    out = []
    for s in supports(pos, w):
        s = sorted(s)
        p = flat(q[s].astype(float), d.astype(float))
        out.append({"on": s, "D = 0": p is not None, "certificate": None if p is not None else certificate(q[s], d)})
    return out


def main(labels, out, every=None):
    base = Count(Model(labels, 0))
    nm = [base.m.c.name[j] for j in base.neu]
    chars, res = base.m.d["chars"], []
    first = [z["first"] for z in base.m.d["classes"]]
    for k in first if every else first[:1]:
        ct = Count(Model(labels, k)) if k else base
        pos = [i for i, j in enumerate(ct.neu) if ct.m.c.phase[j] == 0]
        w = cubics(ct, pos)
        v = verdict(ct, pos, w)
        r = {"class": len(res), "symmetry": chars[k]["symmetry"], "invariant fields": len(pos), "cubics": [[nm[i] for i in x] for x in w], "largest supports with cubic F = 0": len(v), "of them with D = 0": sum(z["D = 0"] for z in v),
             "D = 0 without F": flat(ct.m.c.q[ct.neu[pos]].astype(float), -np.array(ct.m.c.d["trace"], float)) is not None, "certificates": [{"on": [nm[i] for i in z["on"]], "y": z["certificate"]} for z in v if not z["D = 0"]],
             "flat supports": [[nm[i] for i in z["on"]] for z in v if z["D = 0"]]}
        if not k:
            enough = []
            for n in range(len(w) + 1):
                for x in itertools.combinations(range(len(w)), n):
                    if not any(set(e) <= set(x) for e in enough) and not any(z["D = 0"] for z in verdict(ct, pos, [w[i] for i in x])):
                        enough.append(x)
            r["least sets of cubics that exclude D = 0"] = [[r["cubics"][i] for i in e] for e in enough]
        res.append(r)
        print({k_: v_ for k_, v_ in r.items() if k_ not in ("certificates", "flat supports", "cubics")}, "cubics", len(w), "certified", Counter(c["y"] is not None for c in r["certificates"]), flush=True)
    json.dump({"key": base.m.d["key"], "note": "y: whole numbers, y.q >= 0 on the support, y.trace > 0", "classes": res}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
