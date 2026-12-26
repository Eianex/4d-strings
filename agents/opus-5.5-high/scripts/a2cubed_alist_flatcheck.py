# ruff: noqa: E501
"""Exact Cartan D = 0 for the characters of a ceiling table (the difference with local-alist-hidden: classes with 38, 40 and 48 invariant fields of C14C91A0588D).

For each character: integers q (charge vectors of the invariant neutral components, dual basis) and the trace vector; a rational y >= 0 with sum y q = -(sum of all charges)
whose fields break every U(1) (rank over the rationals), checked with fractions; the stored point is the sum of one solution
and of solutions of the homogeneous problem, so anyone can check it by substitution. Off-diagonal hidden D terms are not part of this check.
Run: python FILE CEILING.jsonl KEY OUT.json
"""

import json
import sys
from fractions import Fraction

import a2cubed_alist_ceiling as ce
import a2cubed_filters_all as al
import numpy as np
from scipy.optimize import linprog
from sympy import QQ, Matrix
from sympy.polys.matrices import DomainMatrix


def main(source, key, out):
    v = ce.pr.Vac(key)
    c, res = v.ru, []
    q = np.rint(c.q).astype(object)
    assert np.abs(c.q - q.astype(float)).max() < 1e-9
    goal = -q.sum(0)
    free = q[[c.neutral[k] for k in c.by["1"]]]
    full = DomainMatrix.from_Matrix(Matrix(free.tolist())).convert_to(QQ).rank()
    with open(source, encoding="utf8") as fo:
        rows = [json.loads(r) for r in fo]
    for r in rows:
        if r["key"] != key:
            continue
        even = al.even(v.c, np.array(r["chi"]), 3)[1]
        ids = [c.neutral[k] for k in sorted((x for x, _ in even), key=lambda k: c.neutral[k])]
        a, n = q[ids].astype(float), len(ids)
        # basis solutions of random costs, and solutions of the homogeneous problem with sum y = 1: one of the first plus all of the second is a solution
        rng, sols, on, rays = np.random.default_rng(0), [], set(), 0
        for t in range(80):
            ray = t >= 20
            h = np.append(goal * (not ray), 1).astype(float)
            z = linprog(rng.normal(size=n) if ray else rng.random(n), A_eq=np.vstack([a.T, np.ones(n) * ray]), b_eq=h * np.r_[np.ones(len(goal)), ray], bounds=[(0, None)] * n, method="highs")
            if z.status:
                continue
            s = [i for i in range(n) if z.x[i] > 1e-7 * z.x.max()]
            m = [[int(q[ids[i]][k]) for i in s] + [0 if ray else int(goal[k])] for k in range(len(goal))] + [[1] * (len(s) + 1)] * ray
            m = DomainMatrix.from_Matrix(Matrix(m)).convert_to(QQ)
            e, piv = m.rref()
            if len(s) in piv or len(piv) < len(s):
                continue
            y = {s[i]: Fraction(int(x.numerator), int(x.denominator)) for i, x in enumerate(e.to_Matrix()[: len(s), len(s)])}
            if min(y.values()) > 0:
                sols.append((ray, y))
                rays += ray
                on |= set(s)
        rank = DomainMatrix.from_Matrix(Matrix(q[ids][sorted(on)].tolist())).convert_to(QQ).rank() if on else 0
        y = {i: sum((s.get(i, Fraction(0)) * (1 if ray else Fraction(1, max(len(sols) - rays, 1))) for ray, s in sols), Fraction(0)) for i in on}
        ok = bool(sols) and all(sum(y[i] * int(q[ids[i]][k]) for i in y) == int(goal[k]) for k in range(len(goal)))
        res.append({"chi": r["chi"], "symmetry": r["symmetry"], "invariant": n, "exact Cartan D = 0": ok, "fields on": len(on), "rank": int(rank), "of": int(full), "|v|^2 by component (state, component)": {str(list(c.neutral)[list(c.neutral.values()).index(ids[i])]): str(x) for i, x in sorted(y.items())}})
        print({k: v for k, v in res[-1].items() if k[0] != "|"}, flush=True)
    with open(out, "w", encoding="utf8") as fo:
        json.dump(res, fo, separators=(",", ":"))
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
