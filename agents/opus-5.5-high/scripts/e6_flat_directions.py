"""Flat directions of the E6 transposition witness at field level (R6012).

A set V of SM-neutral fields is kept if (i) no allowed term up to degree 5 gives a nonzero F-term
on it, i.e. no monomial has all its fields but one (counted once) in V, and (ii) the 12 abelian
and the family-Cartan D-terms vanish with every field of V nonzero. Both conditions go into one
integer program, so no cancellation between different terms is used: the sets found are F-flat to
degree 5 for ANY values of the coefficients. `full_d_flat` then puts every family antitriplet along
one basis vector, so sum F F^dagger is diagonal, and takes diagonal adjoints: the complete
non-abelian D-terms vanish, not only their Cartan part.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_flat_directions.py
"""

import itertools
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "exotics")]
import e6_exotics_momentum as em  # noqa: E402
import exotics as ex  # noqa: E402

from strings4d import e6_three_three_one as m  # noqa: E402

EPS = 1e-3


def build(key=ex.CANON, witness=0):
    sym, t = m.load_symmetry(), m.load()[key]
    model = ex.Model(t, t["witnesses"][witness], 5)
    em.filter_terms(model, m.right_classes(sym, t, sym["shifts"][key]["h"]))
    return model


def f_conditions(model, names):
    """Sets of fields that may not all lie in V."""
    names = set(names)
    out = set()
    for terms in model.terms.values():
        for t in terms:
            c = Counter(model.fs[i].name for i in t.slots)
            for g, k in c.items():
                rest = frozenset(c) if k > 1 else frozenset(c) - {g}
                if rest <= names:
                    out.add(rest)
    return [s for s in out if not any(r < s for r in out)]


def solve(model, names, conds, want=(), groups=()):
    """Largest V containing ``want`` and at least one field of each group; None if impossible."""
    var = [v for v in ex.dflat_variables(model) if v[0].split("[")[0] in names]
    nz, nx = len(names), len(var)
    pos = {n: i for i, n in enumerate(names)}
    rows, lo, hi = [], [], []

    def row(d, a, b):
        r = np.zeros(nz + nx)
        for i, x in d.items():
            r[i] += x
        rows.append(r)
        lo.append(a)
        hi.append(b)

    for s in conds:
        row({pos[n]: 1 for n in s}, -np.inf, len(s) - 1)
    for g in groups:
        row({pos[n]: 1 for n in g}, 1, np.inf)
    for k in range(len(var[0][2])):
        row({nz + j: float(v[2][k]) for j, v in enumerate(var) if v[2][k]}, 0, 0)
    comp = {}
    for j, v in enumerate(var):
        n = v[0].split("[")[0]
        row({nz + j: 1, pos[n]: -1}, -np.inf, 0)
        comp.setdefault(n, []).append(j)
    for n, js in comp.items():
        if n.startswith("A"):
            continue                          # a diagonal adjoint vev has no Cartan weight
        row({**{nz + j: 1 for j in js}, pos[n]: -EPS}, 0, np.inf)
    lb = np.zeros(nz + nx)
    for n in want:
        lb[pos[n]] = 1
    res = milp(np.r_[-np.ones(nz), np.zeros(nx)],
               constraints=LinearConstraint(np.array(rows), lo, hi),
               integrality=np.r_[np.ones(nz), np.zeros(nx)], bounds=Bounds(lb, np.ones(nz + nx)))
    if res.status != 0:
        return None
    return [n for n in names if res.x[pos[n]] > 0.5]


def full_d_flat(model, v):
    """{field: (family direction or None, |vev|^2)} exact, with one direction per antitriplet."""
    var = [x for x in ex.dflat_variables(model) if x[0].split("[")[0] in v and x[0][0] != "A"]
    fam = sorted({x[0].split("[")[0] for x in var if "[" in x[0]})
    for dirs in itertools.product(range(3), repeat=max(len(fam) - 1, 0)):
        pick = dict(zip(fam, (0, *dirs), strict=True)) if fam else {}
        if len(set(pick.values())) != 3:
            continue
        sub = [x for x in var if "[" not in x[0] or int(x[0][-2]) == pick[x[0].split("[")[0]]]
        sup, sol, ok = ex.dflat_support(sub)
        if ok and len(sup) == len(sub):
            return {n.split("[")[0]: (pick.get(n.split("[")[0]), x) for n, x in sol.items()}, sub
    return None, None


def unbroken(sub):
    """Rank of the unbroken Cartan among u(1)^8, family Cartan (2); colour and weak Cartans, on
    which these vevs are neutral, are left out."""
    w = sp.Matrix([[sp.Rational(x) for x in v[2][:14]] for v in sub])
    return 10 - w.rank()


def report(model, title, v):
    vals, sub = full_d_flat(model, set(v))
    print("\n" + title, "->", " ".join(v))
    print("  fully D-flat, |vev|^2:", None if vals is None else
          {n: (d, str(x)) for n, (d, x) in vals.items()})
    if vals:
        y = model.y
        assert all(m.dot(x[2][:12], y) == 0 for x in sub)
        print("  unbroken U(1) besides the weak T8 (q.y included):", unbroken(sub))
    print("  ranks deg 3, 4, 5:", ex.ranks(model, v, [3, 4, 5], check=True), flush=True)


def main(all_shifts=False):
    for key in (m.load() if all_shifts else [ex.CANON]):
        model = build(key)
        cats = model.vev_categories()
        names = [x for k, v in cats.items() if k != "W3" for x in v]
        conds = f_conditions(model, names)
        print("\n==", key, "fields", len(names), "minimal F-conditions", len(conds))
        plus = [f.name for f, y in zip(model.fs, model.yab, strict=True)
                if f.rep == (1, 1, 1) and y == 0 and f.name.startswith("U2")
                and frozenset(["M_0", f.name]) not in conds]
        fams = [[f"X{model.f}_{i}" for i in range(9)]]
        neutral = [cats["S3n"] + cats["M"]]
        v = solve(model, names, conds, want=plus, groups=neutral + fams)
        report(model, f"largest set with {plus}, a neutral singlet and family breaking", v)
        best = fewest_u1(model, names, conds, plus, cats)
        report(model, "fewest unbroken U(1) found, weak adjoint on", best)


def fewest_u1(model, names, conds, plus, cats):
    """Among the sets with all allowed singlets, the weak adjoint and six family antitriplets, one
    that leaves the smallest number of U(1)s (stops at one: q.y can never be broken)."""
    best = None
    fam = [f"X{model.f}_{i}" for i in range(9)]
    base = solve(model, names, conds, want=[*plus, *cats["Aw"]], groups=[cats["S3n"], fam])
    single = [n for n in base if n not in fam]
    for six in itertools.combinations(fam, 6):
        v = set(single) | set(six)
        if any(c <= v for c in conds):
            continue
        _, sub = full_d_flat(model, v)
        if sub is None:
            continue
        n = unbroken(sub)
        if best is None or n < best[0]:
            best = (n, sorted(v))
        if n == 1:
            break
    return best[1]


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
