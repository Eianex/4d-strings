"""Exact root centralizer and genuine confining-singlet chiral index of the R474 fit."""

from collections import Counter
from fractions import Fraction as F
from functools import cache

from astra_line20_audit import A, cases, coweights

# isort: split
from strings4d import three_family_point as T

# isort: split
from strings4d.hidden_neutral_scan import (
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    weight_matrix,
)

# isort: split
from strings4d.hidden_shift_scan import shift_coordinates


def components(fac, y):
    """Filter ALL roots first, then split the orthogonal components."""
    roots = {
        tuple(int(v) // T.SCALE for v in r) for a in fac.pos for r in (a, -a) if T.charge(r, y) == 0
    }
    out = []
    while roots:
        component = [min(roots)]
        roots.remove(component[0])
        for r in component:
            neighbors = {s for s in roots if T.dot(r, s)}
            component.extend(sorted(neighbors))
            roots -= neighbors
        out.append(T.Factor(fac.copy, component))
    return out


def describe(factors):
    return [(f.copy, f.rank, 2 * len(f.pos)) for f in factors]


def singlet_evaluator(fac):
    # Weyl denominator coefficient at -lambda equals the sign of
    # w when rho-lambda=w.rho; zero if it is not in this orbit.
    cartan = [fac.labels(a) for a in fac.simple]

    @cache
    def coefficient(labs):
        u = [1 - v for v in labs]  # rho's Dynkin labels are all one.
        parity = 1
        while min(u) < 0:
            i = next(i for i, x in enumerate(u) if x < 0)
            u = [x - u[i] * g for x, g in zip(u, cartan[i], strict=True)]
            parity = -parity
        return parity if all(x == 1 for x in u) else 0

    return coefficient


def audit():
    p = [[0, 1, 2, 0], [0, 2, 0, 0, 0, 0], [0] * 6]
    (case,) = [
        r for r in cases() if r["p"] == p and r["pair"] == [4, 2] and r["s1"] == [0, 0, 0, 1, 0, 0]
    ]
    mo = A._model()
    _, b1, g1, _ = mo
    ts, facs = A.setup_point(tuple(case["s1"]), tuple(tuple(t) for t in case["p"]))
    c, w = case["pair"]
    y = [F(x) for x in case["y"]]
    assert T.dot(y, y) == 1
    old, new, residual = [], [], []
    for i, f in enumerate(facs):
        if i in (c, w):
            assert all(T.charge(r, y) == 0 for r in f.pos)
        elif all(T.charge(r, y) == 0 for r in f.simple):
            old.append(f)
            new.append(f)
        else:
            sub = components(f, y)
            residual.append((describe([f]), describe(sub)))
            new.extend(sub)
    assert residual == [([(2, 5, 30)], [(2, 2, 6), (2, 1, 2)])]
    print("old hidden", describe(old), "centralizer", describe(new), "recovered", residual)
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
    wts = chiral_weights_fast(total, weight_matrix(g1, b1))
    assert not any(T.anomalous_vector(total, b1, g1))
    left = [k for k, v in wts.items() if v > 0]
    assert len(left) == 356

    def labels(k):
        weak = facs[w].labels(k)
        assert len(weak) == 1
        return T.charge(k, y), weak[0]

    for fs, counts, multiplicity in ((old, (43, 39), 9), (new, (16, 12), 6)):
        conf = [facs[c], *fs]
        centre = [om for f in conf for om in coweights(f)]
        basis = [r for f in conf for r in f.simple]
        # Check that the signed input is a character of the actual retained group.
        for f in [*conf, facs[w]]:
            for k, value in wts.items():
                for r, label in zip(f.simple, f.labels(k), strict=True):
                    reflected = tuple(int(a - label * b) for a, b in zip(k, r, strict=True))
                    assert wts[reflected] == value
        invariant = Counter()
        for k, value in wts.items():
            invariant[(*labels(k), *(T.charge(k, r) for r in basis))] += value
        central = []
        for k in left:
            hy, ww = labels(k)
            if (hy + F(ww, 2)).denominator != 1 and all(
                T.charge(k, om).denominator == 1 for om in centre
            ):
                central.append(k)
        nonzero = sum(
            invariant[(*labels(k), *(T.charge(k, r) for r in basis))] != 0 for k in central
        )
        assert (len(central), nonzero) == counts
        print("centre-null labels and nonzero projected indices:", len(central), nonzero)

        projectors = [singlet_evaluator(f) for f in conf]
        singlets = Counter()
        for k, value in wts.items():
            for f, coefficient in zip(conf, projectors, strict=True):
                value *= coefficient(f.labels(k))
                if not value:
                    break
            if value:
                singlets[labels(k)] += value
        half = {
            key: n
            for key, n in sorted(singlets.items())
            if n and (key[0] + F(key[1], 2)).denominator != 1
        }
        assert half == {(-F(1, 2), 0): -multiplicity, (F(1, 2), 0): multiplicity}
        print("true confining-singlet fractional index by (Y, 2*T3):", half)


if __name__ == "__main__":
    audit()
