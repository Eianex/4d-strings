"""Restrict integrable massless SU(9)_2 characters to the inherited SU(3)^2."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product

import sympy as sp
from opus_b46_even_equivalence import setup

from strings4d import z6ii_chirality as zc


def chars():
    m, shifts, o, G, co, M, ib0, g1 = setup(0)
    _, a = shifts[0]
    fam = [sp.Matrix([q]) * g1.inv() * ib0 * G * o.I.basis.T for q in zc.g_sector_charges(m, a)]
    w = sorted({tuple(F(q[i]) for i in (1, 4, 2, 3)) for q in fam})
    assert len(w) == 9
    zero = (F(0),) * 4

    def add(*xs):
        return tuple(sum(v) for v in zip(*xs, strict=True))

    def neg(x):
        return tuple(-v for v in x)

    c = {"1": Counter({zero: 1}), "9": Counter(w)}
    c["36"] = Counter(add(*xs) for xs in combinations(w, 2))
    c["45"] = Counter(add(*xs) for xs in combinations_with_replacement(w, 2))
    c["84"] = Counter(add(*xs) for xs in combinations(w, 3))
    c["80"] = Counter(add(x, neg(y)) for x, y in product(w, repeat=2))
    c["80"][zero] -= 1
    for name in ("9", "36", "45", "84"):
        c[name + "b"] = Counter({neg(q): n for q, n in c[name].items()})
    assert all(sum(v.values()) == int(k.rstrip("b")) for k, v in c.items())
    # Exact conformal-weight cut on integrable level-two affine primaries.
    from strings4d.rigid_wilson_lines import cartan

    gi = cartan("A", 8).inv()
    rho = sp.ones(1, 8)
    good = set()
    for a, b in combinations_with_replacement(range(-1, 8), 2):
        v = sp.zeros(1, 8)
        for i in (a, b):
            if i >= 0:
                v[i] += 1
        h = (v * gi * (v + 2 * rho).T)[0] / 22
        if h <= 1:
            good.add((a + 1, b + 1))
    assert good == {(0, 0), (0, 1), (0, 2), (0, 3), (0, 6), (0, 7), (0, 8), (1, 1), (1, 8), (8, 8)}
    names = list(c)
    weights = sorted(set().union(*(set(v) for v in c.values())))
    A = sp.Matrix([[c[name][q] for name in names] for q in weights])
    assert A.rank() == len(names)
    rows = list(A.T.rref()[1])
    return names, weights, A, rows, A[rows, :].inv()


def decompose(st, es, P):
    names, weights, A, rows, inv = chars()
    _, _, old, *_ = setup(0)
    ib = es[0].I.basis * P
    cf = old.I.basis * ib.T * (ib * ib.T).inv()
    assert cf * ib == old.I.basis
    tab = {}
    for g, ss in st.items():
        gross = defaultdict(Counter)
        for (q, r, _), n in ss.items():
            if r[0] != -F(1, 2):
                continue
            v = cf * sp.Matrix(q)
            p = tuple(F(v[i]) for i in (1, 4, 2, 3))
            s = tuple(F(v[i]) for i in (0, 5))
            gross[s][p] += n
        for s, c in gross.items():
            assert set(c) <= set(weights), (g, s, set(c) - set(weights))
            b = sp.Matrix([c[q] for q in weights])
            z = inv * b[rows, :]
            assert A * z == b, (g, s, tuple(z))
            assert all(v.is_Integer and v >= 0 for v in z), (g, s, tuple(z))
            tab[g, s] = Counter({n: int(v) for n, v in zip(names, z, strict=True) if v})
    total = Counter()
    for (g, s), c in tab.items():
        total.update(c)
        print("SU9", g, s, c, flush=True)
    anomaly = sum(
        (total[n] - total[n + "b"]) * a for n, a in [("9", 1), ("36", 5), ("45", 13), ("84", 9)]
    )
    assert anomaly == 0
    print("SU9 total", total, "cubic anomaly", anomaly, flush=True)
    return tab


def su5_index(tab):
    """Regular SU5 block in SU9, independent of spectator breaking/VEVs."""
    total = Counter()
    for c in tab.values():
        total.update(c)
    net = {k: total[k] - total[k + "b"] for k in ("9", "36", "45", "84")}
    # For 9=5+4, 84=wedge^3 9 gives 10bar+4*10+6*5+4*1.
    # Fundamental and antisymmetric cubic alone suffice in this witness.
    assert not net["36"] and not net["45"]
    n10 = 3 * net["84"]
    n5 = net["9"] + 6 * net["84"]
    # Count the two adjoints other than the universal gaugino.
    adjoint_matter = sum(c["80"] for (g, s), c in tab.items() if g != (0, 0))
    assert (n10, n5, adjoint_matter) in ((0, 0, 1), (-3, 3, 2))
    print(
        "regular SU5 signed index (10,5)",
        n10,
        n5,
        "twisted chiral adjoints",
        adjoint_matter,
        flush=True,
    )
    return n10, n5, adjoint_matter
