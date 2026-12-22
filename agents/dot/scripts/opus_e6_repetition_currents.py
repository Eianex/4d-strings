"""Resolve the full Lie algebra at the E6 binary repetition representative.

Run with Opus-b R5031's src (3080cb02) on PYTHONPATH. The marked plane
comes from opus_e6_transposition_planes.py, monodromy 3 and orbit 216.
"""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

import sympy as sp
from opus_e6_full_currents import K, algebra, currents, data
from strings4d.niemeier_completion import GluedModelNiemeier

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import front_b39 as f39
from strings4d import front_b43 as f43

NAME = "E6^4"


def model(kind="repetition"):
    s, d = f39.code_automorphisms(NAME, lambda p: tuple(p) == (1, 1, 2))[0]
    assert s == (0, 1, 3, 2)
    w, mon = f39.six_a_elements(NAME, s, d)[2]
    assert mon == ((1, (4, 0, 1, 0)), (1, (0, 0, 2, 1)), (2, (4, 4, 1, 1)))
    u = [2, 3, 4, 6, 2, 1, 0, 0, 0, 0, 0, 0, 2, 3, 4, 6, 2, 1, 1, 3, 2, 6, 4, 2]
    v = [-1, -3, -2, -3, -1, -2, 0, 0, 0, 0, 0, 0, -1, -3, -2, -3, -1, -2, -2, -3, -1, -3, -2, -1]
    if kind == "mixed":
        v = [-3, -6, -6, -9, -3, -3] + [0] * 18
    elif kind == "one-line":
        u = [3, 3, 6, 9, 3, 0] + [0] * 18
        v = [0, 3, 0, 0, 0, 3] + [0] * 18
    elif kind != "repetition":
        raise ValueError(kind)
    m = GluedModelNiemeier(NAME, sp.Matrix([u]) / 3, sp.Matrix([v]) / 3, w)
    g = f43.model_glue(m)
    assert g["type"] == kind
    profiles = {"repetition": [3, 3, 3, 9], "mixed": [3, 6, 6, 9], "one-line": [3, 9, 12, 12]}
    assert sorted(f43.d1_with_plane(g["words"], j) for j in range(4)) == profiles[kind]
    return m


def restrict_cartan(m, cs, blocks):
    rows = sp.Matrix([[K.to_sympy(t) for t in h[0]] for h in cs])
    ambient = rows * m.coords
    off = [i for i in range(30) if i // 6 not in blocks]
    return [([K.from_sympy(x) for x in n.T * rows], {}) for n in ambient[:, off].T.nullspace()]


def casimir(xs, br, metric):
    """Generalized Killing endomorphism relative to the OPE double pole."""
    size = len(xs)
    nc = [i for i, (_, r) in enumerate(xs) if not r]
    pivots = [next(iter(r)) if r else None for _, r in xs]
    c = sp.Matrix([[K.to_sympy(t) for t in xs[i][0]] for i in nc])
    if nc:
        cols = list(c.rref()[1])
        inv = c[:, cols].inv()

    def coordinates(value):
        h, roots = value
        v = [
            roots.get(p, K.zero) / xs[i][1][p] if p is not None else K.zero
            for i, p in enumerate(pivots)
        ]
        assert set(roots) <= {j for _, r in xs for j in r}
        assert all(
            roots.get(t, K.zero) == v[i] * a for i, (_, r) in enumerate(xs) for t, a in r.items()
        )
        if any(h):
            assert nc
            z = sp.Matrix([[K.to_sympy(h[j]) for j in cols]]) * inv
            assert z * c == sp.Matrix([[K.to_sympy(a) for a in h]])
            for i, x in zip(nc, z, strict=True):
                v[i] = K.from_sympy(x)
        return sp.Matrix([K.to_sympy(t) for t in v])

    ad = [sp.zeros(size) for _ in xs]
    for i, j in combinations(range(size), 2):
        r = coordinates(br(xs[i], xs[j]))
        ad[i][:, j] = r
        ad[j][:, i] = -r
    g = sp.Matrix(size, size, lambda i, j: K.to_sympy(metric(xs[i], xs[j])))
    l = sp.Matrix(size, size, lambda i, j: sp.expand(sp.trace(ad[i] * ad[j])))
    return (g.inv() * l).applyfunc(sp.simplify)


def resolve(job):
    m, d, shift = job
    M, B, orbits, _ = d
    loc = {}
    for roots in orbits:
        for r in roots:
            p = sp.Matrix([r]) * m.coords
            loc[r] = next(j for j in range(4) if any(p[6 * j : 6 * j + 6]))
    orb, weights = currents(m, d, shift)
    count = Counter({q: len(v) for q, v in weights.items()})
    assert count[(0,) * 6] == 26 and sum(count.values()) == 38
    observed = Counter()
    for (q, _), n in fa.gauge_bosons({0: orb.sector(0)})[0].items():
        observed[tuple(sp.Rational(x) for x in q)] += n
    assert observed == count
    basis = [x for v in weights.values() for x in v]
    cs = [x for x in basis if not x[1]]
    assert len(cs) == 6
    br, metric = algebra(M, B)
    ideals = []
    pols = []
    # The pair distinguishes the four shift classes with three
    # rank-one factors from the four with an A2 and a larger center.
    a2_pair = {0: 2, 3: 8}
    a1_triplet = {0: 1, 2: 9}
    for blocks, expected in (
        ((0,), {0: 2, 6: 8}),
        ((1,), {3: 8, 6: 8}),
        ((2, 3), None),
    ):
        vectors = restrict_cartan(m, cs, blocks)
        vectors += [v for v in basis if v[1] and {loc[r] for r in v[1]} == set(blocks)]
        mat = casimir(vectors, br, metric)
        actual = mat.eigenvals()
        if expected is not None:
            assert actual == expected
        else:
            assert actual in (a2_pair, a1_triplet)
        ideals.append(vectors)
        pols.append(actual)
    # The commuting two-dimensional complement of the four block Cartans.
    roots = sp.Matrix([r for o in orbits for r in o])
    c = sp.Matrix([[K.to_sympy(x) for x in h[0]] for h in cs])
    central = (c * M * roots.T).T.nullspace()
    assert len(central) == 2
    cartan = [sp.Matrix([[K.to_sympy(x) for x in h[0]]]) for vs in ideals for h in vs if not h[1]]
    assert sp.Matrix.vstack(*cartan, *(a.T * c for a in central)).rank() == 6
    for left, right in combinations(ideals, 2):
        for u in left:
            for v in right:
                h, r = br(u, v)
                assert not any(h) and not r
    print(shift, pols, flush=True)
    return pols[-1] == a2_pair


if __name__ == "__main__":
    m = model()
    d = data(m)
    shifts = f25.chiral_shifts(m).values()
    assert len(shifts) == 8
    with ProcessPoolExecutor(max_workers=8) as pool:
        assert Counter(pool.map(resolve, ((m, d, a) for a in shifts))) == {True: 4, False: 4}
