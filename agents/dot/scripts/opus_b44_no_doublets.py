"""Audit R2127 D1=12 plane, using read-only Opus be545b7.

Run with PYTHONPATH=<Opus>/src:<Opus>/tests, from the dot checkout.
Exact gauge/weight/character arithmetic; engine modular closure is numerical.
"""
from collections import Counter
from fractions import Fraction as F

import sympy as sp

# isort: split
from strings4d import front_a3 as fa

# isort: split
from strings4d import front_b25 as b25

# isort: split
from strings4d import front_b42 as b42

# isort: split
from strings4d import z6ii_chirality as zc

# isort: split
from strings4d.niemeier_completion import even_orbit_signs_trivial, massless_untwisted_roots

B3 = (18, 3, ((F(1, 3), 6), (F(2, 3), 12)))
A2 = (6, 2, ((F(2), 6),))
B2 = (8, 2, ((F(1, 3), 4), (F(2, 3), 4)))
A1_HIGH = (2, 1, ((F(1, 3), 2),))
A1_LOW = (2, 1, ((F(2), 2),))
HITS = (0, 1, 8, 15, 31, 32, 60, 64)
PAIRS = ((0,), (1, 5), (2, 4), (3,))


def components(roots, gi):
    """Orthogonal factors of the root system, with exact norm multiplicities."""
    rs = sorted(roots)
    r = sp.Matrix(rs)
    gram = r * gi * r.T
    left = set(range(len(rs)))
    out = {}
    while left:
        todo, comp = {left.pop()}, set()
        while todo:
            u = todo.pop()
            comp.add(u)
            v = {v for v in left if gram[u, v] != 0}
            todo.update(v)
            left -= v
        inds = sorted(comp)
        sig = (len(comp), r[inds, :].rank(),
               tuple(sorted(Counter(F(gram[u, u]) for u in comp).items())))
        assert sig not in out
        out[sig] = [rs[u] for u in inds]
    return out


def positive(roots):
    return {r for r in roots if next(x for x in r if x) > 0}


def simples(roots):
    pos = positive(roots)
    return [u for u in sorted(pos)
            if not any(tuple(x-y for x, y in zip(u, v, strict=True)) in pos for v in pos)]


def cartan_data(roots, gi):
    comp = components(roots, gi)
    assert set(comp) == {B3, A2}
    s = sp.Matrix(simples(comp[B3]) + simples(comp[A2]))
    norms = [(s.row(i)*gi*s.row(i).T)[0] for i in range(5)]
    assert norms == [sp.Rational(1, 3), sp.Rational(2, 3),
                     sp.Rational(2, 3), 2, 2]
    c = sp.diag(*[2/n for n in norms])*s*gi
    assert c*s.T == sp.Matrix([[2, -2, 0, 0, 0], [-1, 2, -1, 0, 0],
                               [0, -1, 2, 0, 0], [0, 0, 0, 2, -1],
                               [0, 0, 0, -1, 2]])
    return c


def decompose(weights, positive_dynkin):
    """Multiply by the Weyl denominator; dominant terms = irreps."""
    for r in positive_dynkin:
        delta = Counter({tuple(x-y for x, y in zip(w, r, strict=True)): -n
                         for w, n in weights.items()})
        weights = weights.copy()
        weights.update(delta)
        weights = Counter({w: n for w, n in weights.items() if n})
    out = {w: n for w, n in weights.items() if min(w) >= 0}
    assert all(n > 0 for n in out.values())
    return out


def readout(m, a, i):
    orb = b25.orbifold(m, a, "Z6-II")
    assert orb.closure_defect() < 1e-10
    spec = fa.spectrum(orb)
    assert fa.supersymmetries(orb, spec) == 1 and fa.tachyons(orb) == 0
    gi = sp.Matrix(orb.I.G.tolist()).inv()
    roots = Counter()
    vectors = Counter()
    for k, states in spec.items():
        for (c, r, _), n in states.items():
            if r[0] == 1 and not any(r[1:]):
                vectors[k] += n
                if any(c):
                    assert k == 0
                    roots[c] += n
    assert vectors == {0: 30}
    assert len(roots) == 24 and set(roots.values()) == {1}
    c = cartan_data(roots, gi)
    pd = [tuple(c*sp.Matrix(r)) for r in positive(roots)]
    # Orient A2 by its U triplet surplus; the sign can change with coset.
    gross = []
    for ks in PAIRS:
        ws = Counter()
        for k in ks:
            for (q, r, _), n in spec[k].items():
                w = tuple(c*sp.Matrix(q))
                assert all(x.is_Integer for x in w)
                # stronger than an index: no state with charges in both factors
                assert not (any(w[:3]) and any(w[3:]))
                if r[0] == -F(1, 2):
                    ws[w] += n
        for w, n in ws.items():
            for j in range(5):
                # simple-root labels are columns of this Cartan matrix
                mat = ((2, -1, 0, 0, 0), (-2, 2, -1, 0, 0),
                       (0, -1, 2, 0, 0), (0, 0, 0, 2, -1), (0, 0, 0, -1, 2))
                assert ws[tuple(x-w[j]*y for x, y in zip(w, mat[j], strict=True))] == n
        gross.append(decompose(ws, pd))
    z, spin, adj, vec = (0,)*5, (1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0)
    t, tb, octet = (0, 0, 0, 0, 1), (0, 0, 0, 1, 0), (0, 0, 0, 1, 1)
    if gross[0][t] == 1:
        t, tb = tb, t
    assert gross == [{z: 6, t: 2, tb: 1, octet: 1, adj: 2, vec: 2},
                     {z: 12, spin: 12},
                     {z: 3, t: 3, vec: 3, spin: 6},
                     {z: 16, tb: 4, vec: 8}]
    assert tuple(sum(spec[k].values()) for k in range(6)) == (316,216,162,336,162,216)
    print(i, "B3_3 A2_1 U1, 30 vector components; gross", gross, flush=True)


def main():
    m = b42.b3_model(108, 0)
    b, g = zc.invariant_basis(m, 1)
    assert g.det() == 108 and even_orbit_signs_trivial(m)
    gi = g.inv()
    roots = Counter((tuple(sp.Matrix([list(al)+[0]*6])*m.form*b.T), d)
                    for al, d in massless_untwisted_roots(m))
    assert all(any(c) for c, _ in roots)
    shifts = list(b25.chiral_shifts(m).items())
    assert len(shifts) == 80
    hits = []
    for i, (_, a) in enumerate(shifts):
        rs = Counter()
        for (c, d), n in roots.items():
            if (d*sum(sp.Rational(x, 6)*y for x, y in zip(a, c, strict=True))) % 1 == 0:
                rs[c] += sp.Rational(n, d)
        assert set(rs.values()) == {1}
        sig = set(components(rs, gi))
        if sig == {B3, A2}:
            hits.append(i)
        else:
            assert sig == {B2, A1_HIGH, A1_LOW}
    assert tuple(hits) == HITS
    print("80 shifts: 8 B3 A2, 72 B2 A1 A1", flush=True)
    for i in hits:
        readout(m, shifts[i][1], i)
    # For inherited colour A2_3 and weak A1_1, theta^j for j=1,2,4,5
    # cannot give Q even with another shift, by Cartan norm alone.
    assert F(2, 9)+F(1, 2) == F(13, 18) > F(2, 3)
    print("No Q anywhere in the 8 spectra; shift bound 13/18 > 2/3")


if __name__ == "__main__":
    main()
