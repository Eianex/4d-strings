"""Bounds on the quark doublets of the E6 repetition representative.

Read Opus-b R5031 (3080cb02) on PYTHONPATH. Exact rational momentum
shells are upper bounds before projection; theta^2 and theta^4 masses
are separately counted by the modular spectrum engine.
"""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product

import sympy as sp
from opus_e6_full_currents import POW, K, algebra, currents, data
from opus_e6_repetition_currents import casimir, model

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import z6ii_chirality as z6
from strings4d.leech import short_vectors_exact

DIRECT_WEAK = {(0, 1, 2), (0, 2, 1), (1, 1, 1), (2, 2, 2)}


def ambient_roots(m, d):
    return {r: sp.Matrix([r]) * m.coords for o in d[2] for r in o}


def partition_roots(m, d):
    r = ambient_roots(m, d)
    groups = [{x for x, p in r.items() if any(p[:, i:j])} for i, j in ((0, 6), (6, 12), (12, 24))]
    assert list(map(len, groups)) == [24, 72, 48]
    # No root is anti-invariant under theta^3. Therefore every
    # parent root term has a nonzero theta^3-fixed Cartan charge.
    w3 = m.action_in_basis(3)
    assert all(sp.Matrix([x]) * w3 != -sp.Matrix([x]) for x in r)
    return r, groups


def exact_shell(m, orb, k):
    lat = orb.lats[k]
    f = lat.basis
    u = sp.Matrix(lat.dual_u.tolist())
    d = u * lat.Ginv
    center = k * sp.Matrix([orb.h]) * m.gram * f.T * u.inv()
    pos = d * (lat.GL + lat.GR) * d.T
    ambient = d * f * m.coords
    return [
        p
        for n in short_vectors_exact(pos.tolist(), -2 * z6.LEFT_VACUUM[k], list(-center))
        if not any((p := (sp.Matrix([n]) + center) * ambient)[:, 24:])
    ]


def left_weights(orb, sector):
    # Fraction and Rational can compare equal but hash differently.
    out = Counter()
    for (q, r, _), n in orb.sector(sector).items():
        if r[0] == -sp.S.Half:
            out[tuple(map(sp.Rational, q))] += n
    return out


def edge_counts(support, roots):
    return [
        [
            (q, p)
            for q in support
            if (p := tuple(x + y for x, y in zip(q, t, strict=True))) in support
        ]
        for t in roots
    ]


def check_matter(job):
    m, d, shift = job
    r, groups = partition_roots(m, d)
    orb, weights = currents(m, d, shift)
    visible = [
        sorted(q for q, vs in weights.items() if any(q) and any(set(rr) & group for _, rr in vs))
        for group in (groups[0], groups[2])
    ]
    assert list(map(len, visible)) == [6, 6]
    for rs in visible:
        assert all(len(weights[q]) == 1 for q in rs)
    # First sector has the exact oscillator-free charge shell;
    # theta^5 is its CPT conjugate for this argument.
    # z6.invariant_basis and Orbifold.I.basis are different bases of
    # the same ambient fixed lattice. Transform before comparing charges.
    f0, g0 = z6.invariant_basis(m, 1)
    f1 = orb.I.basis * m.coords
    change = f1 * m.form * f0.T * g0.inv()
    assert change * f0 == f1
    assert change != sp.eye(6)
    c = {tuple(change * sp.Matrix(q)) for q in z6.g_sector_charges(m, shift)}
    left1 = left_weights(orb, 1)
    assert len(c) == 27 and Counter(left1.values()) == {3: 27}
    assert set(left1) in (c, {tuple(-x for x in q) for q in c})
    assert any(q % 1 for q in sp.Matrix([shift]) * g0 / 6)
    assert not any(edge_counts(left1, visible[0]))
    counts = [len(e) for e in edge_counts(left1, visible[1])]
    assert sum(counts) == 18
    print(shift, 1, counts, flush=True)

    rr = sp.Matrix.vstack(*(r[x] for x in groups[0]))
    shells = Counter()
    for p in exact_shell(m, orb, 3):

        def nrm(i, j):
            q = p[:, i:j]
            return (q * m.form[i:j, i:j] * q.T)[0] / 2

        shells[nrm(0, 6), nrm(6, 12), nrm(12, 24), bool(any(rr * m.form * p.T))] += 1
    assert shells == {
        (sp.Rational(1, 6), 0, sp.Rational(1, 3), False): 48,
        (sp.S.Half, 0, 0, True): 24,
        (0, sp.S.Half, 0, False): 24,
        (0, 0, sp.S.Half, False): 24,
        (0, 0, 0, False): 1,
    }
    # For any block with zero moment and zero oscillator excitation,
    # nonzero theta^3-fixed root charges cannot act; there is no
    # momentum target at that block energy. In the mixed shell all
    # fixed D4 root charges vanish, as checked above. This excludes
    # bifactor states involving the permuted pair in theta^3.

    roots = [q for q in visible[1] if q > tuple(-x for x in q)]
    assert len(roots) == 3
    direct = tuple(shift[3:]) in DIRECT_WEAK
    for k in (2, 4):
        left = left_weights(orb, k)
        assert Counter(left.values()) == {3: 6}
        assert not any(edge_counts(left, visible[0]))
        edges = edge_counts(left, roots)
        n = [len(e) for e in edges]
        assert n == ([1, 1, 1] if direct else [0, 0, 0])
        if direct:
            assert len({q for e in edges for p in e for q in p}) == 6
        print(shift, k, n, [sum(left[p] + left[q] for p, q in e) for e in edges], flush=True)


def e6_phases(m, d, shifts):
    """Untwisted E6-root multiplets under the two invisible SU(3)s."""
    M, B, O, S = d
    br, metric = algebra(M, B)
    r, groups = partition_roots(m, d)
    e6 = groups[1]
    # No Wilson shift in this entire E6 block. One phase calculation
    # therefore applies to all eight chiral shifts.
    for a in shifts:
        orb = f25.orbifold(m, a, "Z6-II")
        h = sp.Matrix([orb.h])
        assert all((h * M * sp.Matrix(x))[0] == 0 for x in e6)
    a = shifts[0]
    orb, weights = currents(m, d, a)
    basis = [v for vs in weights.values() for v in vs if set(v[1]) & e6]
    assert len(basis) == 16
    c = casimir(basis, br, metric)

    def combine(x):
        h = [
            sum((K.from_sympy(a) * v[0][i] for a, v in zip(x, basis, strict=True)), K.zero)
            for i in range(M.rows)
        ]
        rr = {
            r: K.from_sympy(a) * t
            for a, v in zip(x, basis, strict=True)
            for r, t in v[1].items()
            if a
        }
        return h, rr

    ideals = [[combine(x) for x in (c - ev * sp.eye(16)).nullspace()] for ev in (6, 3)]
    assert list(map(len, ideals)) == [8, 8]
    grams = [sp.Matrix(8, 8, lambda i, j: K.to_sympy(metric(v[i], v[j]))).inv() for v in ideals]
    pat = sp.zeros(6, 30)
    pat[:, 6:12] = sp.eye(6)
    rows = pat * m.form * m.coords.T * M.inv()
    assert rows * m.coords == pat
    w = m.element[6:12, 6:12]
    for j in range(1, 6):
        eig = K.to_sympy(POW[j])
        cc = [
            ([K.from_sympy(t) for t in x.T * rows], {}) for x in (w.T - eig * sp.eye(6)).nullspace()
        ]
        rr = []
        for o in O:
            if o[0] not in e6:
                continue
            ph = 0
            cs = []
            for root in o:
                cs.append(POW[ph])
                ph = (ph + 3 * int(S[root]) - j) % 6
            if ph == 0:
                rr.append(([K.zero] * M.rows, dict(zip(o, cs, strict=True))))
        xx = cc + rr
        p = [next(iter(v)) for _, v in rr]
        if cc:
            mat = sp.Matrix([[K.to_sympy(t) for t in v[0]] for v in cc])
            cols = list(mat.rref()[1])
            inv = mat[:, cols].inv()

        def coordinates(value):
            h, roots = value
            v = [roots.get(k, K.zero) / u[1][k] for k, u in zip(p, rr, strict=True)]
            assert set(roots) <= {t for _, r in rr for t in r}
            assert all(
                roots.get(t, K.zero) == v[i] * a
                for i, (_, r) in enumerate(rr)
                for t, a in r.items()
            )
            old = [0] * len(cc)
            if any(h):
                assert cc
                z = sp.Matrix([[K.to_sympy(h[k]) for k in cols]]) * inv
                assert (
                    (z * mat - sp.Matrix([[K.to_sympy(t) for t in h]]))
                    .applyfunc(sp.simplify)
                    .is_zero_matrix
                )
                old = list(z)
            return sp.Matrix(old + [K.to_sympy(t) for t in v])

        vals = []
        for yy, g in zip(ideals, grams, strict=True):
            ad = [sp.Matrix.hstack(*(coordinates(br(y, x)) for x in xx)) for y in yy]
            matc = sum(
                (g[i, k] * ad[i] * ad[k] for i in range(8) for k in range(8) if g[i, k]),
                sp.zeros(len(xx)),
            )
            vals.append(matc.applyfunc(sp.simplify).eigenvals())
        expected = {
            1: [{sp.Rational(8, 3): 9}, {sp.Rational(4, 3): 9}],
            2: [{sp.Rational(8, 3): 18}, {sp.Rational(10, 3): 18}],
            3: [{0: 8}, {3: 8}],
        }
        assert vals == expected[min(j, 6 - j)]
        print("E6 phase", j, len(xx), vals, flush=True)
    helicity = []
    for r in product((sp.S.Half, -sp.S.Half), repeat=3):
        rr = (-sp.S.Half, *r)
        if sum(rr) % 2 == 0:
            helicity.append(
                int(-6 * sum(x * sp.Rational(v) for x, v in zip(rr, fa.Z6II_V, strict=True))) % 6
            )
    assert sorted(helicity) == [0, 1, 2, 3]


if __name__ == "__main__":
    m = model()
    d = data(m)
    shifts = list(f25.chiral_shifts(m).values())
    assert len(shifts) == 8
    with ProcessPoolExecutor(max_workers=8) as pool:
        list(pool.map(check_matter, ((m, d, a) for a in shifts)))
    e6_phases(m, d, shifts)
