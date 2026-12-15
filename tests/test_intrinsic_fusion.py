"""R039: obstruction residues and rank-three construction, exact arithmetic."""

from itertools import product

import sympy as sp

from strings4d.intrinsic_fusion import DUAL, GRAM, A, B, grade, gradings, low_shells


def test_parity_obstructions():
    # m,n are pairings with A,B. Twice the projected norm is 6m²+3n².
    assert [(m, n) for m, n in product(range(2), repeat=2)
            if (6*m*m+3*n*n) % 4 == 0] == [(0, 0)]
    # If two complementary vectors on one line had twice-norms 2 and
    # odd modulo four, their doubled inner product would square to 2 mod 4.
    assert {(2*k) % 4 for k in (1, 3)} == {2}
    assert {k*k % 4 for k in range(4)} == {0, 1}
    assert [k for k in range(6) if 2*k % 6 == 2] == [1, 4]


def test_global_sixth_grading():
    assert GRAM == GRAM.T and GRAM.is_positive_definite
    assert all(x % 2 == 0 for x in GRAM.diagonal())
    assert GRAM.det() == 72
    shells = dict(low_shells())
    assert shells[A] == 2 and shells[B] == 4
    assert (sp.Matrix([A])*DUAL*sp.Matrix(B))[0] == 0
    assert set(gradings()) == set(product((2, 5), (1, 4), (3,)))
    for chi in gradings():
        channels = set()
        for a, b in product(shells, repeat=2):
            if (shells[a], shells[b]) != (2, 4) or (grade(chi, a), grade(chi, b)) != (1, 2):
                continue
            c = tuple(-x-y for x, y in zip(a, b, strict=True))
            if shells.get(c) == 6:
                assert grade(chi, c) == 3
                channels.add((a, b, c))
        assert len(channels) == 2
        assert (A, B, (-2, -2, -1)) in channels
        assert shells[0, 1, 0] == 1 and grade(chi, (0, 1, 0)) in (1, 4)


def test_neutral_cubic_labels():
    from itertools import combinations_with_replacement

    neutral = {t for t in combinations_with_replacement(range(1, 6), 3) if sum(t) % 6 == 0}
    assert len(neutral) == 6
    shells = dict(low_shells())
    for chi in gradings():
        found = set()
        for a, b in combinations_with_replacement(shells, 2):
            c = tuple(-x-y for x, y in zip(a, b, strict=True))
            if c not in shells or shells[a]+shells[b]+shells[c] != 12:
                continue
            labels = tuple(sorted(grade(chi, p) for p in (a, b, c)))
            if labels[0]:
                found.add(labels)
        assert found == neutral


def test_parity_sector_minima():
    from collections import Counter

    from strings4d.intrinsic_fusion import neutral_triangles, parity_shells

    for n in (1, 3, 5):
        # Basis of the even sublattice: 2e0 and e0+ei, then the A2 roots.
        basis = sp.eye(n+1)
        basis[:, 0] = sp.Matrix([2]+[1]*n)
        gram = sp.diag(basis*sp.diag(3, *([1]*n))*basis.T, sp.Matrix([[2, -1], [-1, 2]]))
        assert gram.det() == 36 and all(d % 2 == 0 for d in gram.diagonal())
        # The character vector e0+3 sum(ei) belongs to this lattice.
        assert (1+3*n) % 2 == 0
        assert all(x % 6 == 0 for x in gram*sp.Matrix([(1-3*n)//2]+[3]*n+[2, 4]))
        shells = dict(parity_shells(n))
        assert len(shells) == {1: 55, 3: 43, 5: 31}[n]
        minima = [min(w for k, w in shells.values() if k == i) for i in range(6)]
        assert minima == ([0, 4, 4, 12, 4, 4] if n == 1 else [0, 4, 8, 12, 8, 4])
        if n == 1:
            continue
        counts = Counter()
        ground = Counter()
        for triangle in neutral_triangles(shells):
            labels = tuple(sorted(shells[p][0] for p in triangle))
            counts[labels] += 1
            if all(shells[p][1] == minima[shells[p][0]] for p in triangle):
                ground[labels] += 1
        assert ground == {(1, 2, 3): 3, (3, 4, 5): 3, (2, 2, 2): 1, (4, 4, 4): 1}
        extra = 7 if n == 3 else 3
        assert counts == {**ground, (1, 1, 4): extra, (2, 5, 5): extra}


def test_spinor_extension():
    from collections import Counter

    from strings4d.intrinsic_fusion import neutral_triangles, parity_shells

    # Replace the norm-six generator by its half plus the D10 spinor.
    d = sp.eye(10)
    d[:, 9] = sp.Matrix([-1]*9+[2])
    basis = sp.diag(1, d)
    basis[0, :] = sp.ones(1, 11)/2
    gram = basis*sp.diag(6, *([1]*10))*basis.T
    assert gram.det() == 6 and all(x.is_integer for x in gram)
    assert all(x % 2 == 0 for x in gram.diagonal())
    # Character -2 times the old norm-six generator.
    character = sp.Matrix([[-2]+[0]*10])
    assert all(x.is_integer for x in character*basis.inv())
    assert all(x % 6 == 0 for x in character*sp.diag(6, *([1]*10))*basis.T)
    # D10 dual is integral or all half-integral. Only zero and signed
    # unit vectors fit. m is the pairing with the norm-six generator.
    assert 10*sp.Rational(1, 4) > 1
    assert [(m, t) for m in range(-2, 3) for t in (0, 1)
            if m*m+6*t <= 6 and (m+t) % 2 == 0] == [(-2, 0), (0, 0), (2, 0)]

    shells = dict(parity_shells(3, spinor=True))
    minima = [min(w for k, w in shells.values() if k == i) for i in range(6)]
    assert minima == [0, 4, 8, 12, 8, 4]
    counts = Counter()
    ground = Counter()
    for triangle in neutral_triangles(shells):
        labels = tuple(sorted(shells[p][0] for p in triangle))
        counts[labels] += 1
        if all(shells[p][1] == minima[shells[p][0]] for p in triangle):
            ground[labels] += 1
    assert ground == {(1, 2, 3): 1, (3, 4, 5): 1}
    assert counts == {**ground, (1, 1, 4): 5, (2, 5, 5): 5}

    # A naive truncation of momentum addition to the minima is not associative.
    p, q = (2, 0, 0, 0, 0), (0, 0, 0, 0, 1)
    opposite = tuple(-x for x in q)

    def projected(x, y):
        if x is None or y is None:
            return None
        z = tuple(i+j for i, j in zip(x, y, strict=True))
        if z in shells and shells[z][1] == minima[shells[z][0]]:
            return z
        return None

    assert projected(p, q) == (2, 0, 0, 0, 1)
    assert projected(projected(p, opposite), q) is None
    assert projected(p, projected(opposite, q)) == p
