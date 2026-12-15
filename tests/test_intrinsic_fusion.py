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


def test_saturation_and_crossed_channel():
    from strings4d.intrinsic_fusion import neutral_triangles, parity_shells

    shells = dict(parity_shells(3, spinor=True))
    p = (2, 0, 0, 0, 0)
    q = (0, 0, 0, 0, 1)

    def negate(x):
        return tuple(-i for i in x)

    def add(x, y):
        return tuple(i+j for i, j in zip(x, y, strict=True))

    def dot12(x, y):
        return x[0]*y[0]+3*sum(x[i]*y[i] for i in (1, 2, 3))+8*x[4]*y[4]

    current = add(p, q)
    assert dot12(current, current) == 12
    saturated = {}
    for x, (label, weight) in shells.items():
        assert dot12(x, x) == weight
        charge = dot12(current, x)
        assert abs(charge) <= weight
        if abs(charge) == weight:
            saturated[x] = (label, weight)
    positive = {p, q, current}
    assert set(saturated) == positive | {negate(x) for x in positive} | {(0,)*5}
    assert {tuple(sorted(saturated[x][0] for x in tri))
            for tri in neutral_triangles(saturated)} == {(1, 2, 3), (3, 4, 5)}

    # Positions 0, z, 1, infinity. Powers of z and (1-z) on the chiral side.
    external = (p, negate(q), q, negate(p))
    assert tuple(map(sum, zip(*external, strict=True))) == (0,)*5
    assert (dot12(p, negate(q)), dot12(negate(q), q)) == (0, -8)
    crossed = add(p, negate(q))
    assert shells[crossed] == (5, 12) and crossed not in saturated
    assert add(crossed, q) == add(p, add(negate(q), q)) == p
    # Positive saturation, unlike absolute saturation, gives a closed
    # associative product after setting non-saturating sums to zero.
    ring = positive | {(0,)*5}

    def multiply(x, y):
        if x is None or y is None:
            return None
        total = add(x, y)
        return total if total in ring else None

    for x, y, z in product(ring, repeat=3):
        assert multiply(multiply(x, y), z) == multiply(x, multiply(y, z))
    assert multiply(p, p) is multiply(q, q) is None
    assert multiply(p, q) == current


def test_split_spinor_currents():
    def d(n):
        basis = sp.eye(n)
        basis[:, -1] = sp.Matrix([-1]*(n-1)+[2])
        return basis

    first = sp.eye(4)
    first[:, 0] = sp.Matrix([2, 1, 1, 1])
    metric = sp.diag(3, 1, 1, 1, 6, *([1]*10))
    old = sp.diag(first, 1, d(10))
    new = sp.diag(first, 1, d(6), d(4))
    for basis in (old, new):
        basis[4, 4:] = sp.ones(1, 11)/2
    inclusion = new*old.inv()
    assert all(x.is_integer for x in inclusion) and abs(inclusion.det()) == 2

    e, f = sp.eye(15).row(0), sp.eye(15).row(4)
    spin = sp.zeros(1, 15)
    spin[0, 5:11] = sp.ones(1, 6)
    currents = sp.Matrix.vstack(e, (f+spin)/2, (f-spin)/2)
    assert currents*metric*currents.T == 3*sp.eye(3)
    assert sp.ones(1, 3)*currents == e+f
    assert all(x.is_integer for x in currents*metric*new.T)
    assert not all(x.is_integer for x in currents*metric*old.T)
    assert currents*metric*sp.Matrix.vstack(e/3, f/3).T == sp.Matrix([[1, 0], [0, 1], [0, 1]])
    assert all(x.is_integer for x in 2*currents*new.inv())
    # D6 half-integral vectors cost at least 6/4. D4 half-integral
    # vectors can fit only at norm one with zero line component.
    old_grade = e+3*sum((sp.eye(15).row(i) for i in range(1, 4)), sp.zeros(1, 15))-2*f
    aligned = old_grade+3*spin+6*sp.eye(15).row(11)
    for g in (old_grade, aligned):
        assert all(x.is_integer for x in g*new.inv())
        assert all(x % 6 == 0 for x in g*metric*new.T)
        assert tuple(x % 6 for x in g*metric*sp.Matrix.vstack(e/3, f/3).T) == (1, 2)
    assert tuple(x % 6 for x in old_grade*metric*currents.T) == (3, 0, 0)
    assert tuple(x % 6 for x in aligned*metric*currents.T) == (3, 3, 3)
    assert (spin*metric*spin.T)[0]/4 > 1
    extra = [t for t in product((-1, 1), repeat=4) if sum(t) % 4 == 0]
    assert len(extra) == 8
    for t in extra:
        vector = sp.Matrix([[0]*11+list(t)])/2
        assert all(x.is_integer for x in vector*metric*new.T)
        assert (vector*metric*vector.T)[0] == 1
        assert vector*metric*currents.T == sp.zeros(1, 3)
        assert (vector*metric*old_grade.T)[0] == 0
        assert (vector*metric*aligned.T)[0] % 6 == 3


def test_odd_current_closure():
    """R051. Exact cocycle, Wick poles and primitive lattice intersections."""
    from sympy.matrices.normalforms import smith_normal_form

    def d(n):
        basis = sp.eye(n)
        basis[:, -1] = sp.Matrix([-1]*(n-1)+[2])
        return basis

    stack = sp.Matrix.vstack
    axes = [sp.eye(15).row(i) for i in range(15)]
    e, x, y, z, f = axes[:5]
    a, b, c, h, k, m = axes[5:11]
    u = a+b+c+h+k+m
    metric = sp.diag(3, 1, 1, 1, 6, *([1]*10))
    even = sp.diag(sp.eye(4), 1, d(6), d(4))
    even[:4, 0] = sp.Matrix([2, 1, 1, 1])
    even[4, 4:] = sp.ones(1, 11)/2
    odd = sp.diag(sp.eye(4), 1, d(6), d(4))
    odd[4, 4:11] = sp.ones(1, 7)/2
    odd[11, 11:] = sp.ones(1, 4)/2
    inv = odd.inv()
    gram = odd*metric*odd.T
    assert all(t.is_integer for t in gram) and gram.det() == 18
    assert all(t.is_integer for t in even*inv) and abs((even*inv).det()) == 4
    s, t = (f+u)/2, (f-u)/2
    frame = stack(e, s, t, x+a-b, x+b-c, x+c-a, y+h-k, y+k-m, y+m-h)
    coords = frame*inv
    assert all(v.is_integer for v in coords)
    assert frame*metric*frame.T == 3*sp.eye(9)
    assert not all(v.is_integer for v in e*even.inv())
    assert not all(v.is_integer for v in s*even.inv())
    assert not all(v.is_integer for v in (s+e)*even.inv())

    parity = gram.diagonal().T
    grade = e+3*(x+y+z)-2*f+3*u+6*axes[11]
    assert (odd*metric*grade.T-3*parity) % 6 == sp.zeros(15, 1)
    marked = stack(e/3, f/3)
    assert (marked*metric*grade.T) % 6 == sp.Matrix([1, 2])
    assert all(v.is_integer for v in marked*metric*odd.T)
    comm = (gram+parity*parity.T) % 2
    lower = sp.Matrix(15, 15, lambda i, j: comm[i, j] if i > j else 0)
    assert (lower+lower.T) % 2 == comm
    signs = (coords*lower*coords.T).applyfunc(lambda n: (-1)**n)
    assert signs+signs.T == 2*sp.diag(*signs.diagonal())

    for r in (3, 9):
        rows = frame[:r, :]
        proj = metric*rows.T*rows/3
        assert proj*proj == proj and proj.trace() == r and marked*proj == marked
        current = sp.ones(1, r)*rows/3
        assert current*metric*rows.T == sp.ones(1, r)
        assert (current*metric*current.T)[0] == sp.Rational(r, 3)
        assert marked*metric*current.T == sp.Matrix([1, 2])/3
        # Coefficients of 1, j, :jj: and derivative j in the opposite products.
        j = sp.Matrix(sp.symbols(f'j0:{r}'))
        deriv = sp.Matrix(sp.symbols(f'd0:{r}'))
        for direction in (1, -1):
            poles = sp.zeros(3, 1)
            for i in range(r):
                normalization = signs[i, i]
                poles += sp.Rational(2, 3)*normalization*signs[i, i]*sp.Matrix([
                    1, direction*j[i], (j[i]**2+direction*deriv[i])/2])
            stress = j.dot(j)/6
            assert poles == sp.Matrix([sp.Rational(2*r, 3), 2*direction*sum(j)/3,
                                       2*stress+direction*sum(deriv)/3])

    assert current == (e+f)/3+x+y
    inside = stack(e, x, y, s, a+h, a-b, b-c, h-k, k-m)
    outside = stack(z, a+b+c-h-k-m, odd[11:, :])
    for basis, det in ((inside, 27), (outside, 6)):
        inclusion = basis*inv
        assert all(v.is_integer for v in inclusion)
        assert all(abs(v) == 1 for v in smith_normal_form(inclusion, domain=sp.ZZ).diagonal())
        assert (basis*metric*basis.T).det() == det
    assert (a+b)*(sp.eye(15)-proj) == outside.row(1)/3
    assert inside*proj == inside and outside*proj == sp.zeros(6, 15)
    assert abs((stack(inside, outside)*inv).det()) == 3
    assert (inside*metric*current.T-(inside*metric*inside.T).diagonal().T) % 2 == sp.zeros(9, 1)
    assert (z*metric*current.T)[0] == 0 and (z*metric*z.T)[0] == 1
    # A different frame size is possible, but a full frame would have nonintegral index squared.
    triality = sp.Matrix([[1, 1, 1, 1], [1, 1, -1, -1],
                          [1, -1, 1, -1], [1, -1, -1, 1]])/2
    extra = sp.Matrix([[1, 1, 1, 0], [1, -1, 0, 1],
                       [1, 0, -1, -1], [0, 1, -1, 1]])*triality*sp.eye(15)[11:, :]
    assert all(v.is_integer for v in extra*inv)
    larger = stack(frame, extra)
    assert larger*metric*larger.T == 3*sp.eye(13)
    assert not (3**15/gram.det()).is_integer
