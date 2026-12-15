"""R058. Exact Weyl census, two discriminant pairings and lifted order."""

from itertools import product

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

G = 2*sp.eye(6)
for i, j in [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]:
    G[i, j] = G[j, i] = -1
B = sp.eye(6)[[0, 1, 3, 4, 5, 2], :]
B[-1, :] = -sp.Matrix([[1, 2, 3, 2, 1, 2]])
C = sp.Matrix([[0, 1], [-1, -1]])
R = B.inv()*sp.diag(C, C, C)*B
W = sp.Matrix([[1, 2, 0, 1, 2, 0]])/3
SWAP = sp.eye(6)[[0, 1, 4, 5, 2, 3], :]
TWIST = -B.inv()*SWAP*sp.diag(sp.eye(2), C, C)*B


def test_complex_orientation():
    # Six, three and two-fold rotations in separate planes, either orientation.
    assert abs(B.det()) == 3
    for i, j, k in product((1, 2), repeat=3):
        rotation = B.inv()*sp.diag(C**i, C**j, C**k)*B
        assert all(v.is_integer for v in rotation)
        bad = B.inv()*sp.diag(-C**i, C**j, -sp.eye(2))*B
        assert any(not v.is_integer for v in bad)

    # Closure under simple reflections. Each row remains a root, so small integers suffice.
    identity = np.eye(6, dtype=np.int64)
    gram = np.array(G, dtype=np.int64)
    simple = [identity-np.outer(gram@u, u) for u in identity]
    seen = {identity.tobytes(): identity}
    pending = [identity]
    while pending:
        u = pending.pop()
        for s in simple:
            v = u@s
            key = v.tobytes()
            if key not in seen:
                pending.append(v)
                seen[key] = v
    assert len(seen) == 51840
    assert np.array(TWIST, dtype=np.int64).tobytes() in seen
    group = np.array(list(seen.values()))
    assert np.all(group@gram@group.transpose(0, 2, 1) == gram)

    def trace(m):
        return np.trace(m, axis1=1, axis2=2)

    for i, j, k in product((1, 2), repeat=3):
        r = np.array(B.inv()*sp.diag(C**i, C**j, C**k)*B, dtype=np.int64)
        central = group[np.all(group@r == r@group, axis=(1, 2))]
        assert len(central) == 648
        g = central
        chosen = g[(trace(g) == -2) & (trace(g@g) == 0) & (trace(g@g@g) == -2)
                   & np.all(np.linalg.matrix_power(g, 6) == identity, axis=(1, 2))]
        assert len(chosen) == 72
        assert np.all(trace(chosen@r) == 1) and np.all(trace(chosen@r@r) == 1)


def test_paired_lift():
    g = TWIST
    assert all(v.is_integer for v in g) and g*G*g.T == G
    assert all(v.is_integer for v in W*(g-sp.eye(6)))
    assert g*R == R*g and g**6 == sp.eye(6)
    t = sp.Symbol('t')
    assert g.charpoly(t).as_expr() == ((t+1)**2*(t**4+t**2+1)).expand()
    assert (sp.eye(6)-g).rank() == 6
    # Reverse the orientation of the symmetric plane of the exchanged pair.
    # On symmetric and antisymmetric planes independently.
    change = sp.eye(6)
    change[2:, 2:] = sp.Matrix.vstack(sp.eye(2).row_join(sp.eye(2)),
                                     sp.eye(2).row_join(-sp.eye(2)))
    planes = change*B
    adapted = planes.inv()*sp.diag(C, C**2, C)*planes
    assert planes*g*planes.inv() == sp.diag(-sp.eye(2), -C, C)
    assert adapted**3 == sp.eye(6) and adapted*G*adapted.T == G
    assert adapted*g == g*adapted and any(not v.is_integer for v in adapted)
    assert sorted([(g*adapted**i).trace() for i in range(3)]) == [-2, -2, 4]

    for orientation in (1, -1):
        basis = sp.eye(12)
        basis[0, :] = W.row_join(orientation*W)
        gram = basis*sp.diag(G, -G)*basis.T
        assert gram.det() == 1 and all(v.is_integer for v in gram)
        assert all(v % 2 == 0 for v in gram.diagonal())
        action = basis*sp.diag(sp.eye(6), g)*basis.inv()
        assert all(v.is_integer for v in action)
        assert action*gram*action.T == gram
        # The cocycle change is alternating. Its strict lower half gives a quadratic sign.
        cocycle = sp.Matrix(12, 12, lambda i, j, gram=gram: gram[i, j] if i > j else
                            gram[i, i]/2 if i == j else 0)
        lower = lift_sign(action, cocycle)
        check_powers(action, gram, lower)
        check_reflection(basis, action, cocycle, lower)
        left = sp.eye(12)[:6, :]*basis.inv()
        assert all(v.is_integer for v in left)
        fixed = left*lower*left.T
        assert (fixed+fixed.T) % 2 == sp.zeros(6)
        assert fixed.diagonal() % 2 == sp.zeros(1, 6)
        total = sum((action**n*lower*(action**n).T for n in range(6)), sp.zeros(12))
        assert (total+total.T) % 2 == sp.zeros(12)
        assert total.diagonal() % 2 == sp.zeros(1, 12)


def lift_sign(action, cocycle):
    delta = action*cocycle*action.T-cocycle
    assert delta+delta.T == sp.zeros(12)
    return sp.Matrix(12, 12, lambda i, j: delta[i, j] if i > j else 0)


def trivial_sign(form):
    return ((form+form.T) % 2 == sp.zeros(form.rows)
            and form.diagonal() % 2 == sp.zeros(1, form.rows))


def check_powers(action, gram, lower):
    total = sp.zeros(12)
    for k, det in enumerate((3, 9, 4, 9, 3), 1):
        previous = action**(k-1)
        total += previous*lower*previous.T
        diff = action**k-sp.eye(12)
        diagonal, u, v = smith_normal_decomp(diff, domain=sp.ZZ)
        assert u*diff*v == diagonal and abs(u.det()) == abs(v.det()) == 1
        fixed = u[diagonal.rank():, :]
        assert fixed*diff == sp.zeros(fixed.rows, 12)
        assert fixed.rows == (6 if k in (1, 5) else 8)
        assert trivial_sign(fixed*total*fixed.T)
        form = fixed*gram*fixed.T
        assert form.det() == det
        order = 6/sp.gcd(6, k)
        scaled = order*form.inv()
        assert all(t.is_integer for t in scaled)
        assert all(t % 2 == 0 for t in scaled.diagonal())


def check_reflection(basis, action, cocycle, lower):
    # A root in the half-turn plane. Its lift commutes but need not square to one.
    mirror = sp.eye(6)-G[:, 0]*sp.eye(6)[0, :]
    assert mirror*G*mirror.T == G and mirror.det() == -1
    assert B*mirror*B.inv() == sp.diag(sp.Matrix([[-1, 0], [1, 1]]), sp.eye(4))
    r = basis*sp.diag(sp.eye(6), mirror)*basis.inv()
    assert all(t.is_integer for t in r) and r*action == action*r
    sign = lift_sign(r, cocycle)
    assert trivial_sign(lower+action*sign*action.T-sign-r*lower*r.T)
    square = sign+r*sign*r.T
    assert not trivial_sign(square) and r**2 == sp.eye(12)


def test_spin_lifts_and_levels():
    # Coordinates are external, half-turn, sixth, third. Phases in twelfths.
    twists = [sp.Matrix([0, half, 1, 2])/6 for half in (-3, 3)]
    weights = [sp.Matrix(s)/2 for s in product((-1, 1), repeat=4) if sp.prod(s) == 1]
    mirror = sp.diag(-1, -1, 1, 1)
    assert mirror*twists[0] == twists[1]
    # The first R057 unit fermion z=p+q lies in the half-turn plane.
    assert all(v[1] % 1 == sp.S.Half for v in twists)
    assert all((s[0] == -(mirror*s)[0]) for s in weights)
    assert all(mirror*s in weights for s in weights)
    for k, expected in enumerate((2, 4, 4, 4, 2, 8), 1):
        for v in twists:
            order = 6/sp.gcd(k, 6)
            assert sum((k*v.dot(s)).is_integer for s in weights) == expected
            assert all((order*k*v.dot(s)).is_integer for s in weights)
            assert all((order*k*u).is_integer for u in v)
            fractions = [(k*u) % 1 for u in v]
            vacuum = sum(u*(1-u)/2 for u in fractions)
            assert vacuum == (sp.Rational(11, 36), sp.Rational(2, 9), sp.S.One/4,
                              sp.Rational(2, 9), sp.Rational(11, 36), 0)[k-1]
            assert (order*(vacuum + k*k*v.dot(v)/2)).is_integer
        assert all((k*(twists[1]-twists[0]).dot(s)-sp.Rational(k, 2)).is_integer
                   for s in weights)


def minimal_shell(seed):
    """Simple reflections preserve the class. R056 fixes the full count."""
    points = {tuple(seed): seed}
    todo = [seed]
    while todo:
        v = todo.pop()
        for i, t in enumerate(v*G):
            u = v-t*sp.eye(6)[i, :]
            if tuple(u) not in points:
                points[tuple(u)] = u
                todo.append(u)
    assert len(points) == 27
    assert all((u*G*u.T)[0] == sp.Rational(4, 3) for u in points.values())
    assert all(t.is_integer for u in points.values() for t in u-seed)
    return list(points.values())


def test_first_dressing():
    # For each left weight the signed permutation acts on a right 27.
    # Work with actual lattice phases, including the glue generator.
    for orientation in (1, -1):
        basis = sp.eye(12)
        basis[0, :] = W.row_join(orientation*W)
        inv = basis.inv()
        gram = basis*sp.diag(G, -G)*basis.T
        action = basis*sp.diag(sp.eye(6), TWIST)*inv
        cocycle = sp.Matrix(12, 12, lambda i, j, m=gram: m[i, j] if i > j else
                            m[i, i]/2 if i == j else 0)
        lower = lift_sign(action, cocycle)
        for sector in (1, -1):
            left = sp.Matrix.vstack(*minimal_shell(sector*W))
            right = sp.Matrix.vstack(*minimal_shell(orientation*sector*W))
            index = {tuple(right[i, :]): i for i in range(27)}
            image = [index[tuple((right*TWIST)[i, :])] for i in range(27)]
            unseen = set(range(27))
            lengths = []
            while unseen:
                start = min(unseen)
                j = start
                signs = sp.zeros(27, 1)
                length = 0
                while j in unseen:
                    unseen.remove(j)
                    rows = left.row_join(sp.ones(27, 1)*right[j, :])*inv
                    assert all(t.is_integer for t in rows)
                    signs += (rows*lower).multiply_elementwise(rows)*sp.ones(12, 1)
                    j = image[j]
                    length += 1
                assert j == start and signs % 2 == sp.zeros(27, 1)
                lengths.append(length)
            assert sorted(lengths) == [3, 6, 6, 6, 6]
            assert [sum(n for n in lengths if k % n == 0) for k in range(6)] == [27, 0, 0, 3, 0, 0]
            assert [sum(j*n % 6 == 0 for n in lengths) for j in range(6)] == [5, 4, 5, 4, 5, 4]
    # Two equal transverse parents, each with twelve units of central charge.
    assert sp.S.Half + sp.Rational(4, 3)/2 - sp.Rational(12, 24) == sp.Rational(2, 3)


def test_helicity_insertions():
    # z tracks twice helicity, t the sixth-root phase. Reduce modulo t^6-1.
    z, t = sp.symbols('z t')
    vectors = [sign*sp.eye(4).row(i) for i in range(4) for sign in (-1, 1)]
    # R054 uses d+H (odd minus count). Also test the opposite chirality.
    u = z+1/z
    for half, chirality in product((-3, 3), (-1, 1)):
        spinors = [sp.Matrix([s])/2 for s in product((-1, 1), repeat=4) if sp.prod(s) == chirality]
        angles = sp.Matrix([0, half, 1, 2])
        for mult, expected in [([1, 0, 0, 0, 0, 0], (u-2)*(u+1)),
                               ([5, 4, 5, 4, 5, 4], (u-2)*(5*u-8))]:
            signed = 0
            projected = []
            for sign, states in [(1, vectors), (-1, spinors)]:
                unsigned = 0
                for s in states:
                    phase = s.dot(angles)
                    assert phase.is_integer
                    unsigned += z**(2*s[0])*sum(n*t**((j+phase) % 6)
                                                 for j, n in enumerate(mult))
                projected.append(sp.expand(unsigned).coeff(t, 0))
                signed += sign*unsigned
            if sum(mult) == 1:
                assert projected == [z**2+z**-2, u]
            else:
                assert projected == [5*z**2+5*z**-2+26, 18*z+18/z]
            assert sp.expand(signed).coeff(t, 0).expand() == expected.expand()
            assert sp.expand(signed.subs(t, 1)-sum(mult)*(u-2)**2) == 0


def test_shift_representative():
    theta = sp.Matrix([[1, 2, 3, 2, 1, 2]])
    roots = sp.eye(6)[:5, :].col_join(theta)
    assert abs(roots.det()) == 2 and theta*G == sp.eye(6)[5, :]
    coxeter = sp.prod(sp.eye(6)-G*r.T*r for r in (roots.row(i) for i in range(6)))
    change = sp.Matrix([[1, 1, 2, 1, 1, 1], [0, 1, 1, 1, 0, 0],
                        [0, -1, -1, -1, -1, 0], [0, 1, 1, 1, 1, 1],
                        [0, -1, -1, 0, 0, -1], [0, 0, -1, -1, 0, -1]])
    assert change*G*change.T == G and all(t.is_integer for t in W*(change-sp.eye(6)))
    assert coxeter*change == change*TWIST
    # Embed A5 in six coordinates of sum zero and A1 along a length-squared-two axis.
    embed = (sp.eye(7)[:5, :]-sp.eye(7)[1:6, :]).col_join(sp.eye(7)[6, :])
    lattice = roots.inv()*embed
    assert lattice*sp.diag(1, 1, 1, 1, 1, 1, 2)*lattice.T == G
    assert all(t % 1 == sp.S.Half for t in lattice[5, :])
    # Phase multiset on the minimal 27 agrees with R061.
    shift = sp.Matrix([5, 3, 1, -1, -3, -5, 6])/12
    for sector in (1, -1):
        phases = [6*(v*lattice*shift)[0] % 6 for v in minimal_shell(sector*W)]
        assert [phases.count(i) for i in range(6)] == [5, 4, 5, 4, 5, 4]


def shifted_shell(k, half, spin, sector=0):
    # All coordinates scaled by 12. The last bosonic coordinate has metric 2.
    shift = (5, 3, 1, -1, -3, -5, 3, 0, half, 2, 4)
    metric = (1,)*6+(2,)+(1,)*4
    dual = tuple(a*b for a, b in zip(shift, metric, strict=True))
    assert sum(a*b for a, b in zip(dual, shift, strict=True)) == 144
    assert sum(shift[:6]) == 0 and all(t % 2 for t in shift[:7])
    assert sum(shift[7:]) % 4 == 0 and all(t % 2 == 0 for t in shift[7:])

    def options(t, offset):
        return [n for n in range(-12, 13) if (n-k*t-offset) % 12 == 0]

    fermions = [f for f in product(*(options(t, spin) for t in shift[7:]))
                if (sum(f)-k*sum(shift[7:])) % 24 == 12]
    for glue in (0, 6):
        offsets = (4, 4, -8, 4, 4, -8)  # 12 times W in the A5 coordinates
        pairs = zip(shift[:6], offsets, strict=True)
        for a in product(*(options(t, glue+sector*w) for t, w in pairs)):
            if sum(a):
                continue
            for b, f in product(options(shift[6], glue), fermions):
                v = a+(b, b)+f  # duplicate the A1 coordinate for Euclidean products
                if sum(t*t for t in v) != 144:
                    continue
                phase = sum(t*u for t, u in zip(a+(b,)+f, dual, strict=True))-72*k
                assert phase % 24 == 0 and (sector != 0 or k*phase % 144 == 0)
                yield v, (phase//24) % 6


def test_projected_zero_levels():
    for half in (-6, 6):
        shells = []
        for spin in (0, 6):
            raw = [list(shifted_shell(k, half, spin)) for k in range(6)]
            assert list(map(len, raw)) == [8, 2, 2, 4, 2, 2]
            kept = [[v for v, j in sector if j == 0] for sector in raw]
            assert list(map(len, kept)) == [2, 2, 1, 0, 1, 2]
            expected = [[-12, 12], [0, 0], [0], [], [0], [0, 0]]
            if spin:
                expected = [[-6, 6], [half, half], [-half], [], [half], [-half, -half]]
            assert [sorted(v[8] for v in sector) for sector in kept] == expected
            shells.append(sp.Matrix([v for sector in kept for v in sector])/12)
        vectors, spinors = shells
        for shell in shells:
            for row in (shell*shell.T).tolist():
                assert sorted(row) == [-1]+[0]*6+[1]
        assert all(abs(t) == sp.S.Half for t in vectors*spinors.T)


def test_mixed_shift_phases():
    # D4 Fourier matrix on O,V,S,C. V-C has S eigenvalue one.
    fourier = sp.Matrix([[1, 1, 1, 1], [1, 1, -1, -1],
                         [1, -1, 1, -1], [1, -1, -1, 1]])/2
    signed = sp.Matrix([0, 1, 0, -1])
    assert fourier*signed == signed
    # In units of 1/6, the midpoint contribution is 3*k*ell.
    seen = set()
    sizes = []
    for seed in product(range(6), repeat=2):
        if seed in seen:
            continue
        pending = [seed]
        orbit = set()
        while pending:
            k, ell = pending.pop()
            if (k, ell) in orbit:
                continue
            orbit.add((k, ell))
            pending.extend([(ell, -k % 6), (k, (ell+k) % 6)])
            for j in range(6):
                def phase(a, b, charge=j):
                    return b*(charge+3*a) % 6
                assert phase(k, ell+6) == phase(k, ell) == phase(k+6, ell, j-6)
                assert (phase(k, ell)+k*j+3*k*k) % 6 == phase(k, ell+k)
                assert (3*k*ell-6*k*ell) % 6 == (3*ell*(-k)) % 6
        assert not seen.intersection(orbit)
        seen.update(orbit)
        sizes.append(len(orbit))
    assert sorted(sizes) == [1, 3, 8, 24] and len(seen) == 36


def restored_frames():
    # R062 coordinates with the A1 coordinate duplicated.
    axes = sp.eye(12)
    theta = sp.Matrix([[1, 2, 3, 2, 1, 2]])
    embed = (axes[:5, :]-axes[1:6, :]).col_join(axes[6, :]+axes[7, :])
    old = sp.eye(6)[:5, :].col_join(theta).inv()*embed
    assert old*old.T == G
    roots = [axes[i, :]-axes[j, :] for i, j in product(range(6), repeat=2) if i != j]
    roots += [sign*embed[5, :] for sign in (-1, 1)]
    for half in (-6, 6):
        shift = sp.Matrix([[5, 3, 1, -1, -3, -5, 3, 3, 0, half, 2, 4]])/12
        assert old[0, :].dot(shift) == sp.Rational(1, 6)
        vectors = [v for k in range(6) for v, j in shifted_shell(k, half, 0) if not j]
        units = sp.Matrix([v for v in vectors if next(x for x in v if x) > 0])/12
        assert units*units.T == sp.eye(4) and units[0, :] == axes[8, :]
        # All potentially invariant Fourier terms in the rotated supercurrent.
        terms = [r+sign*axes[i, :] for r in roots for i, sign in product((9, 10, 11), (-1, 1))
                 if (r+sign*axes[i, :]).dot(shift).is_integer]
        assert len(terms) == 40
        residual = set()
        for term in terms:
            label = term*units.T
            assert label[0] == 0 and label.dot(label) == 1
            assert all(t.is_integer for t in label)
            residual.add(tuple(term-label*units))
        assert len(residual) == 40
        while True:
            rows = sp.Matrix(sorted(residual))
            gram = rows*rows.T
            size = len(residual)
            for i, j in product(range(size), repeat=2):
                if gram[i, j] == -1:
                    residual.add(tuple(rows.row(i)+rows.row(j)))
            if len(residual) == size:
                break
        assert len(residual) == 72
        positive = {r for r in residual if next(x for x in r if x) > 0}
        sums = {tuple(a+b for a, b in zip(u, v, strict=True))
                for u, v in product(positive, repeat=2)}
        simple = sp.Matrix(sorted(positive-sums))[[0, 4, 5, 1, 2, 3], :]
        assert simple*simple.T == G and simple*units.T == sp.zeros(6, 4)
        d4 = (units[:3, :]-units[1:, :]).col_join(units[2, :]+units[3, :])
        restored = d4.col_join(simple)
        assert (restored*restored.T).det() == 12
        # The projection kernel is generated by six times the first root and
        # the remaining generators corrected by multiples of the first.
        fermions = (axes[8:11, :]-axes[9:, :]).col_join(axes[10, :]+axes[11, :])
        original = old.col_join(fermions)
        assert (original*original.T).det() == 12
        kernel = original-6*(original*shift.T)*old[0, :]
        kernel[0, :] = 6*old[0, :]
        assert (kernel*kernel.T).det() == 12*36
        step = shift-3*old[0, :]
        inv = restored.T*(restored*restored.T).inv()
        generators = kernel.col_join(step)
        assert generators*inv*restored == generators
        assert all(t.is_integer for t in generators*inv)
        coords = step*kernel.T*(kernel*kernel.T).inv()
        assert sp.ilcm(*[t.q for t in coords]) == 6
        # Lift the old glue with a root correction. Its D4 class is trivial.
        glue = W*old+4*old[0, :]
        assert glue.dot(shift).is_integer
        translated = glue*inv
        assert translated*restored == glue
        assert all(t.is_integer for t in translated[:4])
        assert any(all(t.is_integer for t in translated[:, 4:]-sign*W) for sign in (-1, 1))
        # One vector coset and one spinor coset, both entirely in the D4 factor.
        for spin in (0, 6):
            shell = sp.Matrix([v for k in range(6) for v, j in shifted_shell(k, half, spin)
                               if not j])/12
            assert shell*simple.T == sp.zeros(8, 6)
            assert all(t.is_integer for t in (shell-sp.ones(8, 1)*shell.row(0))*inv)
        yield shift, old, embed, units, simple, terms


def test_restored_translation_lattice():
    assert len(list(restored_frames())) == 2


def rephase(delta, coords):
    """Quadratic primitive of the symmetric mod-two difference of sign forms."""
    assert all(t.is_integer for t in coords)
    exponent = sum(delta[i, i]*n*(n-1)/2 for i, n in enumerate(coords))
    exponent += sum(delta[i, j]*n*coords[j] for i, n in enumerate(coords) for j in range(i))
    return (-1)**int(exponent % 2)


def coordinates(basis):
    return basis.T*(basis*basis.T).inv()


def transported_currents(shift, old, embed, units, simple, terms):
    axes = sp.eye(12)
    root_sign = sp.Matrix(6, 6, lambda i, j: G[i, j] if i > j else int(i == j))
    product_sign = sp.diag(root_sign, sp.Matrix(4, 4, lambda i, j: 1 if i > j else 0))
    ambient = sp.Matrix(12, 12, lambda i, j: 1 if i > j else 0)
    initial = old.col_join(axes[8:, :])
    final = simple.col_join(units)
    fourier = embed.col_join(axes[8:, :])
    common = initial-6*(initial*shift.T)*old[0, :]
    common[0, :] = 6*old[0, :]
    assert (common*common.T).det() == 3*36
    initial_inv, final_inv = coordinates(initial), coordinates(final)
    restriction = fourier*initial_inv
    before, after = common*initial_inv, common*final_inv
    for inc in (restriction, before, after):
        assert all(t.is_integer for t in inc)
    first = fourier*ambient*fourier.T-restriction*product_sign*restriction.T
    second = before*product_sign*before.T-after*product_sign*after.T
    for delta in (first, second):
        assert (delta-delta.T) % 2 == sp.zeros(10)
    fourier_inv, common_inv = coordinates(fourier), coordinates(common)
    currents = {i: {} for i in (-3, -2, -1, 1, 2, 3)}
    for term in terms:
        # Fourier images of the A5 cyclic diagonals and A1 half-turn.
        if term[6]:
            coeff = sp.I*term[9]*term[6]/2
        else:
            i, j = list(term[:6]).index(1), list(term[:6]).index(-1)
            coeff = (1 if i < j else -1)/sp.sqrt(12 if term[9] else 6)
        coeff *= rephase(first, term*fourier_inv)*rephase(second, term*common_inv)
        row = term*final_inv
        assert row*final == term and all(t.is_integer for t in row)
        label = sum(i*n for i, n in enumerate(row[6:]))
        currents[label][tuple(row[:6])] = coeff
    return currents, root_sign


def current_poles(left, right, sign):
    double = 0
    cartan = sp.zeros(1, 6)
    poles = {}
    for (a, c), (b, d) in product(left.items(), right.items()):
        u, v = sp.Matrix([a]), sp.Matrix([b])
        pairing = (u*G*v.T)[0]
        if pairing >= 0:
            continue
        coeff = c*d*(-1)**int((u*sign*v.T)[0] % 2)
        if pairing == -2:
            double += coeff
            cartan += coeff*u
        else:
            root = tuple(u+v)
            poles[root] = poles.get(root, 0)+coeff
    return double, cartan, {root: value for root, value in poles.items() if value != 0}


def test_transported_current_poles():
    for frame in restored_frames():
        currents, sign = transported_currents(*frame)
        for i, current in currents.items():
            for root, coeff in current.items():
                assert currents[-i][tuple(-n for n in root)] == -sp.conjugate(coeff)
        for i, j in product(currents, repeat=2):
            double, cartan, poles = current_poles(currents[i], currents[j], sign)
            assert double == int(i == -j)
            assert cartan == sp.zeros(1, 6)
            assert not poles

        shift, old, _, units, simple, _ = frame
        original = old.col_join(sp.eye(12)[8:, :])
        inv = coordinates(original)
        # The sector is unique modulo six since the shift has exact order six.
        assert sp.ilcm(*[t.q for t in shift*inv]) == 6
        sectors = []
        for i, current in currents.items():
            sector = ((1, 2, 5)[abs(i)-1]*(1 if i < 0 else -1)) % 6
            sectors.append(sector)
            for root in current:
                residue = sp.Matrix([root])*simple-sector*shift
                assert all(t.is_integer for t in residue*inv)
        assert sorted(sectors) == [1, 1, 2, 4, 5, 5]
        assert units*simple.T == sp.zeros(4, 6)

        # Control: a relative sign error and its conjugate preserve the norm
        # but must spoil at least one of the mutual simple-pole cancellations.
        broken = currents[1].copy()
        broken[next(iter(broken))] *= -1
        conjugate = {tuple(-n for n in r): -sp.conjugate(c) for r, c in broken.items()}
        assert current_poles(broken, conjugate, sign)[0] == 1
        assert any(current_poles(broken, currents[i], sign)[2] for i in (2, -2, 3, -3))


def test_supercurrent_descent():
    for frame in restored_frames():
        currents, sign = transported_currents(*frame)
        # G = sum psi_i J_i. Only psi_{-j} contracts with psi_j.
        # The unit cocycle is strictly lower triangular in the unit axes.
        lower = sp.Matrix(4, 4, lambda i, j: 1 if i > j else 0)
        charges = {j: sp.sign(j)*sp.eye(4)[abs(j), :] for j in currents}
        descendants = {}
        for j, v in charges.items():
            residues = []
            for i, u in charges.items():
                power = u.dot(v)
                assert power >= -1
                if power == -1:
                    assert u+v == sp.zeros(1, 4) and (u*lower*v.T)[0] == 0
                    residues.append(currents[i])
            assert residues == [currents[-j]]
            descendants[j] = residues[0]
        metric = sp.Matrix([[current_poles(a, b, sign)[0] for a in descendants.values()]
                            for b in descendants.values()])
        assert metric*metric.T == sp.eye(6)
        assert sp.kronecker_product(sp.eye(6), metric).rank() == 36


def test_left_shift_screen():
    # Coordinates of the right glue generator in the shifted_shell convention.
    theta = sp.Matrix([[1, 2, 3, 2, 1, 2]])
    embed = (sp.eye(7)[:5, :]-sp.eye(7)[1:6, :]).col_join(sp.eye(7)[6, :])
    assert 12*W*sp.eye(6)[:5, :].col_join(theta).inv()*embed == sp.Matrix([[4, 4, -8, 4, 4, -8, 0]])
    gram = np.array(G, dtype=np.int64)
    shifts = np.array(list(product(range(6), repeat=6)), dtype=np.int64)
    norm = ((shifts@gram)*shifts).sum(axis=1)
    legal = norm % 12 == 0
    shifts, norm = shifts[legal], norm[legal]
    assert len(shifts) == 6804

    def orders(rows):
        return np.array([next(n for n in (1, 2, 3, 6) if not any(n*r % 6)) for r in rows])

    order, effective = orders(shifts), orders(shifts@gram)
    example = np.all(shifts == [0, 0, 1, 2, 3, 0], axis=1)
    assert example.sum() == 1 and norm[example][0] == 12 and effective[example][0] == 6
    glue = np.array(6*W, dtype=np.int64)
    # Index by spin lift, vector/spinor, spatial twist, glue class and insertion charge.
    shell = np.zeros((2, 2, 6, 3, 6), dtype=int)
    for i, half in enumerate((-6, 6)):
        for j, spin in enumerate((0, 6)):
            for k, c in product(range(6), range(3)):
                for v, phase in shifted_shell(k, half, spin, c):
                    if spin or v[8] == 0:
                        shell[i, j, k, c, phase] += 1
    counts = np.zeros((len(shifts), 6), dtype=int)
    for k in range(6):
        covered = np.zeros(len(shifts), dtype=int)
        for c in range(3):
            mask = np.all((k*shifts+c*glue) % 6 == 0, axis=1)
            covered += mask
            # P_L=-ka/6 contributes +k a²/72 to the midpoint phase.
            charge = (-k*(norm[mask]//12)) % 6
            counts[mask, k] = shell[0, 0, k, c, charge]
            for i, j, orientation in product(range(2), range(2), (-1, 1)):
                values = shell[i, j, k, orientation*c % 3, charge]
                assert np.array_equal(values, counts[mask, k]+2*j*int(k == 0))
        assert np.array_equal(covered, (k % effective == 0).astype(int))
    expected = {1: [0, 2, 1, 0, 1, 2], 2: [0, 0, 1, 0, 1, 0],
                3: [0]*6, 6: [0]*6}
    assert np.array_equal(counts, np.array([expected[n] for n in effective]))
    pairs, sizes = np.unique(np.column_stack((order, effective)), axis=0, return_counts=True)
    assert dict(zip(map(tuple, pairs), sizes, strict=True)) == {
        (1, 1): 1, (2, 2): 27, (3, 1): 2, (3, 3): 240, (6, 2): 54, (6, 6): 6480}


def weyl_orbit(seed, modulus=None):
    gram = np.array(G, dtype=np.int64)
    seen = {seed}
    queue = [seed]
    for row in queue:
        for i, t in enumerate(row@gram):
            other = list(row)
            other[i] -= t
            if modulus:
                other[i] %= modulus
            key = tuple(other)
            if key not in seen:
                seen.add(key)
                queue.append(key)
    return seen


def invariant_simple_roots(rep):
    roots = np.array(sorted(weyl_orbit((1, 0, 0, 0, 0, 0))))
    assert len(roots) == 72
    phases = roots@np.array(G, dtype=np.int64)@rep % 6
    positive = {tuple(r) for r in roots[phases == 0] if next(t for t in r if t) > 0}
    sums = {tuple(np.add(i, j)) for i, j in product(positive, repeat=2)}
    return np.array(sorted(positive-sums)), tuple(np.bincount(phases, minlength=6))


def test_shift_orbits():
    gram = np.array(G, dtype=np.int64)
    shifts = np.array(list(product(range(6), repeat=6)), dtype=np.int64)
    allowed = set(map(tuple, shifts[((shifts@gram)*shifts).sum(axis=1) % 12 == 0]))
    assert len(allowed) == 6804
    lookup = {}
    stats = {}
    types = {72: (1, 51840, 6, 3), 40: (27, 1920, 5, 4),
             18: (240, 216, 6, 27), 10: (2160, 24, 4, 12)}
    while allowed:
        rep = min(allowed)
        orbit = weyl_orbit(rep, 6)
        assert orbit <= allowed
        allowed -= orbit
        simple, phases = invariant_simple_roots(rep)
        form = sp.Matrix(simple@gram@simple.T)
        assert (len(orbit), 51840//len(orbit), form.rows, form.det()) == types[phases[0]]
        name = ''.join(map(str, rep))
        stats[name] = phases
        lookup.update(dict.fromkeys(orbit, name))
    assert len(lookup) == 6804 and len(stats) == 10
    center = np.array(6*W, dtype=np.int64)[0]
    inverse, translated = {}, {}
    for row, name in lookup.items():
        opposite = lookup[tuple(-np.array(row) % 6)]
        image = lookup[tuple((row+center) % 6)]
        assert inverse.setdefault(name, opposite) == opposite
        assert translated.setdefault(name, image) == image
        assert stats[name] == stats[image] == stats[opposite]
    assert {k: v for k, v in inverse.items() if k < v} == {
        '000123': '000213', '120120': '210210', '240240': '420420'}
    for cycle in [('000000', '240240', '420420'), ('000033', '210210', '120120'),
                  ('000123', '001230', '000213'), ('000240',)]:
        assert tuple(translated[s] for s in cycle) == cycle[1:]+cycle[:1]
    assert set(stats.values()) == {(72, 0, 0, 0, 0, 0), (40, 0, 0, 32, 0, 0),
                                   (18, 0, 27, 0, 27, 0), (10, 12, 15, 8, 15, 12)}


def test_order_three_weight_index():
    from collections import Counter

    rep = (0, 0, 0, 2, 4, 0)
    theta = sp.Matrix([[1, 2, 3, 2, 1, 2]])
    embed = (sp.eye(7)[:5, :]-sp.eye(7)[1:6, :]).col_join(sp.eye(7)[6, :])
    lattice = sp.eye(6)[:5, :].col_join(theta).inv()*embed
    simple, _ = invariant_simple_roots(rep)
    basis = sp.Matrix(simple[[0, 5, 1, 2, 3, 4]])*lattice
    metric = sp.diag(1, 1, 1, 1, 1, 1, 2)
    assert basis*metric*basis.T == sp.diag(*([sp.Matrix([[2, -1], [-1, 2]])]*3))
    shift = [int(x) for x in 2*sp.Matrix([rep])*lattice]
    center = [int(x) for x in 12*W*lattice]
    # First fundamental triplet weights in Dynkin coordinates.
    triplet = [(1, 0), (-1, 1), (0, -1)]
    expected = {}
    for signs in product((-1, 1), repeat=3):
        for weights in product(triplet, repeat=3):
            label = tuple(s*t for s, pair in zip(signs, weights, strict=True) for t in pair)
            expected[label] = -3*sp.prod(signs)
    for orientation, half in product((-1, 1), (-6, 6)):
        index = Counter()
        for k, c, glue in product(range(6), range(3), (0, 6)):
            helicity = Counter()
            for v, j in shifted_shell(k, half, 6, c*orientation):
                helicity[j] += v[8]//6
            # 12² times norm two is 288, so every component is at most 16.
            opts = [[n for n in range(-16, 17) if (n-k*t-c*r-glue) % 12 == 0]
                    for t, r in zip(shift, center, strict=True)]
            for a in product(*opts):
                if sum(a[:6]) or sum(n*n for n in a)+a[-1]**2 != 288:
                    continue
                phase = sum((2*n-k*t)*t for n, t in zip(a, shift, strict=True))
                phase += (2*a[-1]-k*shift[-1])*shift[-1]
                assert phase % 48 == 0
                label = tuple(sp.Matrix([a])*metric*basis.T/12)
                index[label] += helicity[phase//48 % 6]
        assert {r: n for r, n in index.items() if n} == {
            r: -half//6*n for r, n in expected.items()}
        # Restrict one triplet to the simple-root SU(2), keeping both other
        # factors resolved but forgetting the commuting charge in this one.
        for i in (1, 3, 5):
            restricted = Counter()
            for label, coefficient in index.items():
                restricted[label[:i]+label[i+1:]] += coefficient
            assert not any(restricted.values())
