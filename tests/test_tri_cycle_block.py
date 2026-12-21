"""Enhanced-point family weights and the four picture changes."""
import json
from collections import Counter
from itertools import combinations, permutations
from math import prod
from pathlib import Path

import sympy as sp

from strings4d.tri_cycle_block import ALPHA, channels, coefficients, zeros

DATA = Path(__file__).parent / "data"
LEGS = (51, 60, 105, 94, 90, 90, 80)


def load(name):
    return json.loads((DATA / f"tri_cycle_{name}.json").read_text())


def test_all_right_momenta():
    rows = load("enhanced")
    counts = Counter()
    for k, q, h, en, n, p in rows:
        counts[k, tuple(q), tuple(h), en] += n
        assert sum(x*x for x in p) == sum((a % 6)*(6-a % 6) for a in (k, 2*k, 3*k))
    assert counts == Counter({(k, tuple(q), tuple(h), en): n for k, q, h, en, n in load("full")})
    base = load("boost")
    for j, i in enumerate(LEGS):
        matches = [r for r in rows if r[:4] == base[i][:4]]
        assert all(r[4] == 1 for r in matches)
        assert len(matches) == len({tuple(r[5][4:]) for r in matches}) == base[i][4]
        assert {tuple(r[5][:4]) for r in matches} == {
            tuple(next(r for r in load("right") if r[:5] == base[i])[5])}
        sign = 1 if j < 3 else -1
        want = {tuple(sign*2*x for x in a) for a in ALPHA} if j < 6 else {(0, 0, 0)}
        assert {tuple(r[5][4:]) for r in matches} == want


def test_picture_charges_and_assignments():
    base = load("boost")
    p = [next(r for r in load("right") if r[:5] == base[i])[5] for i in LEGS]
    h = [base[i][2] for i in LEGS]
    pairs = list(channels())
    assert len({legs for legs, _ in pairs}) == len(pairs) == 54
    assert Counter(pair for _, pair in pairs) == {(0, 1): 18, (0, 2): 18, (1, 2): 18}
    assert [i for i in range(3) if (ALPHA[i][0]-ALPHA[i][2]) % 3 == 1] == [0, 1, 2]
    for legs, pair in pairs:
        right = [list(row) for row in p]
        for j, i in enumerate(legs):
            right[j] += [(2 if j < 3 else -2)*x for x in ALPHA[i]]
        right[6] += [0]*3
        currents = [[0, 0, 1, -1, 0, 0, 0], [0, 1, -1, 0, 0, 0, 0]]
        currents += [[0]*4 + [-x for x in ALPHA[i]] for i in pair]
        total = sp.ones(1, 7)*sp.Matrix(right) + 6*sp.ones(1, 4)*sp.Matrix(currents)
        assert total == sp.zeros(1, 7)
        for i, j in combinations(range(4), 2):
            assert sp.Matrix(currents[i]).dot(currents[j]) + int(i//2 == j//2) - 1 == -1
        for i, root in enumerate(currents):
            exponents = [3-h[j][i//2] + sum(x*y for x, y in zip(root, row, strict=True))
                         for j, row in enumerate(right)]
            assert set(exponents) == {0, 6}
            assert tuple(j for j, x in enumerate(exponents) if x) == zeros(legs, pair)[i]


def test_all_four_current_determinants():
    points = tuple(range(7))
    insertions = (7, 8, 9, 10)
    vandermonde = prod(b-a for a, b in combinations(insertions, 2))
    values = []
    for legs, pair in channels():
        groups = zeros(legs, pair)
        determinant = coefficients(groups, points).det()
        values.append(abs(determinant))
        # Sum over the 24 orders directly, with no polynomial determinant trick.
        total = 0
        for perm in permutations(range(4)):
            parity = sum(a > b for a, b in combinations(perm, 2))
            total += (-1)**parity * prod(insertions[i]-points[j]
                                       for i, k in enumerate(perm) for j in groups[k])
        assert total == vandermonde * determinant
    assert (len(values), min(values), max(values)) == (54, 180, 2736)


def test_cyclic_channel_span():
    """R2360. Conditional family support, with independent orbit coefficients."""
    support = {legs for legs, _ in channels()}
    reps = [legs for legs in support if legs[0] == 0]
    assert len(reps) == 18
    assert {tuple((x+i) % 3 for x in (q, u, c, h))+tuple(sorted(((v+i) % 3, (w+i) % 3)))
            for q, u, c, h, v, w in reps for i in range(3)} == support
    assert all((q+u+c-h-v-w) % 3 == 0 for q, u, c, h, v, w in support)
    # Each cyclic character just rescales the three columns by nonzero phases.
    source, higgs, vacuum = (1, 2, 3), (2, 3, 1), (3, 1, 2)
    for offset in range(3):
        rows = [[source[(c+i) % 3]*higgs[(h+i) % 3]*vacuum[(v+i) % 3]*vacuum[(w+i) % 3]
                 for i in range(3)] for _, u, c, h, v, w in reps if u == offset]
        assert sp.Matrix(rows).rank() == 3
    # Alignment of C and both V's along one label, for arbitrary Higgs.
    assert {(q, u, h) for q, u, c, h, v, w in support if c == v == w == 0} == {
        (1, 2, 0), (2, 1, 0)}


def test_common_axis_determinant():
    """R2361. Independent orbit coefficients, common clock basis as in R2360."""
    x, y, z, t = sp.symbols("x y z t")
    source, vacuum = (1, x, y), (1, z, t)
    higgs = sp.symbols("h:3")
    matrix = sp.zeros(3)
    for j, ((q, u, c, h, v, w), _) in enumerate(channels()):
        if q:
            continue
        # A nontrivial shift character multiplies each row i by omega**(b*i).
        # Their product is one, so this determinant works for all three.
        for i in range(3):
            matrix[i, (u+i) % 3] += (sp.Symbol(f"a{j}")*source[(c+i) % 3]*higgs[(h+i) % 3]
                                     *vacuum[(v+i) % 3]*vacuum[(w+i) % 3])
    for missing, pair in [({x: 0, z: 0}, [0, 2]), ({y: 0, t: 0}, [0, 1])]:
        assert matrix.subs(missing).extract(pair, pair) == sp.zeros(2)
    # Exact witness for the four possible quadratic terms and their independence.
    values = {a: int(a.name[1:])+1 for a in matrix.free_symbols if a.name.startswith("a")}
    values.update(zip(higgs, (1, 2, 3), strict=True))
    example = matrix.subs(values)
    origin = dict.fromkeys((x, y, z, t), 0)
    assert example.subs(origin).rank() == 2
    det = example.det().expand()
    cross = sp.Matrix([det.coeff(a).coeff(b).subs(origin)
                       for a in (x, z) for b in (y, t)]).reshape(2, 2)
    assert all(cross) and cross.det() != 0

    # Aligned Higgs: source deviations cost two powers, vacuum deviations one.
    aligned = matrix.subs(dict(zip(higgs, (1, 0, 0), strict=True)))
    def cost(entry):
        return min(2*(i+j)+k+d for i, j, k, d in sp.Poly(entry, x, y, z, t).monoms())

    assert min(sum(cost(aligned[i, j]) for i, j in enumerate(p))
               for p in permutations(range(3))) == 4
    aligned_det = sp.Poly(aligned.subs(values).det(), x, y, z, t)
    leading = {m for m, _ in aligned_det.terms() if 2*sum(m[:2])+sum(m[2:]) == 4}
    assert leading == {(1, 1, 0, 0), (1, 0, 0, 2), (0, 1, 2, 0), (0, 0, 2, 2)}


def test_axial_first_insertion():
    """R2365. Interior right factor only, with the locality signs of R2319."""
    roots = [sp.Matrix(r) for r in ALPHA]
    assert sum(roots, sp.zeros(3, 1)) == sp.zeros(3, 1)
    z, w, s = sp.symbols("z w s")
    first = sp.prod(z-j for j in (3, 4, 5))
    second = sp.prod(z-j for j in (0, 1, 2))
    for label in range(3):
        live = []
        for i, j in combinations(range(3), 2):
            assert roots[i]+roots[j] == -roots[3-i-j]
            assert all((-roots[k]).dot(-roots[3-i-j]) == -1 for k in (i, j))
            groups = zeros((label,)*6, (i, j))
            cols = [first*(z-w), second*(z-w)]
            for group in groups[2:]:
                cols.append((z-s)*sp.prod(z-k for k in range(6) if k not in group))
            if label not in (i, j):
                assert cols[2] == cols[3]
                continue
            live.append((i, j))
            assert set(cols[2:]) == {(z-s)*first, (z-s)*second}
            mat = sp.Matrix([[col.subs(z, p) for col in cols] for p in range(7, 11)])
            assert mat.det().subs({w: 11, s: 6}) != 0
        assert len(live) == 2


def test_axial_fourier_and_parity():
    """R2366–67. Shared Fourier frame and root cocycle before integration."""
    from itertools import product

    z = sp.Symbol("z")
    fourier = sp.Matrix(3, 3, lambda i, j: z**(i*j))
    dual = sp.Matrix(3, 3, lambda i, j: z**((-i*j) % 3))/3
    for k in (1, 2):
        current = dual*sp.diag(1, z**k, z**(2*k))*fourier
        shift = sp.Matrix(3, 3, lambda i, j, k=k: int((i-j) % 3 == k))
        assert all(sp.rem(sp.expand(v), z**2+z+1, z) == 0 for v in current-shift)

    # In simple root coordinates alpha_2 = -alpha_0-alpha_1.
    e = sp.Matrix([[1, 0], [-1, 1]])
    roots = [sp.Matrix(r) for r in ((1, 0), (0, 1), (-1, -1))]
    assert sp.Matrix(ALPHA)*sp.Matrix(ALPHA).T == sp.Matrix(
        3, 3, lambda i, j: roots[i].dot((e+e.T)*roots[j]))

    def sign(word):
        return (-1)**sum(roots[i].dot(e*roots[j]) for i, j in combinations(word, 2))

    for word in permutations(range(3)):
        for fixed in range(3):
            swap = tuple((2*fixed-i) % 3 for i in word)
            assert sign(word) == -sign(swap)
    # Any word reduces to three multiplicity parities after sorting.
    for counts in product(range(2), repeat=3):
        word = tuple(i for i, n in enumerate(counts) for _ in range(n))
        swap = tuple((-i) % 3 for i in word)
        assert sign(word)*sign(swap) == (-1)**sum(i*j for i, j in combinations(counts, 2))
    for i, j in product(range(3), repeat=2):
        assert sign((i, j, i, j)) == (-1 if i != j else 1)
        assert sign((i, j, j, i)) == 1


def axial_quadratic(positions, w, y, seventh=6, sixth=5):
    """Two positive roots. Strip the common fractional powers and Vandermonde."""
    from itertools import product

    def column(z, group):
        marks = (0, 1, 2, 3, 4, sixth, seventh)
        return prod(z-marks[j] for j in group)

    def external(z, i):
        # Relative to a positive insertion with label different from zero.
        return column(z, range(3))/column(z, range(3, 6)) if i == 0 else 1

    total = 0
    for p, q in combinations(range(4), 2):
        a, b = [positions[j] for j in range(4) if j not in (p, q)]
        c, d = positions[p], positions[q]
        first = column(a, (3, 4, 5))*column(b, (0, 1, 2))
        first -= column(b, (3, 4, 5))*column(a, (0, 1, 2))
        for i, j in product(range(3), repeat=2):
            groups = zeros((0,)*6, (i, j))
            base = (-1)**(p+q+1)*first*column(c, groups[2])*column(d, groups[3])
            if i == j:
                base *= (c-d)**3
            for k, l_idx in {(i, j), (j, i)}:
                term = base*external(w, k)*external(y, l_idx)
                term *= (w-y)**(2 if i == j else -1)
                for pos, index in ((c, i), (d, j)):
                    for point, label in ((w, k), (y, l_idx)):
                        term *= (pos-point)**(-2 if index == label else 1)
                total += -term if i != j and i == k else term
    return total


def test_axial_two_insertions():
    """R2367. Full relative sum at a separated witness."""
    positions = tuple(map(sp.Integer, range(7, 11)))
    w, y = sp.Integer(11), sp.Integer(12)
    total = axial_quadratic(positions, w, y)
    assert total == sp.Rational(172167052633, 49)
    assert total != 0 and total == axial_quadratic(positions, y, w)
    assert total == -axial_quadratic(positions[1::-1]+positions[2:], w, y)
    # Equal-chirality Cartan currents have no pole with one another.
    z = sp.Symbol("z")
    # Common denominator of degree 12, every term is O(z^-2).
    # Eleven regular samples reconstruct the numerator exactly.
    denominator = (z-y)*prod(z-i for i in range(3, 6))*prod((z-i)**2 for i in positions)
    samples = [(i, denominator.subs(z, i)*axial_quadratic(positions, i, y))
               for i in map(sp.Integer, range(13, 24))]
    reduced = sp.cancel(sp.interpolate(samples, z)/denominator)
    assert reduced.subs(z, w) == total
    assert reduced.subs(z, y).is_finite
    # Restore the common fractional factor (A/B)^(1/3) before testing
    # that the simple residues at picture positions vanish.
    log_derivative = sum(1/(z-i) for i in range(3, 6))/3-sum(1/(z-i) for i in range(3))/3
    for point in positions:
        regular = sp.cancel((z-point)**2*reduced)
        assert regular.subs(z, point).is_finite and regular.subs(z, point) != 0
        assert (regular.diff(z)+log_derivative*regular).subs(z, point) == 0


def axial_reduction(positions, seventh=6, sixth=5):
    """Expand the stripped two-variable form in four pole and two regular modes."""
    # Multiplication by the common denominators leaves degree <=10
    # per variable, so the grid certifies the rational identity.
    left = list(map(sp.Integer, range(13, 24)))
    right = list(map(sp.Integer, range(24, 35)))
    residues = [sp.Rational(-1 if i < 3 else 1, 3) for i in range(6)]

    marks = (0, 1, 2, 3, 4, sixth)

    def basis(z):
        poles = []
        for p in positions:
            slope = sum(r/(p-marks[i]) for i, r in enumerate(residues))
            poles.append(1/(z-p)**2-slope*(1/(z-p)-1/(z-sixth)))
        return poles+[1/(z-i)-1/(z-sixth) for i in (3, 4)]

    values = sp.Matrix([[axial_quadratic(positions, w, y, seventh, sixth) for y in right]
                        for w in left])
    a, b = [sp.Matrix([basis(z) for z in samples]) for samples in (left, right)]
    matrix = a[:6, :].inv()*values[:6, :6]*b[:6, :].inv().T
    assert matrix == matrix.T and a*matrix*b.T == values
    # Add the twisted derivative of 1/(z-p). Only six external
    # residues remain. Quotient by the derivative of a constant.
    project = sp.zeros(6, 6)
    for j, p in enumerate(positions):
        for i, r in enumerate(residues):
            project[i, j] = r/(marks[i]-p)
        project[5, j] -= sum(project[:, j])
    for i in (3, 4):
        project[i, i+1] = 1
        project[5, i+1] = -1
    quotient = project[:5, :]-sp.Matrix(residues[:5])*project[5, :]/residues[5]
    return matrix, quotient*matrix*quotient.T


def test_axial_contact_reduction():
    positions = tuple(map(sp.Integer, range(7, 11)))
    m, q = axial_reduction(positions)
    assert m.rank() == 5
    assert q.rank() == 3 and q[:3, :3].det() == -76321751040
    assert q*sp.ones(5, 1) == sp.zeros(5, 1)

    def vandermonde(points):
        return prod(b-a for a, b in combinations(points, 2))

    moved = tuple(map(sp.Integer, (-1, 7, 9, 12)))
    other, reduced = axial_reduction(moved)
    assert reduced/vandermonde(moved) == q/vandermonde(positions)
    for points, block in ((positions, m), (moved, other)):
        assert block[:4, :4].diagonal() == sp.zeros(1, 4)
        for i, j in combinations(range(4), 2):
            a, b = [v for k, v in enumerate(points) if k not in (i, j)]
            c, d = points[i], points[j]
            first = prod((a-k)*(b-k+3) for k in (3, 4, 5))
            first -= prod((b-k)*(a-k+3) for k in (3, 4, 5))
            pair = 9*(c-d)*(c-6)*(d-6)*prod((c-k)*(d-k) for k in range(3))
            assert block[i, j] == (-1)**(i+j+1)*first*pair


def test_axial_moving_seventh():
    """R2370. Quadratic dependence, moving kernel and exceptional rank drops."""
    positions = tuple(map(sp.Integer, range(7, 11)))
    samples = [axial_reduction(positions, i)[1]/12 for i in (-2, -1, 6)]
    assert all(m*sp.ones(5, 1) == sp.zeros(5, 1) for m in samples)
    a, b, c = [m[:4, :4] for m in samples]
    assert a.col_join(b).rank() == 4
    s = sp.Symbol("s")
    m = (a*(s+1)*(s-6)/8-b*(s+2)*(s-6)/7+c*(s+2)*(s+1)/56).applyfunc(sp.expand)
    kernel = sp.Matrix([58-26*s, 27*s-45, -s-15, s-5])
    assert (m*kernel).applyfunc(sp.expand) == sp.zeros(4, 1)
    exceptional = 15*s**4-150*s**3+399*s**2-120*s-400
    assert (m.adjugate()+155520*exceptional*kernel*kernel.T).applyfunc(sp.expand) == sp.zeros(4)
    assert sp.gcd(exceptional, exceptional.diff(s)) == 1
    assert sp.gcd(exceptional, m[:2, :2].det()) == 1
    assert all(exceptional.subs(s, i) != 0 for i in range(6))


def exceptional_curve(s, t):
    """R2371. Seventh mark s, sixth mark t, first five at 0 through 4."""
    return ((t**2-52*t+100)*s**4+(46*t**2+128*t-440)*s**3
            +(-215*t**2+260*t+484)*s**2+(168*t**2-624*t)*s+144*t**2)


def test_axial_two_moving_marks():
    """Interpolate after clearing the two moving residue denominators."""
    positions = tuple(map(sp.Integer, range(7, 11)))
    s, t = sp.symbols("s t")
    change = sp.eye(5)[1:, :]
    change[:, 0] = sp.Matrix([-1, -1, 1, 1])
    nodes = (5, 11, -3, -4)
    m = sp.zeros(4)
    for u in nodes:
        basis = sp.diag(1, 1, 3-u, 4-u)*change
        a, b, c = [basis*axial_reduction(positions, i, u)[1]*basis.T/12 for i in (-2, -1, 6)]
        sample = a*(s+1)*(s-6)/8-b*(s+2)*(s-6)/7+c*(s+2)*(s+1)/56
        m += sample*prod((t-j)/(u-j) for j in nodes if j != u)
    m = m.applyfunc(sp.expand)
    kernel = sp.Matrix([(7*s-12)*(t-1), -6*(t-2), 4-s, 3-s])
    assert (m*kernel).applyfunc(sp.expand) == sp.zeros(4, 1)
    # R2375. A plane containing two distinct kernel lines cannot be isotropic.
    tangent = kernel.diff(s)
    assert tangent[2] == -1 and kernel[2]-kernel[3] == 1
    assert sp.expand((tangent.T*m*tangent)[0]+288*t*(t-1)*(t-2)) == 0
    curve = exceptional_curve(s, t)
    factor = 1152*t*(t-1)*(t-2)*curve
    assert (m.adjugate()-factor*kernel*kernel.T).applyfunc(sp.expand) == sp.zeros(4)
    assert sp.expand(m[:2, :2].det()+4*curve) == 0
    # R2373. A rank-one point must annihilate both principal minors.
    minor = m[::2, ::2].det()
    other = m[::3, ::3].det()
    resultant = sp.resultant(curve, minor, t)
    support = (s*(s-1)*(s-2)*(s-3))**4*((5*s-11)*(7*s-12))**2
    assert sp.expand(resultant-110075314176*support) == 0
    for mark, collision in ((sp.Rational(11, 5), 0), (sp.Rational(12, 7), 1)):
        common = sp.gcd_list([p.subs(s, mark) for p in (curve, minor, other)])
        assert sp.Poly(common, t).monic().as_expr() == t-collision


def test_axial_exceptional_parametrization():
    """R2372. Branch points and rational chart of the exceptional locus."""
    s, t, u = sp.symbols("s t u")
    curve = exceptional_curve(s, t)
    cubic = 1025*t**3-7410*t**2+16908*t-10648
    assert sp.factor(sp.discriminant(curve, s)) == 764411904*(t*(t-1)*(t-2))**3*cubic
    scale = 48*s*(s-1)*(s-2)
    assert sp.expand(sp.discriminant(curve, t)-scale**2*(s-3)*(s-4)) == 0
    assert sp.Poly(curve, t).primitive()[0] == 1
    a, b, _ = sp.Poly(curve, t).all_coeffs()
    mark = (4-3*u**2)/(1-u**2)
    other = sp.cancel(((-b+scale*u*(s-3))/(2*a)).subs(s, mark))
    assert sp.cancel(curve.subs({s: mark, t: other})) == 0


def test_axial_left_character():
    """R2374. Same complex character before conjugating the right insertion."""
    from strings4d.niemeier_e6 import E6_CARTAN

    raw = load("lattice")
    g, a, b = [sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "action", "fixed")]
    coords = sp.Matrix(load("coords"))/6
    direction = sp.Matrix([[0, 0, 0, 0, 4, 9, 1, 3, -3, -3]])*b
    first = direction*coords[:, :6]*E6_CARTAN*coords[:, :6].T*g.inv()
    u = first-first*a
    z = sp.Symbol("z")
    current = u+z**2*u*a+z*u*a**2

    def vanishes(matrix):
        return all(sp.rem(sp.expand(v), z**2+z+1, z) == 0 for v in matrix)

    assert not vanishes(current) and vanishes(current*g*current.T)
    # R2390. Keep the two current probes fixed while turning the loop rows.
    functional = g*current.T
    right = sp.Matrix(raw["right"][1])/raw["right"][0]
    second = coords[:, 24:26]*sp.Matrix([[1, -1, 0], [0, 1, -1]])
    frame = right.row_join(second)
    proj = -frame*frame.T*g.inv()
    rot = a*(sp.eye(28)-proj)+proj
    assert vanishes(rot*functional-z**2*functional)
    assert vanishes(rot*functional*(rot*functional).T-z*functional*functional.T)
    for vertex in range(3):
        trace = sum(z**((1+vertex)*j) for j in range(3))
        assert sp.rem(trace, z**2+z+1, z) == (3 if vertex == 2 else 0)
    rows = load("boost")
    for j, index in enumerate(LEGS):
        sector = rows[index][0]
        momentum = sp.Matrix([rows[index][1]])*(b*g*b.T).inv()*b/6
        assert (momentum*g*momentum.T)[0] == (sp.Rational(2, 3) if j < 6 else 2)
        assert vanishes(current*g*momentum.T)
        residue = -1 if j < 3 else int(j < 6)
        assert sector % 3 == residue % 3
        assert vanishes(current*a**sector-z**(residue % 3)*current)
    # Orders in a local cube-root coordinate for F dz / A.
    assert [2+r-3*int(r == 1) for r in (-1, 1)] == [1, 0]
    # The worst radial exponent of the paired area density is above -1.
    for r in (-1, 1):
        left = sp.Rational(r, 3)-int(r == 1)
        right = sp.Rational(r, 3)-1
        assert 1+left+right > -1


def test_axial_circular_boundary():
    """R2376. Boundary powers and regular subspace in the R2371 coordinates."""
    for r in (-1, 1):
        exponent = sp.Rational(r, 3)
        assert 1+2*exponent-int(r == 1) > 0
    # z=p+radius*u. The leading 1/conjugate(z-p) times dz gives u^2 dtheta.
    radius, u = sp.symbols("radius u", nonzero=True)
    leading = radius*u/(radius/u)
    assert leading == u**2
    assert sp.residue(leading/u, u, 0) == 0
    # Residues at 3 and 4 of (1,z)/A, rescaled as in R2371.
    z, t = sp.symbols("z t")
    cubic = (z-3)*(z-4)*(z-t)
    rows = sp.Matrix([[(i-t)*i**j/cubic.diff(z).subs(z, i) for j in (0, 1)]
                      for i in (3, 4)])
    assert sp.cancel(rows.det()) == -1


def test_axial_seventh_fibre():
    """R2377. Equal transported charges, though the raw third block has opposite sign."""
    raw = load("lattice")
    g, a, b = [sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "action", "fixed")]
    coords = sp.Matrix(load("coords"))/6
    row = sp.Matrix([load("boost")[80][1]])*(b*g*b.T).inv()*b/6
    first = coords[:, :6]
    assert a*first == -coords[:, 12:18] and a**2*first == coords[:, 6:12]
    assert a**3*first == first and row*a == row
    charges = [row*a**j*first for j in range(3)]
    assert charges == [sp.Matrix([[-1]*5+[0]])/2]*3
    z = sp.Symbol("z")
    for character in (1, 2):
        weighted = sum((z**(j*character)*q for j, q in enumerate(charges)), sp.zeros(1, 6))
        assert all(sp.rem(v, z**2+z+1, z) == 0 for v in weighted)


def test_axial_period_projection():
    """R2378–79. Independence on three seventh-mark samples before Gram congruence."""
    from strings4d.tri_cycle_periods import determinant, period_projection

    iv, projection = period_projection()
    for i, row in enumerate(((-4, -3), (1, 1))):
        for j, exact in enumerate(row):
            assert exact in projection[i, j+2]
    positions = tuple(map(sp.Integer, range(7, 11)))
    change = sp.eye(5)[1:, :]
    change[:, 0] = sp.Matrix([-1, -1, 1, 1])
    basis = sp.diag(1, 1, -2, -1)*change
    samples = []
    for mark in (-2, -1, 6):
        rational = basis*axial_reduction(positions, mark)[1]*basis.T/12
        matrix = iv.matrix([[iv.mpf(int(c.p))/int(c.q) for c in row]
                            for row in rational.tolist()])
        m = projection*matrix*projection.T
        samples.append([m[0, 0], m[0, 1], m[1, 1]])
    value = determinant(samples)
    assert 938203705318 < value < 938203705320


def test_seventh_ward_factor():
    """R2380. The left seventh charge exhausts weight one in a single invariant U(1)."""
    raw = load("lattice")
    g, a, b = [sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "action", "fixed")]
    rows = load("boost")
    p = sp.Matrix([rows[j][1] for j in LEGS])*(b*g*b.T).inv()*b/6
    last = p[-1, :]
    assert rows[80][0] == 3 and rows[80][3] == 6 and last*a == last
    assert (a**3-sp.eye(28)).rank() == 4
    assert (a**3-sp.eye(28))*sp.Matrix(load("coords"))[:, :24] == sp.zeros(28, 24)
    charges = p*g*last.T
    assert charges == sp.Matrix([1, 1, -2, -4, -4, -4, 12])/6
    assert sum(charges) == 0 and charges[-1]**2/(2*charges[-1]) == 1
    assert last*g*(sp.eye(28)-a).T == sp.zeros(1, 28)


def test_seventh_integral_functional():
    """R2381. Scalar-picture right powers, locality and positive test polynomial."""
    rows, right = load("boost"), load("right")
    p = sp.Matrix([next(r[5] for r in right if r[:5] == rows[i]) for i in LEGS])/6
    h = sp.Matrix([rows[i][2] for i in LEGS])/6+sp.ones(7, 3)/2
    assert sum(h[-1, :]) == 1
    powers = p*p[-1, :].T+h*h[-1, :].T-sp.ones(7, 1)
    assert powers == sp.Matrix([-5, -5, -2, -4, -4, -4, 0])/6
    for i in (0, 1):
        assert p[i, :].dot(p[-1, :])+(h[i, :]-sp.ones(1, 3)/2).dot(h[-1, :])-sp.S.Half == powers[i]
    left = sp.Matrix([1, 1, -2, -4, -4, -4, 0])/6
    assert left-powers == sp.Matrix([1, 1, 0, 0, 0, 0, 0])
    assert min(2*powers) > -2 and sum(2*powers)+4 == -4
    z = sp.Symbol("z")
    assert prod((z-j)**int(k) for j, k in enumerate(left-powers)) == z*(z-1)


def test_integrated_seventh_matrix():
    """R2382–83. Plane moments and the fixed six-mark matrix in the eta basis."""
    from strings4d.tri_cycle_periods import area_gram, period_projection

    iv, projection = period_projection()
    gram = area_gram(iv, (2, 2, 2, 4, 4, 4), 1)
    plane = area_gram(iv, (5, 5, 2, 4, 4, 4), 2)
    for matrix in (gram, plane):
        for i, j in combinations(range(matrix.rows), 2):
            assert 0 in matrix[i, j]-matrix[j, i]
    moments = plane[2, :]-plane[1, :]
    for i, lower in enumerate((2139609278093135, 7980353348158311, 30493062140720802)):
        assert lower < 10**15*moments[0, i] < lower+1
    positions = tuple(map(sp.Integer, range(7, 11)))
    change = sp.eye(5)[1:, :]
    change[:, 0] = sp.Matrix([-1, -1, 1, 1])
    basis = sp.diag(1, 1, -2, -1)*change
    m0, m1, m2 = (moments[0, i] for i in range(3))
    weights = ((m2-5*m1-6*m0)/8, (-m2+4*m1+12*m0)/7, (m2+3*m1+2*m0)/56)
    integrated = iv.matrix(4)
    for mark, weight in zip((-2, -1, 6), weights, strict=True):
        rational = basis*axial_reduction(positions, mark)[1]*basis.T/12
        integrated += iv.matrix([[iv.mpf(int(c.p))/int(c.q) for c in row]
                                 for row in rational.tolist()])*weight
    pairing = gram*projection
    result = pairing*integrated*pairing.T
    assert 0 in result[0, 1]-result[1, 0]
    a, b, c = result[0, 0], result[0, 1], result[1, 1]
    for entry, lower in zip((a, b, c), (-145090215, -662992584, -2452025181), strict=True):
        assert lower < 1000*entry < lower+1
    assert -83794305173 < a*c-b**2 < -83794305172

    # A repeated left mode (z-r) eta_0 has exactly two null directions.
    def repeated(r):
        return a*r**2-2*b*r+c

    for j in (2574399, 6564640):
        assert repeated(iv.mpf(j)/10**6)*repeated(iv.mpf(j+1)/10**6) < 0


def test_six_mark_reflection():
    """R2384. Projective base stabilizer and Gram matrix of the opposite character."""
    from mpmath.ctx_iv import MPIntervalContext

    from strings4d.tri_cycle_periods import area_gram

    marks = tuple(range(6))
    actions = set()
    for images in permutations(marks, 3):
        equations = sp.Matrix([[i, 1, -i*j, -j] for i, j in enumerate(images)])
        a, b, c, d = equations.nullspace()[0]
        if all(c*i+d != 0 for i in marks):
            action = tuple((a*i+b)/(c*i+d) for i in marks)
            if set(action) == set(marks):
                actions.add(action)
    assert actions == {marks, marks[::-1]}
    sectors = [load("boost")[j][0] for j in LEGS[:6]]
    assert all((i+j) % 3 == 0 for i, j in zip(sectors, sectors[::-1], strict=True))
    assert sorted(sectors) != sorted((-i) % 6 for i in sectors)
    iv = MPIntervalContext()
    iv.dps = 44
    change = iv.matrix([[1, 0], [5, -1]])
    gram = area_gram(iv, (2, 2, 2, 4, 4, 4), 1)
    dual = area_gram(iv, (4, 4, 4, 2, 2, 2), 1)
    assert all(0 in entry for entry in dual-change*gram*change.T)
