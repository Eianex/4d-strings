"""R2330. Integral lifts, no choice of vertex cocycles."""
import json
from pathlib import Path

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

from strings4d.niemeier_e6 import E6_CARTAN, LEFT_FORM


def load(name):
    return json.loads((Path(__file__).parent / "data" / f"tri_cycle_{name}.json").read_text())


def reflect(g, m, root):
    inverse = g.inv()
    exchange = sp.eye(28)
    for start in (0, 6, 12):
        pairing = m[:, start:start+6]*E6_CARTAN*root.T
        exchange *= sp.eye(28)-pairing*pairing.T*inverse
    return exchange


def half_turn(triple, rot, exchange):
    # With product (x,r)(y,r) = (x+y*r,r^2), the positive exchange
    # sends (x,y) to (y, y+(x-y)*r^-1), here r=rot^2.
    x, y, z = triple
    return (z*exchange, (z+(y-z)*rot)*exchange,
            (z+(y-z)*rot+(x-y)*rot**2)*exchange)


def test_marked_cover():
    w = sp.Symbol("w")
    t = (2+w)/3
    # The affine lifts have translations 1, 0, -w in product order.
    for relation in (1-w**3, (1-w)*t-1, -w*t-(1-t)):
        assert sp.rem(relation, w**2+w+1, w) == 0


def test_cycle_lifts():
    raw = load("lattice")
    g, a, b, h, r = (sp.Matrix(raw[k][1])/raw[k][0]
                     for k in ("gram", "action", "fixed", "shift", "right"))
    m = sp.Matrix(load("coords"))/6
    second = m[:, 24:26]*sp.Matrix([[1, -1, 0], [0, 1, -1]])
    assert r == m[:, 26:]*sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0],
                                    [0, 0, 1, -1], [0, 0, 1, 1]])
    assert m[:, :24]*LEFT_FORM*m[:, :24].T-r*r.T-second*second.T == g
    right = r.row_join(second)
    proj = -right*right.T*g.inv()
    rot = a*(sp.eye(28)-proj)+proj
    assert rot**3 == sp.eye(28) and all(t.is_Integer for t in rot)
    assert rot*m[:, :6] == -m[:, 12:18] and rot*m[:, 6:12] == m[:, :6]
    assert rot*m[:, 12:18] == -m[:, 6:12]
    classes = 3*m[:, [0, 6, 12]]
    assert all(t.is_Integer for t in classes)
    assert (classes[:, 0]+classes[:, 1]-classes[:, 2]) % 3 == sp.zeros(28, 1)
    fourth = classes[:, 1]-classes[:, 0]
    f = (g*b.T).row_join(right)*6
    assert rot*f == f
    d, u, v = smith_normal_decomp(f, domain=sp.ZZ)
    assert d.rank() == 16
    kernel = u[16:, :]
    assert kernel*f == sp.zeros(12, 17)
    assert (kernel*fourth) % 3 == sp.zeros(12, 1)
    # R2334. At the enhanced point every moving lift is a rotation difference.
    image = sp.Matrix((sp.eye(28)-rot).T.tolist())
    assert hermite_normal_form(image) == hermite_normal_form(sp.Matrix(kernel.T.tolist()))
    for turn in (rot, rot**2):
        numerator = 2*sp.eye(28)+turn
        assert kernel*numerator*(sp.eye(28)-turn) == 3*kernel
        assert (kernel*numerator*g*kernel.T) % 3 == sp.zeros(12)
    # First-sheet Dynkin labels generate the entire integral weight lattice.
    weights = m[:, :6]*E6_CARTAN
    assert all(t.is_Integer for t in weights)
    assert hermite_normal_form(sp.Matrix((kernel*weights).T.tolist())) == sp.eye(6)
    assert kernel+(-kernel*rot)*rot**2 == sp.zeros(12, 28)
    shift = (h*g*b.T*6).row_join(sp.Matrix([[0, 1, 2, 3, 2, 0, -2]]))
    base, enhanced = load("boost"), load("enhanced")

    def lifts(index):
        for row in sorted(enhanced):
            if row[:4] != base[index][:4]:
                continue
            target = sp.Matrix([row[1]+row[-1]])-row[0]*shift
            w = target*v
            y = sp.Matrix([[w[i]/d[i, i] for i in range(16)]]).row_join(sp.zeros(1, 12))*u
            assert y*f == target and all(t.is_Integer for t in y)
            yield y

    exchange = reflect(g, m, sp.Matrix([[0, 0, 0, 0, -1, -1]]))
    assert exchange*rot == rot*exchange
    # R2335. In oriented sheet coordinates the two momentum labels have
    # index three in the product of the two weight lattices.
    pair = (kernel*weights).row_join(kernel*rot*weights)
    assert abs(pair.det()) == 3
    assert (kernel*(sp.eye(28)-rot)*classes[:, 0]) % 3 == sp.zeros(12, 1)
    beta = sp.Matrix([0, 0, 0, 0, -1, -1])
    difference = kernel*(sp.eye(28)-rot)*weights*beta
    # First momentum zero, second momentum the fifth simple root.
    witness = sp.zeros(1, 6).row_join(E6_CARTAN[4, :])*pair.inv()
    assert all(t.is_Integer for t in witness)
    assert witness*kernel*weights == sp.zeros(1, 6)
    assert (witness*difference)[0] % 3 == 1
    assert kernel*proj == sp.zeros(12, 28) and kernel*g*h.T == sp.zeros(12, 1)
    def phase(momentum):
        return momentum*(sp.eye(28)-rot)*weights*beta % 3

    assert phase(kernel*rot) == phase(kernel)
    assert phase(-kernel*exchange) == phase(kernel)
    for t, s in ((kernel, sp.zeros(12, 28)), (sp.zeros(12, 28), kernel)):
        legs = t, s-t*rot, -s*rot
        assert legs[0]-legs[1] == (legs[0]-legs[2])*(sp.eye(28)+rot)
        turned = half_turn(legs, rot, exchange)
        assert turned[0]-turned[2] == -(legs[0]-legs[2])*exchange
        assert half_turn(tuple(leg*rot for leg in legs), rot, exchange) == tuple(
            leg*rot for leg in turned)
    # R2336. Mark the first cycle by x/y and the second by its deck image.
    cycle = kernel*(sp.eye(28)+rot)
    period_a = cycle*weights
    period_b = cycle*rot**2*weights
    assert period_b == -kernel*rot*weights
    assert (2*period_a+period_b)*beta+difference == 3*kernel*weights*beta

    # Moving the last insertion by one period sees the shifted charge.
    charge = 3*(sp.Matrix([base[105][1]])/6*(b*g*b.T).inv()*b*m)[:, :6]
    assert base[105][0] == 5
    assert 6*charge == sp.Matrix([[1, -3, -1, -3, 1, 2]])
    assert all(x.is_Integer for x in charge-15*(h*m)[:, :6])
    correction = period_a*charge.T
    assert all(x.is_Integer for x in 6*correction)
    assert all(x.is_Integer for x in 2*charge*E6_CARTAN)
    for desired, fraction in ((sp.eye(6)[0, :], sp.Rational(1, 6)),
                              (E6_CARTAN[0, :], sp.Rational(1, 2))):
        witness = (2*desired).row_join(-desired)*pair.inv()
        assert all(x.is_Integer for x in witness)
        assert witness*period_a == witness*period_b == desired
        assert (witness*correction)[0] % 1 == fraction
    # R2342. Three sign characters on oriented sheets, before projection.
    spectator = sp.Matrix([1, 1, 1, 1, 1, 0])
    first_sign = weights*spectator
    signs = first_sign.row_join(rot*first_sign).row_join(rot**2*first_sign)
    assert all(v.is_Integer for v in signs)
    assert exchange*signs == signs
    assert kernel*signs*sp.ones(3, 1) == sp.zeros(12, 1)
    pairs = sp.Matrix((kernel*signs[:, :2]).tolist())
    # All four parity pairs occur, even at fixed external labels.
    assert hermite_normal_form(pairs.T.row_join(2*sp.eye(2))) == sp.eye(2)
    # Cubing the sixth-root phase isolates its sign on arbitrary weights.
    assert (6*weights*charge.T-first_sign) % 2 == sp.zeros(28, 1)
    assert (cycle*signs[:, 0]-kernel*signs[:, 2]) % 2 == sp.zeros(12, 1)

    # Convert the sheet functionals to lattice rows using the full metric.
    roots = signs.T*g.inv()
    assert all(v.is_Integer for v in roots)
    assert roots*g*roots.T == 2*sp.eye(3)
    diffs = sp.Matrix([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])*roots
    assert diffs*f == sp.zeros(3, 17)
    assert diffs[0, :]*weights == sp.zeros(1, 6)
    assert diffs.T*sp.ones(3, 1) == sp.zeros(28, 1)
    assert diffs*signs % 2 == sp.zeros(3)
    assert diffs*exchange == diffs
    assert diffs*rot == diffs[[2, 0, 1], :]
    assert diffs*g*diffs.T == 6*sp.eye(3)-2*sp.ones(3)
    assert (kernel*signs-kernel*g*diffs.T) % 2 == sp.zeros(12, 3)
    assert all(any(v % 2 for v in row) for row in diffs.tolist())
    check_integral_gluing(kernel, g, f, roots, signs, diffs)
    toral = h-shift[:, 10:]*right.T*g.inv()/6
    assert toral*f == shift and toral*rot == toral
    check_six_glue(lifts, rot, kernel, f, shift, fourth, pair, weights, g, toral)
    neutral, = lifts(49)
    assert (neutral*fourth)[0] % 3 == 0
    triples = list(zip(*(lifts(j) for j in (101, 61, 105)), strict=True))
    assert len(triples) == 3
    check_fixed_companions(triples, neutral, weights, rot, g, h, spectator, beta)
    for i, triple in enumerate(triples):
        assert [(y*fourth)[0] % 3 for y in triple] == [(-i) % 3]*3
        rows = sp.Matrix.vstack(*triple)
        for turn, sign in ((rot, 1), (rot**2, -1)):
            pairing = (2*sp.eye(28)+turn)*g*rows.T
            chars = kernel*pairing
            assert (chars*sp.ones(3, 1)) % 3 == sp.zeros(12, 1)
            assert (kernel*rot*pairing-chars) % 3 == sp.zeros(12, 3)
            for j in (0, 1):
                assert (chars[:, j]-chars[:, j+1]-sign*difference) % 3 == sp.zeros(12, 1)
            # Independent closure changes (t,-tR,0), (0,s,-sR).
            assert (chars[:, 0]-kernel*rot*pairing[:, 1]-sign*difference) % 3 == sp.zeros(12, 1)
            assert (chars[:, 1]-kernel*rot*pairing[:, 2]-sign*difference) % 3 == sp.zeros(12, 1)
        first, middle, last = triple
        # The compensator includes the picture root, the current and twelve shifts.
        total = first+middle*rot**2+last*rot+neutral
        fixed = total*(sp.eye(28)+rot+rot**2)/3
        assert all(t.is_Integer for t in fixed)
        family = [[-6, 0, 6], [0, 6, -6], [6, -6, 0]][i]
        assert fixed*f+12*shift == sp.Matrix([[0]*10+[0, 0, -6, 6]+family])
        correction = fixed-total
        assert correction*f == sp.zeros(1, 17)
        assert first+correction+middle*rot**2+last*rot+neutral == fixed
        # The neutral lift need not itself be fixed. Absorb its moving part.
        neutral_fixed = neutral*(sp.eye(28)+rot+rot**2)/3
        assert all(t.is_Integer for t in neutral_fixed)
        x = first+correction+neutral-neutral_fixed
        assert x*f == first*f
        closed = (x, middle, last)
        # On the affine fibre the relative character is constant for each
        # operation, but the origin itself can pick up a phase.
        turned = half_turn(closed, rot, exchange)
        cycle = x-last
        assert turned[0]-turned[2] == -cycle*exchange
        assert cycle*(sp.eye(28)+rot+rot**2)*m[:, :6] == beta.T
        assert cycle*signs*sp.ones(3, 1) == sp.zeros(1, 1)
        assert ((turned[0]-turned[2]-cycle)*signs) % 2 == sp.zeros(1, 3)
        assert (cycle*signs-cycle*g*diffs.T) % 2 == sp.zeros(1, 3)
        for index, move in enumerate((turned[0]-turned[2]-cycle, cycle*rot-cycle)):
            assert move*f == sp.zeros(1, 17)
            assert phase(move)[0] == index
        total = fixed-neutral_fixed
        assert total*rot == total*exchange == total
        # Two free kernel variations span the whole fibre of closed triples.
        zero = sp.zeros(12, 28)
        for changes in [(zero, zero, zero), (kernel, -kernel*rot, zero),
                        (zero, kernel, -kernel*rot)]:
            reps = sp.ones(12, 1)
            legs = tuple(reps*row+delta for row, delta in zip(closed, changes, strict=True))
            transformed = half_turn(legs, rot, exchange)
            assert half_turn(transformed, rot, exchange) == legs
            u0, u1, u2 = transformed
            assert u0+u1*rot**2+u2*rot == reps*total
            for before, after in zip(legs, transformed, strict=True):
                assert before*f == after*f
            assert ((u0-u2+legs[0]-legs[2])*classes) % 3 == sp.zeros(12, 3)


def test_quadratic_glue_phases():
    # R2329 current weights (1, omega^2, omega^2).
    zeros = []
    for quadratic in range(3):
        for linear in range(3):
            powers = [(quadratic*k*k+linear*k+offset) % 3
                      for k, offset in enumerate((0, 2, 2))]
            if sorted(powers) == [0, 1, 2]:
                zeros.append((quadratic, linear))
    assert zeros == [(1, 1), (1, 2)]


def test_enhanced_exchange():
    """R2332. Exchange the weights, keeping the three sheet classes fixed."""
    raw, rows = load("lattice"), load("boost")
    g, a, b, h, r = (sp.Matrix(raw[k][1])/raw[k][0]
                     for k in ("gram", "action", "fixed", "shift", "right"))
    m = sp.Matrix(load("coords"))/6
    dual = (b*g*b.T).inv()*b
    p, q, other, neutral = [sp.Matrix([rows[j][1]])*dual/6 for j in (101, 105, 61, 49)]
    root = 3*((p-q)*m)[:, :6]
    assert root == sp.Matrix([[0, 0, 0, 0, -1, -1]])
    assert root*E6_CARTAN*root.T == sp.Matrix([[2]])
    exchange = reflect(g, m, root)
    assert all(t.is_Integer for t in exchange)
    assert exchange**2 == sp.eye(28) and exchange*g*exchange.T == g
    assert exchange*a == a*exchange and h*exchange == h
    assert exchange*r == r and exchange*m[:, 18:] == m[:, 18:]
    assert p*exchange == q and q*exchange == p
    assert other*exchange == other and neutral*exchange == neutral
    assert all(t.is_Integer for t in (exchange-sp.eye(28))*m[:, :18])
    direction = sp.Matrix([[0, 0, 0, 0, 4, 9, 1, 3, -3, -3]])*b
    odd = (direction-direction*exchange)/2
    even = direction-odd
    assert odd == -sp.Rational(9, 2)*(p-q)
    assert odd*g*even.T == sp.zeros(1)
    assert [(t*g*t.T)[0]/3 for t in (direction, odd, even)] == [
        38, sp.Rational(9, 2), sp.Rational(67, 2)]


def test_commuting_sign_extension():
    from strings4d.tri_cycle_transport import sign_lifts

    raw = load("lattice")
    g, a, r = (sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "action", "right"))
    m = sp.Matrix(load("coords"))/6
    second = m[:, 24:26]*sp.Matrix([[1, -1, 0], [0, 1, -1]])
    right = r.row_join(second)
    proj = -right*right.T*g.inv()
    rot = a*(sp.eye(28)-proj)+proj
    w = reflect(g, m, sp.Matrix([[0, 0, 0, 0, -1, -1]]))
    assert w*rot == rot*w and rot**3 == w**2 == sp.eye(28)
    e, q = sign_lifts(g, rot, w)
    assert (e+e.T-g) % 2 == sp.zeros(28)
    assert (e.diagonal()-g.diagonal()/2) % 2 == sp.zeros(1, 28)
    assert (rot*e*rot.T-e) % 2 == sp.zeros(28)
    assert (q+q.T-w*e*w.T+e) % 2 == sp.zeros(28)
    # Zero as quadratic functions on all integer rows, not just basis vectors.
    for delta in (rot*q*rot.T-q, w*q*w.T+q):
        assert (delta+delta.T) % 2 == sp.zeros(28)
        assert delta.diagonal() % 2 == sp.zeros(1, 28)


def test_period_sign_dual():
    """R2337. Discriminant of the sign kernel and its Fourier support."""
    raw = load("lattice")
    g, b, h = (sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "fixed", "shift"))
    m = sp.Matrix(load("coords"))/6
    row = sp.Matrix([load("boost")[105][1]])/6
    charge = 3*(row*(b*g*b.T).inv()*b*m)[:, :6]
    shift = 3*(h*m)[:, :6]
    form = E6_CARTAN
    parity = 2*charge*form
    basis = sp.eye(6)
    basis[0, 0] = 2
    for j in range(1, 6):
        basis[j, 0] = parity[j] % 2
    assert parity[0] == 1 and basis.det() == 2
    assert basis*parity.T % 2 == sp.zeros(6, 1)
    assert (basis*form*basis.T).det() == 12
    assert (charge*form*charge.T)[0] == sp.Rational(5, 6)

    def inside(x):
        return all(v.is_Integer for v in x*basis.inv())

    root = sp.eye(6)[0, :]
    assert inside(6*charge) and inside(2*root)
    assert inside(5*shift-charge) and inside(shift+charge)
    assert inside(sp.Matrix([[0, 0, 0, 0, -1, -1]]))
    reps = [j*charge+i*root for j in range(6) for i in range(2)]
    for index, x in enumerate(reps):
        j, i = divmod(index, 2)
        assert not any(inside(x-y) for y in reps[:index])
        assert all(v.is_Integer for v in x*form*basis.T)
        assert all(v.is_Integer for v in x*form) == (j % 2 == 0)
        # T exponent in twelfths, negative S exponent in sixths.
        assert (6*x*form*x.T)[0] % 12 == (5*j*j+6*i*j) % 12
        for other, y in enumerate(reps):
            k, bit = divmod(other, 2)
            assert (6*x*form*y.T)[0] % 6 == (5*j*k+3*(i*k+j*bit)) % 6


def test_complementary_sign_action():
    """R2342. Half-difference classes 1, 2, 3 add by XOR and pair off-diagonally."""
    identity = sp.eye(4)
    turn = identity[:, [0, 3, 1, 2]]
    assert turn**3 == identity

    def shift(a):
        return identity[:, [a ^ b for b in range(4)]]

    def clock(a):
        return sp.diag(*(1 if b in (0, a) else -1 for b in range(4)))

    for a in (1, 2, 3):
        image = {1: 3, 2: 1, 3: 2}[a]
        assert turn*shift(a) == shift(image)*turn
        assert turn*clock(a) == clock(image)*turn
        for b in (1, 2, 3):
            sign = 1 if a == b else -1
            assert clock(a)*shift(b) == sign*shift(b)*clock(a)
            # Compare both orders on the product basis in sixths of a turn.
            if a != b:
                for j in range(6):
                    for k in range(4):
                        before = 5*j + 3*int(clock(a)[k, k] == -1)
                        after = 5*((j+1) % 6) + 3*int(clock(a)[k ^ b, k ^ b] == -1)
                        assert (after-before) % 6 == 2


def check_integral_gluing(kernel, g, f, roots, signs, diffs):
    """R2343. Recover the full binary part and the residual ternary class."""
    gram = kernel*g*kernel.T
    assert gram.det() == 3**6
    assert gram.diagonal() % 2 == sp.zeros(1, 12)
    # Choose representatives dual to the first two complementary signs.
    parity = kernel*signs[:, :2] % 2
    reps = sp.Matrix.vstack(*(kernel[parity.tolist().index(row), :]
                              for row in ([1, 0], [0, 1])))
    refined = kernel-parity*reps
    refined = refined.col_join(2*reps)
    refined = hermite_normal_form(sp.Matrix(refined.T.tolist())).T
    assert refined*signs % 2 == sp.zeros(12, 3)
    assert (refined*g*refined.T).det() == 16*gram.det()
    basis = reps.col_join(diffs[:2, :]/2)
    assert all(v.is_Integer for v in basis*g*refined.T)
    half = sp.Matrix([[0, 1], [1, 0]])
    pairing = sp.zeros(2).row_join(sp.eye(2)).col_join(sp.eye(2).row_join(half))
    assert 2*basis*g*basis.T % 2 == pairing
    assert pairing.det() % 2 == 1

    # Project each half-root off the fixed diagonal before adding its complement.
    moving = (sp.eye(3)-sp.ones(3)/3)*roots/2
    assert moving*f == sp.zeros(3, 17)
    joint = moving+diffs/2
    assert joint == -2*moving[[2, 0, 1], :]
    assert all(v.is_Integer for v in kernel*g*joint.T)
    assert all(v.is_Integer for v in 3*joint)
    assert (3*joint*signs) % 2 == sp.zeros(3)
    assert (roots+diffs)*f == roots*f != sp.zeros(3, 17)
    assert all(any(not v.is_Integer for v in row) for row in joint.tolist())
    assert all(v.is_Integer for v in joint-joint[[1, 2, 0], :])
    assert (joint*g*joint.T) % 1 == sp.ones(3)/3
    for i in range(3):
        for j in range(3):
            candidate = moving[i, :]+diffs[j, :]/2
            assert all(v.is_Integer for v in kernel*g*candidate.T) == (i == j)
            assert not all(v.is_Integer for v in candidate)


def test_integral_gluing_stabilizer():
    """Translation and phase stabilizer of the uniform sum over the four glue classes."""
    from itertools import product

    # Labels (u,v) use two bits each, with u integral and v a half-difference.
    glue = {(u, 0) for u in range(4)}
    stabilizer = set()
    def phase(u, v, c, d):
        cross = (u & d).bit_count() + (v & c).bit_count()
        swapped = ((d & 1) << 1) | (d >> 1)
        return (-1)**(cross+(v & swapped).bit_count())

    for a, b, c, d in product(range(4), repeat=4):
        image = {(u ^ a, v ^ b): phase(u, v, c, d) for u, v in glue}
        if image == dict.fromkeys(glue, 1):
            stabilizer.add((a, b, c, d))
    assert stabilizer == {(a, 0, c, 0) for a, c in product(range(4), repeat=2)}


def check_fixed_companions(triples, neutral, weights, rot, g, h, spectator, beta):
    """R2344. Compare fixed projections modulo integral rows before identifying labels."""
    from itertools import product
    from math import isqrt

    trace = sp.eye(28)+rot+rot**2
    legs = sp.Matrix.vstack(*(leg for triple in triples for leg in triple), neutral)
    single = weights.T*g.inv()
    assert all(t.is_Integer for t in single)
    diagonal = single*trace
    total = spectator.T*diagonal
    assert total*rot == total
    assert (total*g*total.T)[0] == 6
    assert legs*g*total.T == sp.zeros(10, 1)
    assert h*g*total.T == sp.zeros(1, 1)
    assert h*trace == 3*h

    def label(row):
        return tuple(int(t) % 3 for t in row)

    projected = legs*trace
    generators = projected[[0, 1, 3], :]
    span = {label(sp.Matrix([a])*generators) for a in product(range(3), repeat=3)}
    assert len(span) == 27 and all(label(row) in span for row in projected.tolist())
    assert label(-total) not in span

    # Cauchy-Schwarz in the root metric bounds each coordinate at norm squared <= 6.
    bounds = [isqrt(int(6*x)) for x in E6_CARTAN.inv().diagonal()]
    ranges = [range(-u+(u+int(t)) % 2, u+1, 2)
              for u, t in zip(bounds, spectator, strict=True)]
    matches = []
    for coords in product(*ranges):
        v = sp.Matrix(coords)
        if (v.T*E6_CARTAN*beta)[0] or (v.T*E6_CARTAN*v)[0] > 6:
            continue
        if label(-v.T*diagonal) in span:
            matches.append(v)
    candidate = sp.Matrix([1, 3, 3, 5, 3, 2])
    assert matches == [-candidate, candidate]
    assert (candidate.T*E6_CARTAN*candidate)[0] == 6
    fixed = candidate.T*diagonal/3
    moving = fixed-candidate.T*single
    assert moving*trace == sp.zeros(1, 28)
    assert any(not x.is_Integer for x in moving)
    assert [i for i in range(10) if all(x.is_Integer for x in moving+projected[i, :]/3)] == [1]
    assert all(x.is_Integer for x in 6*h) and label(6*h) not in span
    sectors = [load("boost")[i][0] for i in (101, 61, 105)]*3+[load("boost")[49][0]]
    assert sectors == [5, 2, 5]*3+[0]
    for i, sector in enumerate(sectors):
        combined = moving+projected[i, :]/3+sector*h
        assert not all(x.is_Integer for x in combined)
        assert all(x.is_Integer for x in combined-sector*h) == (i == 1)
    # Same sign on weights, different refined class: the difference flips the parity bit.
    delta = (candidate-spectator)/2
    assert all(x.is_Integer for x in delta)
    assert (delta.T*E6_CARTAN*spectator)[0] % 2 == 1

    # R2345. The 23rd coordinate annihilates the entire diagonal modulo three.
    assert diagonal[:, 22] % 3 == sp.zeros(6, 1)
    assert projected[[1, 4, 7], 22] % 3 == sp.Matrix([0, 1, 2])
    c = sp.Matrix([1, -3, -1, -3, 1, 2])/6
    form = E6_CARTAN
    assert 2*form*c == sp.Matrix([1, -1, 0, -1, 1, 1])
    residues = [a for a in product(range(3), repeat=6)
                if not any((sp.Matrix([a])*diagonal+projected[1, :]) % 3)
                and not (sp.Matrix([a])*form*2*c)[0] % 3]
    assert residues == [(0, 0, 1, 2, 2, 0)]
    bounds = [isqrt(int(42*x)) for x in form.inv().diagonal()]
    ranges = [range(-u+(r+u) % 6, u+1, 6)
              for u, r in zip(bounds, (3, 3, 1, 5, 5, 0), strict=True)]
    solutions = []
    for coords in product(*ranges):
        if coords[0] != coords[1] or coords[3] != coords[4]+coords[5]:
            continue
        w = sp.Matrix(coords)
        norm = (w.T*form*w)[0]
        if norm <= 42:
            assert norm == 42 and w.T*form*c == w.T*form*beta == sp.zeros(1)
            assert (w-spectator) % 2 == sp.zeros(6, 1)
            solutions.append(w)
    assert len(solutions) == 6

    def in_even_lattice(t):
        return all(x.is_Integer for x in t) and (t.T*form*2*c)[0] % 2 == 0

    first, middle, last = triples[0]
    total = first+middle*rot**2+last*rot
    closed_first = first+total*trace/3-total
    assert all(t.is_Integer for t in closed_first)
    for w in [candidate, *solutions]:
        bit = int(w != candidate)
        step = c+w/2
        assert in_even_lattice(step-4*c-bit*sp.eye(6)[:, 0])
        for j, b in product(range(6), range(2)):
            row = j*c+b*sp.eye(6)[:, 0]
            target = ((j+4) % 6)*c+((b+bit) % 2)*sp.eye(6)[:, 0]
            assert in_even_lattice(row+step-target)
            assert (6*row.T*form*step)[0] % 6 == ((2+3*bit)*j) % 6
        assert (6*step.T*form*step)[0] % 6 == 2
        moving = w.T*(diagonal/3-single)
        for turn in (rot, rot**2):
            new_middle = middle*trace/3+moving*turn
            change = new_middle-middle
            assert all(x.is_Integer for x in change)
            assert change*trace == sp.zeros(1, 28)
            left = closed_first-change*rot**2
            assert left+new_middle*rot**2+last*rot == total*trace/3
            assert left*trace == first*trace
        # Superpose the two closed changes. The relative character of their
        # difference is trivial because the moving vector is beta-orthogonal.
        gap = moving*(rot-rot**2)
        assert all(t.is_Integer for t in gap)
        assert gap*(sp.eye(28)-rot)*weights*beta == sp.zeros(1)

    # A passive unitary basis change preserves rank but not component support.
    selector = sp.diag(1, 0, 0)
    fourier_row = sp.ones(1, 3)/sp.sqrt(3)
    mixed = fourier_row.T*fourier_row
    assert mixed**2 == mixed and mixed.rank() == selector.rank() == 1
    assert mixed.diagonal() == sp.ones(1, 3)/3

    pair_sum = closed_first+middle*rot**2
    images = [middle*trace/3*rot**2+w.T*(diagonal/3-single)*rot**j
              for w in solutions for j in range(3)]
    check_relative_signs(images, pair_sum, g, rot, weights, beta)
    check_prism(solutions, weights, rot, g, h, projected, last, total, images)


def check_relative_signs(images, pair_sum, g, rot, weights, beta):
    """R2346. Integral products only, before twisted vertex factors."""
    from itertools import product

    from strings4d.tri_cycle_transport import sign_lifts

    identity = sp.eye(28)
    exchange = identity
    for j in range(3):
        p = rot**j*weights*beta
        exchange = exchange*(identity-p*p.T*g.inv())
    sign, _ = sign_lifts(g, rot, exchange)
    assert len({tuple(y) for y in images}) == 18
    for i, y in enumerate(images):
        assert all(t.is_Integer for t in y)
        assert (y-images[i % 3]) % 2 == sp.zeros(1, 28)
        assert (y-images[0])*(identity-rot)*weights*beta == sp.zeros(1)
        assert ((pair_sum-y)*g*y.T)[0] % 2 == 1

    def relative(form, offset):
        powers = []
        for y in images[:3]:
            row = y+offset
            powers.append(((pair_sum-row)*form*row.T)[0] % 2)
        return tuple((v-powers[0]) % 2 for v in powers[1:])

    # The polar forms of two cyclically averaged quadratic rephasings.
    def polar(i, j):
        seed = sp.zeros(28)
        seed[i, j] = seed[j, i] = 1
        return sum((rot**k*seed*(rot.T)**k for k in range(3)), sp.zeros(28)) % 2

    zero = sp.zeros(1, 28)
    assert relative(sign, zero) == (1, 0)
    patterns, offsets = set(), set()
    for a, b in product(range(2), repeat=2):
        form = sign+a*polar(1, 0)+b*polar(6, 1)
        assert (rot*form*rot.T-form) % 2 == sp.zeros(28)
        assert (form+form.T-g) % 2 == sp.zeros(28)
        assert (form-sign).diagonal() % 2 == sp.zeros(1, 28)
        patterns.add(relative(form, zero))
        offset = sp.Matrix([[a, b]+[0]*26])*(identity-rot)
        offsets.add(relative(sign, offset))
    assert patterns == offsets == set(product(range(2), repeat=2))


def check_prism(solutions, weights, rot, g, h, projected, last, total, images):
    """R2347. Simultaneous reflections and an equivariant choice of last lift."""
    roots = sp.Matrix.hstack(*[(solutions[0]-solutions[j])/6 for j in (1, 2, 3)])
    assert all(x.is_Integer for x in roots)
    assert roots.T*E6_CARTAN*roots == sp.Matrix([[2, 1, 0], [1, 2, 0], [0, 0, 2]])
    identity = sp.eye(28)
    p = weights*roots
    assert projected*p == sp.zeros(10, 3) and h*p == sp.zeros(1, 3)
    columns = p.row_join(rot*p)
    d, u, v = smith_normal_decomp((identity-rot)*columns, domain=sp.ZZ)
    assert abs(d[:6, :].det()) == 1
    coeff = -last*columns*v*d[:6, :].inv()*u[:6, :]
    z = last+coeff*(identity-rot)
    assert all(t.is_Integer for t in z) and z*columns == sp.zeros(1, 6)
    assert z*rot**2*p == sp.zeros(1, 3)
    fixed = total*(identity+rot+rot**2)/3
    inverse = g.inv()
    actions = []
    for j, permutation in enumerate(((1, 0, 2, 4, 3, 5), (2, 1, 0, 5, 4, 3),
                                     (3, 4, 5, 0, 1, 2))):
        action = identity
        for k in range(3):
            col = rot**k*p[:, j]
            action = action*(identity-col*col.T*inverse)
        assert all(t.is_Integer for t in action)
        assert action*g*action.T == g and action*rot == rot*action
        assert z*action == z and fixed*action == fixed
        for i, y in enumerate(images):
            target = images[3*permutation[i//3]+i % 3]
            assert y*action == target
            assert (fixed-y-z*rot)*action == fixed-target-z*rot
        actions.append(action)
    assert roots[:, 2] == -sp.Matrix([1, 1, 1, 1, 1, 0])
    check_prism_signs(g, rot, actions, fixed, z*rot, images, p[:, 2].T*inverse)


def check_prism_signs(g, rot, actions, fixed, last, images, probe):
    """R2348. Solve for every character modification of the three lifts."""
    from sympy.polys.matrices import DomainMatrix

    from strings4d.tri_cycle_transport import sign_lifts

    n = g.rows
    identity = sp.eye(n)
    forms = [sign_lifts(g, rot, a) for a in actions]
    for a, (e, q) in zip(actions, forms, strict=True):
        assert e == forms[0][0]
        assert (q+q.T-a*e*a.T+e) % 2 == sp.zeros(n)
    actions = [*actions, rot]
    cocycle = forms[0][0]
    forms = [q for _, q in forms]+[sp.zeros(n)]

    def word(indices):
        motion = identity
        phase = sp.zeros(n)
        linear = [sp.zeros(n) for _ in range(3)]
        for i in indices:
            phase += motion*forms[i]*motion.T
            if i < 3:
                linear[i] += motion
            motion = motion*actions[i]
        return motion, phase % 2, sp.Matrix.hstack(*linear) % 2

    relations = [(i, i) for i in range(3)] + [(0, 1)*3, (0, 2)*2, (1, 2)*2]
    relations += [(i, 3, i, 3, 3) for i in range(3)]
    rows = []
    for relation in relations:
        motion, phase, linear = word(relation)
        assert motion == identity
        assert (phase+phase.T) % 2 == sp.zeros(n)
        rows.append(linear.row_join(phase.diagonal().T))

    def reduce_binary(matrix):
        reduced, pivots = DomainMatrix.from_Matrix(matrix).convert_to(sp.GF(2)).rref()
        assert matrix.cols-1 not in pivots
        return reduced.to_Matrix()[:len(pivots), :] % 2, pivots

    equations, pivots = reduce_binary(sp.Matrix.vstack(*rows))
    # The conjugate reflection fixes vertex one. Record signs on the
    # individual factors and on their ordered sum in the same convention.
    stabilizer, q, linear = word((0, 1, 0))
    def signs(y):
        legs = sp.Matrix.vstack(fixed-y-last, y, last, fixed)
        assert legs*stabilizer == legs
        affine = (legs*linear).row_join((legs*q*legs.T).diagonal().T)
        return (affine-affine[:, list(pivots)]*equations) % 2

    data = signs(images[0])
    def rank(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(sp.GF(2)).rank()

    assert len(pivots) == 56 and rank(data[:, :-1]) == 3
    assert (sp.ones(1, 4)*data) % 2 == sp.zeros(1, 3*n+1)
    assert all(signs(y) == data for y in images[1:3])

    # Require each generator to have positive sign on the total.
    constraints, extra = [], []
    for i in range(3):
        motion, phase, lin = word((i,))
        assert fixed*motion == fixed
        constraint = (fixed*lin).row_join(fixed*phase*fixed.T)
        constraints.append(constraint)
        for y in images:
            legs = sp.Matrix.vstack(fixed-y-last, y, last)
            values = (legs*lin).row_join((legs*phase*legs.T).diagonal().T)
            assert (sp.ones(1, 3)*values-constraint) % 2 == sp.zeros(1, 3*n+1)
            extra.append(values)
    equations, pivots = reduce_binary(sp.Matrix.vstack(equations, *constraints))
    normalized = signs(images[0])
    assert len(pivots) == 58 and rank(normalized[:, :-1]) == 2
    assert normalized[3, :] == sp.zeros(1, 3*n+1)
    assert (sp.ones(1, 3)*normalized[:3, :]) % 2 == sp.zeros(1, 3*n+1)

    # Rephase by a rotation-invariant binary character. The trace projects
    # onto all such characters in characteristic two.
    trace = identity+rot+rot**2
    changes = sp.Matrix.vstack(*[(a-identity)*trace for a in actions[:3]]) % 2
    assert rank(changes) == 3
    assert equations[:, :-1]*changes % 2 == sp.zeros(len(pivots), n)
    assert data[:, :-1]*changes % 2 == sp.zeros(4, n)

    # Stronger, optional choice: every leg maps with positive sign.
    system = sp.Matrix.vstack(*rows, *constraints, *extra)
    reduced, pivots = reduce_binary(system)
    assert len(pivots) == 62
    witness = sp.zeros(3*n, 1)
    for i, pivot in enumerate(pivots):
        witness[pivot] = reduced[i, -1]
    assert (system[:, :-1]*witness+system[:, -1]) % 2 == sp.zeros(system.rows, 1)

    # R2349. Compare the order-six action in the toral export with the
    # order-three sheet rotation, keeping the shift as a separate phase.
    from strings4d.tri_cycle_transport import binary_solution

    raw = load("lattice")
    a, b, h = (sp.Matrix(raw[k][1])/raw[k][0] for k in ("action", "fixed", "shift"))
    assert a**6 == identity and a**3 != identity and a**2 != identity
    assert a*rot == rot*a and a*g*a.T == g and b*a == b
    assert h*a == h and all(t.is_Integer for t in 6*h)
    assert (a**3*g).diagonal() % 2 == sp.zeros(1, n)
    assert rank(b) == b.rows == n-(a-identity).rank()
    polar = (a*cocycle*a.T-cocycle) % 2
    seed = sp.Matrix(n, n, lambda i, j: polar[i, j] if i < j else 0)
    correction = binary_solution(b, (b*seed*b.T).diagonal().T % 2)
    seed += sp.diag(*correction)
    lift = sum((rot**j*seed*(rot.T)**j for j in range(3)), sp.zeros(n)) % 2
    assert (rot*lift*rot.T-lift) % 2 == sp.zeros(n)
    assert (lift+lift.T-polar) % 2 == sp.zeros(n)
    assert (b*lift*b.T).diagonal() % 2 == sp.zeros(1, b.rows)
    sixth = sum((a**j*lift*(a.T)**j for j in range(6)), sp.zeros(n))
    assert (sixth+sixth.T) % 2 == sp.zeros(n)
    assert sixth.diagonal() % 2 == sp.zeros(1, n)
    compatible = []
    for i in range(3):
        motion, phase, lin = word((i,))
        assert motion*a == a*motion and h*motion == h
        assert (motion-identity)*trace*(a-identity) == sp.zeros(n)
        delta = phase+motion*lift*motion.T-lift-a*phase*a.T
        assert (delta+delta.T) % 2 == sp.zeros(n)
        compatible.append(((identity-a)*lin).row_join(delta.diagonal().T))
    cases = [(rows, 68, 3), (rows+constraints, 70, 2), (rows+constraints+extra, 74, 0)]
    for group, expected, dimension in cases:
        equations, pivots = reduce_binary(sp.Matrix.vstack(*group, *compatible))
        data = signs(images[0])
        assert len(pivots) == expected and rank(data[:, :-1]) == dimension
        assert (sp.ones(1, 4)*data) % 2 == sp.zeros(1, 3*n+1)
        if dimension < 3:
            assert data[3, :] == sp.zeros(1, 3*n+1)
        if dimension == 0:
            assert data == sp.zeros(4, 3*n+1)
    check_mixed_prism(g, a, b, actions[:3], images, stabilizer)
    second, neutral_rows, simple_roots = check_family_reflection(g, a, b, stabilizer)
    # R2351. Center the standalone comparison on a full positive lift.
    def substitute(matrix, system, indices):
        return (matrix-matrix[:, list(indices)]*system) % 2

    centered = substitute(linear.row_join(sp.zeros(n, 1)), equations, pivots)[:, -1]
    reference = q+sp.diag(*centered)
    for motion, phase in [(stabilizer, reference), (a, lift), (rot, sp.zeros(n))]:
        comm = reference+stabilizer*phase*stabilizer.T-phase-motion*reference*motion.T
        assert (comm+comm.T) % 2 == sp.zeros(n)
        assert comm.diagonal() % 2 == sp.zeros(1, n)
    square = reference+stabilizer*reference*stabilizer.T
    assert (square+square.T) % 2 == sp.zeros(n) and square.diagonal() % 2 == sp.zeros(1, n)
    tests = []
    for y in images:
        legs = sp.Matrix.vstack(fixed-y-last, y, last)
        assert (legs*reference*legs.T).diagonal() % 2 == sp.zeros(1, 3)
        tests.append(legs)
    observations = sp.Matrix.vstack(*tests)
    check_colour_signs(g, rot, a, lift, stabilizer, second, reference, rank, reduce_binary,
                       neutral_rows, probe, observations)
    check_root_lifts(g, a, rot, lift, cocycle, simple_roots, (stabilizer, second),
                     neutral_rows, observations, probe)
    # The negative spectator root distinguishes the two extensions.
    orbit = sp.Matrix.vstack(probe, probe*a, probe*a**2)
    assert orbit*a == orbit[[1, 2, 0], :]
    assert orbit*stabilizer == orbit
    assert orbit*g*orbit.T == 2*sp.eye(3)
    assert orbit*g*h.T == sp.zeros(3, 1)
    for form in (lift, reference):
        assert (orbit*form*orbit.T).diagonal() % 2 == sp.zeros(1, 3)

    for normalized in (False, True):
        group = rows+compatible+(constraints if normalized else [])
        eq, piv = reduce_binary(sp.Matrix.vstack(*group))
        restriction = substitute(linear.row_join(sp.zeros(n, 1)), eq, piv)[:, :-1]
        intrinsic = (identity-stabilizer).col_join(identity-a)
        if normalized:
            intrinsic = intrinsic.col_join(fixed)
        base_rank = rank(intrinsic)
        assert n-base_rank == 9-normalized
        assert rank(intrinsic.col_join(identity-rot)) == base_rank
        assert intrinsic*restriction % 2 == sp.zeros(intrinsic.rows, 3*n)
        assert rank(restriction) == 8-normalized
        assert orbit*restriction % 2 == sp.zeros(3, 3*n)
        assert rank(intrinsic.col_join(orbit)) == base_rank+1

        # No triple detects this extra bit, even with all signs prescribed.
        observed = intrinsic.col_join(observations)
        assert rank(observed)-base_rank == rank(observations*restriction) == 3-normalized
        assert rank(observed.col_join(orbit)) == rank(observed)+1
        assert len({tuple(t*restriction % 2) for t in tests}) == 1
        if not normalized:
            check_probe(g, a, b, orbit, restriction, intrinsic, rank)


def check_probe(g, a, b, orbit, restriction, intrinsic, rank):
    """R2352. Follow the three spectator rows, not their physical masses."""
    coords = sp.Matrix(load("coords"))/6
    roots = coords[:, :6]*E6_CARTAN
    single = roots.T*g.inv()
    direction = sp.Matrix([[0, 0, 0, 0, 4, 9, 1, 3, -3, -3]])*b
    first = direction*coords[:, :6]*single
    left = (first-first*a).col_join(first*a-first*a**2)
    metric = left*g*left.T
    assert metric == 38*sp.Matrix([[2, -1], [-1, 2]])
    pairing = orbit*g*left.T
    assert pairing == 4*sp.Matrix([[1, 0], [-1, 1], [0, -1]])
    assert orbit*coords[:, 24:] == sp.zeros(3, 6)
    coeff = pairing*metric.inv()
    t = sp.Symbol("t")
    scale = (1+38*t**2)/(1-38*t**2)
    mix = 2*t/(1-38*t**2)
    # Right basis has positive Euclidean Gram metric/38.
    right_norm = (38*mix)**2*coeff*(metric/38)*coeff.T
    left_gain = (scale**2-1)*coeff*metric*coeff.T
    assert (right_norm-left_gain).applyfunc(sp.cancel) == sp.zeros(3)
    gain = 64*t**2/(3*(1-38*t**2)**2)
    assert (right_norm.diagonal()/2-sp.ones(1, 3)*gain).applyfunc(sp.cancel) == sp.zeros(1, 3)
    # The invariant sum is a sum of distinct momentum states.
    assert (sp.ones(1, 3)*pairing) == sp.zeros(1, 2)
    assert sp.trace(right_norm).cancel() == (6*gain).cancel()
    seen = set()
    todo = [tuple(sp.eye(6)[0, :])]
    while todo:
        key = todo.pop()
        if key in seen:
            continue
        seen.add(key)
        for i, x in enumerate(sp.Matrix([key])*E6_CARTAN):
            if x:
                todo.append(tuple(t-x if j == i else t for j, t in enumerate(key)))
    assert len(seen) == 72
    detectors = []
    for v in sorted(seen):
        row = sp.Matrix([v])*single
        if not any(row*restriction % 2) and rank(intrinsic.col_join(row)) > rank(intrinsic):
            detectors.append(row)
    assert detectors == [orbit[0, :], -orbit[0, :]]


def check_mixed_prism(g, a, b, generators, images, stabilizer):
    """R2350. The left plane of the R2309 boost, without any right rotation."""
    from itertools import product

    coords = sp.Matrix(load("coords"))/6
    direction = sp.Matrix([[0, 0, 0, 0, 4, 9, 1, 3, -3, -3]])*b
    first = direction*coords[:, :6]*E6_CARTAN*coords[:, :6].T*g.inv()
    assert first*(sp.eye(28)+a+a**2) == direction
    left = (first-first*a).col_join(first*a-first*a**2)
    metric = left*g*left.T
    assert metric == 38*sp.Matrix([[2, -1], [-1, 2]])
    r, s, t = generators
    motions = [(r*s)**i*r**j*t**k for i, j, k in product(range(3), range(2), range(2))]
    assert len({tuple(m) for m in motions}) == 12
    assert all(m*coords[:, 24:] == coords[:, 24:] for m in motions)
    assert [m for m in motions if left*m == left] == [sp.eye(28), stabilizer]
    projector = g*left.T*metric.inv()*left
    assert [m for m in motions if left*m*projector == left*m] == [sp.eye(28), stabilizer]
    # Compare norms of projections, not masses. Rotating a sheet preserves them.
    for i, y in enumerate(images):
        vertex, orientation = divmod(i, 3)
        target = (0, 2, 1, 3, 5, 4)[vertex]
        assert y*stabilizer == images[3*target+orientation]
        pairing = y*g*left.T
        overlap = (pairing*metric.inv()*pairing.T)[0]
        assert 57*overlap == (32, 2, 2, 8, 22, 22)[vertex]**2


def check_family_reflection(g, a, b, stabilizer):
    """R2353. Compare the order-three family operators with the surviving involution."""
    from strings4d.mixed_six_translations import (
        order_three_characters,
        rank_mod_three,
        translation_commutator,
    )
    from strings4d.tri_cycle_vacua import FUNDAMENTAL

    identity = sp.eye(a.rows)
    rows = order_three_characters(a)
    invariant = rows*(identity+stabilizer)*(identity+a**3)
    assert invariant*stabilizer == invariant*a**3 == invariant
    form = translation_commutator(a, g, 2, invariant)
    assert rank_mod_three(invariant) == 11 and rank_mod_three(form) == 2
    assert rank_mod_three(b.col_join(invariant)) == 12
    i, j = next((i, j) for i in range(12) for j in range(12) if form[i, j] == 1)
    pair = invariant[[i, j], :]
    assert rank_mod_three(b.col_join(pair)) == 12
    for sector in (1, 2, 4, 5):
        assert rank_mod_three(translation_commutator(a, g, sector, pair)) == 2

    # R2354. Identify the reflection on the full charge space.
    metric = (b*g*b.T).inv()
    colour = sp.Matrix([[0]*4+list(FUNDAMENTAL[1]-FUNDAMENTAL[2])])/6
    assert [list(6*colour), 1] in load("mixed_vectors")
    assert (colour*metric*colour.T)[0] == sp.Rational(2, 3)
    swap = sp.eye(10)[:, [*range(8), 9, 8]]
    assert sp.eye(10)-3*metric*colour.T*colour == swap
    assert metric*b*stabilizer*g*b.T == swap
    data = load("boost")
    mixed = load("mixed")

    def partner(index):
        sector, charge, *rest = data[index]
        new = [sector, list(sp.Matrix([charge])*swap), *rest]
        assert data[index] in mixed and new in mixed
        return data.index(new)

    for index in (101, 61, 105, 49, 94, 90, 80, 119, 100, 65, 72, 76):
        assert partner(index) == index
    for left, right in ((51, 60), (52, 59), (53, 58)):
        legs = [left, right, 105, 94, 90, 90, 80]
        assert sum((sp.Matrix([data[t][1]]) for t in legs), sp.zeros(1, 10)) == sp.zeros(1, 10)
        assert (partner(left), partner(right)) == {51: (52, 59), 52: (51, 60), 53: (53, 58)}[left]
    # The reflected sheet root is the difference of the first two prism roots.
    coords = sp.Matrix(load("coords"))/6
    root = sp.Matrix([[0, 0, 1, 0, 0, 0]])*E6_CARTAN*coords[:, :6].T*g.inv()
    assert root*g*b.T == -colour
    action = identity
    for k in range(3):
        v = root*a**k
        action = action*(identity-g*v.T*v)
    assert action == stabilizer
    other = sp.Matrix([[0]*4+list(FUNDAMENTAL[0]-FUNDAMENTAL[1])])/6
    embedded = E6_CARTAN*coords[:, :6].T*g.inv()
    simple = other*(embedded*g*b.T).T*((embedded*g*b.T)*(embedded*g*b.T).T).inv()
    assert simple*embedded*g*b.T == other
    second = identity
    for k in range(3):
        v = simple*embedded*a**k
        assert (v*g*v.T)[0] == 2
        second = second*(identity-g*v.T*v)
    assert (stabilizer*second)**3 == identity
    assert metric*b*second*g*b.T == sp.eye(10)-3*metric*other.T*other
    system = (stabilizer-identity).row_join(second-identity)
    _, u, _ = smith_normal_decomp(system, domain=sp.ZZ)
    fixed = u[system.rank():, :]
    from sympy.polys.matrices import DomainMatrix
    common = DomainMatrix.from_Matrix((fixed*(identity-a)).T).convert_to(sp.GF(3))
    translations = common.nullspace().to_Matrix()*fixed
    assert translations*system == sp.zeros(10, 56)
    assert rank_mod_three(translation_commutator(a, g, 2, translations)) == 2
    assert rank_mod_three(b.col_join(translations)) == 12
    direction = sp.Matrix([[0, 0, 0, 0, 4, 9, 1, 3, -3, -3]])*b
    first = direction*coords[:, :6]*embedded
    left = (first-first*a).col_join(first*a-first*a**2)
    raw = load("lattice")
    h = sp.Matrix(raw["shift"][1])/raw["shift"][0]
    pairs = {(51, 60), (52, 59), (53, 58)}
    reached = set()
    for i in range(3):
        for j in range(2):
            motion = (stabilizer*second)**i*second**j
            assert all(x.is_Integer for x in motion)
            assert motion*a == a*motion
            assert all(x.is_Integer for x in h*motion-h) == (i == j)
            assert left*motion == left and motion*coords[:, 24:] == coords[:, 24:]
            induced = metric*b*motion*g*b.T
            reached.add(tuple(data.index([data[t][0], list(sp.Matrix([data[t][1]])*induced),
                                          *data[t][2:]]) for t in (51, 60)))
    assert reached == pairs

    # An affine correction to the second generator at the torus level.
    v = simple*embedded
    assert (h*g*v.T)[0] == -sp.Rational(1, 3)
    y = -v*(a+2*a**2)/3
    assert y*(identity-a)+h*second-h == v
    assert y*(identity+second) == sp.zeros(1, 28)
    cycle = stabilizer*second
    assert y*(identity+cycle+cycle**2) == sp.zeros(1, 28)
    return second, fixed, (-root, v)


def check_colour_signs(g, rot, a, lift, stabilizer, second, reference, rank, reduce_binary,
                       neutral_rows, probe, observations):
    """R2355. Binary shifts distinct from the order-three affine correction."""
    from strings4d.tri_cycle_transport import sign_lifts

    n = g.rows
    identity = sp.eye(n)
    zero = sp.zeros(n)
    q = sign_lifts(g, rot, second)[1]
    generators = [(stabilizer, reference, identity.row_join(zero)),
                  (second, q, zero.row_join(identity))]
    systems = []

    def relation(delta, linear):
        assert (delta+delta.T) % 2 == zero
        systems.append(linear.row_join(delta.diagonal().T))

    for m, form, lin in generators:
        relation(form+m*form*m.T, (identity+m)*lin)
        for t, f in ((rot, zero), (a, lift)):
            assert t*m == m*t
            relation(form+m*f*m.T-f-t*form*t.T, (identity-t)*lin)
    move, phase, chars = identity, zero, zero.row_join(zero)
    for m, form, lin in generators*3:
        phase += move*form*move.T
        chars += move*lin
        move = move*m
    assert move == identity
    relation(phase, chars)
    reduced, pivots = reduce_binary(sp.Matrix.vstack(*systems))
    projection = generators[0][2]
    restriction = projection.row_join(sp.zeros(n, 1))-projection[:, list(pivots)]*reduced
    assert len(pivots) == 46
    assert rank(restriction[:, :-1]) == rank(restriction) == 9
    residual = (identity-stabilizer).col_join(identity-a)
    assert residual*restriction % 2 == sp.zeros(2*n, 2*n+1)

    # R2356. Require trivial binary action on the common fixed lattice.
    assert probe*second == probe and neutral_rows.shape == (22, n)
    for m, form, lin in generators:
        assert neutral_rows*m == neutral_rows
        evaluated = neutral_rows*form*neutral_rows.T
        assert (evaluated+evaluated.T) % 2 == sp.zeros(neutral_rows.rows)
        systems.append((neutral_rows*lin).row_join(evaluated.diagonal().T))
    reduced, pivots = reduce_binary(sp.Matrix.vstack(*systems))
    assert len(pivots) == 54
    restricted = projection.row_join(sp.zeros(n, 1))-projection[:, list(pivots)]*reduced
    assert rank(restricted[:, :-1]) == 1
    assert probe*restricted % 2 == sp.zeros(1, 2*n+1)
    assert observations*restricted[:, :-1] % 2 == sp.zeros(54, 2*n)
    assert observations*restricted[:, -1] % 2 == sp.Matrix([1, 0, 1]*18)

    # Integral lifts omit sector shifts. Do not assign their individual
    # signs to physical external fields, which are colour neutral.
    raw = load("lattice")
    h = sp.Matrix(raw["shift"][1])/raw["shift"][0]
    trace = identity+rot+rot**2
    for j, sector in enumerate((5, 2, 5)):
        row = observations[j, :]*trace
        assert row*second != row
        shifted = row+3*sector*h
        assert shifted*second == shifted*stabilizer == shifted


def check_root_lifts(g, a, rot, lift, e, roots, actions, neutral, observations, probe):
    """R2357. Root lifts with central square and colour torus corrections."""
    n = g.rows
    identity = sp.eye(n)
    zero = sp.zeros(n)

    def trivial(form):
        return (form+form.T) % 2 == zero and form.diagonal() % 2 == sp.zeros(1, n)

    q = []
    for i, root in enumerate(roots):
        other = roots[1-i]
        assert (root*g*other.T)[0] == -1
        motion, phase = identity, zero
        for j in range(3):
            r, s = root*a**j, other*a**j
            u = g*r.T
            reflection = identity-u*r
            raw = u*r*e.T
            assert (raw+raw.T-reflection*e*reflection.T+e) % 2 == zero
            assert trivial(raw+reflection*raw*reflection.T-sp.diag(*u))
            corrected = raw+sp.diag(*(g*s.T))
            assert trivial(corrected+reflection*corrected*reflection.T)
            phase += motion*corrected*motion.T
            motion = motion*reflection
        assert motion == actions[i]
        assert trivial(phase+motion*phase*motion.T)
        assert trivial(rot*phase*rot.T-phase)
        assert trivial(lift+a*phase*a.T-phase-motion*lift*motion.T)
        assert neutral*g*root.T == sp.zeros(neutral.rows, 1)
        assert (neutral*phase*neutral.T).diagonal() % 2 == sp.zeros(1, neutral.rows)
        q.append(phase)
    motion, phase = identity, zero
    for m, f in list(zip(actions, q, strict=True))*3:
        phase += motion*f*motion.T
        motion = motion*m
    assert motion == identity and trivial(phase)
    assert (probe*q[0]*probe.T)[0] % 2 == 0
    assert (observations*q[0]*observations.T).diagonal().T % 2 == sp.Matrix([1, 0, 1]*18)

    # R2358. Two independent simultaneous conjugations, exhausting
    # the 56 - 54 free bits found above without fixing any root signs.
    orbit = [g*(root*(identity+a+a**2)).T for root in roots]
    for i, d in enumerate(orbit):
        assert a*d == rot*d == d
        assert (identity-actions[i])*d == 2*d
        assert (identity-actions[1-i])*d == -orbit[1-i]
        assert any(x % 2 for x in d)


def test_mixed_colour_ladders():
    """R2359. Look even across sectors, ignoring oscillator labels."""
    import numpy as np

    from strings4d.tri_cycle_vacua import FUNDAMENTAL, sm_labels

    base, mixed = load("boost"), load("mixed")
    roots = [[0]*4+list(x-y) for x in FUNDAMENTAL[:3] for y in FUNDAMENTAL[:3] if any(x-y)]
    assert len(roots) == 6 and all([r, 1] in load("mixed_vectors") for r in roots)

    def neighbours(index):
        assert base[index] in mixed
        targets = {tuple(np.add(base[index][1], r)) for r in roots}
        return [row for row in mixed if tuple(row[1]) in targets]

    neutral = (101, 61, 105, 49, 94, 90, 80, 119, 100, 65, 72, 76)
    assert not sm_labels(np.array([base[i][1] for i in neutral]))[:, :2].any()
    for i in neutral:
        assert not neighbours(i)
    for triple in ((51, 52, 53), (58, 59, 60)):
        for i in triple:
            assert sorted(neighbours(i)) == sorted(base[j] for j in triple if i != j)


def check_six_glue(lifts, rot, kernel, f, shift, fourth, pair, weights, g, toral):
    """R2385–86. Ordered cuts, with row 80 in the fixed subspace."""
    identity = sp.eye(28)
    average = (identity+rot+rot**2)/3
    neutral, = lifts(80)
    fixed = neutral*average
    assert all(t.is_Integer for t in fixed)
    assert fixed*f == neutral*f
    turns = [2, 2, 2, 1, 1, 1]
    prefixes = [rot**(sum(turns[:i]) % 3) for i in range(6)]
    conjugation = [(identity-rot**a)*prefix for a, prefix in zip(turns, prefixes, strict=True)]
    assert sum(conjugation, sp.zeros(28)) == sp.zeros(28)
    assert hermite_normal_form(sp.Matrix(conjugation[0].T.tolist())) == hermite_normal_form(
        sp.Matrix(kernel.T.tolist()))
    assert conjugation[0]*average == sp.zeros(28)
    assert average*conjugation[0] == sp.zeros(28) and conjugation[0].rank() == 12
    assert abs(pair.det())**4 == 81

    # Coordinates on K/(1-R)K, where K is the integral moving kernel.
    coords = weights.row_join(rot*weights)*pair.inv()
    assert kernel*coords == sp.eye(12)
    d, _, v = smith_normal_decomp(kernel*(identity-rot)*coords, domain=sp.ZZ)
    assert sorted(map(abs, d.diagonal())) == [1]*6+[3]*6
    residue = coords*v[:, 6:]
    beta = sp.Matrix([0, 0, 0, 0, -1, -1])
    character = v.inv()*kernel*(identity-rot)*weights*beta
    assert character[:6, :] % 3 == sp.zeros(6, 1)
    for label in range(3):
        rows = [list(lifts(i))[label] for i in (51, 60, 105)]
        rows += [list(lifts(i))[2-label] for i in (94, 90, 90)]
        assert [(y*fourth)[0] % 3 for y in rows] == [(label*a) % 3 for a in turns]
        total = sum((y*p for y, p in zip(rows, prefixes, strict=True)), fixed)
        assert total*f+24*shift == sp.Matrix([[0]*11+[-6, 0, 6, 0, 0, 0]])
        correction = total*average-total
        assert all(t.is_Integer for t in correction) and correction*f == sp.zeros(1, 17)
        rows[0] += correction
        assert sum((y*p for y, p in zip(rows, prefixes, strict=True)), fixed) == total*average

        # A double exchange translates opposite legs by b*w_i-a*w_j and its negative.
        w = sp.Matrix.vstack(*rows)*(identity-rot)*residue % 3
        moves = []
        phase_moves = []
        local_moves = []
        for i in range(6):
            for j in range(i+1, 6):
                delta = turns[j]*w[i, :]-turns[i]*w[j, :]
                a, b = turns[i], turns[j]
                x, y = rows[i], rows[j]
                first = (x+y*(rot**a-identity))*rot**(3-b)
                second = (y+first*(rot**b-identity))*rot**(3-a)
                assert ((first-x)*residue-delta) % 3 == sp.zeros(1, 6)
                assert ((second-y)*residue+delta) % 3 == sp.zeros(1, 6)
                assert (first-x)*f == (second-y)*f == sp.zeros(1, 17)
                assert first+second*rot**a == x+y*rot**a
                # R2392. The oriented pairing descends through K(1-R).
                exponent = (first-x)*(2*identity+rot**a)*g*x.T
                exponent += (second-y)*(2*identity+rot**b)*g*y.T
                local_moves.append(exponent[0] % 3)
                move = (sp.eye(6)[:, i]-sp.eye(6)[:, j])*delta
                move -= sp.Matrix(turns)*(2*move[0, :])
                free = move[1:5, :]
                moves.append(free.reshape(1, 24))
                phase_moves.append((free*character[6:, :]).T)
        # R2388. Global sheet rotation preserves the affine fibre.
        deck = sp.Matrix.vstack(*rows)*(rot-identity)
        assert deck*f == sp.zeros(6, 17)
        assert total*average*rot == total*average
        # R2391. Local pairing for a common active rotation, in thirds.
        origin = sp.zeros(28, 1)
        exponents = []
        for i, (y, turn) in enumerate(zip(rows, turns, strict=True)):
            inverse = 2*identity+rot**turn
            origin += (identity-rot**turn)*inverse*g*y.T
            assert (kernel*inverse*g*kernel.T) % 3 == sp.zeros(12)
            assert (kernel*(rot-identity)*inverse*g*y.T) % 3 == sp.zeros(12, 1)
            exponent = (deck[i, :]*inverse*g*y.T)[0]
            mobile = y*(identity-average)
            norm = (mobile*g*mobile.T)[0]
            assert exponent == -3*norm/turn
            exponents.append(exponent % 3)
        assert origin % 3 == sp.zeros(28, 1)
        assert exponents == ([0, 1, 1, 1, 1, 1] if label == 0 else [2, 0, 0, 2, 2, 2])
        assert sum(exponents) % 3 == 2
        check_axial_spin(rows+[fixed], average, toral, g, exponents)
        phases = deck*residue*character[6:, :] % 3
        assert phases == sp.Matrix([0, 0, 1, 1, 2, 2])
        assert sum(phases) % 3 == 0
        # First entry already vanishes in the gauge used above.
        assert phases[1:5, :] % 3 == sp.Matrix([0, 1, 1, 2])
        span = sp.Matrix.vstack(*moves).to_DM().convert_to(sp.GF(3))
        assert span.rank() == 9
        phases_all = sp.Matrix.vstack(*phase_moves).to_DM().convert_to(sp.GF(3))
        assert phases_all.rank() == 4
        assert phase_moves[0] % 3 == sp.zeros(1, 4) and local_moves[0] == 2
        for array, rank in ((moves, 9), (phase_moves, 5)):
            extended = sp.Matrix.vstack(*array).row_join(sp.Matrix(local_moves))
            assert extended.to_DM().convert_to(sp.GF(3)).rank() == rank
        pairs = [(a, b) for i, a in enumerate(turns) for b in turns[i+1:]]
        for same, rank in ((True, 3), (False, 4)):
            indices = [i for i, (a, b) in enumerate(pairs) if (a == b) == same]
            assert phases_all.extract(indices, range(4)).rank() == rank


def test_axial_double_exchange():
    """R2387. One moving coordinate over the integral cube-root ring."""
    r = sp.Matrix([[0, -1], [1, -1]])
    unit = sp.eye(2)
    assert r**2+r+unit == sp.zeros(2)
    for a in (1, 2):
        for b in (1, 2):
            # Column convention. Exchange twice, restoring the original order.
            x, y = sp.eye(4)[:2, :], sp.eye(4)[2:, :]
            first = r**(-b)*(x+(r**a-unit)*y)
            second = r**(-a)*(y+(r**b-unit)*first)
            assert first+r**a*second == x+r**a*y
            action = first.col_join(second)
            change = action-sp.eye(4)
            assert change[:, :2].rank() == change.rank() == 2
            relative = unit.col_join(-r**(-a))
            assert action*relative == relative*r**(-a-b)
            if a == b:
                assert action**3 == sp.eye(4)
            else:
                assert change**2 == sp.zeros(4)


def test_axial_cover_cochains():
    """R2389. Three vertices over a common base point, six lifted loops."""
    turns = [2, 2, 2, 1, 1, 1]
    r = sp.eye(3)[[1, 2, 0], :]
    edges = sp.Matrix.vstack(*(sp.eye(3)-r**a for a in turns))
    faces = sp.Matrix.hstack(*(r**sum(turns[:i]) for i in range(6)))
    caps = sp.diag(*([sp.ones(1, 3)]*6))
    boundary = faces.col_join(caps)
    assert boundary*edges == sp.zeros(9, 3)
    assert edges.rank() == 2 and boundary.rank() == 8
    # Gauge away the first edge, then solve the product for the last.
    plane = sp.Matrix([[1, 0], [0, 1], [-1, -1]])
    assert hermite_normal_form(edges[:3, :]) == hermite_normal_form(plane)
    section = sp.zeros(3, 8).col_join(sp.diag(*([plane]*4)))
    section = section.col_join(-faces[:, -3:].T*faces[:, :-3]*section)
    assert boundary*section == sp.zeros(9, 8)
    basis = edges[:, :2].row_join(section)
    d, _, _ = smith_normal_decomp(basis, domain=sp.ZZ)
    assert all(abs(t) == 1 for t in d.diagonal())
    assert basis.rank() == 18-boundary.rank()


def check_axial_spin(rows, average, shift, gram, pairing):
    """R2393–95. Twisted-state spin versus the conjugate coefficient action."""
    from strings4d.front_a3 import Z6II_V
    from strings4d.tri_cycle_block import ALPHA

    v = sp.Matrix(Z6II_V[1:])
    shift_sq = (shift*gram*shift.T)[0]
    assert shift_sq == sp.Rational(1, 18)
    length = shift_sq-v.dot(v)
    assert length == -sp.Rational(1, 3)
    vacuum = 6*sp.Rational(1, 3)*sp.Rational(2, 3)/2
    base = load("boost")
    spins, translation = [], []
    for y, index in zip(rows, (51, 60, 105, 94, 90, 90, 80), strict=True):
        k, _, r, *_ = base[index]
        p = y*average
        q = p+k*shift
        bare = (p*gram*p.T)[0]/2
        shifted = (q*gram*q.T)[0]/2
        assert shifted == {2: sp.Rational(1, 9), 4: sp.Rational(1, 9),
                           5: sp.Rational(1, 36), 3: sp.Rational(3, 4)}[k]
        assert shifted-bare == k*(p*gram*shift.T)[0]+k**2*shift_sq/2
        if k % 3:
            inverse = k % 3
            spin = (inverse*(bare+vacuum)) % 1
            assert (k*spin-bare-vacuum).is_Integer
        else:
            assert p == y and bare == 2
            spin = sp.S.Zero  # sign-free sheet lift on the fixed row
        # Right theta has -b*v before conjugation. Its label is already shifted.
        right = sp.Matrix(r)/6
        assert all(t.is_Integer for t in right+k*v-sp.ones(3, 1)/2)
        phase = (q*gram*shift.T)[0]+right.dot(v)-k*length/2
        assert (phase+spin).is_Integer
        spins.append(spin)
        translation.append(phase)
    offsets = [(-3*t-e) % 3 for t, e in zip(spins, pairing+[0], strict=True)]
    assert offsets == [2, 2, 2, 1, 1, 1, 0]
    assert sum(spins) % 1 == sp.Rational(1, 3)
    assert sum(translation) % 1 == sp.Rational(2, 3)
    # The first-plane picture roots cancel the remaining right charge.
    first_shift = sp.Matrix([0, 1, 2, 3])/6
    roots = sp.Matrix([[0, 0, 1, -1], [0, 1, -1, 0]])
    assert roots*first_shift == sp.ones(2, 1)/(-6)
    assert (sp.ones(1, 2)*roots).T == sp.Matrix([0, 1, 0, -1])
    second_shift = sp.Matrix([1, 0, -1])/3
    assert (sp.Matrix(ALPHA)*second_shift) % 1 == sp.ones(3, 1)/3
    assert (24*shift).applyfunc(lambda x: x % 1) == sp.zeros(1, 28)
    # A full set of residues suffices for arbitrary nonnegative orders.
    for positive in range(3):
        for negative in range(3):
            neutral = (sum(spins)+sp.Rational(positive-negative, 3)).is_Integer
            assert neutral == ((2+negative-positive) % 3 == 0)


def test_axial_sheet_stabilizer():
    """R2396–97. Fix the external charges pointwise, then test the shift."""
    from strings4d.niemeier_e6 import roots_e6

    raw = load("lattice")
    g, b, h = (sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "fixed", "shift"))
    m = sp.Matrix(load("coords"))/6
    x = m[:, :6]
    legs = (51, 60, 105, 94, 90, 90, 80)
    base = load("boost")
    charges = sp.Matrix([base[i][1] for i in legs])*(b*g*b.T).inv()*b/6
    c = E6_CARTAN
    assert (charges*x).rank() == 4
    first = sp.Matrix([[0, 0, 0, 1, 1, 0]])
    second = sp.Matrix([[1, 1, 1, 2, 1, 1]])
    roots = roots_e6()
    assert len(set(roots)) == 72
    assert {r for r in roots if charges*x*c*sp.Matrix(r) == sp.zeros(7, 1)} == {
        tuple(r) for r in (first, -first, second, -second)}
    assert (first*c*second.T)[0] == 0
    for root, order in ((first, 1), (second, 3)):
        w = reflect(g, m, root)
        assert w*g*w.T == g and charges*w == charges
        assert all(t.is_Integer for t in w)
        assert sp.ilcm(*(t.q for t in (h*w-h)*g)) == order
        if order == 1:
            assert h*w == h

    direction = sp.Matrix([[0, 0, 0, 0, 4, 9, 1, 3, -3, -3]])*b*x
    assert (direction*c*second.T)[0] == 0
    odd = (direction*c*first.T)[0]*first/2
    even = direction-odd
    assert (even*c*first.T)[0] == 0
    assert [(u*c*u.T)[0] for u in (even, odd)] == [sp.Rational(51, 2), sp.Rational(25, 2)]
    reflected = direction*(sp.eye(6)-c*first.T*first)
    mean = (direction.T*direction+reflected.T*reflected)/2
    assert mean == even.T*even+odd.T*odd and mean.rank() == 2

    # Sheet root and its diagonal projection have different lengths.
    root_row = first*c*x.T*g.inv()
    assert all(t.is_Integer for t in root_row) and (root_row*g*root_row.T)[0] == 2
    assert root_row*g*h.T == sp.zeros(1, 1)
    step = 6*b*g*root_row.T
    projected = step.T*(b*g*b.T).inv()*b/6
    assert (projected*g*projected.T)[0] == sp.Rational(2, 3)
    for i in legs:
        k, q, spin, *_ = base[i]
        for sign in (-1, 1):
            target = list(sp.Matrix(q)+sign*step)
            assert not any(row[:3] == [k, target, spin] for row in base)
