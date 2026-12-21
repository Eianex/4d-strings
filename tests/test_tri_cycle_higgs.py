"""R2324–27. Exact witnesses at the level of the effective selection rules."""
import json
from itertools import product
from pathlib import Path

import sympy as sp

from strings4d.tri_cycle_higgs import (
    down_example,
    mass_c,
    mass_pencil,
    matrix_bases,
    shift,
    source_example,
    up_example,
)
from strings4d.tri_cycle_right import RightScreen
from strings4d.tri_cycle_vacua import FUNDAMENTAL, Spectrum, Support


def load(name):
    return json.loads((Path(__file__).parent / "data" / f"tri_cycle_{name}.json").read_text())


def test_enhanced_triples_and_pencil():
    base, enhanced = load("boost"), load("enhanced")
    # Two distinct components of the same fundamental, with the same hidden labels.
    assert base[101][1][:4] == base[105][1][:4]
    assert base[101][1][4:] == FUNDAMENTAL[3].tolist()
    assert base[105][1][4:] == FUNDAMENTAL[5].tolist()
    assert base[61][1][4:] == (-FUNDAMENTAL[3]-FUNDAMENTAL[5]).tolist()
    legs = [101, 61, 105, 49]
    right = RightScreen(base, load("right"))
    assert right.assignments(legs) == [(((0, 0, 1, -1),), ())]
    assert sum(right.h[j] for j in legs).tolist() == [12, 6, 6]
    second = [sorted(tuple(r[-1][4:]) for r in enhanced if r[:4] == base[j][:4])
              for j in legs]
    assert second[3] == [(0, 0, 0)] and second[0] == second[1] == second[2]
    choices = list(product(range(3), repeat=3))
    zero = {c for c in choices if sum((sp.Matrix(second[0][j]) for j in c),
                                      sp.zeros(3, 1)) == sp.zeros(3, 1)}
    assert zero == {c for c in choices if len(set(c)) == 3} and len(zero) == 6
    allowed = {c for c in choices if sum(c) % 3 == 0}
    assert allowed == zero | {(i, i, i) for i in range(3)}
    x = sp.Matrix(sp.symbols("x:3"))
    a, f, r = sp.symbols("a f r")
    matrix = mass_pencil(x, a, f, r)
    assert sp.expand(matrix.det() - ((a**3+f**3+r**3)*sp.prod(x)
                                     - a*f*r*sum(t**3 for t in x))) == 0
    alternating = matrix.subs({a: 0, f: 1, r: -1})
    assert alternating.T == -alternating and alternating*x == sp.zeros(3, 1)
    assert alternating.rank() == 2
    assert matrix.subs({a: 0, f: 1, r: 2}).det() == 9*sp.prod(x)


def test_effective_degrees_and_symmetry():
    s = Spectrum(load("boost"), load("mixed"))
    v = Support(s, (49, 65, 72, 76, 90, 105))
    assert tuple(s.k[[90, 105, 101, 61, 119, 100, 94, 51, 60, 110, 124, 54, 107]]) == (
        4, 5, 5, 2, 5, 4, 4, 2, 2, 5, 5, 2, 5)
    b, x, h = [sp.Matrix(sp.symbols(f"{name}:3")) for name in "bxh"]
    a, f, r, z = sp.symbols("a f r z")
    for expr, legs in [(source_example(b, x), (2,)), (mass_pencil(x, a, f, r), (101, 61)),
                       (mass_c(b, x), (119, 100)), (up_example(b, x, h), (51, 60, 94)),
                       (down_example(b, x, h), (51, 110, 124)),
                       (down_example(b, x, h), (54, 107, 124))]:
        degrees = v.selected(legs)[-2:]
        for entry in expr:
            if entry != 0:
                assert {(sum(m[:3]), sum(m[3:])) for m in sp.Poly(entry, *b, *x).monoms()
                        } == {degrees}

    def check(m):
        assert all(sp.rem(sp.expand(t), z*z+z+1, z) == 0 for t in m)

    # Positive triplets use P, negative ones N. Superpotential dots are bilinear.
    shift = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    for p, n in [(shift, shift), (sp.diag(1, z, z*z), sp.diag(1, z*z, z))]:
        check(source_example(n*b, p*x)-source_example(b, x))
        check(p.T*mass_pencil(p*x, a, f, r)*p-mass_pencil(x, a, f, r))
        check(p.T*mass_c(n*b, p*x)*n-mass_c(b, x))
        check(p.T*up_example(n*b, p*x, n*h)*p-up_example(b, x, h))
        check(p.T*down_example(n*b, p*x, p*h)*p-down_example(b, x, h))


def test_light_higgs_and_three_minors():
    coords = sp.symbols("s t u v")
    b = sp.Matrix([1, *coords[:2]])
    x = sp.Matrix([1, *coords[2:]])
    point = dict(zip(coords, (2, 0, 2, 3), strict=True))
    equations = source_example(b, x).col_join(sp.Matrix([mass_c(b, x).det()]))
    assert equations.subs(point) == sp.zeros(4, 1)
    assert equations.jacobian(coords).subs(point).det() == -2907576
    b, x = b.subs(point), x.subs(point)
    a, c = mass_pencil(x, 0, 1, 2), mass_c(b, x)
    assert a.det() == 54 and c.rank() == 2
    mixing = sp.Matrix(3, 3, sp.symbols("m:9"))
    h = sp.Matrix([0, 0, 1])
    u = -a.T.inv()*mixing.T*h
    assert a.T*u+mixing.T*h == c.T*h == sp.zeros(3, 1)
    assert up_example(b, x, [1, 0, 0]).det() == 6
    assert down_example(b, x, h).det() == 6*81**3


def test_nine_matrix_units():
    b, x = sp.Matrix([1, 2, 0]), sp.Matrix([1, 2, 3])
    h, v = sp.eye(3).col(0), sp.eye(3).col(2)
    assert sp.Matrix.hstack(*(shift(b, i) for i in range(3))).det() == 9
    up, down = matrix_bases(b, x, h, v)
    z = sp.Symbol("z")
    clock, inverse = sp.diag(1, z, z**2), sp.diag(1, z**2, z)
    cyclic = sp.Matrix.hstack(*(shift(sp.eye(3).col(i), 1) for i in range(3)))
    for p, n in [(clock, inverse), (cyclic, cyclic)]:
        rotated = matrix_bases(n*b, p*x, n*h, p*v)
        for before, after in zip((up, down), rotated, strict=True):
            for m, r in zip(before, after, strict=True):
                assert all(sp.rem(sp.expand(t), z*z+z+1, z) == 0 for t in p.T*r*p-m)
    # Exact inverse maps reconstruct arbitrary targets with the same b,x,h,v.
    yu = sp.diag(1, 2, 3)
    yd = sp.Matrix([[1, 1, 0], [0, 1, 1], [sp.I, 0, 1]])
    for terms, target in [(up, yu), (down, yd), (down, sp.diag(3, 2, 1))]:
        linear = sp.Matrix.hstack(*(m.reshape(9, 1) for m in terms))
        assert linear.rank() == 9
        weights = linear.inv()*target.reshape(9, 1)
        assert sum((w*m for w, m in zip(weights, terms, strict=True)), sp.zeros(3)) == target
    a, d = yu*yu.H, yd*yd.H
    assert (a*d-d*a).det() == 240*sp.I


def test_one_current_response():
    base, enhanced = load("boost"), load("enhanced")
    # Fourier conjugation of the two traceless Cartan eigenvectors.
    z = sp.Symbol("z")
    fourier = sp.Matrix(3, 3, lambda i, j: z**(i*j))
    dual = sp.Matrix(3, 3, lambda i, j: z**((-i*j) % 3))/3
    units = sp.eye(3)
    roots = set()
    for sign in (-1, 1):
        diagonal = sp.diag(*(z**((sign*j) % 3) for j in range(3)))
        current = (fourier*diagonal*dual).applyfunc(
            lambda t: sp.rem(sp.expand(t), z*z+z+1, z))
        assert current == sp.Matrix(3, 3, lambda i, j, s=sign: int((i+s-j) % 3 == 0))
        roots.update(tuple(6*(units.col(i)-units.col(j))) for i, j in product(range(3), repeat=2)
                     if current[i, j])
    assert len(roots) == 6 and (0, 0, 0) not in roots
    legs = [sorted(tuple(r[-1][4:]) for r in enhanced if r[:4] == base[j][:4])
            for j in (101, 61, 105, 49)]
    allowed = {}
    for labels in product(range(3), repeat=3):
        q = tuple(-sum(values) for values in zip(*(leg[i] for leg, i in
                  zip(legs, (*labels, 0), strict=True)), strict=True))
        if q in roots:
            allowed[labels] = q
    assert allowed == {(i, i, i): tuple(-3*t for t in legs[0][i]) for i in range(3)}

    x = sp.Matrix(sp.symbols("x:3"))
    t, a, d = sp.symbols("t a d")
    matrix = mass_pencil(x, t*d, a, -a)
    slope = sp.diff(matrix.det(), t).subs(t, 0)
    assert sp.expand(slope - a**2*d*sum(w**3 for w in x)) == 0
    assert slope.subs(dict(zip(x, (1, 2, 3), strict=True))) == 36*a**2*d
    assert matrix.subs(t, 0).adjugate() == a**2*x*x.T


def test_diagonal_bulk_period():
    raw, base = load("lattice"), load("boost")
    g, fixed = [sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "fixed")]
    metric = fixed*g*fixed.T
    assert metric[:4, 4:].is_zero_matrix
    legs = [base[j] for j in (101, 61, 105, 49)]
    assert [r[0] % 3 for r in legs] == [2, 2, 2, 0]
    assert legs[-1][1][4:] == [0]*6
    for _, q, _, energy, _ in legs:
        p = sp.Matrix(q)/6
        assert p.dot(metric.inv()*p) == sp.Rational(energy, 3)
    enhanced = load("enhanced")
    for leg in legs[:3]:
        momenta = [sp.Matrix(r[-1][4:])/6 for r in enhanced if r[:4] == leg[:4]]
        assert len(momenta) == 3
        assert all((-3*p).dot(p) == -sp.Rational(2, 3) for p in momenta)
    # z = w^3 at 0,1. At infinity z = w^(-3). Orders of z^n dz/y^j.
    modes = []
    for j in range(3):
        if 2-j >= 0:
            modes.extend((j, n) for n in range((2*j-4)//3+1))
    assert modes == [(2, 0)]
    a = sp.Rational(2, 3)
    # Schwinger parameters. Check the exponents and the beta integral.
    assert 2*a-1 == 1-a == sp.Rational(1, 3)
    integral = sp.pi*sp.gamma(2*a-1)*sp.gamma(1-a)**2/(sp.gamma(a)**2*sp.gamma(2-2*a))
    assert integral == sp.pi*(sp.gamma(1-a)/sp.gamma(a))**3
    # Independent angular expansion inside the unit disc and its inversion.
    coeff, partial, stop = 1., 0., 12000
    for n in range(stop):
        partial += coeff**2/(2*n+2/3)
        coeff *= (n+2/3)/(n+1)
    remainder = float(integral/(4*sp.pi))-partial
    assert 0 < remainder < 0.75*(stop-1)**(-2/3)


def test_axial_doublet_zero():
    """R2362. A family of effective coefficient choices, not a modulus."""
    t, z = sp.symbols("t z")
    b1, b2, x1, x2 = variables = sp.symbols("b1 b2 x1 x2")
    b, x = sp.Matrix([1, b1, b2]), sp.Matrix([1, x1, x2])

    def tensors(b, x):
        products = [b[i]*x[i] for i in range(3)]
        c = sp.diag(*(products[i]+products[(i+1) % 3] for i in range(3)))
        sums = [sum(b[(i+j) % 3]**3*x[i]**3 for i in range(3)) for j in range(3)]
        third = sum(products[i]**2*products[(i+1) % 3] for i in range(3))
        return sp.Matrix([sums[1]-t**3*sums[0], sums[2]-t**3*sums[0], third]), c

    sources, c = tensors(b, x)
    cycle = sp.eye(3)[:, [1, 2, 0]]
    for p, n in [(cycle, cycle), (sp.diag(1, z, z**2), sp.diag(1, z**2, z))]:
        shifted, moved = tensors(n*b, p*x)
        for diff in (shifted-sources, p.T*moved*n-c):
            assert all(sp.rem(sp.expand(v), z**2+z+1, z) == 0 for v in diff)

    point = {b1: t, b2: t, x1: 0, x2: 0}
    equations = sources.col_join(sp.Matrix([c.det()]))
    assert equations.subs(point) == sp.zeros(4, 1)
    assert equations.jacobian(variables).subs(point).det() == 9*t**6
    assert c.subs(point) == sp.diag(1, 0, 1)
    v = sp.eye(3)[:, 1]
    a = mass_pencil(x.subs(point), 1, 1, 1)
    assert a.det() == -1
    other = sp.Matrix(3, 3, sp.symbols("m:9"))
    u = -a.T.inv()*other.T*v
    assert a.T*u+other.T*v == c.subs(point).T*v == sp.zeros(3, 1)
    enhanced = mass_pencil(x.subs(point), 0, 1, -1)
    assert enhanced.rank() == 2 and enhanced[:, 0] == sp.zeros(3, 1)
    assert (other.T*v)[0] == other[1, 0]


def test_higgs_tilt():
    """R2363. Weight of a Higgs tilt and a symmetry-allowed mixed correction."""
    from strings4d.tri_cycle_block import channels

    t, h, delta = sp.symbols("t h delta")
    b, x, direction = sp.Matrix([1, t, t]), sp.Matrix([1, 0, 0]), sp.Matrix([1, h, h])
    matrix = sp.zeros(3)
    values = {}
    for j, ((q, u, c, k, v, w), _) in enumerate(channels()):
        if q:
            continue
        a = sp.Symbol(f"a{j}")
        values[a] = j+1
        for i in range(3):
            matrix[i, (u+i) % 3] += a*x[(c+i) % 3]*direction[(k+i) % 3]*b[(v+i) % 3]*b[(w+i) % 3]
    assert matrix[0, 0] == 0
    for i in (1, 2):
        for entry in (matrix[0, i], matrix[i, 0]):
            assert set(sp.Poly(entry, t, h).monoms()) == {(2, 0), (1, 1)}
    mixed = up_example(b, x, direction)
    assert mixed == sp.diag(1+2*h*t**2, 0, 0)
    det = (matrix.subs(values)+delta*mixed).det().expand()
    assert det.subs(t, 0) == -165*delta
    assert det.subs(delta, 0).coeff(t, 2) == 3843*h**2
    assert det.subs({delta: 0, h: 0}) == 3625*t**4
    slope = sp.Symbol("s")
    assert det.subs({delta: 0, h: slope*t}).expand().coeff(t, 4) == 3843*slope**2+7472*slope+3625


def test_axial_compatibility():
    """R2364. Four clock-neutral cubic coordinates and two transverse controls."""
    import itertools

    allowed = {powers for powers in itertools.product(range(4), repeat=3)
               if sum(powers) == 3 and (powers[1]+2*powers[2]) % 3 == 0}
    assert allowed == {(3, 0, 0), (0, 3, 0), (0, 0, 3), (1, 1, 1)}
    t, alpha, beta = sp.symbols("t alpha beta")
    # Replace the third source of R2362 by itself plus prod(b)*sum(x_i^3)
    # minus (t^2 + alpha)*S0. Add beta*b[i+2]*x[i+2] to each diagonal.
    sources = sp.Matrix([[-t**3, 1, 0, 0], [-t**3, 0, 1, 0], [-t**2-alpha, 0, 0, 1]])
    kernel = sp.Matrix([(-1)**j*sources[:, [i for i in range(4) if i != j]].det()
                        for j in range(4)])
    assert sources*kernel == sp.zeros(3, 1) and kernel[0] == 1
    relation = kernel[3]**3-sp.prod(kernel[:3])
    fourth = sp.Matrix([[beta, 0, 0, 0]])
    conditions = sp.Matrix([relation, (fourth*kernel)[0]])
    assert conditions.subs({alpha: 0, beta: 0}) == sp.zeros(2, 1)
    assert conditions.jacobian([alpha, beta]).subs({alpha: 0, beta: 0}).det() == 3*t**4
