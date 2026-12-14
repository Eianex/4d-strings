"""Certificates for the simultaneous rotation of the two order-three walls."""

from sympy import GF, Matrix, diag, eye, zeros
from sympy.polys.matrices import DomainMatrix

from .mixed_six_cyclotomic_glue import cyclotomic_lattices
from .mixed_six_phase import (
    _standard_correction,
    quadratic_sign,
    sign_cocycle,
)
from .mixed_six_reflection_glue import fixed_triangles
from .mixed_six_reflectors import embedded_wall_normals, reflection_matrix
from .z6ii_chirality import _reduced, invariant_basis, shift_cosets


def rotation_candidates(m, certificates):
    """Build integral-basis maps using small certificates on L1 and L3."""
    g, gram = m.action_in_basis(), m.gram
    blocks = cyclotomic_lattices(g)
    l1 = fixed_triangles(blocks[1], gram)
    l3 = blocks[3]
    coords3 = l3 * m.coords
    positive_metric = diag(m.form[:24, :24], -m.form[24:, 24:])
    red, _ = _reduced(coords3 * positive_metric * coords3.T)
    l3 = red * l3
    p1, p3 = [gram * b.T * (b * gram * b.T).inv() for b in (l1, l3)]
    odd = embedded_wall_normals(m)
    base = eye(g.rows)
    for i in (0, 1, 2, 4):
        base *= reflection_matrix(odd[i, :], gram)
    for a1, a3 in certificates:
        t = base + p1 * (Matrix(6, 6, a1) - eye(6)) * l1
        t += p3 * (Matrix(10, 10, a3) - eye(10)) * l3
        if not all(x.is_integer for x in t):
            raise ValueError("the block actions did not glue integrally")
        yield t.applyfunc(int)


def chiral_shifts(m):
    """Representatives in integral Narain coordinates."""
    h, _ = invariant_basis(m, 1)
    h = h * m.form * m.coords.T * m.gram.inv()
    return {a: Matrix([a]) * h / 6 for a in shift_cosets(m).values() if any(a)}


def phase_character_six(equations, phases):
    """Solve for a character with denominators dividing six."""
    rhs = phases * 6
    if not all(x.is_integer for x in rhs):
        raise ValueError("the phase equations are not in sixths")
    augmented = equations.row_join(rhs).applyfunc(int)
    solutions = []
    for p in (2, 3):
        data = DomainMatrix.from_Matrix(augmented).convert_to(GF(p))
        reduced, pivots = data.rref()
        if equations.cols in pivots:
            raise ValueError("no character with denominator six")
        col = zeros(equations.cols, 1)
        reduced = reduced.to_Matrix()
        for i, j in enumerate(pivots):
            col[j] = reduced[i, -1]
        solutions.append(col)
    c = (3 * solutions[0] + 4 * solutions[1]).applyfunc(lambda x: x % 6) / 6
    if any(not v.is_integer for v in equations * c - phases):
        raise ValueError("bad character reconstruction")
    return c


def commuting_lift_phases(gram, g, t, shift):
    """Phases in turns for an order-three lift commuting with the shifted g.

    The commutator and cube are characters, so basis rows suffice for both
    constraints. This constructs an action on the parent lattice vertices,
    not on the twisted ground-state fibres of the gauged model.
    """
    eps = sign_cocycle(gram)
    raw_g = quadratic_sign(g * eps * g.T - eps)
    raw_t = quadratic_sign(t * eps * t.T - eps)
    cg = _standard_correction(g, raw_g) + gram * shift.T
    unit = eye(g.rows)
    square = t**2

    def phase_g(x):
        return (raw_g(x) / 2 + (x * cg)[0]) % 1

    def phase_t0(x):
        return raw_t(x) / 2

    basis = [unit[i, :] for i in range(unit.rows)]
    comm = [(phase_t0(x) + phase_g(x * t) - phase_g(x) - phase_t0(x * g)) % 1 for x in basis]
    cube = [(-phase_t0(x) - phase_t0(x * t) - phase_t0(x * square)) % 1 for x in basis]
    data = Matrix.vstack(g - unit, unit + t + square).applyfunc(int)
    ct = phase_character_six(data, Matrix(comm + cube))

    def phase_t(x):
        return (phase_t0(x) + (x * ct)[0]) % 1

    return phase_g, phase_t
