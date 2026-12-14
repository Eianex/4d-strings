"""Neutral mixed cyclic oscillator budgets and half-turn vacuum phases."""

from collections import Counter
from fractions import Fraction as Q

from sympy import Matrix, Poly, eye
from sympy.matrices.normalforms import hermite_normal_form

from .mixed_six_cusp import root_rows
from .mixed_six_dimension_gauge import bounded_quadratic_rows
from .mixed_six_g3_character import H, _inverse_eta
from .mixed_six_modular import H_TWIST
from .mixed_six_modules import fixed_lattice, poisson_multiplicity
from .mixed_six_rotation_level import left_vacuum_data
from .z6ii_chirality import _reduced


def mixed_cyclic_primitive_shell(gram, c):
    """Fixed dual scaled by 6, short-shell norms, and unprojected fibre dimension."""
    fixed = fixed_lattice(c)
    fixed_gram = fixed * gram * fixed.T
    _, dual = _reduced(fixed_gram.inv())
    scaled = 6 * dual
    if (
        scaled.rows != 4
        or scaled.det() != 4
        or any(not v.is_integer for v in scaled)
        or any(v % 2 for v in scaled.diagonal())
    ):
        raise ValueError(
            "fixed dual is not an even rank-four Gram of determinant four after scaling"
        )
    roots = root_rows(scaled)
    root_index = abs(hermite_normal_form(Matrix(roots).T).det())
    hist = Counter(
        Q((Matrix([v]) * dual * Matrix(v))[0]) for v in bounded_quadratic_rows(dual, Q(1, 3))
    )
    cp = c.charpoly()
    x, p = cp.gen, cp.as_poly()
    moving_det = abs(p.exquo(Poly((x - 1) ** fixed.rows, x)).eval(1))
    return scaled, len(roots), root_index, hist, poisson_multiplicity(moving_det, fixed_gram.det())


def mixed_neutral_half_turn_traces(fixed_gram, sign):
    """Tr C and Tr C² at p=0 and the NS weight H in the C³ sector."""
    if sign not in (-1, 1):
        raise ValueError("expected a signed primitive sixth turn")
    if fixed_gram.rows != 4 or fixed_gram.det() != 324:
        raise ValueError("unexpected fixed lattice for the mixed sixth turn")
    if any(v % 3 for v in fixed_gram) or any(v % 6 for v in fixed_gram.diagonal()):
        raise ValueError("nonconstant theta weight at the cusp -1/3")
    lp, ln2 = _inverse_eta({1: 3, 2: -4, 3: 1, 6: 4})
    rp, rn2 = _inverse_eta({1: 2, 2: 1, 6: 1})
    v = tuple(sign * x for x in H_TWIST)
    vector = tuple(h + 3 * a for h, a in zip(H, v, strict=True))
    if any(x.denominator != 1 for x in vector) or sum(vector) % 2 != 1:
        raise ValueError("the characteristic is not in the NS vector class")
    # At -R, c=3, a=-1. All Poisson residue weights equal one, so the
    # rank-four theta coefficient is -3²/sqrt(324), with weight stripped.
    assert Q(3**4, int(fixed_gram.det())) * ln2 * rn2 == 1
    rp += Q(1, 2) + 3 * sum(a * a for a in v) / 2 + sum(h * a for h, a in zip(H, v, strict=True))
    t1 = (lp + Q(1, 2) - rp) % 1
    return t1, (Q(1, 2) - t1) % 1


def cubic_oscillator_characters(c, g_power):
    """C eigenphases on the two oscillator legs, and their dimensions for right g,g²,g³."""
    if g_power != 5:
        raise ValueError("the displayed right spin weights require C to act as g^(-1)")
    counts, weight = left_vacuum_data(c, g_power)
    if counts != (0, 10, 8) or weight != Q(5, 6) or c**6 != eye(c.rows):
        raise ValueError("not a mixed primitive sector of this family")
    # In the C^(-1) sector the change of conformal spin is 1/6,
    # so C^(-1) acts on its creator by e(1/6), i.e. C by e(-1/6).
    # In C³ the NS vacuum with phase e(1/6) likewise needs e(-1/6).
    return (Q(5, 6), Q(5, 6)), (counts[2] // 2, counts[2] // 2)
