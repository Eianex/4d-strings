"""Lattice vertex sign conventions and compatible untwisted lifts (row basis)."""

from sympy import Matrix, zeros
from sympy.matrices.normalforms import hermite_normal_form

from .mixed_six_cusp_glue import restriction
from .mixed_six_modules import fixed_lattice
from .mixed_six_wilson import winding_right_inverse


def sign_cocycle(gram):
    """Exponent of a bimultiplicative sign cocycle for an even lattice."""

    def entry(i, j):
        if i > j:
            return gram[i, j]
        return gram[i, i] / 2 if i == j else 0

    return Matrix(gram.rows, gram.cols, entry)


def quadratic_sign(diff):
    """Quadratic primitive of an alternating bilinear form over F2."""
    dd = diff.applyfunc(lambda z: z % 2)
    if dd != dd.T or any(dd.diagonal()):
        raise ValueError("the difference is not alternating modulo two")
    upper = Matrix(dd.rows, dd.cols, lambda i, j: dd[i, j] if i < j else 0)
    return lambda x: (x * upper * x.T)[0] % 2


def extend_character(rows, values):
    """Extend prescribed generator phases to a rational character of the ambient span."""
    if not rows.rows:
        return zeros(rows.cols, 1)
    basis = hermite_normal_form(rows.T).T
    right = basis.T * (basis * basis.T).inv()
    coords = rows * right
    assert coords * basis == rows and all(v.is_integer for v in coords)
    phase = right * winding_right_inverse(coords) * values
    if not all(v.is_integer for v in rows * phase - values):
        raise ValueError("generator phases do not respect the relations")
    return phase


def _standard_correction(action, raw):
    fixed = fixed_lattice(action)
    return extend_character(fixed, Matrix([(-raw(fixed[i, :]) / 2) % 1 for i in range(fixed.rows)]))


def compatible_standard_lifts(gram, action, cover, common):
    """Sign transport between two lattice vertex algebras and their common sublattice.

    Returns the two cocycles, lift phases on each lattice in its coordinates,
    and the vertex sign exponent on the common lattice in its own coordinates.
    This is an untwisted vertex-algebra statement, not a choice of twisted vacuum phases.
    """
    base = sign_cocycle(gram)
    upstairs = sign_cocycle(cover * gram * cover.T)
    covact = restriction(cover, action)
    subact = restriction(common, action)
    inc = common * cover.inv()
    cmp = quadratic_sign(common * base * common.T - inc * upstairs * inc.T)
    raw = quadratic_sign(action * base * action.T - base)
    raw_c = quadratic_sign(covact * upstairs * covact.T - upstairs)
    corr_c = _standard_correction(covact, raw_c)

    def lift_c(x):
        return (raw_c(x) / 2 + (x * corr_c)[0]) % 1

    want = Matrix(
        [
            (lift_c(inc[i, :]) - raw(common[i, :]) / 2 - cmp(subact[i, :]) / 2) % 1
            for i in range(common.rows)
        ]
    )
    fixed = fixed_lattice(action)
    target = (
        Matrix.vstack(want, Matrix([(-raw(fixed[i, :]) / 2) % 1 for i in range(fixed.rows)]))
        if fixed.rows
        else want
    )
    corr = extend_character(Matrix.vstack(common, fixed), target)

    def lift(x):
        return (raw(x) / 2 + (x * corr)[0]) % 1

    return base, upstairs, lift, lift_c, cmp


def reflection_radical_exponent(w, turn, gram, cocycle, phase_turn, momentum):
    """Phase of U_(w-wT) on a fixed-momentum fiber, with positive leg factors stripped."""
    wt = w * turn
    x = w - wt
    fixed = (w + wt) / 2
    return (
        phase_turn(w)
        + (fixed * gram * fixed.T)[0] / 2
        - (fixed * gram * momentum.T)[0]
        + (x * cocycle * wt.T)[0] / 2
    ) % 1


def rotated_inverse_triple_exponent(x, action, cocycle, phase, amplitude, radical):
    """Scalar of P*(bPb^-1)*(b²Pb^-2) for P=exp(2πi A) U_x^-1."""
    ys = [x * action**k for k in range(3)]
    y = -sum(ys, zeros(1, x.cols))
    inv = sum((z * cocycle * z.T)[0] / 2 for z in ys)
    prod = sum((a * cocycle * b.T)[0] / 2 for i, a in enumerate(ys) for b in ys[i + 1 :])
    return (3 * amplitude - 2 * phase(x) - phase(ys[1]) + inv + prod + radical(y)) % 1
