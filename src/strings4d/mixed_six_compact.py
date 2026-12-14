"""Periods and a phase-independent saddle bound for the geometric 6–3–2 block."""

from math import exp

from sympy import Matrix, eye

from .mixed_six_cusp import saturate
from .mixed_six_cusp_glue import TorsionLabels


def primitive_plane(theta):
    """Integral winding vectors in the real primitive sixth-root plane."""
    phi = theta**2 - theta + eye(theta.rows)
    if len(phi.T.nullspace()) != 2 or theta**6 != eye(theta.rows):
        raise ValueError("expected an order-six action with one primitive plane")
    return saturate(Matrix.hstack(*phi.T.nullspace()).T).lll()


def common_point_periods(theta):
    """Periods of equivariant affine maps with all three local labels equal to zero.

    Once the order-six point is chosen as origin, a cover period w is in
    the primitive plane. Its order-three and order-two local labels are
    the classes of w in the respective translation quotients.
    """
    plane = primitive_plane(theta)
    images = [TorsionLabels(theta**k) for k in (2, 3)]
    congruences = []
    moduli = []
    for image in images:
        for i, d in enumerate(image.divisors):
            if d > 1:
                congruences.append((plane * image.change).col(i))
                moduli.append(d)
    if not congruences:
        return plane
    d = Matrix.diag(*moduli)
    c = Matrix.hstack(*congruences)
    kernel = saturate(Matrix.hstack(*Matrix.vstack(c, -d).T.nullspace()).T)
    return (kernel[:, :2] * plane).lll()


def hexagonal_tail_bound(s: float) -> float:
    """Upper bound on sum exp(-s*(a*a+a*b+b*b)) away from (0,0)."""
    if s <= 0:
        raise ValueError("the shortest nonzero action must be positive")
    q = exp(-s / 2)
    return 4 * q / (1 - q) ** 2 if q < 1 else float("inf")


def hexagonal_parity_tail(s: float, cutoff: int = 5) -> tuple[float, float]:
    """Bound Q>1 weights separately on 2P and its complement.

    The same (small) exterior bound is added to both partial sums.
    """
    if s <= 0 or cutoff < 1:
        raise ValueError("require positive action and cutoff")
    box = range(-cutoff, cutoff + 1)
    even, odd = 0.0, 0.0
    for a in box:
        for b in box:
            q = a * a + a * b + b * b
            if q <= 1:
                continue
            if a % 2 or b % 2:
                odd += exp(-s * q)
            else:
                even += exp(-s * q)
    n = cutoff + 1
    r = exp(-s / 2)
    if r == 1:
        return float("inf"), float("inf")
    outside = 4 * exp(-s * n * n / 2) * (1 + r) / ((1 - exp(-s * n)) * (1 - r))
    return even + outside, odd + outside
