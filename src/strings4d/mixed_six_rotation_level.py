"""Exact cyclic Ramond level periods for the two commuting lifts."""

from math import gcd, lcm

from sympy import Matrix, Rational, eye

from .mixed_six_modules import fixed_lattice

# Six internal right-moving bosons, angles (1,2,-3)/6. The extra rotation
# acts trivially on the right, and the two transverse bosons are untwisted.
RIGHT_TRACES = (6, -2, 0, -2, 0, -2)


def left_vacuum_data(action, g_power):
    """Real eigenmode counts of orders two, three, six, and the left vacuum weight."""
    right = [RIGHT_TRACES[k * g_power % 6] for k in range(4)]
    size, tr1, tr2, tr3 = [(action**k).trace() - right[k] for k in range(4)]
    pair_sum = (size - tr2) / 3
    pair_diff = (tr3 - tr1) / 3
    n2 = (size - 2 * pair_sum - tr1 - pair_diff) / 2
    n3, n6 = pair_sum + pair_diff, pair_sum - pair_diff
    counts = (n2, n3, n6)
    if any(not x.is_integer or x < 0 for x in counts):
        raise ValueError("invalid real eigenmode multiplicities")
    weight = n2 / 16 + n3 / 18 + 5 * n6 / 144
    return tuple(map(int, counts)), weight


def cyclic_geometry(gram, g, t, a, b):
    """Order, fixed lattice, dual Gram, and oscillator data for g^a t^b."""
    order = lcm(6 // gcd(6, a), 3 // gcd(3, b))
    action = g**a * t**b
    if action**order != eye(g.rows):
        raise ValueError("inconsistent product order")
    basis = fixed_lattice(action)
    dual = (basis * gram * basis.T).inv()
    counts, weight = left_vacuum_data(action, a)
    return order, basis, dual, counts, weight


def product_phase(x, g, t, a, b, phase_g, phase_t):
    """Phase on a vertex acted on by g^a and then t^b."""
    phase = 0
    for _ in range(a):
        phase += phase_g(x)
        x = x * g
    for _ in range(b):
        phase += phase_t(x)
        x = x * t
    return phase % 1


def fixed_character(basis, g, t, a, b, phase_g, phase_t):
    """Restriction of the lifted product to the fixed lattice."""
    return Matrix(
        [[product_phase(basis[i, :], g, t, a, b, phase_g, phase_t) for i in range(basis.rows)]]
    )


def cyclic_level_residue(order, dual, weight, eta):
    """Constant, unit-coordinate and quadratic-difference residues.

    In a dual basis the squared norm is (n+eta) Q (n+eta)^T, where
    eta gives the shift pairings with the original fixed basis.
    """
    half = Rational(1, 2)
    shift = eta * dual
    zero = (order * (weight + half * (shift * eta.T)[0])) % 1
    step = tuple((order * (half * dual[i, i] + shift[i])) % 1 for i in range(dual.rows))
    second = tuple((order * x) % 1 for x in dual)
    return zero, step, second


def right_t_period(order, g_power):
    """Right spin-field T period for both D4 vector and spinor classes.

    N times the twist is in the D4 root lattice; all allowed unshifted
    H-charges have squared norm / 2 = 1/2 modulo one.
    """
    nu = tuple(Rational(g_power * a, 6) for a in (0, 1, 2, -3))
    if any(not (order * a).is_integer for a in nu) or order * sum(nu) % 2:
        return False
    angles = tuple(a % 1 for a in nu)
    boson = sum(a * (1 - a) for a in angles) / 2
    return (order * (boson + sum(a**2 for a in nu) / 2)).is_integer
