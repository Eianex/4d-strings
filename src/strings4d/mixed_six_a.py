"""Checks for the bosonic neutral (g, g^2, g^3) channel on an active 6-cycle."""
from fractions import Fraction


def deck_rotate(point: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    """Multiplication by tau on C/(Z + tau Z), tau = exp(i pi/3)."""
    a, b = point
    return -b % 1, (a + b) % 1


def diagonal_projection(step: int) -> tuple[tuple[int, ...], ...]:
    """Cycles of g^step, permuted transitively by g; diagonal L/R phases cancel."""
    unseen = set(range(6))
    cycles = []
    while unseen:
        start = min(unseen)
        cycle = [start]
        i = (start + step) % 6
        while i != start:
            cycle.append(i)
            i = (i + step) % 6
        unseen.difference_update(cycle)
        cycles.append(tuple(cycle))
    return tuple(cycles)


def three_bilinears(mixed, holomorphic_pairs):
    """Wick value in one common flat coordinate; mixed is real and constant."""
    return mixed * (6 * mixed**2 + abs(sum(holomorphic_pairs))**2)


def equianharmonic_torus_wick(ctx):
    """Gaussian zero-winding values for the six branch-point choices, no Jacobians."""
    tau = (1 + ctx.j * ctx.sqrt(3)) / 2
    q = ctx.exp(ctx.pi * ctx.j * tau)
    order3 = ((1 + tau) / 3, -(1 + tau) / 3)
    order2 = (ctx.mpf("0.5"), tau / 2, (1 + tau) / 2)
    mixed = -ctx.pi / tau.imag

    def hol(point):
        def theta(z):
            return ctx.jtheta(1, ctx.pi * z, q)

        d0 = theta(point)
        d1 = ctx.diff(theta, point)
        d2 = ctx.diff(theta, point, 2)
        return d2 / d0 - (d1 / d0)**2 - mixed

    return [
        three_bilinears(mixed, (hol(x), hol(y), hol(x - y)))
        for x in order3
        for y in order2
    ]
