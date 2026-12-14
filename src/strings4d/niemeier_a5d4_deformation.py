"""Charge support of marginal deformations of the diagonal Niemeier model."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from typing import NamedTuple

import sympy as sp

from .leech_plane import D4_BASIS
from .niemeier_a5d4_ascents import AscendedState, _a5_root


class MarginalSupport(NamedTuple):
    sixth_phase: int
    left: tuple[tuple, ...]
    right: tuple[tuple[int, ...], ...]


def _left_modes():
    for start, length in ((0, 6), (5, 6), (10, 3), (15, 3)):
        for step in range(1, length):
            roots = tuple(_a5_root(start, (j+step) % length, j) for j in range(length))
            yield 6 * step // length, roots
    for sign in (-1, 1):
        alpha = (0,) * 20 + tuple(sp.Matrix([[1, sign, 0, 0]]) * D4_BASIS.inv())
        yield 3, (alpha, tuple(-x for x in alpha))


def _d4_modes():
    # Vector-representation eigendirections of the signed three-cycle
    # and the last conjugation, ordered as V=(0, 3, 2, 1) in sixths.
    x, y = sp.eye(8)[:, :4], sp.eye(8)[:, 4:]
    omega = (-1 + sp.I*sp.sqrt(3)) / 2
    zeta = (1 + sp.I*sp.sqrt(3)) / 2
    unit = (
        (x[:, 0:3] * sp.ones(3, 1) / sp.sqrt(3) + sp.I*x[:, 3]) / sp.sqrt(2),
        ((y[:, 0]-y[:, 1]+y[:, 2]) / sp.sqrt(3) + sp.I*y[:, 3]) / sp.sqrt(2),
        (x[:, 0]+sp.conjugate(omega)*x[:, 1]+omega*x[:, 2]) / sp.sqrt(3),
        (y[:, 0]+sp.conjugate(zeta)*y[:, 1]+sp.conjugate(zeta)**2*y[:, 2]) / sp.sqrt(3),
    )
    weights = [(j, 1, vec, phase)
               for j, (vec, phase) in enumerate(zip(unit, (0, 3, 2, 1), strict=True))]
    weights += [(j, -1, vec.conjugate(), -phase) for j, _, vec, phase in weights[:]]
    old_modes = tuple(
        (m, tuple(sp.conjugate(zeta)**(m*j) for j in range(3)) + (0,))
        for m in (1, 3, 5)
    ) + ((3, (0, 0, 0, 1)),)
    for m, coefficients in old_modes:
        roots = []
        for (i, sign_i, u, phase_i), (j, sign_j, v, phase_j) in combinations(weights, 2):
            if i == j or (phase_i + phase_j - m) % 6:
                continue
            # Expand the old Cartan generator sum c_k x_k wedge y_k.
            coefficient = sp.simplify(sum(
                c * sp.conjugate(u[k]*v[k+4] - v[k]*u[k+4])
                for k, c in enumerate(coefficients)
            ))
            if coefficient != 0:
                root = (0,) * 3 + tuple(
                    6*(sign_i*(k == i) + sign_j*(k == j)) for k in range(4)
                )
                roots.append(root)
        yield m, tuple(roots)


def _right_modes():
    for step in (1, 2):
        roots = tuple(
            tuple(6*((k == (j+step) % 3)-(k == j)) for k in range(3)) + (0,) * 4
            for j in range(3)
        )
        yield 2*step, roots
    yield from _d4_modes()


def invariant_marginals() -> tuple[MarginalSupport, ...]:
    """The complexified current-current deformations that commute with g."""
    return tuple(
        MarginalSupport(m, left, right)
        for (m, left), (n, right) in product(tuple(_left_modes()), tuple(_right_modes()))
        if m == n
    )


def _sum_charge(pair_a, pair_b):
    return tuple(tuple(x + y for x, y in zip(a, b, strict=True))
                 for a, b in zip(pair_a, pair_b, strict=True))


def marginal_momentum_counts(groups: tuple[tuple[AscendedState, ...], ...]) -> Counter:
    """Count terms compatible with one or two marginal insertions.

    This compares only the charge supports of the insertions. It applies
    neither their relative coefficients nor the integrated sphere correlator.
    """
    single = {charge for m in invariant_marginals() for charge in product(m.left, m.right)}
    double = {_sum_charge(a, b) for a, b in combinations_with_replacement(tuple(single), 2)}
    zero = (0,) * 24, (0,) * 7
    out: Counter = Counter()
    for parents in product(*groups):
        for a, b, c in product(*(p.components for p in parents)):
            left = tuple(-x - y - z for x, y, z in zip(a.left, b.left, c.left, strict=True))
            right = tuple(-x - y - z for x, y, z in zip(a.right, b.right, c.right, strict=True))
            charge = left, right
            out["terms"] += 1
            if charge in single:
                out["first_order"] += 1
            if charge in double:
                out["second_order"] += 1
                if charge != zero:
                    out["second_order_new"] += 1
    return out
