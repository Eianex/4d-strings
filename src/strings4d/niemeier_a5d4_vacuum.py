"""Finite charge tests for a singlet vacuum of the D4-plane example."""

from collections import Counter
from itertools import combinations

import sympy as sp

from .niemeier_a5d4_spectrum import gauge_labels
from .z6ii_chirality import invariant_basis

# Root-coordinate momenta multiplied by three. The first is untwisted.
VEV_NUMERATORS = (
    (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 0, 0, 0, 0, 0, 0),
    (0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, -1, 0, 0, 0, -1, 0, 0, -1, 1, 0, 0, 0, 0),
    (-1, -1, 0, -1, -1, 1, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 1, 0, 1, -1, 0, 0, 0, 0),
)
VEV_TWISTS = (0, 2, 2)
VEV_H_MOMENTA = ((0, 1, 0), (sp.Rational(1, 3), sp.Rational(2, 3), 0),
                (sp.Rational(1, 3), sp.Rational(2, 3), 0))


def vacuum_charges(model) -> sp.Matrix:
    """Rows are the 22 charges of the three VEVs."""
    basis, _ = invariant_basis(model, 1)
    return sp.Matrix(VEV_NUMERATORS) * model.form[:24, :24] * basis[:, :24].T / 3


class VacuumInsertions:
    """Unique candidate insertion numbers for any collection of external charges."""

    def __init__(self, charges: sp.Matrix):
        self.columns = charges.T
        self.rows = list(charges.rref()[1])
        self.inverse = self.columns[self.rows, :].inv()

    def exponents(self, charge: tuple, twist: int) -> tuple[int, ...] | None:
        """Return gauge- and twist-neutral nonnegative VEV powers, if they exist."""
        target = -sp.Matrix(charge)
        powers = self.inverse * target[self.rows, :]
        if any(not x.is_integer or x < 0 for x in powers):
            return None
        if self.columns * powers != target:
            return None
        if (twist + sum(t * n for t, n in zip(VEV_TWISTS, powers, strict=True))) % 6:
            return None
        return tuple(int(n) for n in powers)


def _with_vev_h(h: tuple, powers: tuple[int, ...]) -> tuple:
    return tuple(
        x + sum(n * vev[i] for n, vev in zip(powers, VEV_H_MOMENTA, strict=True))
        for i, x in enumerate(h)
    )


def f_term_candidates(charges: sp.Matrix, fields: Counter) -> list:
    """Gauge- and twist-allowed superpotential terms with at most one non-VEV field.

    At least two VEV insertions are necessary because the point of expansion
    has a supersymmetric massless spectrum. All powers are searched at once.
    """
    insertions = VacuumInsertions(charges)
    out = []
    for q, twist, h in fields:
        powers = insertions.exponents(q, twist)
        if powers is not None and sum(powers) >= 2:
            out.append((q, twist, powers, _with_vev_h(h, powers)))
    return out


def _colour_fields(model, fields: Counter) -> dict:
    basis, gram = invariant_basis(model, 1)
    dual = gram.inv() * basis[:, :24]
    out = {}
    for q, twist, h in fields:
        labels = gauge_labels(sp.Matrix([q]) * dual)
        if any(labels[0] + labels[1]):
            out[q, twist, h] = labels
    return out


def chiral_colour_weights(model, charges: sp.Matrix, fields: Counter) -> Counter:
    """Net chiral gauge weights under the generators preserved by all VEVs."""
    unbroken = sp.Matrix.hstack(*charges.nullspace())
    grouped: Counter = Counter()
    for key, labels in _colour_fields(model, fields).items():
        q, _, _ = key
        remaining = tuple(sp.Matrix([q]) * unbroken)
        grouped[remaining, labels] += fields[key]
    out: Counter = Counter()
    for (q, (a, b, j)), count in grouped.items():
        conjugate = tuple(-x for x in q), (tuple(-x for x in a), tuple(-x for x in b), -j)
        if count > grouped[conjugate]:
            out[a, b, j] += count - grouped[conjugate]
    return out


def colour_mass_candidates(model, charges: sp.Matrix, fields: Counter) -> Counter:
    """Necessary gauge, twist and H-momentum conditions for colour mass terms.

    Counts distinct weight entries by pair of twists and VEV powers. For a
    degree-d sphere superpotential term, d-3 picture changers can supply at
    most d-3 units of change in the sum of absolute H charges.
    """
    insertions = VacuumInsertions(charges)
    out: Counter = Counter()
    for (q, t, h), (p, u, s) in combinations(_colour_fields(model, fields), 2):
        total = tuple(a + b for a, b in zip(q, p, strict=True))
        powers = insertions.exponents(total, t + u)
        if powers is None or sum(powers) == 0:
            continue
        right = _with_vev_h(tuple(a + b for a, b in zip(h, s, strict=True)), powers)
        if sum(abs(v - 1) for v in right) <= sum(powers) - 1:
            out[tuple(sorted((t, u))), powers] += 1
    return out
