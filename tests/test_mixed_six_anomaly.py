"""Sector-resolved charge checks for all eight chiral Leech shifts."""

from itertools import combinations_with_replacement

import pytest
from sympy import Matrix, Rational, expand, prod, symbols, zeros

from strings4d.mixed_six_anomaly import (
    charged_half_turn_exponents,
    fixed_charge_shell,
    g3_fixed_massless_fibre,
    triplet_blocks,
)
from strings4d.z6ii_chirality import (
    invariant_basis,
    model,
    shift_cosets,
)


@pytest.fixture(scope="module")
def shifted_leech():
    m = model(1728)
    return m, [a for k, a in sorted(shift_cosets(m).items()) if any(k)]


def cubic_tensor(rows):
    return tuple(
        sum(w[i] * w[j] * w[k] for w in rows)
        for i, j, k in combinations_with_replacement(range(6), 3)
    )


def test_order_two_is_needed_without_axions_or_changes_to_charged_spectrum(shifted_leech):
    m, shifts = shifted_leech
    gi = invariant_basis(m, 1)[1].inv()
    assert len(shifts) == 8
    for a in shifts:
        shell = fixed_charge_shell(m, 1, a, Rational(1, 3))
        assert set(shell.values()) == {Rational(1, 3)}
        charges = list(shell)
        blocks = triplet_blocks(charges, gi)
        g = [Matrix([q]) for q in charges] * 3
        g3 = [-3 * w for tri in blocks for w in tri]
        assert sum(g, zeros(1, 6)) == sum(g3, zeros(1, 6)) == zeros(1, 6)
        assert any(cubic_tensor(g))
        assert not any(cubic_tensor(g + g3))
        assert fixed_charge_shell(m, 2, a, Rational(2, 3)) == {}
        fibre = g3_fixed_massless_fibre(m, a)
        charged = {tuple(w) for v in g3 for w in (v, -v)}
        assert fibre == {**dict.fromkeys(charged, 2), (0,) * 6: 16}


def test_truncated_cubic_is_smooth_and_has_an_explicit_three_factor_decomposition():
    xy = [(x, y) for x, y in zip(symbols("x:3"), symbols("y:3"), strict=True)]
    p = sum(sum(t**3 for t in (x, y, -x - y)) for x, y in xy)
    assert expand(p + 3 * sum(prod((x, y, x + y)) for x, y in xy)) == 0
    for x, y in xy:
        # x(2y+x)=y(2x+y)=0 only at x=y=0 (over C, too).
        assert expand(p.diff(x) + 3 * y * (2 * x + y)) == 0
        assert expand(p.diff(y) + 3 * x * (2 * y + x)) == 0
        assert Matrix([[2, 1], [1, 2]]).det() == 3


def test_exact_charged_half_turn_trace_for_every_coset(shifted_leech):
    m, shifts = shifted_leech
    gram = invariant_basis(m, 1)[1]
    gi = gram.inv()
    for a in shifts:
        blocks = triplet_blocks(list(fixed_charge_shell(m, 1, a, Rational(1, 3))), gi)
        positive = {tuple(-3 * w) for tri in blocks for w in tri}
        fibre = g3_fixed_massless_fibre(m, a)
        charged = set(fibre) - {(0,) * 6}
        for p, (plus, minus) in charged_half_turn_exponents(gram, a, charged):
            # For massless states T identifies Tr(g^4)=Tr(g) and unitarity
            # then gives Tr(g^2)=conj(Tr(g)). Projection is (2+4 Re Tr)/6.
            assert (plus, minus) == (
                (Rational(5, 6), Rational(1, 2))
                if p in positive
                else (Rational(1, 2), Rational(1, 6))
            )
