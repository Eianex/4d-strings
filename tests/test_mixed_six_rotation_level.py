"""Cyclic level periods, including the products of the two order-three actions."""

from itertools import product

from sympy import Rational

from strings4d.mixed_six_modules import fixed_lattice
from strings4d.mixed_six_rotation import (
    chiral_shifts,
    commuting_lift_phases,
    rotation_candidates,
)
from strings4d.mixed_six_rotation_level import (
    cyclic_geometry,
    cyclic_level_residue,
    fixed_character,
    right_t_period,
)
from strings4d.z6ii_chirality import model
from test_mixed_six_rotation import CERTIFICATES


def test_all_nonidentity_products_pass_cyclic_ramond_level_matching():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    fixed = fixed_lattice(g)
    shifts = chiral_shifts(m)
    tested = 0
    degenerate_budget = []
    for t in rotation_candidates(m, CERTIFICATES):
        cases = {}
        for a, b in product(range(6), range(3)):
            if not (a or b):
                continue
            cases[a, b] = cyclic_geometry(gram, g, t, a, b)
        for h in shifts.values():
            if not all(q.is_integer for q in (h * t - h) * gram * fixed.T):
                continue
            pg, pt = commuting_lift_phases(gram, g, t, h)
            for (a, b), (order, basis, dual, counts, weight) in cases.items():
                eta = fixed_character(basis, g, t, a, b, pg, pt)
                constant, increments, products = cyclic_level_residue(order, dual, weight, eta)
                assert constant == 0 and not any(increments) and not any(products)
                assert right_t_period(order, a)
                tested += 1
                if b and a in (2, 4):
                    degenerate_budget.append(not any(eta))
                    assert counts == (0, 18, 0) and weight == 1
                    assert basis.rows == 6 and abs(dual.det()) == Rational(1, 3**5)
            assert cases[0, 1][-1] == cases[2, 0][-1] == Rational(2, 3)
            assert cases[1, 0][-1] == cases[1, 1][-1] == Rational(5, 6)
    assert tested == 136 and len(degenerate_budget) == 32 and all(degenerate_budget)
