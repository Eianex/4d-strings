"""Exact charge tensors of the mixed-six massless walls."""

from itertools import combinations

from sympy import Matrix, diag, eye, ones, zeros

from strings4d.mixed_six_gauge_threshold import (
    beta_operator,
    invariant_metric,
    wall_charge_rows,
)
from strings4d.mixed_six_massless_locus import shared_odd_configuration
from strings4d.mixed_six_neutral import SHIFT3
from strings4d.mixed_six_z6ii import charged_one


def test_wall_charges_are_two_orthogonal_centered_triangles_in_every_coset():
    _, parts = shared_odd_configuration()
    order = [i for part in parts for i in part]
    corner = (3 * eye(3) - ones(3)) / 6
    metric = invariant_metric()
    base = wall_charge_rows((1, 1, 1))
    for signs in SHIFT3:
        rows = wall_charge_rows(signs)
        assert rows == base * diag(*(s for s in signs for _ in range(2)))
        assert len({tuple(row) for row in rows.tolist()}) == 6
        assert {tuple(-q for q in row) for row in rows.tolist()} <= {
            tuple(Matrix([q])) for q in charged_one(signs)
        }
        rows = rows[order, :]
        assert rows * metric * rows.T == diag(corner, corner)
        assert ones(1, 3) * rows[:3, :] == ones(1, 3) * rows[3:, :] == zeros(1, 6)


def test_logarithmic_weight_on_each_wall_and_on_triangle_intersections():
    _, parts = shared_odd_configuration()
    rows = wall_charge_rows((1, 1, 1))
    tensors = [beta_operator(rows[i, :]) for i in range(6)]
    for a in tensors:
        assert a.rank() == 1 and a.trace() == 2 and a * a == 2 * a
    for part in parts:
        a = beta_operator(rows[list(part), :])
        assert a.rank() == 2 and a.trace() == 6 and a * a == 3 * a
    full = beta_operator(rows)
    assert full == sum(tensors, zeros(6))
    assert full.rank() == 4 and full.trace() == 12 and full * full == 3 * full

    # Count exactly the rank on admissible simultaneous wall intersections.
    # A two-element subset in one triangle forces all three.
    ranks = {}
    for k in range(7):
        for js in combinations(range(6), k):
            if any(len(set(js).intersection(p)) == 2 for p in parts):
                continue
            op = beta_operator(rows[list(js), :] if js else zeros(0, 6))
            ranks.setdefault(k, set()).add(op.rank())
    assert ranks == {0: {0}, 1: {1}, 2: {2}, 3: {2}, 4: {3}, 6: {4}}
