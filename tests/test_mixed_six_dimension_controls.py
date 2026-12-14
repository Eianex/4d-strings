from itertools import product

from sympy import eye

from strings4d.mixed_six_dimension_controls import (
    control_seed_period,
    leech_dimension_control,
    leech_rank_four_discriminant_cases,
    right_data,
)
from strings4d.mixed_six_modular import discriminant_factors
from strings4d.mixed_six_modules import fixed_lattice, kernel_rows, poisson_multiplicity


def test_rank_four_rootless_discriminant_leaves_only_the_scaled_unimodular_case():
    assert leech_rank_four_discriminant_cases() == {2: [], 3: [81], 6: []}


def test_leech_dimension_controls_pass_lift_and_one_loop_period_checks():
    for dim, expected in ((5, (3, 3, 1)), (6, (1, 1, 1))):
        gram, g = leech_dimension_control(dim)
        right = right_data(dim)[1]
        assert right**3 == eye(right.rows)
        assert gram.rows == 36 - 2 * dim
        i = eye(g.rows)
        assert g**6 == i and g**2 != i and g**3 != i
        assert not any(t % 2 for t in (g**3 * gram).diagonal())
        for k, (det, mult) in enumerate(zip((1296, 729, 256), expected, strict=True), 1):
            fk = fixed_lattice(g**k)
            jk = fk * gram * fk.T
            assert abs(jk.det()) == det
            if k == 1:
                assert discriminant_factors(jk) == (6,) * 4
                assert control_seed_period(dim, 1, jk, c=3, multiple=3, period=2)
            if k == 2:
                p = fk * g * gram * fk.T
                assert p == p.T and not any(t % 2 for t in p.diagonal())
            assert control_seed_period(dim, k, jk)
            assert control_seed_period(dim, k, jk, c=0)
            mov = kernel_rows(gram * fk.T)
            d = abs((mov * (i - g**k) * gram * mov.T * (mov * gram * mov.T).inv()).det())
            assert poisson_multiplicity(d, det) == mult


def test_right_active_charge_filter_for_all_supersymmetric_orders_above_4d():
    from fractions import Fraction as Q

    cases = {
        2: ({Q(0)}, {Q(-1), Q(0), Q(1)}, {Q(0)}),
        3: ({Q(-1, 3)}, {Q(1, 3)}, {Q(-1), Q(0), Q(1)}),
        6: ({Q(-2, 3)}, {Q(-1, 3)}, {Q(0)}),
    }
    for m, expected in cases.items():
        v = (0, 0, Q(1, m), Q(-1, m))
        for k in (1, 2, 3):
            eta = [(k * z) % 1 for z in v]
            limit = 1 - sum(z * (1 - z) for z in eta)
            for odd in (0, 1):
                states = []
                for nums in product(range(-6 + odd, 7, 2), repeat=4):
                    if (sum(nums) % 4) != (0 if odd else 2):
                        continue
                    q = [Q(n, 2) + k * z for n, z in zip(nums, v, strict=True)]
                    if sum(x * x for x in q) <= limit:
                        states.append(q)
                assert {q[2] - q[3] for q in states} == expected[k - 1]
                if not k % m:
                    neutral = [q for q in states if q[2] == q[3]]
                    assert len(neutral) == 4
                    if odd:
                        # Both active spin weights are equal: invariant under the rotation.
                        assert all(abs(q[2]) == Q(1, 2) for q in neutral)
                    else:
                        # Only the four vector polarizations in the spectator space survive.
                        assert all(q[2] == q[3] == 0 for q in neutral)
