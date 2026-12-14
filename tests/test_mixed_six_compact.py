from math import exp, pi, sqrt

from sympy import Matrix, diag, eye

from strings4d.mixed_six_compact import (
    common_point_periods,
    hexagonal_parity_tail,
    hexagonal_tail_bound,
    primitive_plane,
)


def test_separated_lattice_restricts_both_local_labels():
    sixth = Matrix([[0, -1], [1, 1]])
    third = Matrix([[0, -1], [1, -1]])
    theta = diag(sixth, third, -eye(2))
    periods = common_point_periods(theta)
    b = periods[:, :2]
    # The ideal (1-zeta^2)(1-zeta^3) in the unmixed hexagonal lattice.
    expected = (eye(2) - sixth**2) * (eye(2) - sixth**3)
    assert abs(b.det()) == 12
    assert all(v.is_integer for v in b * expected.inv())
    assert all(v.is_integer for v in expected * b.inv())


def test_glued_cusp_allows_every_integral_primitive_period():
    theta = Matrix(
        [
            [-3, 7, -318, -331, -141, -53],
            [-1, 2, -73, -75, -24, -2],
            [0, 0, -247, -253, -25, 49],
            [0, 0, 204, 209, 24, -37],
            [0, 0, 126, 129, 2, -36],
            [0, 0, -126, -129, -3, 35],
        ]
    )
    plane = primitive_plane(theta)
    assert common_point_periods(theta) == plane
    w = Matrix([[0, 0, 6, 5, -19, -23]])
    basis = Matrix.vstack(w, w * theta)
    assert abs(basis[:, [2, 3]].det()) != 0
    assert all(v.is_integer for v in plane[:, [2, 3]] * basis[:, [2, 3]].inv())
    assert all(v.is_integer for v in basis[:, [2, 3]] * plane[:, [2, 3]].inv())


def test_constant_saddle_dominates_even_with_arbitrary_phases():
    s = 4
    finite = sum(
        exp(-s * (a * a + a * b + b * b)) for a in range(-10, 11) for b in range(-10, 11) if a or b
    )
    assert finite < hexagonal_tail_bound(s) < 0.73


def test_leech_local_period_bound_does_not_cover_all_labels():
    action_per_norm = pi * sqrt(3) / 12
    assert hexagonal_tail_bound(8 * action_per_norm) < 0.94
    short_action = 2 * action_per_norm
    assert 6 * exp(-short_action) > 1


def test_leech_tail_with_normalized_weyl_overlap():
    s = pi * sqrt(3) / 6
    even, odd = hexagonal_parity_tail(s)
    assert even < 0.159597 and odd < 0.417774
    x = 6 * exp(-s) / sqrt(3)
    worst = even + odd / sqrt(3)
    assert x - 1 < worst < 0.401
    # More than 2 degrees away from relative phase pi suffices.
    from cmath import exp as cis

    assert abs(1 - x * cis(2j * pi / 180)) > worst


def test_larger_radius_is_safe_if_origin_survives_projection():
    s = 2.0
    even, odd = hexagonal_parity_tail(s)
    assert even + (6 * exp(-s) + odd) / sqrt(3) < 0.5


def test_leech_theta_parity_identity():
    import mpmath as mp

    with mp.workdps(55):
        tau = -mp.mpf(1) / 4 + mp.j * mp.sqrt(3) / 12
        terms = [
            (a % 2 == b % 2 == 0, mp.exp(2j * mp.pi * tau * (a * a + a * b + b * b)))
            for a in range(-16, 17)
            for b in range(-16, 17)
        ]
        even = mp.fsum(w for p, w in terms if p)
        odd = mp.fsum(w for p, w in terms if not p)
        assert abs(odd + mp.j * mp.sqrt(3) * even) < mp.mpf("1e-48")


def test_conditional_leech_zero_is_quadratic_in_the_radial_modulus():
    import mpmath as mp

    with mp.workdps(55):
        t = mp.sqrt(3) / 12
        vals = [mp.mpf(0) for _ in range(3)]
        f = vals.copy()
        for a in range(-18, 19):
            for b in range(-18, 19):
                q = a * a + a * b + b * b
                w = mp.exp(-2 * mp.pi * t * q)
                if a % 2 == b % 2 == 0:
                    out = vals
                else:
                    out = f
                    w *= 1 if q % 4 == 1 else -1
                for d in range(3):
                    out[d] += w * (-2 * mp.pi * q) ** d
        e, ep, epp = vals
        _, fp, fpp = f
        tol = mp.mpf("1e-49")
        assert abs(ep + 2 * mp.sqrt(3) * e) < tol
        assert abs(fp + 6 * e) < tol
        assert abs(epp + fpp / mp.sqrt(3) - 48 * e) < tol
        assert epp - fpp / mp.sqrt(3) > 140


def test_reference_signed_theta_sums_add():
    import mpmath as mp

    with mp.workdps(55):
        t = mp.sqrt(3) / 12
        vals = [mp.mpc(0), mp.mpc(0)]
        for a in range(-16, 17):
            for b in range(-16, 17):
                n = a * a + a * b + b * b
                j = int(not (a % 2 == b % 2 == 0))
                # Physical monodromy is theta inverse; the oriented B weight
                # is +i^Q. The odd gauge matrix element is -i/sqrt(3).
                vals[j] += mp.exp(2 * mp.pi * t * (-n)) * [1, mp.j, -1, -mp.j][n % 4]
        assert abs(vals[1] - mp.j * mp.sqrt(3) * vals[0]) < mp.mpf("1e-48")
        assert abs(vals[0] - mp.j * vals[1] / mp.sqrt(3) - 2 * vals[0]) < mp.mpf("1e-48")
        assert mp.mpf("2.31918") < (2 * vals[0]).real < mp.mpf("2.31920")
