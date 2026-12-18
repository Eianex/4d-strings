"""R210-R214: A2' on the IIA side of CHL Z6 (notes/core-iia.md).  Exact; primes 2 and 3 only."""

from fractions import Fraction
from math import gcd

import sympy as sp

from strings4d.core_iia import (
    LOCAL_TYPES,
    SYMPLECTIC_SHAPES,
    chl_observables,
    coincidences,
    fixed_points_from_orbifold_euler,
    holomorphic_lefschetz,
    lefschetz_traces,
    local_contribution,
    orbit_type_shape,
    psi,
    sigma,
    singular_strata,
    strata_rank,
)

NIKULIN = {2: 8, 3: 6, 4: 4, 6: 2, 8: 2}


def test_fixed_points_from_orbifold_euler_number():
    """R210: chi_orb(K3/Z_d) = 24 for all d | N forces F(N) = 24/psi(N) = Nikulin's counts; for
    squarefree N this is the origin rule's 24/sigma(N) (6: 24/(1 + 2 + 3 + 6) = 2)."""
    for n, expected in NIKULIN.items():
        f = fixed_points_from_orbifold_euler(n)
        assert f[n] == expected == Fraction(24, psi(n))
        assert all(f[d] == Fraction(24, psi(d)) for d in f)
    assert sigma(6) == psi(6) == 12 and 24 // sigma(6) == 2
    assert sigma(4) == 7 and psi(4) == 6 and sigma(8) == 15 and psi(8) == 12


def test_frame_shape_is_orbit_type_decomposition():
    """R211: m_d = chi(orbit-size-d stratum)/d reproduces 2A, 3A, 4B, 6A, 8A; Lefschetz traces."""
    for n, shape in SYMPLECTIC_SHAPES.items():
        assert orbit_type_shape(n) == {d: Fraction(m) for d, m in shape.items()}
        f = fixed_points_from_orbifold_euler(n)
        traces = lefschetz_traces(shape, n)
        assert all(traces[k - 1] == f[n // gcd(n, k)] for k in range(1, n + 1))
    assert lefschetz_traces(SYMPLECTIC_SHAPES[6], 6) == [2, 6, 8, 6, 2, 24]


def test_singular_strata_carry_the_coinvariant_rank():
    """R212: K3/Z6 has 2 A5 + 2 A2 + 2 A1 of rank 16 = 24 - 8 = coinvariant rank; same for all N.
    These are the would-be twisted moduli removed by the Schwarz-Sen RR embedding (any D)."""
    assert singular_strata(6) == [(6, 2), (3, 2), (2, 2)]
    for n, shape in SYMPLECTIC_SHAPES.items():
        assert strata_rank(n) == 24 - sum(shape.values())


def test_holomorphic_lefschetz_and_the_sixty_degree_point():
    """R213: sum over fixed points of 1/|1 - z|^2 = chi(O_K3) = 2 for every order; each point
    contributes exactly 1 only for order 6 (|1 - e^{i pi/3}| = 1)."""
    for n in LOCAL_TYPES:
        assert holomorphic_lefschetz(n) == 2
    unit = [n for n in LOCAL_TYPES if all(local_contribution(n, a) == 1 for a, _ in LOCAL_TYPES[n])]
    assert unit == [6]
    assert local_contribution(8, 1) == 1 + sp.sqrt(2) / 2


def test_chl_z6_observables_in_d4_d5_d6():
    """R214: the frame shape, the half-BPS weight and the twisted vacua do not depend on D; only
    n_V = 10 - D, rank = 20 - 2D, the internal m1 = 4 - D and 4D S-duality do.  Internal m1 = 0
    (= A2) holds only in D = 4; k = m1 = 2 holds only for 6A among orders 2, 3, 4, 6, 8."""
    rows = [chl_observables(d) for d in (4, 5, 6)]
    for r in rows:
        assert r["m1 (Lefschetz)"] == 2 and r["half-BPS eta weight"] == 4
        assert r["twisted vacua"] == [Fraction(-1, 6), Fraction(-1, 3), Fraction(-1, 2)]
        assert r["vector multiplets"] == 10 - r["D"] and r["rank"] == 20 - 2 * r["D"]
    assert [r["internal m1 = m1 - (D-2)"] for r in rows] == [0, -1, -2]
    assert [r["electric-magnetic S-duality"] for r in rows] == [True, False, False]
    assert rows[0]["rank"] == 12  # R185
    c = coincidences()
    assert [n for n, v in c.items() if v["k"] == v["m1"]] == [6]
    assert [n for n, v in c.items() if v["m1"] == 2] == [6, 8]
