"""Tests for notes/leech-spacetime-test.md (opus-5.5-high)."""

import os
from collections import Counter

import pytest
import sympy as sp

from strings4d.leech import ELEMENT_6A
from strings4d.leech_spacetime import (
    FIXED_STRANDS,
    a3a3_order6_automorphisms,
    acts_trivially_on_discriminant,
    discriminant_q_values,
    eisenstein_n2_lattice,
    fixed_strands,
    plane_lattice,
    smith_invariants,
)

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_fixed_plane_lattice_is_4_plus_4():
    assert fixed_strands(ELEMENT_6A) == FIXED_STRANDS
    p = plane_lattice()
    g = (p.dot(p.T) // 8).tolist()
    assert sp.Matrix(g).det() == 16
    assert smith_invariants(g) == [4, 4]  # discriminant group Z/4 x Z/4: exponent 4
    # it contains two orthogonal norm-4 vectors (the <4> + <4> form)
    a, b = sp.Matrix(p[0]), sp.Matrix(p[1])
    u, v = a + b, a - b
    assert (u.T * u)[0] / 8 == 4 or (v.T * v)[0] / 8 == 4


def test_no_fixed_point_free_order6_rotation_of_a3a3_acts_trivially():
    """Exhaustive over Aut(A3 + A3): the order-6 rotations acting trivially on the
    discriminant group all have eigenvalue 1 (factor x - 1)."""
    x = sp.symbols("x")
    autos = a3a3_order6_automorphisms()
    assert len(autos) == 1200
    trivial = [p for p, t in autos if t]
    assert trivial and all(sp.Poly(p, x).eval(1) == 0 for p in trivial)
    # the N = 1 twists Z6-I (Phi6^2 Phi3) and Z6-II (Phi6 Phi3 Phi2^2) do not occur trivially
    for p, t in autos:
        if sp.Poly(p, x).eval(1) != 0:
            assert not t


def test_order3_rotation_with_fixed_plane_exists():
    G, T = eisenstein_n2_lattice()
    assert all(e.is_integer for e in G) and all(G[i, i] % 2 == 0 for i in range(6))
    assert G.det() == 16 and smith_invariants(G.tolist()) == [4, 4]
    assert all(e.is_integer for e in T) and T**3 == sp.eye(6)
    assert T.T * G * T == G or T * G * T.T == G
    x = sp.symbols("x")
    assert sp.factor(T.charpoly(x).as_expr()) == (x - 1) ** 2 * (x**2 + x + 1) ** 2
    assert acts_trivially_on_discriminant(G, T)
    # same discriminant form as A3 + A3, i.e. diag(7/4, 7/4) = minus that of Leech ∩ F
    a3 = sp.Matrix([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])
    assert Counter(discriminant_q_values(G)) == Counter(discriminant_q_values(sp.diag(a3, a3)))


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_deep_hole_currents_live_along_spacetime():
    from strings4d.leech_spacetime import f_neutral_currents

    r = f_neutral_currents([5, 1, 3, 4, 2, 5, 4, 0])
    assert r["dim"] == 48 and r["f_neutral"] == 8 and r["shift_on_F"] == [-23, 3]
