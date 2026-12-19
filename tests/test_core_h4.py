"""Tests for notes/core-h4.md (R215-R220): meaning of H4+, D = 4 census, Gepner-point caveat."""

import cmath
from fractions import Fraction as F

import sympy as sp

from strings4d import core_h4 as h


def test_permutation_readings_of_the_internal_twist():
    """R215 (a): the 6D internal twist 1^{-2} 2^2 3^2 6^2 is the char poly of a signed
    permutation (2 flips, 4 three-cycles, 2 negative three-cycles), read off the R197 lattice;
    and the left internal char poly contains the right one in D = 4 and D = 6 alike."""
    assert h.r197_is_signed_permutation()
    assert h.left_contains_right(4) and h.left_contains_right(6)
    # an ordinary permutation needs nonnegative exponents: that is H4 itself
    for dim in (4, 5, 6):
        assert (min(h.internal_frame(dim).values()) >= 0) == (dim <= 4)


def test_twining_positivity_is_h4_and_twisted_sectors_count_states():
    """R215 (b), (d): twining characters 1/eta_pi have nonnegative coefficients iff D <= 4 (q^1
    coefficient = internal trace 4 - D); the twisted Fock spaces prod eta(tau/d)^{-m_d} equal the
    eigenvalue Fock spaces and are positive in every D, so no 'negative multiplicity' appears."""
    for dim in (4, 5, 6):
        fr = h.internal_frame(dim)
        tw = h.twining_coefficients(fr, 14)
        assert tw[1] == 4 - dim == h.trace(fr)
        assert (min(tw) >= 0) == (dim == 4)
        fock = h.twisted_fock_coefficients(fr, 40)
        assert fock == h.fock_from_eigenvalues(h.eigen_multiplicities(fr), 40)
        assert min(fock) >= 0
    assert h.twining_coefficients(h.internal_frame(4), 6) == [1, 0, 2, 2, 5, 4]


def test_level_does_not_track_h4():
    """R216 (c): E8 gauge shifts at level 1 have traces 5 (E6 x SU(3)) and -8 (SO(16)) on the
    248 currents; in the table of models, H4+ fails without a forced level > 1 (CHL Z6 in 6D),
    and level > 1 appears where H4+ holds (R195 in 4D at the decoupled-T^2 point)."""
    assert h.shift_trace_on_e8(h.SHIFT_SO16) == {"invariant_roots": 112, "trace": -8, "imag": True}
    assert h.shift_trace_on_e8(h.SHIFT_E6_SU3) == {"invariant_roots": 78, "trace": 5, "imag": True}
    assert h.r190_gauge_traces() == {"A (order 3)": 5, "B (order 2)": -8}
    for name, dim, rootless, tr, h4, *_rest in h.MODEL_TABLE:
        assert h4 == (tr >= 0), name
        if rootless:
            frame = h.TRACE_ONE_FRAME if name.startswith("R220") else h.SIX_A
            assert tr == h.trace(h.internal_frame(dim, frame)), name
    rows = h.MODEL_TABLE
    assert any(not r[4] and not r[6] for r in rows)  # H4+ fails, no forced level > 1
    assert any(r[4] and r[7] and r[1] == 4 for r in rows)  # H4+ holds, level > 1 in 4D


def test_two_primes_let_d6_decompactify():
    """R217: on Leech, the fixed lattice of 6A has l_2 = l_3 = 4 (= cycles of even length, =
    cycles of length divisible by 3) while 6 cycles are long; for the prime-power powers
    1^6 3^6 and 1^8 2^8, l_p equals the number of long cycles. Nikulin's rank(I) >= l(I) in the
    right-twist class gives D <= 6 for l = 4 (attained by R197, whose D4(3) has rank 4 = l_3,
    l_2 = 2 on the same directions) and D <= 5 if every long cycle carried its own glue (l = 6)."""
    rows = {r["k"]: r for r in h.leech_power_table()}
    assert rows[1]["ell"] == rows[1]["divisible"] == {2: 4, 3: 4} and rows[1]["long"] == 6
    assert rows[2]["frame"] == {1: 6, 3: 6} and rows[2]["ell"][3] == rows[2]["long"] == 6
    assert rows[3]["frame"] == {1: 8, 2: 8} and rows[3]["ell"][2] == rows[3]["long"] == 8
    assert h.max_dim_r188_class(8, 4) == 6 and h.max_dim_r188_class(8, 6) == 5
    assert h.r197_fixed_p_ranks() == {"rank": 4, 2: 2, 3: 4}


def test_d4_census_of_left_shapes():
    """R218: generalised left shapes in D = 4 with order 6, vacuum level matching against the
    C-carrying right twist (1/6, -1/6, 0) in all sectors, and m_1 <= 1: 11 shapes, 2 with P1.
    6A is among the m_1 >= 2 solutions. For the P1 shape 1^{-1} 2^8 3^3 Hermite forces the rank-6
    Phi3 block to have det exactly 432, and the A2 x M family cannot provide it."""
    cen = h.d4_census()
    frames = [tuple(sorted(r["frame"].items())) for r in cen]
    assert len(cen) == 11
    p1 = {tuple(sorted(r["frame"].items())) for r in cen if r["P1"]}
    assert p1 == {((1, -1), (2, 8), (3, 3), (6, 0)), ((1, 1), (2, 7), (3, -3), (6, 3))}
    assert all(r["internal_trace"] < 0 for r in cen) and len(set(frames)) == 11
    assert h.right_ok(h.SIX_A) and h.vacuum(h.SIX_A) == F(-1, 6)
    feas = [h.rigid_feasibility(r["blocks"]) for r in cen]
    excluded = [f for f in feas if False in (v[2] for v in f.values())]
    assert len(excluded) == 2
    assert h.forced_rank6_phi3_det() == [432]
    big = [r for r in h.d4_census(max_trace=24) if r["trace"] >= 2]
    assert len(big) == 7
    perms_p1 = [r["frame"] for r in big if min(r["frame"].values()) >= 0 and r["P1"]]
    assert perms_p1 == [h.SIX_A]
    assert h.tensor_family_fails()


def test_r188_r197_are_not_at_a_symmetric_t4_point():
    """R219: Gamma ∩ Phi6(g) has det 1296 (4D and 6D), so no g-compatible T^4 + rest split exists:
    never the Gepner E x E' point. There is a point with purely right-moving lattice A2(-1)^2
    (primitive): there the left lattice has det 9 and roots D6^3 (not E8^2 + A2^2); the rigid
    part has roots D4^3 at every point."""
    for model in ("4d", "6d"):
        assert h.no_symmetric_t4_split(model)
        assert h.isotypic_lattices(model)["det_rigid"] == 1296
        pt = h.right_a2_point(model)
        assert pt["primitive"]
        assert pt["gram"] == -sp.Matrix([[2, 1, 0, 0], [1, 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, 2]])
    gl = h.left_lattice_at_right_a2_point("6d")
    assert gl.shape[0] == 20 and gl.det() == 9
    assert h.root_components(gl) == [(60, 6)] * 3
    assert h.rigid_root_components("6d") == [(24, 4)] * 3


def test_rootless_d4_model_with_negative_internal_trace():
    """R220: Gamma^{22,6} glued from D4 + U(2)^2 (g = 1), A2 x D4 + A2(2) (g = -1) and
    A2 x I_{3,2} (60-degree rotation) is even, self-dual, of signature (22, 6); g has order 6,
    left shape 1^1 2^7 3^-3 6^3 (trace 1, so internal trace -1 in D = 4: H4+ fails), right twist
    (1/6, -1/6, 0); P1 holds (E = -1/6); level matching and integral NSV degeneracies (4, 1, 128)
    in every sector; the rigid left part has no roots. Spectrum at a generic point: N = 2,
    n_V = 7, n_H = 3 + 12 + 45 + 20 = 80, bosons = fermions in every trace. The invariant lattice
    D4 + U(2)^2 has no U summand, so D = 4 is the maximal dimension of this model."""
    c = h.trace_one_checks()
    assert c["integral"] and c["even"] and c["det"] == 1 and c["signature"] == (22, 6)
    assert c["isometry"] and c["order"] == 6 and c["even_power"] and c["rigid_roots"] == 0
    x = h.X
    assert sp.expand(c["charpoly"] - (x - 1) ** 8 * (x + 1) ** 10 * (x**2 - x + 1) ** 5) == 0
    assert all(s["vacuum_ok"] and s["momenta_ok"] for s in c["sectors"])
    assert [s["D2"] for s in c["sectors"]] == [16, 1, 16384, 1, 16]
    fr = h.TRACE_ONE_FRAME
    assert h.trace(fr) == 1 and h.trace(h.internal_frame(4, fr)) == -1
    assert h.vacuum(fr) == F(-1, 6)
    s = h.trace_one_spectrum()
    assert s["susy"] and s["momenta"] == {F(2, 3): 0, F(4, 3): 78}
    assert s["N0"] == {1: 24, 2: 174, 3: 256}
    tol = 1e-8
    expect = {"untwisted": 3, "theta1+5": 12, "theta2+4": 45, "theta3": 20}
    assert all(abs(s["hypers"][k] - v) < tol for k, v in expect.items())
    assert abs(s["n_H"] - 80) < tol and s["n_V"] == 7
    assert abs(s["values"][(0, 1)] - 6) < tol and abs(s["values"][(2, 3)] - 6) < tol
    # theta^3: Z(3,0) = Z(3,3) = 256, the other four -8 -> eigenvalue counts 80, 0, 88, 0, 88, 0
    z3 = [256, -8, -8, 256, -8, -8]
    counts = [sum(z3[m] * cmath.exp(-2j * cmath.pi * j * m / 6) for m in range(6)).real / 6
              for j in range(6)]
    assert all(abs(c - e) < tol for c, e in zip(counts, [80, 0, 88, 0, 88, 0], strict=True))
    assert h.trace_one_decompactification() == {"rank": 8, 2: 6, 3: 0}
    assert h.max_dim_r188_class(8, 6) == 5
    assert h.trace_one_no_u_summand()  # no U at all: D_max = 4
