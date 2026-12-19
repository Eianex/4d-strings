"""Tests for notes/front-a-25.md (R2140-R2146). The fast ones take about half a minute (the
6A-shaped swap model is built, not expanded). STRINGS4D_SLOW=1 adds the exact SL(2, Z) engine on
that model (closure, N = 1, no tachyons, gauge bosons; about four minutes)."""
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a25 as P

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


@pytest.fixture(scope="module")
def model():
    return P.exact_swap_model()


# ---------------------------------------------------------------- R2140 / R2141


def test_r2140_cyclic_block_permutation_fixes_only_norms_in_6z():
    out = P.cyclic_block_obstruction()
    assert out["min_norm"] == 6
    assert all(x.is_integer for x in out["fixed_gram_over_3"])


def test_r2141_six_a_shapes():
    assert P.six_a_shapes_for_block_orbit(2, 8) == [(4, 2, 8)]
    assert P.six_a_shapes_for_block_orbit(3, 8) == []
    assert P.six_a_shapes_for_block_orbit(3, 6) == [(4, 2, 6)]


def test_r2141_swap_element_has_the_6a_spectrum():
    e, ku, kw = P.swap_element()
    assert P.char_poly_ok(e)
    assert P.left_angles(e) == tuple(sorted(fa.LEECH_LEFT_ANGLES))
    assert ku * e == ku and kw * e == kw
    assert e ** 6 == sp.eye(24) and e ** 3 != sp.eye(24) and e ** 2 != sp.eye(24)


def test_r2142_invariant_lattice_is_a2_2_cubed(model):
    lats = {d: (lat.r, lat.signature, lat.det) for d, lat in model.lats.items()}
    assert lats == {1: (6, (6, 0), 1728), 2: (12, (10, 2), 729), 3: (16, (14, 2), 1024),
                    6: (28, (22, 6), 1)}
    g = model.I.GL
    assert sorted(g[i, i] for i in range(6)) == [4] * 6
    assert sorted(abs(x) for x in g if x not in (0, 4)) == [2] * 6


# ---------------------------------------------------------------- R2143 / R2144


def test_r2143_ladder():
    assert P.ky_ratio_ladder(1, Fr(6)) == [Fr(5, 3), Fr(17, 3)]
    assert P.ky_ratio_ladder(2, Fr(6)) == [Fr(5, 3), Fr(11, 3), Fr(17, 3)]
    assert P.ky_ratio_ladder(3, Fr(5)) == [Fr(5, 3), Fr(3), Fr(13, 3)]
    for k in (1, 2, 3, 6):
        assert P.ky_ratio_ladder(k)[1] == Fr(5, 3) + Fr(4, k)      # 17/3 at k = 1 (R2061)


def test_r2143_norm_two_x_is_the_x_boson():
    out = P.level1_x_vectors()
    assert out["norm2"] > 0 and out["xi_roots"]


def test_r2144_colour_is_an_orthogonal_summand(model):
    q = P.a2_quadruple()
    for pair in q[2:]:
        out = P.colour_glue_test(model, *pair)
        assert out["colour_gram"] == sp.Matrix([[4, -2], [-2, 4]])
        assert out["orthogonal_summand"] and not out["c3_in_projection"]


# ---------------------------------------------------------------- R2142 (exact engine)


@SLOW
def test_r2142_exact_engine(model):
    assert model.closure_defect() < 1e-9
    spec = fa.spectrum(model)
    assert fa.supersymmetries(model, spec) == 1
    assert fa.tachyons(model) == 0
    table = fa.sector_table(model, spec)
    assert all(t[1] == 0 for t in table.values())          # no net chirality without a shift
    gb = fa.gauge_bosons(spec)
    assert set(gb) == {0}
    norms = Counter()
    gi = model.I.Ginv
    for (ch, _pl2), n in gb[0].items():
        q = sp.Matrix([list(ch)])
        norms[(q * gi * q.T)[0]] += n
    assert sum(norms.values()) == 104
    assert norms[1] == 12 and norms[0] == 14          # level-2 SU(3) x SU(3); 6 + 8 Cartan


# ---------------------------------------------------------------- R2145 (c = 1 swap)


def test_r2145_level_matching_arithmetic():
    six_a = P.vacuum_energy(fa.LEECH_LEFT_ANGLES)
    c1 = P.vacuum_energy([Fr(1, 3)] * 2 + [Fr(1, 2)] * 4)
    assert (six_a, c1) == (Fr(5, 6), Fr(13, 18))
    assert (6 * (six_a - c1)) % 1 == Fr(2, 3)
    form = sp.diag(P.E8, P.E8, P.E8)
    e, _, _ = P.swap_element([], P.a2_quadruple()[:2])
    for kind in "AB":
        lam = sp.Matrix([[6 * t for t in P.c1_shift(kind)]])
        assert (lam * form * lam.T)[0] == 8 and (Fr(8, 12)) % 1 == Fr(2, 3)
        assert lam * e == lam


@SLOW
@pytest.mark.parametrize("kind,roots,adj,spinor", [("A", 84, 84, 1.75), ("B", 126, 126, 1.5)])
def test_r2145_shifted_c1_swaps(kind, roots, adj, spinor):
    orb = P.c1_model(kind)
    assert orb.closure_defect() < 1e-9
    spec = fa.spectrum(orb)
    assert fa.supersymmetries(orb, spec) == 1 and fa.tachyons(orb) == 0
    s = P.gauge_and_chiral_summary(orb, spec)
    assert s["level2_roots"] == roots and s["level2_rank"] == 7
    # one adjoint chiral multiplet (r.v = -1/2) besides the gauginos (r.v = 0)
    assert sorted(s["adjoint_like_fermions"].values()) == [adj, adj]
    spinors = sum(n for k in s["net"] for nrm, n in s["net"][k].items() if nrm == spinor)
    assert spinors == (64 if kind == "A" else 56)


# ---------------------------------------------------------------- R2146


def test_r2146_meeting_scales():
    assert 1.5e16 < P.y2_meeting_scale(5 / 3) < 2.5e16
    assert 1e11 < P.y2_meeting_scale(7 / 3) < 2e11
    assert 1e5 < P.y2_meeting_scale(3) < 3e5
    assert P.y2_meeting_scale(11 / 3) is None and P.y2_meeting_scale(17 / 3) is None
    assert P.y2_meeting_scale(11 / 3, "SM") is None
    g = [P.string_coupling(k)[0] for k in (1, 2, 3, 6)]
    assert [round(x, 2) for x in g] == [0.72, 1.02, 1.25, 1.76]
