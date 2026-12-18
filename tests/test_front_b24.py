"""Tests for notes/front-b-24.md (R1380-R1386).

Fast tests: lifts, 2-torsion, lattice pieces, shift classes, tachyon scan, H2 sub-orbifold
consistency. The V(T) integration of one shift class takes about a minute (STRINGS4D_SLOW=1)."""
import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_b24 as f
from strings4d import nosusy_tachyon as nt

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"

TACHYON_FREE = [(0, 0, 0, 1, 0, 1), (0, 0, 1, 0, 0, 1), (0, 0, 1, 1, 1, 1), (0, 1, 0, 1, 0, 1),
                (0, 1, 1, 0, 1, 0), (0, 1, 1, 1, 1, 1), (1, 0, 0, 0, 1, 1), (1, 0, 0, 1, 0, 0),
                (1, 1, 0, 0, 1, 1), (1, 1, 0, 1, 0, 0), (1, 1, 1, 0, 0, 0)]


def test_r1380_every_lift_of_z6ii_is_supersymmetric_but_z6_x_z2_is_not():
    """R365: all spinor lifts of Z6-II keep a supercharge (so the 'other lift' of R1505 is N = 1
    again). In Z6 x Z2 with h = (-1)^F the elements theta^k h keep 0, 2, 0, 4, 0, 2 supercharges,
    and no supercharge survives all of them: no gravitino."""
    assert nt.all_lifts_supersymmetric(nt.PLANES["Z6II"])
    lev = f.negative_right_levels()
    assert [lev[k]["susy"] for k in range(6)] == [0, 2, 0, 4, 0, 2]
    neg = {k: sorted(lev[k]["negative"]) for k in range(6)}
    assert neg[0] == [Fr(-1, 2)]
    assert neg[2] == [Fr(-1, 6)] and neg[4] == [Fr(-1, 6)]
    assert neg[1] == neg[3] == neg[5] == []


def test_r1381_no_two_torsion_translation_on_the_torus():
    """theta-compatible order-2 translations: 2^6 classes, all in Gamma' (none on H, where
    det(1 - theta) = 9 is odd)."""
    assert f.theta_compatible_two_torsion() == {
        "Gamma": 6, "H": 0, "Gamma_prime": 6, "det_one_minus_theta_H": 9}


def test_r1383_pieces_of_gamma_prime():
    s = f.lattice_summary()
    assert s["det_H"] in (1, -1) and s["det_Gp"] in (1, -1) and s["rank_Gp"] == 24
    assert {k: abs(v) for k, v in s["dets"].items()} == {
        "B10": 12, "B11": 12, "B12": 12, "K0": 3, "K1": 12, "K2": 12,
        "WLm0": 144, "WL60": 144, "WR0": 4}
    assert s["glue_order"] == 248832


def test_r1382_shift_classes_and_tachyon_scan():
    cls = f.shift_classes()
    assert len(cls) == 63
    assert all(c["delta2"].is_integer for c in cls)
    good = f.good_shift_classes()
    assert len(good) == 21 and all(c["in_dual"] for c in good)
    free = f.tachyon_free_classes()
    assert [c["c"] for c in free] == TACHYON_FREE
    assert all(int(c["delta2"]) % 2 == 0 for c in free)
    # the other ten good classes (delta^2 odd) have an unprojected tachyon candidate
    assert all(int(c["delta2"]) % 2 == 1 for c in good if c["c"] not in TACHYON_FREE)
    # no gravitino: delta is not in Gamma (h acts as -1 on the supercharges)
    d = f.setup()
    assert not any(f.f12.in_gamma(d["m"], c["delta"]) for c in free)


@pytest.fixture(scope="module")
def h2():
    m = f.H2Model(f.tachyon_free_classes()[0]["delta"])
    m.fit_constants()
    return m


def test_r1383_h2_suborbifold_is_modular(h2):
    """Fitted S-constants are +-1 and tau-independent; independent S/T relations hold; the 7
    pairs in <sigma> or <sigma h> vanish; the torsion orbit cancels (V independent of eps)."""
    fits = h2.fit_constants()
    for c, spread in fits.values():
        assert abs(abs(c) - 1) < 1e-9 and spread < 1e-9
    assert max(h2.closure_defects().values()) < 1e-9
    assert max(h2.vanishing().values()) < 1e-9
    tau = complex(0.07, 1.21)
    za, zb = h2.psi_orbits(tau)
    assert abs(zb) < 1e-9 * max(1.0, abs(za))
    assert abs(za) > 1


@pytest.mark.skipif(not SLOW, reason="about a minute per class (STRINGS4D_SLOW=1)")
def test_r1384_r1385_linear_term_and_runaway():
    """Class (0,0,0,1,0,1): n_B - n_F = 2816 massless (6D-counting) states in the h-orbit,
    c_lin = -19.52 < 0, and v(T) decreases monotonically with Im T (no minimum); v is
    T-duality invariant."""
    p = f.Potential(f.tachyon_free_classes()[0]["delta"])
    assert abs(p.spectrum()[0.0] - 2816) < 1e-6
    assert abs(p.c_lin() - (-19.5208)) < 2e-3
    vs = [p.v(complex(0, t)) for t in (1.0, 1.5, 2.0, 3.0, 5.0)]
    assert all(a > b for a, b in zip(vs, vs[1:], strict=False))
    t = complex(0.3, 1.4)
    assert abs(p.v(t) - p.v(-1 / t)) < 1e-6 * abs(p.v(t))
    assert abs(p.v(t) - p.v(t + 1)) < 1e-6 * abs(p.v(t))
