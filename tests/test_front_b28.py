"""Tests for strings4d.front_b28 (notes/front-b-28.md, R1480-R1486).

Fast tests take about 5 minutes with one CPU (exact LLL on rank-24 majorants); the B^4 scan
with 40 points needs STRINGS4D_SLOW=1."""

import os

import numpy as np
import pytest

from strings4d import front_b28 as m

ZERO = (0, 0, 0, 0)


def test_r1480_family_heisenberg_grading():
    c = m.family_heisenberg_checks()
    assert c["index"] == 9 and c["n_classes"] == 9 and c["theta_trivial"]
    assert c["pairing_alternating"] and c["pairing_nondegenerate"]
    assert c["theta2_is_minus"]
    assert c["rank_gamma"] == 28 and c["fixed_dim"] == 6 and c["exact_division"]
    assert c["det_prime"] == 15552 and c["det_I"] == 1728 and c["D2"] == 9


def test_r1481_rho_point_adds_family_u1_squared():
    r = m.rho_point()
    a = r["algebra"]
    assert r["H_roots"] == 6 and r["H_roots_pure"] and r["H_line_isotropic"]
    assert len(r["H_classes"]) == 2 and ZERO not in r["H_classes"]
    assert a["n_roots"] == 126 and a["dim"] == 32 and a["derived"] == 25
    assert a["dim0"] == 30 and a["derived0"] == 25
    assert a["auto_error"] < 1e-10 and a["eta_character"]
    assert np.allclose(a["holonomies"], 1, atol=1e-9)
    q = m.clock_charges()
    assert np.allclose(sorted(q[:, 0]), [-1, -1, 2])
    assert np.allclose(q.sum(axis=0), 0)
    assert np.allclose(np.linalg.norm(q, axis=1), 2)          # three weights of a triplet


def test_r1482_pstar_family_su3():
    p = m.pstar()
    a = p["algebra"]
    assert p["det"] == 4 and p["v2"] < 0 and p["orthogonal"] == [0, 0, 0, 0]
    assert a["n_roots"] == 120 and a["dim"] == 30 and a["derived"] == 25
    assert np.allclose(a["holonomies"], 1, atol=1e-9) and a["auto_error"] < 1e-10
    assert a["dim0"] == 10 and a["derived0"] == 0                # family-blind part abelian
    su3 = p["su3_block"]
    assert su3["derived"] == 8 and su3["I_weighted"] == 0
    assert len(p["su3_classes"]) == 8 and ZERO not in p["su3_classes"]
    assert all(v == 1 for v in su3["graded"].values()) and p["su3_noncommuting"]
    others = [b for b in a["blocks"] if b is not su3]
    assert sorted(b["derived"] for b in others) == [8, 9]
    for b in others:
        assert len(b["graded"]) == 3 and b["graded"][ZERO] == 2


def test_r1484_no_doublet_pattern_from_subball_weights():
    w = m.subball_root_weights()
    assert len(w - {(0,) * 6}) == 18
    assert m.quark_doublet_patterns(w) == 0


def test_r1483_b4_scan_small():
    res = m.scan_b4(seed=1, n_points=3)
    assert len(res) == 3
    for a in res:
        assert a["auto_error"] < 1e-10
        assert m.quark_doublet_patterns(a["I0"]) == 0


@pytest.mark.skipif(os.environ.get("STRINGS4D_SLOW") != "1", reason="slow (about 10 min)")
def test_r1483_b4_scan_slow():
    res = m.scan_b4(seed=2, n_points=40)
    assert len(res) == 40
    print("scan summary", max(a["dim"] for a in res), max(a["derived"] for a in res),
          sorted({a["derived0"] for a in res}), sum(a["new0"] > 0 for a in res),
          sorted({len(a["I0"] - m.subball_root_weights()) for a in res}))
    assert all(a["auto_error"] < 1e-10 for a in res)
    assert max(a["derived"] for a in res) >= 25          # large non-abelian enhancements occur
    # family-blind su(3) + su(2) does occur off the sub-ball, also with new class-0 roots
    assert max(a["derived0"] for a in res) >= 16
    assert any(a["derived0"] >= 16 and a["new0"] > 0 for a in res)
    # but no (3,2) pattern on the family charges at any point
    assert all(m.quark_doublet_patterns(a["I0"]) == 0 for a in res)
