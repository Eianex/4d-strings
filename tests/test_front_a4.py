"""Tests for front A-4 (notes/front-a-4.md, R1130-R1137). The fast ones (about 15 s) check the lift
classification and the modular closure of the colour-keeping lift; the full spectra (about 45 s
each) need STRINGS4D_SLOW=1."""
import os

import pytest

from strings4d import front_a4 as f4

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")


def test_r1130_lift_classes():
    lc = f4.lift_classes()
    assert {k: v[0] for k, v in lc.items()} == {
        ((), (), (), (), ()): 5184,
        ((), (), (), (2, 2), (2,)): 5184,
        ((), (), (), (3, 3), (2,)): 1296,
    }
    for name, (a5, d4) in f4.CLASS_REPS.items():
        assert f4.is_lift(a5, d4) and f4.is_order_six(a5, d4) and f4.level_matched(a5, d4), name
    assert f4.gauge_type(*f4.CLASS_REPS["III"]) == ((), (), (), (3, 3), (2,))
    # the bare Kostant shift is a lift but neither order six nor level matched
    assert f4.is_lift(f4.KOSTANT, (0, 0, 0, 0)) and not f4.is_order_six(f4.KOSTANT, (0, 0, 0, 0))
    a5, d4 = f4.COLOUR_SHIFT_FRAME
    assert f4.is_order_six(a5, d4) and f4.level_matched(a5, d4)
    assert f4.gauge_type(a5, d4) == ((), (), (3,), (3,), (2,))


def test_r1131_closure_and_degeneracies():
    orb = f4.shift_frame_model(*f4.CLASS_REPS["III"])
    assert [orb.lats[k].det for k in (1, 2, 3)] == [12, 9, 4]
    assert f4.nsv_degeneracies(orb, f4.NSV_DET_PRIME_SHIFT) == {1: 1, 2: 1, 3: 4}
    assert orb.closure_defect() < 1e-10


@SLOW
def test_r1131_not_level_matched_fails_closure():
    bad = ((f4.RHO6,) * 3 + ((3, -3, 3, -3, 1, -1),), (0, 0, 0, 0))     # V^2 = 31/18
    assert f4.is_order_six(*bad) and not f4.level_matched(*bad)
    assert f4.shift_frame_model(*bad).closure_defect() > 1


@SLOW
def test_r1132_r1133_colour_keeping_lift():
    for a5, d4 in (f4.CLASS_REPS["III"], f4.CLASS_III_ALT):
        r = f4.full_spectrum(a5, d4)
        assert r["closure"] < 1e-10 and r["N"] == 1 and r["tachyons"] == 0
        assert r["gauge"] == 36                                  # SU(3)^2 x SU(2) x U(1)^17
        assert r["gs"] == (0, 0)                                 # anomaly free, no anomalous U(1)
        assert r["table"] == {0: (112, 36, 36), 1: (0, 0, 0), 2: (30, 30, 0), 3: (16, 0, 0),
                              4: (24, 24, 0), 5: (48, 48, 0)}
    r = f4.full_spectrum(*f4.CLASS_REPS["III"])
    net = f4.net_reps(f4.decompose(r["ferm"]))
    assert f4.rep_table(net) == {"(1,1,1)": 126, "(1,1,2)": 6}  # colour is vector-like
    g2 = f4.decompose(f4.weyl_vectors(r["orb"], r["spec"], {2}))
    assert f4.rep_table(g2) == {"(1,1,1)": 18, "(1,1,2)": 6}
    doublets = [k for k in net if k[0][2] == 1]
    assert len({k[1][25:] for k in doublets}) == 2                 # 6 = 3 x (opposite U(1) pair)


@SLOW
def test_r1134_abelian_and_su2_lifts():
    r = f4.full_spectrum(*f4.CLASS_REPS["I"])
    assert (r["N"], r["gauge"], r["tachyons"], r["net"]) == (1, 22, 0, 158)
    assert r["gs"] == (0, 1152)                                   # one anomalous U(1), universal GS
    r = f4.full_spectrum(*f4.CLASS_REPS["II"])
    assert (r["N"], r["gauge"], r["tachyons"], r["net"]) == (1, 28, 0, 170)
    assert r["gs"] == (0, 864)


@SLOW
def test_r1135_colour_profile_cross_check():
    a5, d4 = f4.COLOUR_SHIFT_FRAME
    r = f4.full_spectrum(a5, d4)
    assert r["closure"] < 1e-10 and r["N"] == 1 and r["tachyons"] == 0 and r["gauge"] == 36
    assert r["gs"] == (0, 384)
    net = f4.net_reps(f4.decompose(r["ferm"], f4.GROUPS_COLOUR))
    assert f4.rep_table(net) == {"(1,1,1)": 126, "(1,1,2)": 10, "(1,3,1)": 2, "(1,3b,1)": 2,
                                 "(3,1,1)": 2, "(3b,1,1)": 2}
    g2 = f4.rep_table(f4.decompose(f4.weyl_vectors(r["orb"], r["spec"], {2}), f4.GROUPS_COLOUR))
    assert g2["(3,1,1)"] == g2["(3b,1,1)"] == 1                   # colour in the 1/3 sector
    assert not any(k[0][2] and (k[0][0] != (0, 0) or k[0][1] != (0, 0)) for k in net)  # no (3,2)


@SLOW
def test_r1136_rotation_frame_needs_lift_phases():
    assert f4.standard_lift_order_twelve()
    orb = f4.rotation_frame_model(((0,) * 6,) * 4, (0, 0, 0, 0))
    assert [orb.lats[k].det for k in (1, 2, 3)] == [432, 729, 256]
    assert f4.nsv_degeneracies(orb, f4.NSV_DET_PRIME) == {1: 36, 2: 9, 3: 16}
    assert orb.closure_defect() > 1                                # trivial phases: inconsistent
