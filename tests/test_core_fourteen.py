"""Tests for R330-R334, R399 (notes/core-14.md): the 6A x Z6-II model at its Gepner point
in Kac form (lattice automorphism + shift), its spectrum with g0 weights, anomalies
and Green-Schwarz.
Exact except the trace values (floating point, rounded to integers and checked) and the
numerical derivation of the shift (slow test)."""

import os
from fractions import Fraction as F

import pytest

from strings4d import core_fourteen as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
BALANCED = (7, -5, -5, 7)


def test_r330_kac_frame():
    """g' = g w (18 reflections in roots orthogonal to B1) preserves a Weyl chamber; on the left
    it is an involution tau fixing 18 directions; I1 has det 48 (Z2^3 + Z6) and roots
    D4 + D6 + E7 (long roots of F4 in E6, of B6 in D7, and all of E7)."""
    kf = c.kac_frame()
    assert kf["isometry"] and kf["reflections_fix_b1"] and kf["preserves_chamber"]
    assert (kf["reflections"], kf["order"]) == (18, 6)
    s = c.kac_summary()
    assert s["fixed_ranks"] == [18, 24, 20, 24, 18, 28]
    assert (s["I1_det"], s["I1_disc"], s["I1_roots"]) == (48, [2, 2, 2, 6],
                                                          [(24, 4), (60, 6), (126, 7)])


def test_r331_shift_reproduces_the_twining_character():
    """With chi on I1 (R331), Tr sigma' = Tr sigma on the left lattice VOA, resolved by the B1
    charge, to q^2 (exact up to float rounding of the phases)."""
    out = c.twining_check(order=2)
    assert out["max_error"] < 1e-9 and out["nonzero"] == 9


@pytest.mark.skipif(not SLOW, reason="slow (~5 min); set STRINGS4D_SLOW=1")
def test_r331_shift_from_sigma():
    """chi read off from sigma (Cartan of g0 containing B1, its centraliser, root matching):
    all diagram matchings intertwine sigma and g' and give the same chi, of full rank."""
    cc = c.conjugation_character()
    assert cc["h_dim"] == 22 and cc["h0_dim"] == 18 and cc["compatible"] == cc["matchings"] > 0
    for s in cc["solutions"]:
        assert s["consistent"] and (s["rank2"], s["rank3"]) == (18, 18)
        if s["chi"] != c.CHI[c.KEY]:
            # The floating-point Cartan/matching step is platform dependent (x86 CI vs aarch64):
            # it can land on a Weyl-conjugate frame whose chi differs from the stored one. Accept
            # it only if the physics it gives is identical to the stored chi's.
            _assert_same_physics(s["chi"])


def _assert_same_physics(chi: tuple) -> None:
    from strings4d.core_eighteen import kac_copy

    mod = kac_copy(chi, c.KEY)
    assert mod.untwisted_counts(c.KEY) == c.untwisted_counts(c.KEY)
    assert mod.g0_structure(c.KEY) == c.g0_structure(c.KEY)
    for k in (1, 2, 3, 4, 5):
        assert mod.b1_resolved(k, c.KEY) == c.b1_resolved(k, c.KEY)
    assert mod.anomalous_u1(c.KEY) == c.anomalous_u1(c.KEY)


def test_r332_untwisted_sector_and_gauge_algebra():
    """The sigma'-eigenspaces of g_L reproduce R318-R319: 72 vectors, chirals 32 + 64 + 40, and
    g0 = su(2)^2 + su(4)^2 + sp(4) + sp(6) + u(1)^5."""
    u = c.untwisted_counts()
    assert (u["vectors"], u["chiral_1"], u["chiral_2"], u["chiral_3"]) == (72, 32, 64, 40)
    g0 = c.g0_structure()
    assert sorted(f["type"] for f in g0["factors"]) == ["A1", "A1", "A3", "A3", "C2", "C3"]
    assert g0["dim"] == 72 and g0["u1"].shape[0] == 5


def test_r332_twisted_sectors_match_r319():
    """Left-handed fermions per twisted sector: theta 64, theta^2 32, theta^3 144, theta^4 58,
    theta^5 0 (R317-R319); theta and theta^5 agree with R317 state by state (B1 charge, r)."""
    lf = c.left_fermions()
    assert [len(lf[f"theta{k}"]) for k in range(1, 6)] == [64, 32, 144, 58, 0]
    assert len(lf["untwisted"]) == 136 and len(lf["gauginos"]) == 72
    assert c.b1_resolved(1) == c.r319_resolved(1)


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r332_all_sectors_match_r319_state_by_state():
    for k in range(1, 6):
        assert c.b1_resolved(k) == c.r319_resolved(k)


def test_r333_anomalies_and_green_schwarz():
    """No sector is anomaly-free alone, but the whole spectrum is: P = (1/4) L Q on the Cartan of
    g0 (one anomalous U(1), universal Green-Schwarz), non-abelian anomalies cancel, no global
    anomaly."""
    lf = c.left_fermions()
    for name in ("untwisted", "theta1+theta5", "theta2+theta4", "theta3"):
        assert not c.anomaly_test(lf[name])["factorizes"]
    allf = c.all_left_fermions()
    a = c.anomaly_test(allf)
    assert a["factorizes"] and a["lambda"] == F(1, 4) and not a["L_zero"]
    u = c.anomalous_u1()
    assert (u["norm"], u["trQ"], u["trQ3"], u["gs_ratio"]) == (5760, 5760, 8294400, F(1, 4))
    assert set(c.witten_anomaly(allf).values()) == {0}


def test_r334_restriction_to_the_common_group_is_vector_like():
    """Restricted to U(1)^6 = B1 (common to the generic point, preserved by the torus moduli)
    every sector is vector-like and t_A has no B1 charge: the Gepner-point chirality recombines."""
    br = c.b1_restriction()
    assert all(br[k] for k in ("gauginos", "untwisted", "theta1+theta5", "theta2+theta4",
                               "theta3", "total"))
    assert set(br["tA_b1_charge"]) == {0}


def test_r334_families():
    """Each su(4) has zero net fundamentals (the non-abelian spectrum is vector-like); the
    chirality is carried by the u(1) charges (net chiral irreps exist)."""
    nc = c.net_chirality(c.all_left_fermions())
    assert set(nc["sun_net_fundamentals"].values()) == {0}
    assert (len(nc["net"]), sum(nc["net"].values())) == (42, 57)
    nu = c.net_chirality(c.left_fermions()["untwisted"])
    assert sorted(abs(x) for x in nu["sun_net_fundamentals"].values()) == [2, 4]


@pytest.mark.skipif(not SLOW, reason="slow (~5 min); set STRINGS4D_SLOW=1")
def test_r335_balanced_shape():
    """1^7 2^-5 3^-5 6^7 at its Gepner point: same Kac structure (I1 det 48, roots D4 + E6 +
    E6); g0 = su(2)^7 + su(3)^2 + u(1)^7; 44 vectors, 125 + 78 + 81 + 42 chirals; one anomalous
    U(1) with P = (1/4) L Q; vector-like on U(1)^2 = B1; one su(3) is chiral (7 net 3bar)."""
    s = c.kac_summary(BALANCED)
    assert (s["I1_det"], s["I1_roots"]) == (48, [(24, 4), (72, 6), (72, 6)])
    assert c.twining_check(BALANCED, order=2)["max_error"] < 1e-9
    u = c.untwisted_counts(BALANCED)
    assert (u["vectors"], u["chiral_1"], u["chiral_2"], u["chiral_3"]) == (44, 43, 38, 44)
    g0 = c.g0_structure(BALANCED)
    assert sorted(f["type"] for f in g0["factors"]) == ["A1"] * 7 + ["A2"] * 2
    lf = c.left_fermions(BALANCED)
    assert [len(lf[n]) for n in ("untwisted", "theta1+theta5", "theta2+theta4", "theta3")] == \
        [125, 78, 81, 42]
    allf = c.all_left_fermions(BALANCED)
    a = c.anomaly_test(allf, BALANCED)
    assert a["factorizes"] and a["lambda"] == F(1, 4)
    assert c.anomalous_u1(BALANCED)["norm"] == 1440
    assert c.b1_restriction(BALANCED)["total"]
    nc = c.net_chirality(allf, BALANCED)
    assert sorted(abs(x) for x in nc["sun_net_fundamentals"].values()) == [0, 7]
