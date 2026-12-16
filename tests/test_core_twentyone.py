"""Tests for R430-R434 (notes/core-21.md): the su(3)_B content of every twisted sector of the
balanced form 1^7 2^-5 3^-5 6^7 without the shift chi (Lepowsky / Bakalov-Kac twisted modules),
a chiral (3bar, 2) that survives in a D- and F-flat vacuum, the scan of other forms, and the
3-3-1 reading. Floating point on exact algebras (relations checked to 1e-8); phases exact."""

import os
from collections import Counter

import pytest

from strings4d import core_twentyone as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_r430_bakalov_kac_relations_theta():
    """theta = sigma-twisted module: defect 6 (|K/(1 - g)Gamma| = 36), BK commutator (4.43), the
    scalars on (1 - g)Gamma consistent, and (4.30), (4.38) on random vectors and momenta."""
    r = c.twisted().check_relations(trials=8)
    assert r["dim_T"] == 6 and r["commutator_bk"] and r["M_central"] and r["M_relations"]
    assert r["sigma_relation_err"] < 1e-8 and r["cocycle_err"] < 1e-8


@pytest.mark.parametrize("k, dim", [(2, 81), (3, 128)])
def test_r431_bakalov_kac_relations_ground(k, dim):
    """theta^2 (order 3, T of dimension 81 = 3^4) and theta^3 (order 2, 128 = 2^7)."""
    r = c.twisted_ground(k).check(trials=4)
    assert r["dim"] == dim and r["M_relations"] and r["commutator_bk"]
    assert r["cocycle_err"] < 1e-8 and r["sigma_k_err"] < 1e-8


@pytest.mark.skipif(not SLOW, reason="slow (~5 min); set STRINGS4D_SLOW=1")
def test_r430_theta_su3b_chi_free():
    """The zero modes of g0 close into g0 on the 78 massless theta states; su(3)_B: 6 triplets
    and 60 singlets, no sextet; su(3)_A: 6 + 6bar; the profile (|mu|^2, su(3)_A, su(3)_B label)
    is that of the Kac frame, state by state."""
    assert c.homomorphism_check() < 1e-10
    s = c.theta_su3()
    assert s["B"]["irreps"] == Counter({(0, 0): 60, (1, 0): 6})
    assert s["A"]["irreps"] == Counter({(0, 0): 42, (1, 0): 6, (0, 1): 6})
    assert c.theta_profile() == c.kac_theta_profile()


@pytest.mark.skipif(not SLOW, reason="slow (~5 min); set STRINGS4D_SLOW=1")
def test_r431_ground_sectors_chi_free():
    """theta^2: the sigma classes of 39 and 42 states are su(3) singlets. theta^3: the two
    classes of 42 carry 6 3 + 4 3bar and 4 3 + 6 3bar (net +-2), no sextet. With theta (+6) and
    the untwisted -8, anomaly freedom picks +2: twisted total 8 triplets, no sextet."""
    for k in (2, 3):
        r = c.ground_checks(k)
        assert r["sigma_err"] < 1e-8 and r["homomorphism_err"] < 1e-10
    g2 = c.ground_su3(2)
    assert sorted(e["count"] for e in g2.values()) == [39, 42]
    assert all(e["B"]["irreps"] == {(0, 0): e["count"]} for e in g2.values())
    g3 = c.ground_su3(3)
    nets = sorted((e["count"], e["B"]["net3"], e["B"]["net6"]) for e in g3.values())
    assert nets == [(42, -2, 0), (42, 2, 0), (44, 0, 0)]
    assert all(e["B"]["net6"] == 0 and (2, 0) not in e["B"]["irreps"]
               and (0, 2) not in e["B"]["irreps"] for e in g3.values())


@pytest.mark.skipif(not SLOW, reason="slow (~3 min); set STRINGS4D_SLOW=1")
def test_r432_chiral_32_survives():
    """Kac frame: the only fields charged under su(3)_B and su(2)_7 are one (3bar, 2) and one
    (6bar, 2), untwisted, with no conjugates (an index). The 4-vev vacuum is D-flat, F-flat to
    all orders under the selection rules and keeps su(2)^5 + su(3)_A + su(3)_B (with su(2)_7)."""
    p = c.pair_content()
    assert p["net"] == {((0, 2), (1,)): 1, ((0, 1), (1,)): 1}
    assert all(not v for k, v in p["per_sector"].items() if k != "untwisted")
    v = c.vacuum_32()
    assert v["weights"] == [24, 24, 24, 24, 1] and v["flat"] == v["bound"] == 7
    assert v["roots_per_factor"][6] == 2 and v["roots_per_factor"][8] == 6
    assert v["dim"] == 36 and v["u1"] == 5 and sorted(v["sectors"]) == [0, 1, 4, 4]


@pytest.mark.skipif(not SLOW, reason="slow (~4 min); set STRINGS4D_SLOW=1")
def test_r433_untwisted_bifundamentals_other_forms():
    """6A has untwisted (4, 2)/(6, 2) of su(4) x su(2); 1^-2 2^4 3^-2 6^4 has none."""
    r = c.bifundamentals_chi_free((2, 2, 2, 2), theta=False)["untwisted"]
    flat = {}
    for d in r.values():
        for k, v in d.items():
            flat[k] = flat.get(k, 0) + v
    assert flat == {((1, 0, 0), (1,)): 5, ((0, 0, 1), (1,)): 1, ((0, 1, 0), (1,)): 2}
    assert c.bifundamentals_chi_free((-2, 4, -2, 4), theta=False)["untwisted"] == {}


@pytest.mark.skipif(not SLOW, reason="slow (~2 min); set STRINGS4D_SLOW=1")
def test_r434_no_flipped_331_charges():
    """R389 vacuum: light su(3)_B content 5 3 + 12 3bar + 6 + 8, no su(3)_A or su(2) charge on
    them; no u(1)^6 direction gives the flipped 3-3-1 X charges."""
    r = c.flipped331_search()
    assert (r["n_triplets"], r["n_antitriplets"]) == (5, 12)
    assert r["bifundamental_A"] == 0 and r["charged_other"] == 0
    assert r["solutions"] == []
