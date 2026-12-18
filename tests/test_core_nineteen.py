"""Tests for R410-R413 (notes/core-19.md): the chiral su(3)_B of the balanced form 1^7 2^-5 3^-5
6^7 -- chi-free untwisted content and anomaly bookkeeping, the 12 shift candidates give
isometric massless spectra, and the light spectrum of the R389 vacuum.
Exact except the original-frame algebra (floating point, tolerance 1e-6), the trace values
(rounded and checked) and the generic mass-matrix rank (random coefficients, fixed seed)."""

import os
from collections import Counter

import pytest

from strings4d import core_nineteen as n

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_r410_untwisted_su3b_and_twisted_anomaly():
    """Kac frame: under su(3)_B, E_1 = 3 + 2 6bar + 28, E_2 = 6 + 2 3bar + 26, E_3 = 8 + 36
    (convention 3 = (1, 0)); its cubic anomaly is -8, cancelled by theta + theta^5 (+6) and
    theta^3 (+2); theta^2 + theta^4 carries none. su(3)_A: E_3 = 8 + 36, singlets otherwise."""
    k = n.untwisted_su3_kac()
    assert k["B"][1] == Counter({(0, 2): 2, (1, 0): 1, (0, 0): 28})
    assert k["B"][2] == Counter({(2, 0): 1, (0, 1): 2, (0, 0): 26})
    assert k["B"][3] == Counter({(1, 1): 1, (0, 0): 36})
    assert k["A"][1] == Counter({(0, 0): 43}) and k["A"][3] == Counter({(1, 1): 1, (0, 0): 36})
    s = n.su3b_sector_anomalies()
    assert [s[x]["anomaly"] for x in ("untwisted", "theta1+theta5", "theta2+theta4",
                                      "theta3")] == [-8, 6, 0, 2]
    assert sum(v["net3"] for v in s.values()) == 7 and sum(v["net6"] for v in s.values()) == -1


@pytest.mark.skipif(not SLOW, reason="slow (~2 min); set STRINGS4D_SLOW=1")
def test_r410_original_frame_chi_free():
    """Original frame (standard lift of g on the currents, no Kac form, no chi): the su(3)
    contents of E_1, E_2, E_3 are those of the Kac frame, for su(3)_A (12-root support) and
    su(3)_B (72-root support)."""
    o = n.untwisted_su3_original()
    assert o == n.untwisted_su3_kac()


@pytest.mark.skipif(not SLOW, reason="slow (~6 min); set STRINGS4D_SLOW=1")
def test_r411_candidates_give_isometric_spectra():
    """Each of the 12 shift candidates has a complete massless spectrum (all sectors, all r,
    g0 roots and untwisted matter) mapped onto that of the first by an integral isometry of the
    g0 Cartan fixing t_A and preserving B1 (identity or a reflection on B1)."""
    for c in n.CANDIDATES[1:]:
        r = n.spectrum_isometry(n.CANDIDATES[0], c)
        assert r["found"] and r["integral"] and r["t_A"] and abs(r["det"]) == 1
        assert r["on_b1"] in ([[1, 0], [0, 1]], [[2, 3], [-1, -2]])


@pytest.mark.skipif(not SLOW, reason="slow (~2 min); set STRINGS4D_SLOW=1")
def test_r411_full_lattice_twining_blind():
    """Tr sigma'^3 = Tr sigma^3 on the full Narain lattice (right momenta in the fixed B3 plane
    included), resolved by (h_L, h_R, B1, p_R), holds for all 12 candidates: it does not
    separate them."""
    r = n.full_twining(3)
    assert max(r["errors"].values()) < 1e-9 and len(r["errors"]) == 12


def test_r412_light_spectrum_of_the_r389_vacuum():
    """R389 vacuum: 128 chiral fields under su(2)^6 + su(3)^2 + u(1)^6 (and the broken
    directions); 4 eaten; only cubic couplings pass the rules (7 with phi_1, 6 with phi_2); 20
    fields get masses, 104 (270 states) stay light. The light spectrum is anomaly-free under
    the unbroken group; su(3)_B keeps 7 net triplets of one kind + 1 net sextet; su(3)_A is
    vector-like; every su(2) has 18 doublets, 14 of them unpaired under u(1)^6; no light field
    is charged under both an su(3) and an su(2)."""
    ls = n.light_spectrum()
    assert ls["fields"] == 128 and ls["allowed"] == {(1, 0): 7, (0, 1): 6}
    assert ls["massive_fields"] == 20
    c = n.light_checks()
    assert (c["light_fields"], c["light_dof"]) == (104, 270)
    assert c["cubic"] == 0 and c["gravity"] == 0 and c["mixed"] == 0
    assert c["su3"]["B"] == {"net3": 7, "net6": -1, "anomaly": 0}
    assert c["su3"]["A"] == {"net3": 0, "net6": 0, "anomaly": 0}
    assert all(v == {"doublets": 18, "unpaired_charges": 7, "net": 14}
               for v in c["su2"].values()) and len(c["su2"]) == 6
    assert not n.bifundamentals()


def test_r413_hypercharge_like_directions():
    """There are directions of u(1)^6 giving every light su(3)_B triplet a quark-singlet
    hypercharge (4 sign patterns, 2 free parameters each); for su(3)_A, 18."""
    hb = n.hypercharge_candidates(8)
    assert len(hb) == 4 and all(p == 2 for _, p, _ in hb)
    assert len(n.hypercharge_candidates(7)) == 18
