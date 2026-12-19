"""R190-R193: the Gepner version of the no-F D = 6 branch (heterotic Gepner orbifolds).
See notes/intrinsic-core-d6-gepner.md.  Everything exact (fractions, integers).
Only the primes 2 and 3 (k = 10 is the label carrier of R166)."""

from fractions import Fraction as F

import pytest

from strings4d.intrinsic_core_d6_gepner import (
    NIKULIN_FIXED_POINTS,
    HeteroticGepner,
    MinimalModel,
    gepner_model,
    left_untwisted_sectors,
    narain_traces,
    opposite_gravitino_candidates,
    six_a_lefschetz,
    su2_character,
    summary,
    vacuum_orbit_ramond_ground,
)


def test_minimal_model_characters():
    """Coset characters: lowest weights agree mod 1 with h = [l(l+2) - m^2]/4K + s^2/8; chiral
    primaries at h = l/2K, Ramond ground states at c/24; SU(2)_1 vacuum 1 + 3q + 4q^2."""
    assert sum(c for g, _, c in su2_character(1, 0, 2) if g == 1) == 3
    assert sum(c for g, _, c in su2_character(1, 0, 2) if g == 2) == 4
    for k in (1, 4, 10):
        f = MinimalModel(k)
        for lab in f.labels():
            ch = f.character(lab)
            if ch:
                assert min(ch) % 1 == f.h_mod1(lab)
        for ll in range(k + 1):
            assert min(f.character(f.canon((ll, ll, 0)))) == F(ll, 2 * (k + 2))
            assert min(f.character(f.canon((ll, ll + 1, 1)))) == f.c / 24


@pytest.mark.parametrize("levels", [(4, 4, 4), (1, 10, 10)])
def test_standard_gepner_k3(levels):
    """Validation: the (2,2) heterotic Gepner K3 has one gravitino, T = 1, bosons = fermions and
    H - V + 29 T = 273 (V = 383 = E8 + E7 + 2 U(1), H = 627 = 10 x 56 + 67)."""
    s = summary(HeteroticGepner(levels).spectrum())
    assert (s["V"], s["H"], s["T"], s["gravitini"], s["gravitini_opposite"]) == (383, 627, 1, 1, 0)
    assert s["V"] == s["V_bosons"] and s["H"] == s["H_bosons"] and s["anomaly"] == 273


EXPECTED = {  # (levels, left): (V, H)
    ((4, 4, 4), "A"): (228, 472),
    ((4, 4, 4), "B"): (255, 499),
    ((4, 4, 4), "none"): (384, 628),
    ((1, 10, 10), "A"): (221, 465),
}


@pytest.mark.parametrize("key", list(EXPECTED), ids=[f"{lv}-{x}" for lv, x in EXPECTED])
def test_gepner_orbifolds_are_consistent_d6_vacua(key):
    """R190: J_g = (left gauge part of order 3 / 2 / 1, right 6A) gives a level-matched chiral
    (1,0) vacuum: one gravitino, none of the opposite chirality, T = 1, H - V + 29 T = 273."""
    levels, left = key
    m = gepner_model(levels, left)
    assert m.nsv_ok() and m.orders[-1] == 6
    s = summary(m.spectrum(check=True))
    assert (s["V"], s["H"]) == EXPECTED[key]
    assert (s["T"], s["gravitini"], s["gravitini_opposite"], s["anomaly"]) == (1, 1, 0, 273)
    assert s["V"] == s["V_bosons"] and s["H"] == s["H_bosons"]


def test_no_opposite_gravitino_candidates():
    """R190: unlike the T^4 models (2 and 1 candidates, R181), the left-untwisted sectors of the
    Gepner models carry no opposite-chirality gravitino even *before* the J_g projection; the
    left vacuum meets a right Ramond ground state only in the untwisted sector (lemma)."""
    for left, sectors in (("A", [3]), ("B", [2, 4])):
        m = gepner_model((4, 4, 4), left)
        assert left_untwisted_sectors(m) == sectors
        assert set(opposite_gravitino_candidates(m).values()) == {0}
    only_untwisted = {0: 2, 1: 0, 2: 0, 3: 0, 4: 0, 5: 0}
    assert vacuum_orbit_ramond_ground((4, 4, 4), (1, 5, 0)) == only_untwisted
    assert vacuum_orbit_ramond_ground((1, 10, 10), (1, 2, 0)) == only_untwisted


def test_level_matching_control():
    """Negative control: an order-2 left part through E8 > E7 x SU(2) has N * spin = 7/2: it fails
    level matching and the counting gives H - V + 29 T = 72 != 273."""
    m = gepner_model((4, 4, 4), "e7a1")
    assert not m.nsv_ok()
    assert summary(m.spectrum())["anomaly"] != 273


def test_left_right_label_phases_equivalent():
    """R191: on the diagonal Gepner carriers a label phase on the left labels and its inverse on
    the right labels give the same theory (identical massless spectra sector by sector)."""
    a = HeteroticGepner((4, 4, 4), "E6A2", {"phases": (0, 0, 0), "left_phases": (1, 5, 0),
                                            "left": {"H1": (1,)}})
    b = HeteroticGepner((4, 4, 4), "E6A2", {"phases": (5, 1, 0), "left": {"H1": (1,)}})
    assert a.spectrum() == b.spectrum()


def test_a2prime_duality_numbers():
    """R192: Tr(6A^k | H*(K3)) = (2, 6, 8, 6, 2, 24) = Nikulin's fixed-point numbers of the
    symplectic automorphisms of orders 6, 3, 2, 3, 6, 1 (Lefschetz).  For the T^4 models of R180,
    Tr(g | Gamma^{20,4}) = 4 (A) and 6 (B) and m_1 = 6, 8: the 4-plane is rotated, so the CHL
    identity m_1 = Tr(g | H*) does not hold there."""
    tr = six_a_lefschetz((4, 4, 4))
    assert tr == six_a_lefschetz((1, 10, 10)) == [2, 6, 8, 6, 2, 24]
    orders = [6, 3, 2, 3, 6]
    assert tr[:5] == [NIKULIN_FIXED_POINTS[n] for n in orders]
    nt = narain_traces()
    assert [r["H*"] for r in nt["A"]] == [4, 0, 16, 0, 4, 24]
    assert [r["H*"] for r in nt["B"]] == [6, 18, 0, 18, 6, 24]
    assert [r["m1"] for r in nt["A"]][0] == 6 and [r["m1"] for r in nt["B"]][0] == 8
