"""Tests for notes/core-11.md (R310-R314): 1^5 2^5 3^1 6^1 in 6D, spectra, open D = 4 shapes."""

from fractions import Fraction as F

import mpmath as mp
import pytest

from strings4d import core_eleven as c
from strings4d import core_nine as c9


def test_r310_the_6d_shape_has_no_rootless_invariant_block():
    """R310: in D = 6, 1^5 2^5 3^1 6^1 needs B1 of rank 8, det 576, discriminant F2^6 (even)
    + F3^2 (R252: glue (6, 2, 1 or 3, 2), k2 = 4). Rescaling at 2 maps these onto the even
    rank-8 lattices of det 36 with discriminant F2^2 (even) + F3^2: two genera (Gauss indices
    (0, 0) and (4, 4)), 2 + 3 classes, closed under all 5-neighbours. Every L = K_2^#(2) has
    roots, so no rootless model exists."""
    opts = c9.glue_options((12, 6, 2, 1), 6)
    assert {o[:2] for o in opts} == {(6, 2)}
    rows = c.r310_classification()
    assert len(rows) == 5
    for r in rows:
        assert r["det_K"] == 36 and r["det_L"] == 576 and r["back"]
        k2, k3 = r["genus"]
        assert r["inv_K"] == {2: (4, True, 0, k2), 3: (9, True, 0, k3)}
        assert r["inv_L"] == {2: (64, True, 0, k2), 3: (9, True, 0, k3)}
        assert r["roots_L"] > 0
    assert sorted(r["roots_L"] for r in rows) == [4, 6, 10, 12, 24]
    assert c.kneser_reciprocity()


def test_r310_milgram_leaves_two_genera():
    """Even 2-elementary forms of dimension 2 or 6 have Gauss index 0 or 4, 3-elementary of
    dimension 2 have 0 or 4; the signature is 8 = 0 (mod 8): (0, 0) or (4, 4)."""
    pairs = {(k2, k3) for k2 in (0, 4) for k3 in (0, 4) if (k2 + k3 - 8) % 8 == 0}
    assert pairs == set(c.K_CLASSES)


def test_r311_6d_has_only_6a():
    """R311: R252/R253 leave 6A realized and 1^5 2^5 3^1 6^1 open in D = 6 (T4); R310 closes
    the latter, so 6A is the only rootless shape in 6D, with or without P1. 6A has
    m1 = 2 < D - 2 = 4: H4+ fails in 6D for every rootless model."""
    t = c9.table("T4", 6)
    opens = [k for k, v in t.items() if v == "open"]
    assert opens == [(5, 5, 1, 1)]
    realized = [k for k, v in t.items() if v == "realized"]
    assert realized == [(2, 2, 2, 2)] and realized[0][0] - 4 < 0


def test_r313_three_open_4d_shapes_excluded():
    """R313: B2 alone kills 1^8 2^-1 6^3 (only A2(2), wrong 2-index), 1^1 2^-2 3^-3 6^6
    (B2 = N(3): odd for x = 0, D4(3) with the wrong 2-index for x = 2) and 1^-8 2^7 6^3 (genus of
    A2^5: three classes, all with roots, no rootless index-2 sublattice)."""
    r = c.r313_exclusions()
    assert all(v["excluded"] for v in r.values())
    assert r["1^-8 2^7 6^3"]["roots"] == [30, 30, 30]
    assert c.a2_5_reciprocity()


def test_oscillator_counts_match_known_sectors():
    """R220 (1^1 2^7 3^-3 6^3), theta sector: E_L = -1/6 and three alpha_{-1/6} (a6 = 3)."""
    fr = c9.frame_of_key((1, 7, -3, 3))
    assert c.oscillator_counts(fr, 1, F(1, 6))[F(1, 6)] == 3


def test_r312_spectrum_of_the_balanced_shape():
    """R312: 1^7 2^-5 3^-5 6^7 (balanced, B1 = A2(-1) + A2(2)): n_V = 3, n_H = 76 =
    7 + 7 + 41 + 21; modular Z(1, 0) = direct count 14; traces Z(2, 3) = 2, Z(3, 1) = -2."""
    mp.mp.dps = 20
    s = c.spectrum((7, -5, -5, 7), m_pts=48)
    assert s["trace_error"] < 0.02
    assert s["traces"][(1, 0)] == s["direct"][1] == 14
    assert (s["n_V"], s["n_H"]) == (3, 76)
    assert tuple(s["hypers"].values()) == (7, 7, 41, 21)
    assert s["D"] == [1, 81, 128]


@pytest.mark.parametrize("key", [(1, 7, -3, 3), (5, -4, 1, 4), (4, 1, -4, 5)])
def test_r312_direct_counts_and_integrality(key):
    """R312: direct counts Z(k, 0) of every P1 model reproduce SPECTRA with the stored traces;
    R220 (1^1 2^7 3^-3 6^3) is the calibration: n_V = 7, n_H = 80 as in R220/R267."""
    n_v, n_h, hyp = c.SPECTRA[key]
    fr = c9.frame_of_key(key)
    a1 = c.cyclotomic_multiplicities(fr)
    assert n_v == a1[1] - 1 and hyp[0] == a1[6]
    d = {k: c.direct_count(key, k) for k in (1, 2, 3)}
    assert F(d[1], 2) == hyp[1]
    assert sum(hyp) == n_h


def test_r312_calibration_against_r220():
    mp.mp.dps = 20
    s = c.spectrum((1, 7, -3, 3), m_pts=48)
    assert s["traces"] == {(1, 0): 24, (1, 1): 24, (2, 1): 6, (2, 3): 6, (3, 1): -8, (3, 2): -8}
    assert (s["n_V"], s["n_H"]) == (7, 80)


def test_r312_balanced_model_has_no_decompactification():
    """B1 = A2(-1) + A2(2) of 1^7 2^-5 3^-5 6^7 is anisotropic (no isotropic vector in a box;
    proof in the note), so it contains no U: no limit to D = 5 or 6."""
    assert c.isotropic_b1_vectors((7, -5, -5, 7), bound=6) == 0
    assert c.isotropic_b1_vectors((2, 2, 2, 2), bound=1) > 0  # U + U + D4
