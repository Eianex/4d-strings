"""Tests for R440- (notes/core-22.md): 6A x Z6-I beyond the D4 points (su(4) at level one) and
every Standard-Model embedding at point B.

Fast: the saturated blocks, the root systems of Gamma_L at A, B and at the A2(-2)^2 plane
(A1^6 + E6 + E7), the gauge algebra with levels there (su(4) at level one, about 40 s), and
the SM index at point B (frozen spectrum of core_twenty). Slow (STRINGS4D_SLOW=1): the plane
census, the exhaustive vacuum search for one embedding, and the spectrum at the new point."""

import os
from collections import Counter

import pytest

from strings4d import core_twentytwo as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"

# the B6 plane A2(-2) + A2(-2) (saturated-block coordinates) and the B3 atom line
E7_PLANE = ((0, 0, -1, -1, 0, 0, 0, 0), (0, 0, 0, -1, 0, 0, 0, 0),
            (-1, -1, 0, 0, 0, 0, 0, 0), (0, -1, 0, 0, 0, 0, 0, 0))


def test_r440_blocks_and_known_points():
    """Saturated B3 and B6 equal the atom sums (det 15552, 576); the D4 points give
    A5^3 + E6 (A, det 12) and A1^3 + A11 + E6 (B, det 12)."""
    for blk, det in (("B3", 15552), ("B6", 576)):
        b = c.block(blk)
        assert b["det"] == b["atom_det"] == det
    a3 = c.atom_b3()
    ra = c.root_type(c.d4_point("A"), a3)
    rb = c.root_type(c.d4_point("B"), a3)
    assert (c.root_name(ra[0]), ra[1]) == ("A5^3 + E6", 12)
    assert (c.root_name(rb[0]), rb[1]) == ("A1^3 + A11 + E6", 12)


def test_r440_e7_plane_root_system():
    """The B6 plane A2(-2)^2 (det 144) with the B3 atom: Gamma_L = A1^6 + E6 + E7, det 432."""
    rt = c.root_type(E7_PLANE, c.atom_b3())
    assert (c.root_name(rt[0]), rt[1]) == ("A1^6 + E6 + E7", 432)


def test_r441_su4_level_one():
    """At that point g0 = su(4)_1 + su(2)_1^2 + sp(6)_1 + su(2)_3^2 + u(1)^4 (dim 52, rank 14);
    at B the levels of core-20 (su(4)_2) are reproduced."""
    name = c.register("E7", E7_PLANE, c.atom_b3())
    g = c.g0_levels(name)
    assert g["dim"] == 52 and g["rank"] == 14 and g["u1"] == 4
    assert sorted((t, round(float(k))) for t, k in g["factors"]) == [
        ("sp(6)", 1), ("su(2)", 1), ("su(2)", 1), ("su(2)", 3), ("su(2)", 3), ("su(4)", 1)]


def _embedding():
    s3 = c.su3_embeddings()[0]
    return s3, c.su2_embeddings(s3)[2]


def test_r443_sm_index_point_b():
    """Point B, su(3)_c in su(4)_2 (4 -> 3 + 1) and su(2)_L a short-root su(2) of sp(4): the
    index allows two SM families for a suitable hypercharge (Y orthogonal to t_A); with the
    R421 vacuum (Y(vev) = 0) none."""
    s3, s2 = _embedding()
    ct = c._ct()
    names = [f["type"] for f in ct.point_b()["factors"]]
    fac = {r: i for i, rs in enumerate(ct.factor_roots()) for r in rs}
    assert names[s3[2]] == "su(4)"
    assert names[fac[s2[0]]] == "sp(4)" and c._fip(s2[0], s2[0]) == 1  # short root
    net = c.sm_net(s3, s2)["net"]
    r = c.max_families(net, depth=0)
    assert r["k"] == 2 and r["flip"]
    assert c.max_families(net, depth=0, extra=c.vev_equations(s3, s2))["k"] == 0
    assert c.realizable(s3, s2)


def test_r443_diagonal_colour_not_realizable():
    """A diagonal su(3) in su(4) + sp(6) needs a state charged under both: none at point B."""
    diag = [s for s in c.su3_embeddings() if s[2] < 0]
    assert diag
    s2 = c.su2_embeddings(diag[0])[0]
    assert not c.realizable(diag[0], s2)


@pytest.mark.skipif(not SLOW, reason="slow: set STRINGS4D_SLOW=1 (about 5 min)")
def test_r444_no_vacuum_keeps_hypercharge():
    """Exhaustive flat search for the embedding of test_r443: no D-flat set of su(3)_c x
    su(2)_L-singlet vevs is neutral under any family hypercharge."""
    s3, s2 = _embedding()
    r = c.sm_vacuum_exhaustive(s3, s2)
    assert r["spaces"] == 72 and r["d_flat_flats"] == 0 and r["best"] == 0


@pytest.mark.skipif(not SLOW, reason="slow: set STRINGS4D_SLOW=1 (about 3 min)")
def test_r440_plane_census_small():
    """Planes with majorant <= 8: 481 B6 planes (432 D4, 48 det 36, 1 det 144)."""
    pl = c.b6_planes((-2, -4), 8)
    assert Counter(d for d, _ in pl) == Counter({4: 432, 36: 48, 144: 1})
