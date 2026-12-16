"""Tests for notes/core-9.md (R250-R254, R302): the open P1 shape and the census of rootless shapes."""

from fractions import Fraction as F

import pytest

from strings4d import core_nine as c


def test_r250_open_p1_shape_has_no_rootless_phi3_block():
    """R250: the rigid Phi3 block of 1^-1 2^8 3^3 (rank 6, det 432, discriminant F4^2 + F3^3)
    would contain a unimodular Hermitian overlattice, which is I_3 (Hermite); the sublattices of
    index 4 are kernels of F4-functionals of weight 1, 2, 3. Weight 2 is the only one in the
    genus (elementary 2-part) and it has roots; weights 1 and 3 have 2-part (Z/4)^2. A brute
    force over omega-invariant Grams finds rootless lattices of det 432, never with F4^2."""
    r = c.r250_genus_classification()
    assert r["hermite"] == {"rank6_det27_min2": True, "rank4_det9_min2": True}
    k = r["kernels"]
    assert all(k[w]["det"] == 432 for w in (1, 2, 3))
    assert k[2]["invariants"] == [2, 6, 6, 6]  # (Z/2)^4 + (Z/3)^3: the genus, A2 + A2(2)^2
    assert k[2]["min"] == 2
    for w in (1, 3):
        assert any(v % 4 == 0 for v in k[w]["invariants"])
    assert k[3]["min"] == 4  # rootless, but in the wrong genus
    found = c.r250_brute_force(rng=1, hmax=2)
    assert found == {(3, 12, 12): 12, (12, 36): 36}


def test_r251_complete_census_is_nested_and_twist_blind():
    """R251: vacuum level matching in all sectors leaves 23 generalised order-6 shapes in
    D = 4 and 19 in D = 5, 6 (m6 up to 12: R218 capped m6 at 4 and missed 1^1 2^-2 3^-3 6^6).
    The sets are nested (a shape fits in D iff a1 >= D - 2) and identical for the T^4 rotation
    and for Z6-II. P1 shapes: 6 in every D <= 6."""
    sets = {}
    for tw in ("T4", "Z6II"):
        for d in (4, 5, 6):
            sets[(tw, d)] = {c._key(r["frame"]) for r in c.census(d, tw)}
    assert [len(sets[("T4", d)]) for d in (4, 5, 6)] == [23, 19, 19]
    assert all(sets[("T4", d)] == sets[("Z6II", d)] for d in (4, 5, 6))
    assert sets[("T4", 6)] <= sets[("T4", 5)] <= sets[("T4", 4)]
    p1 = {c._key(r["frame"]) for r in c.census(4) if r["P1"]}
    assert len(p1) == 6 and (2, 2, 2, 2) in p1 and (-1, 8, 3, 0) in p1
    low = {c._key(r["frame"]) for r in c.census(4) if r["trace"] <= 1}
    assert len(low) == 12 and (1, -2, -3, 6) in low
    assert c.twist_fits(6, "T4") and not c.twist_fits(6, "Z6II") and c.twist_fits(4, "Z6II")


def test_r252_obstructions_leave_only_6a_with_p1_in_6d():
    """R252: packing (Hermite/Blichfeldt), R250, integral NSV degeneracies, momentum level
    matching and Milgram's formula on every block. D = 6: only 6A and 1^5 2^5 3^1 6^1 survive
    (the rank-2 invariant block is forced to be A2(2), whose 2-part has Gauss index 4, which
    kills 1^4 2^1 3^-4 6^5 and 1^-5 2^10 3^-1 6^2). D = 4: 19 survive (Milgram kills
    1^14 2^-4 3^-2 6^4). With P1: 6A alone in D = 6, five shapes in D = 4."""
    surv = {}
    for d in (4, 6):
        surv[d] = {c._key(r["frame"]): r["P1"] for r in c.census(d)
                   if not c.rigid_excluded(r["mults"], d) and c.glue_options(r["mults"], d)}
    assert set(surv[6]) == {(2, 2, 2, 2), (5, 5, 1, 1)}
    assert [k for k, p in surv[6].items() if p] == [(2, 2, 2, 2)]
    assert len(surv[4]) == 19 and (14, -4, -2, 4) not in surv[4]
    assert sum(surv[4].values()) == 5 and (-1, 8, 3, 0) not in surv[4]
    import sympy as sp

    assert c.binary_rootless(12) and all(f.det() == 12 for f in c.binary_rootless(12))
    assert {c.gauss2(f) for f in c.binary_rootless(12)} == {4}
    assert c.gauss2(sp.Matrix([[4, -2], [-2, 4]])) == 4


@pytest.mark.parametrize("key", sorted(c.REALIZED[("T4", 4)]))
def test_r253_explicit_rootless_models_in_4d(key):
    """R253: every listed T^4-rotation shape has an explicit even self-dual Gamma^{22,6} with
    the right char poly, level matching (vacuum and momenta) in all sectors, integral NSV
    degeneracies, even lambda.g^3 lambda and rootless Phi2 and Phi3 parts."""
    chk = c.realized_checks("T4", 4, key)
    assert chk["ok"], chk


def test_r253_6a_in_6d_and_the_d4_table():
    """R253: 6A in D = 6 (as R197); the D = 4 table: 11 realized (all 5 P1 survivors), 4
    excluded, 8 open; D = 6: 1 realized, 17 excluded, 1 open."""
    chk = c.realized_checks("T4", 6, (2, 2, 2, 2))
    assert chk["ok"] and chk["D"] == [2, 1, 8, 1, 2]
    t4 = c.table("T4", 4)
    stat = [v.split(":")[0] for v in t4.values()]
    assert (stat.count("realized"), stat.count("excluded"), stat.count("open")) == (11, 4, 8)
    p1 = {c._key(r["frame"]) for r in c.census(4) if r["P1"]}
    assert all(t4[k] == "realized" for k in p1 if k != (-1, 8, 3, 0))
    assert t4[(-1, 8, 3, 0)] == "excluded:R250"
    t6 = c.table("T4", 6)
    stat6 = [v.split(":")[0] for v in t6.values()]
    assert (stat6.count("realized"), stat6.count("excluded"), stat6.count("open")) == (1, 17, 1)


def test_r254_h4_plus_selects_4d_over_all_p1_shapes():
    """R254: with P1 and a rootless parent (T^4 rotation, H3), the internal trace
    m1 - (D - 2) >= 0 holds for no shape in D = 6 (only 6A, trace -2) and for 4 of the 5 in
    D = 4; equality m1 = D - 2 (A2) picks 6A in D = 4 alone."""
    p1_6 = [k for k, v in c.table("T4", 6).items() if v == "realized"]
    assert p1_6 == [(2, 2, 2, 2)] and 2 - (6 - 2) < 0
    p1_4 = [k for k, v in c.table("T4", 4).items()
            if v == "realized" and c.vacuum(c.frame_of_key(k)) == F(-1, 6)]
    traces = sorted(k[0] - 2 for k in p1_4)
    assert traces == [-1, 0, 2, 3, 5]
    assert [k for k in p1_4 if k[0] == 2] == [(2, 2, 2, 2)]


@pytest.mark.parametrize("key", sorted(c.REALIZED[("Z6II", 4)]))
def test_r255_z6ii_models(key):
    """R255: with the Z6-II right twist (only in D <= 4) 18 shapes are realized explicitly,
    including the T^4-forbidden P1 shape 1^-1 2^8 3^3 (the Phi3 block is no longer rigid)."""
    chk = c.realized_checks("Z6II", 4, key)
    assert chk["ok"], chk


def test_r255_z6ii_table():
    t = c.table("Z6II", 4)
    stat = [v.split(":")[0] for v in t.values()]
    assert (stat.count("realized"), stat.count("excluded"), stat.count("open")) == (18, 3, 2)
    assert t[(-1, 8, 3, 0)] == "realized"
