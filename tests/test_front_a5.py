"""Tests for front A-5 (notes/front-a-5.md, R1140-R1147). The fast ones (about 15 s) check the SM
element of SU(6) and the finite family S on the diagonal plane; the full spectra (about 45 s each)
and the hypercharge searches (minutes) need STRINGS4D_SLOW=1."""
import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_a5 as f

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")

# The four diagonal-plane shift vectors with exactly three net quark doublets (up to the sign of
# the last D4 entry, which gives identical spectra): (SM element residues, D4 part in twelfths).
MODEL_A = ((0, 1, 4), (6, 4, 4, -2))
MODEL_B = ((1, 2, 5), (6, 2, 2, -2))
MODEL_C = ((1, 2, 5), (6, 6, 6, -6))
MODEL_D = ((2, 1, 4), (6, 4, 4, -2))
MODEL_E = ((3, 2, 5), (6, 6, 6, -6))
# Hypercharge of model B (coefficients on f.u1_basis): three SM families, no chiral exotics.
Y_B = tuple(Fr(x) for x in ("-1/6", "1/3", "1/6", "1/6", "-5/6", "-5/6", "1", "0"))


def _a5(t):
    return (f.sm_block_vector(t), f.Z6, f.Z6, f.Z6)


def test_r1140_sm_element():
    els = f.sm_block_elements()
    assert len(els) == 12 and len(f.sm_classes()) == 6
    assert f.hypercharge_element() in els
    for t in els:
        assert f.sm_gaps(t) == (Fr(1, 6), Fr(1, 3), Fr(1, 2))
        ph = f.root_phases(t)
        assert ph["(3,2)"] in (Fr(1, 6), Fr(5, 6))
        assert ph["(3,1)"] in (Fr(1, 3), Fr(2, 3))
        assert ph["(1,2)"] == Fr(1, 2)
        a, b, c = t
        assert any(((a - 4 * s - k) % 6, (b - 3 * s - k) % 6, (c - k) % 6) == (0, 0, 0)
                   for k in range(6) for s in (1, -1))
        v = f.sm_block_vector(t)
        assert sum(v) == 0 and f.sm_pattern(v) is not None


def test_r1146_weyl_lifts_never_level_matched():
    # odd-twelfths lifts with a (3,2,1) block exist only for the cycle types (2,1^4) and (1^6)
    for c in ((6,), (3, 3), (3, 2, 1), (3, 1, 1, 1), (2, 2, 1, 1)):
        assert not any(f.sm_pattern(b) for b in f._cycle_lifts(c, 1))
    sm = [b for b in f._cycle_lifts((2, 1, 1, 1, 1), 1) if f.sm_pattern(b)]
    assert len(sm) == 96 and {sum(x * x for x in b) % 48 for b in sm} == {30}
    assert {sum(x * x for x in b) % 48 for b in f._cycle_lifts((6,), 1)} == {22}
    assert {sum(x * x for x in b) % 48 for b in f._cycle_lifts((3, 3), 1)} == {22}
    assert {sum(x * x for x in b) % 48 for b in f._cycle_lifts((3, 2, 1), 1)} == {14}
    assert {sum(x * x for x in d) % 48 for d in f._d4_lifts(((1, 1), (1, 1), (2, 1)))} == {24}
    assert {sum(x * x for x in d) % 48 for d in f._d4_lifts(((1, 1), (3, 1)))} == {32}
    # the two D4-plane profiles with a (2,1^4) block: 144 V^2 = 24 mod 48, never level matched
    assert (3 * 22 + 30 + 24) % 48 == 24 and (2 * 22 + 14 + 30 + 32) % 48 == 24
    profs = [p for p, _ in f.d4_plane_profiles()]
    with_sm = {tuple(sorted(p)) for p in profs if (2, 1, 1, 1, 1) in p}
    assert with_sm == {((2, 1, 1, 1, 1), (3, 3), (6,), (6,)),
                       ((2, 1, 1, 1, 1), (3, 2, 1), (6,), (6,))}


@SLOW
def test_r1146_weyl_family_empty():
    assert all(not res for res in f.weyl_sm_lifts().values())


def test_r1141_family_s_diagonal():
    fam = f.family_s("diagonal")
    assert len(fam) == 39
    keys = {(m["t"], m["d4"]) for m in fam}
    for t, d in (MODEL_A, MODEL_B, MODEL_C, MODEL_D, MODEL_E):
        assert (t, d) in keys
        assert f.fast_order("diagonal", _a5(t), d) == 6 and f.level_matched(_a5(t), d)
    gt = f.gauge_type("diagonal", _a5(MODEL_B[0]), MODEL_B[1])
    assert gt == (("A", 1), ("A", 2), ("A", 2), ("A", 2), ("A", 2), ("A", 5))


@SLOW
def test_r1141_family_s_d4_and_closure():
    assert len(f.family_s("d4")) == 18
    for t, d in (MODEL_A, MODEL_B):
        assert f.shift_model("diagonal", _a5(t), d).closure_defect() < 1e-10


@SLOW
def test_r1143_three_quark_doublets():
    for (t, d), table in ((MODEL_A, {"(3,2)": 3, "(3b,1)": 10, "(3,1)": 4}),
                          (MODEL_B, {"(3,2)": 1, "(3b,2)": 4, "(3,1)": 12, "(3b,1)": 6})):
        r = f.full("diagonal", _a5(t), d)
        assert r["closure"] < 1e-10 and r["N"] == 1 and r["tachyons"] == 0
        got = f.table(r["net_content"])
        assert {k: got.get(k, 0) for k in table} == table
        assert abs(f.quark_doublets(r["net_content"])) == 3
        s0 = f.table(r["per_sector"][0])
        assert s0["(1,2)"] == 2 and s0["(8,1)"] == 1
        assert (s0.get("(3,2)"), s0.get("(3b,1)")) == (1, 1) or \
            (s0.get("(3b,2)"), s0.get("(3,1)")) == (1, 1)


@SLOW
def test_r1144_hypercharge_model_b():
    t, d = MODEL_B
    r = f.full("diagonal", _a5(t), d)
    assert f.sm_family_readings("diagonal", _a5(t), d, r["net_content"], 3, 3) != []
    r_a = f.full("diagonal", _a5(MODEL_A[0]), MODEL_A[1])
    assert f.sm_family_readings("diagonal", _a5(MODEL_A[0]), MODEL_A[1],
                                r_a["net_content"], 3, 3) == []
    basis = f.u1_basis("diagonal", _a5(t), d)
    ab = f.abelian_charges(r["net_content"], basis)
    from collections import Counter
    cy = Counter()
    for (hw, ch), m in ab.items():
        (p, q), j = hw
        y = -sum(a * b for a, b in zip(Y_B, ch, strict=True))       # model B: Q < 0, conjugate
        cy[(((q, p), j), y)] += m
    nbad, _ = f._sm_check(cy, 3)
    assert nbad == 0
    gram = [[sum(x * y for x, y in zip(u, w, strict=True)) for w in basis] for u in basis]
    ky = 2 * sum(Y_B[a] * gram[a][b] * Y_B[b] for a in range(len(basis))
                 for b in range(len(basis)))
    assert ky == Fr(25, 3)
