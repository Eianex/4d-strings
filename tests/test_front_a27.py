"""Tests for notes/front-a-27.md (R2180-R2187): the level map for k = 1, 2, 3, 6. Fast tests take a
few seconds (pure arithmetic, one-loop running, E8 vectors of norm <= 2). STRINGS4D_SLOW=1 adds the
check of the level-six row on the M24 and N(D4^6) line lattices (about 45 s)."""
import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_a27 as F

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


# ---------------------------------------------------------------- R2180: allowed k_Y per level


def test_r2180_allowed_ky_per_level():
    assert F.allowed(1, 1, 3) == [Fr(5, 3), Fr(17, 3), Fr(29, 3)]
    assert F.allowed(2, 2, 3) == [Fr(10, 3), Fr(22, 3), Fr(34, 3)]
    assert F.allowed(3, 3, 3) == [Fr(1), Fr(5), Fr(9)]
    assert F.allowed(6, 6, 3) == [Fr(2), Fr(6), Fr(10)]
    for k in F.LEVELS:
        # 5k/3 always passes 3 k_Y + 7k = 12k = 0 mod 12, with |phi_Y|^2 = 2k
        assert F.phi_norm(F.gut_ky(k), k, k) == 2 * k
        # all allowed values are 4N - 7k/3
        assert all((x + Fr(7 * k, 3)) % 4 == 0 for x in F.allowed(k, k, 6))
    assert [F.gut_position(k) for k in F.LEVELS] == [1, 1, 2, 3]
    # mixed levels: the congruence 3 k_Y + 3 k2 + 4 k3 = 0 mod 12
    assert F.allowed(1, 3, 2) == [Fr(3), Fr(7)]
    assert F.allowed(3, 2, 2) == [Fr(7, 3), Fr(19, 3)]


# ---------------------------------------------------------------- R2181: the X-type vector


def test_r2181_x_vector_norm_weight_and_flow():
    for k in F.LEVELS:
        d = F.x_vector_identity(k)
        assert d["matches_charges"] and d["x_norm"] == Fr(2, k)
        assert F.flow_weight(k) == k
    assert [F.x_weight(k) for k in F.LEVELS] == [Fr(1), Fr(53, 80), Fr(23, 45), Fr(269, 864)]
    # at level one the X state is exactly a current; above, strictly below weight 1
    assert all(F.x_weight(k) < 1 for k in (2, 3, 6))


# ---------------------------------------------------------------- R2182: massless reps, anomaly


def test_r2182_massless_reps_and_anomaly():
    dims = {k: sorted({F.dim_su3(a, b) for a, b, *_ in F.su3_reps(k)}) for k in F.LEVELS}
    assert dims[1] == [1, 3]
    assert dims[2] == [1, 3, 6, 8]
    assert dims[3] == [1, 3, 6, 8, 10, 15]
    assert dims[6] == [1, 3, 6, 8, 10, 15, 24, 27]
    assert [F.su2_reps(k)[-1] for k in F.LEVELS] == [Fr(1, 2), Fr(1), Fr(3, 2), Fr(2)]
    assert (F.anomaly(1, 0), F.anomaly(2, 0), F.anomaly(3, 0), F.anomaly(2, 1),
            F.anomaly(1, 1), F.anomaly(3, 1), F.anomaly(2, 2)) == (1, 7, 27, 14, 0, 64, 0)
    assert [F.antiquarks_forced(k) for k in F.LEVELS] == [True, False, False, False]


# ---------------------------------------------------------------- R2183: the lock lemma


def test_r2183_lock_homomorphism_and_level_one():
    assert F.lock_triality(6, 1) == [0, 1, 2, 0, 1, 2]
    assert F.lock_triality(3, 2) == [0, 2, 1]
    with pytest.raises(ValueError):
        F.lock_triality(2, 1)
    with pytest.raises(ValueError):
        F.lock_triality(4, 1)
    ob = F.level_one_lock_obstruction(2)
    assert abs(ob["omega_norm"] - 2 / 3) < 1e-12
    assert ob["by_triality"] == {0: 79, 1: 81, 2: 81}


# ---------------------------------------------------------------- R2184: placement under the lock


def test_r2184_placement_z3_z6():
    z3 = F.lock_placement(F.Z3)
    assert z3["Q"] == [1] and z3["ubar"] == [] and not z3["both_possible"]
    assert F.yukawa_triples(F.Z3) == []
    z6i = F.lock_placement(F.Z6_I)
    assert z6i["Q"] == [1] and z6i["ubar"] == [2] and z6i["both_automatic"]
    assert F.yukawa_triples(F.Z6_I) == [(1, 2, 3)]
    z6ii = F.lock_placement(F.Z6_II)
    assert z6ii["left"] == {0: "both", 1: "L only", 2: "both", 3: "both", 4: "both"}
    assert z6ii["Q"] == [1, 4] and z6ii["ubar"] == [2] and z6ii["L_H"] == [0, 3]
    assert z6ii["both_possible"] and not z6ii["both_automatic"]
    assert F.yukawa_triples(F.Z6_II) == [(1, 2, 3), (4, 2, 0)]
    # the fixed-point families' Yukawa: 1/6 + 1/3 + 1/2 = 1
    assert Fr(1, 6) + Fr(2, 6) + Fr(3, 6) == 1


# ---------------------------------------------------------------- R2186: couplings


def test_r2186_coupling_cost_and_mixed_levels():
    rows = {k: F.equal_level_cost(k) for k in F.LEVELS}
    assert abs(rows[1]["alpha_U_inv"] - 24.3) < 0.1 and abs(rows[1]["M_U"] / 2.0e16 - 1) < 0.02
    for k in F.LEVELS:
        assert abs(rows[k]["alpha_string"] * rows[1]["alpha_U_inv"] - k) < 1e-9
        assert abs(rows[k]["M_string"] / rows[1]["M_string"] - k ** 0.5) < 1e-9
    assert abs(rows[6]["alpha_string"] - 0.247) < 0.001 and abs(rows[6]["M_string"] - 9.3e17) < 1e16
    fits = [(a, b) for a in F.LEVELS for b in F.LEVELS if F.mixed_level_fit(a, b)["fits"]]
    assert fits == [(1, 1), (2, 2), (3, 3), (6, 6)]
    for k in F.LEVELS:
        assert F.mixed_level_fit(k, k)["nearest_allowed"] == F.gut_ky(k)
    assert not any(F.mixed_level_fit(a, b, susy=False)["fits"] for a in F.LEVELS for b in F.LEVELS)


# ---------------------------------------------------------------- R2187: the map


def test_r2187_level_map():
    m = {r["k"]: r for r in F.level_map()}
    assert [m[k]["gut_forced"] for k in F.LEVELS] == [True, False, False, False]
    assert m[6]["x_cartan_norm"] == Fr(1, 3) and m[1]["x_cartan_norm"] == 2
    assert Fr(17, 3) in m[1]["allowed_ky"] and Fr(11, 3) not in m[1]["allowed_ky"]  # MODEL_B
    assert Fr(10) in m[6]["allowed_ky"]                                             # M24, D4^6


@SLOW
def test_r2187_level_six_row_on_models():
    from strings4d import front_a24 as A
    for rows in A.level_six_reports().values():
        lv = rows[0]["levels"]
        assert (lv["k2"], lv["k3"], lv["kY"]) == (6, 6, 10)
        assert Fr(int(lv["kY"])) == F.gut_ky(6) and F.gut_position(6) == 3
        assert {Fr(str(x[1])) for x in rows[0]["x_type"]} == {F.x_cartan_norm(6)}
