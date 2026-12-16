"""R298-R299: independent recount of the R195-R197 spectrum (no theta series, no S/T)."""

from fractions import Fraction as F

from strings4d import verify_r195 as v


def test_lattices_and_unprojected_counts():
    for d6 in (False, True):
        ok = v.lattice_ok(d6)
        assert ok == {"even": True, "det": 1, "g_integral": True, "g_isometry": True}
    assert [v.left_vacuum(k, False) for k in (1, 2, 3)] == [F(-1, 6), F(-1, 3), F(-1, 2)]
    assert [v.degeneracy_sq(k, False) for k in (1, 2, 3)] == [4, 1, 64]
    # (oscillators + rigid momenta) x D_k, as in R189 / R197
    tot4 = {k: c["total"] for k, c in v.phase_free_counts(False).items()}
    tot6 = {k: c["total"] for k, c in v.phase_free_counts(True).items()}
    assert tot4 == {1: 4, 2: 30, 3: 64}
    assert tot6 == {1: 52, 2: 246, 3: 640}


def test_so8_level_3_from_rootless_lattice():
    assert v.untwisted_roots(False)["roots"] == 0
    rt = v.untwisted_roots(True)
    assert rt["roots"] == 72 and rt["orbits"] == [3] * 24
    assert set(rt["phases"]) == {1}  # standard lift: g^3 = +1 on every orbit
    d4 = v.is_d4_at_level_3(rt["charges"])
    assert d4["n"] == 24 and d4["norms"] == {F(2, 3)} and d4["reflection_closed"]
    ch = v.charged_hypers_6d()
    assert ch["n_charges"] == 24 and ch["norms"] == {F(1, 3)}
    assert ch["per_charge_profile"] == {(2, 4, 4)} and ch["total"] == 240


def test_spectrum_verdicts():
    assert v.theta3_heisenberg(False) == {"rank_N": 12, "dim_V": 6, "dim_V_sigma": 2}
    res = v.verdict()
    assert res["b0"] == [4]
    assert len(res["six_d"]) == 1
    six = res["six_d"][0]
    assert (six["n_V"], six["n_H"]) == (28, 272)
    assert six["hypers"] == {"untwisted": 2, "t1": 52, "t2": 110, "t3": 108}
    four = res["four_d"][0]
    assert (four["n_V"], four["n_H"]) == (7, 32)
    assert four["hypers"] == {"untwisted": 2, "t1": 4, "t2": 14, "t3": 12}
    # even without the Heisenberg input, the 6D anomaly alone forces n_H(4D) = 32
    assert res["four_d_nH_anomaly_only"] == {32}
