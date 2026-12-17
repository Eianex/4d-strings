"""core-54 (R890-R895): string thresholds of P47 and the diagonal-breaking threshold (< 20 s)."""

import math
from fractions import Fraction as Fr

from strings4d import core_fiftyfour as m

Z = (Fr(0), Fr(0))
H = Fr(1, 2)


def test_r890_n2_spectra_and_betas():
    # 6D gravitational anomaly n_H - n_V = 244 in both N = 2 theories, no projection failures
    for k, (nv, nh) in {2: (202, 446), 3: (88, 332)}.items():
        sp = m.n2_spectrum(k)
        assert (sp["n_V"], sp["n_H"], sp["failed_projection"]) == (nv, nh, 0)
    b2, b3 = m.n2_betas(2), m.n2_betas(3)
    su5 = {Z: -9, (Fr(0), H): 13, (H, Fr(0)): 7, (H, H): -5}
    for g in ("SU5a", "SU5b", "SU5a'", "SU5b'"):
        assert b2[g]["b"] == 6 and b2[g]["classes"] == su5
        assert b3[g]["b"] == 24
    assert b2["SU3h"]["b"] == 6 and b2["SU3h"]["classes"] == {Z: -5, (Fr(0), H): 9,
                                                                (H, Fr(0)): 11, (H, H): -9}
    assert b3["SU3h"]["b"] == 0


def test_r891_sm_thresholds_universal_for_all_moduli():
    t = m.sm_table()
    assert (t[2]["col"], t[2]["su2"], t[2]["Y"], t[2]["b1_gut"]) == (12, 12, 20, 12)
    assert (t[3]["col"], t[3]["su2"], t[3]["Y"], t[3]["b1_gut"]) == (48, 48, 80, 48)
    assert t[2]["sm_universal"] and t[3]["sm_universal"]
    assert (t[2]["col_prime"], t[3]["col_prime"]) == (6, 16)
    for T3, U3, T2 in ((m.RHO, m.RHO, 1j), (1.3j, 0.2 + 1.1j, 0.1 + 7j), (40j, 1j, 25j)):
        d = m.nonuniversal_string(T3, U3, T2)
        assert abs(d["d32"]) < 1e-9 and abs(d["d21"]) < 1e-9 and d["max_class_diff"] == 0
    assert math.isclose(m.dkl(m.RHO, m.RHO), 2.0670, abs_tol=1e-3)


def test_r892_universal_growth_and_bound():
    s = m.large_volume_slope("SU5a")
    assert math.isclose(s[3], math.pi) and math.isclose(s[2], 8 * math.pi / 3)
    assert m.large_volume_slope("SU5b") == s
    b = m.perturbative_bound(25.0)
    assert math.isclose(b["ImT3_max"], 50.0) and math.isclose(b["ImT2_max"], 18.75)


def test_r893_sm_only_breaking_threshold_needs_light_xy():
    top = m.max_root_mxy(lr=[x / 4 for x in range(-12, 13)])
    assert top["M_XY"] < 3e13 < top["proton_bound"] / 100
    n = m.needed((), 1e16)
    assert 7.5 < n["d21"] < 8.3 and -1.0 < n["d32"] < -0.3


def test_r894_breaking_threshold_replaces_second_fragment():
    L = (("Q", 1, 1.5e3),)
    e = m.exact_r(L, -1.5, -0.4)
    assert abs(e["alpha_s"] - 0.118) < 1e-4 and e["proton_ok"] and e["below_string"]
    assert 0.08 < e["r"] < 0.12 and 5e15 < e["M_XY"] < 1.2e16 and e["mu"] < 3e16
    e5 = m.exact_r((("Q", 1, 1e5),), -1.5, -0.4)
    assert 0.18 < e5["r"] < 0.3 and e5["proton_ok"]
