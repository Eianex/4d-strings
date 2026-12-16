"""R255-R256: the plane-3 string threshold of the P2 vacuum to all massive levels (opus-5.5-high,
2026-12-16; astra's line #130). Note: notes/r235-constant.md. Module: strings4d.r235_constant.
About 2 min (the P2 set-up is shared with tests/test_astra_line12.py)."""

import strings4d.r235_constant as R


def test_plane3_threshold_is_universal():
    """R255: in all eight <g^2> (plane 3) sectors the threshold integrands of SU(3)_c, SU(2)_weak
    and U(1)_Y (k_Y = 5/3) are the same function of tau at every computed mass level (p_L^2/2,
    |p_R|^2/2 <= 4): the R235 constant is 0, Delta_3 - Delta_2 = Delta_2 - Delta_1 = 0 from
    plane 3. Normalisation checked on the massless constants of R230 (b^{(0,2)} = 4.5,
    3 b^{(2,0)} = 40.5, b' = 15). R256, corrected by R355: the common value is Delta = -7.31
    (DKL: b' subtracted; R256 had -3.65, a factor 2 short)."""
    from test_astra_line12 import _p2
    d, _, _ = _p2()
    from strings4d.hidden_shift_scan import shift_coordinates
    from test_astra_line9 import P2
    from test_copy0_shift_scan import total_shift
    from test_three_family_shift import model
    a = shift_coordinates(model(), total_shift(*P2))
    r = R.plane3_thresholds(d["m"], a, d["facs"], d["y"], d["colour"], d["weak"], lmax=4.0)
    assert abs(r["c"] + 3) < 1e-12 and r["det"] == 9
    assert r["n_untwisted"] == 12 and r["n_twisted"] == 108
    for k in ("c", "w", "Y"):
        assert abs(r["massless_untwisted"][k] - 4.5) < 1e-9
        assert abs(r["massless_twisted"][k] - 40.5) < 1e-9
        assert abs(r["b_prime"][k] - 15) < 1e-9
    assert r["max_rel_diff"] < 1e-12
    assert r["max_untwisted_coset_diff"] < 1e-8
    dl = r["delta"]
    assert abs(dl["c"] - dl["w"]) < 1e-9 and abs(dl["w"] - dl["Y"]) < 1e-9
    assert abs(dl["c"] + 7.31) < 4e-3
