"""core-36 (R710-R715): geometric breaking of the su(6)_1 at the k_Y = 5/3 points.

Fast checks (~15 s) on the frozen tests/data/core36.json (scripts/core36_geometric.py) plus
small recomputations: the Kac class, the order-2 and order-3 shift scans, the Kac table, the
minuscule su(6) content and the one order-2 Wilson-line group that keeps an su(3) + su(2)."""

from __future__ import annotations

import json

import numpy as np

from strings4d import core_thirtysix as c36

KAC = [0, 0, 1, 0, 0, 0, 0, 1, 0]    # su(3) + su(6) + u(1)
KAC2 = [0, 0, 0, 1, 0, 0, 0, 0, 1]   # su(2)^2 + su(6) + u(1) (spectator E8 of D4+E8^2)


def test_frozen_json():
    d = c36.load()
    assert set(d["points"]) == set(c36.POINTS)
    assert d["kac"]["n_classes"] == 36
    assert d["kac"]["y_clean_sm_classes_order_divides_6"] == []


def test_r710_structure():
    d = c36.load()
    n_e8 = 0
    for pt in d["points"].values():
        assert pt["fixed_space_pairing"] == 0
        for row, e8 in zip(pt["blocks"]["E8"], pt["e8"], strict=True):
            assert row["B1"] == 0
            if e8["kac"] == [KAC]:   # the E8 of the SM su(6): untouched by the B2 plane
                assert row["B2"] == 0
        for e8 in pt["e8"]:
            assert e8["kac"] in ([KAC], [KAC2])
            assert e8["traces"] == {tuple(KAC): [0, -4, 24, -4, 0],
                                    tuple(KAC2): [1, 5, -8, 5, 1]}[tuple(e8["kac"][0])]
            assert any(n == 30 and lv == 1.0 for n, lv in e8["g0"]["comps"])   # su(6)_1
            n_e8 += 1
    assert n_e8 == 5   # D4+E8^2 has two (one of each class)
    # the frozen traces are matched by exactly one Kac class (recomputed)
    assert [list(k) for k in c36.kac_match([0, -4, 24, -4, 0])] == [KAC]
    s6 = c36.su6_in_shift_frame()
    assert abs(s6["kY"] - 5 / 3) < 1e-12


def test_r711_minuscule_moduli():
    raw = json.loads((c36.HERE / "tests/data/core30_trinification.json").read_text())
    assert c36.su6_label_bound(raw) == [1]
    assert c36.zero_weight_untwisted(raw) == {"count": 2, "singlets": 2}
    for pt in c36.load()["points"].values():
        assert set(pt["su6_label_bound"]) == {1}
        zw = pt["zero_weight_untwisted"]
        assert zw["count"] == zw["singlets"]


def test_r712_gauge_shifts():
    d = c36.load()
    for pt in d["points"].values():
        for e8 in pt["e8"]:
            sc = e8["shift_scan"]
            assert sc["scanned"] == 6 ** 8 and sc["sm_kept_Y_clean"] == 0
    for orders in ((2,), (3,)):
        sc = c36.shift_scan(tuple(KAC[1:]), orders=orders)
        assert sc["sm_kept"] > 0 and sc["sm_kept_Y_clean"] == 0
    assert c36.y_clean_sm_kac(c36.kac_fixed_types()) == []


def test_r713_wilson_lines():
    d = c36.load()
    for pt in d["points"].values():
        for e8 in pt["e8"]:
            for p in (2, 3):
                if f"wilson_p{p}" in e8:
                    assert e8[f"wilson_p{p}"]["level1_su3_su2"] == 0
                else:
                    # spectator E8 of D4+E8^2: the only hits keep su(3)_1^2 + su(2)_1, the
                    # su(3)s inside the spectator su(6), so the SM su(6) is not involved
                    assert e8["kac"] == [KAC2]
                    srch = e8[f"wilson_search_p{p}"]
                    assert srch["complete"] and len(srch["hits"]) == 3
                    for h in srch["hits"]:
                        assert sorted(tuple(c) for c in h["comps"]) == [(2, 1), (6, 1), (6, 1)]
            if e8["kac"] == [KAC]:
                assert e8["wilson_p2"]["n"] == 80 and e8["wilson_p3"]["n"] == 528
    # recompute the only candidate at D4+E7+E8: su(3) + su(2) of level 3
    roots = c36.e8_components("D4+E7+E8")[0]
    alg = c36.e8_algebra(roots)
    cand = d["points"]["D4+E7+E8"]["e8"][0]["wilson_p2"]["with_su3_su2"]
    assert len(cand) == 1
    w = np.array(cand[0]["W"])
    mask = np.all((alg["coords"] @ w.T) % 2 == 0, axis=1)
    t = c36.algebra_type(alg, c36.joint_fixed(alg, mask))
    assert (t["dim"], t["rank"]) == (12, 4)
    assert sorted((n, round(lv)) for n, lv in t["comps"]) == [(2, 3), (6, 3)]


def test_r714_plane_moduli():
    for pt in c36.load()["points"].values():
        for e8 in pt["e8"]:
            b3 = e8["B3"]
            assert not any(n == 6 for n, _ in b3["generic"][3])
            for (_kept, _dim, _rank, comps), _ in b3["lines"]:
                assert not any(n == 6 for n, _ in comps)
