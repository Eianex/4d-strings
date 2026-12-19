"""R400-R405: full scan of the unprotected SU(3)^3 points (astra's line, notes/astra-line17.md).

Fast subset: the fast plane b' against string_thresholds.plane_betas at one point, the
untwisted / twisted split of plane 2, the top-down running against R201/R353, and the stored
scan data (tests/data/astra_line17.json, written by
`python scripts/astra_line17_hyper.py summary OUTDIR tests/data/astra_line17.json`).
"""

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "tests")]

DATA = json.loads((ROOT / "tests" / "data" / "astra_line17.json").read_text())
POS_Y = ((3, 0, 0, 1, 0, 0), ((4, 1, 0, 0), (1, 0, 1, 0, 0, 3), (0, 1, 0, 0, 0, 3)))


@pytest.fixture(autouse=True)
def _fine_scale():
    """astra_line17_scan._model() sets three_family_point.SCALE = 18 for good. Hold it at 18 during
    each test here and put back the module default (6) afterwards, so that other test modules
    sharing this pytest-xdist worker see the default."""
    import astra_line15_scan as S15

    import strings4d.three_family_point as tfp
    tfp.SCALE = S15.FINE_SCALE
    yield
    tfp.SCALE = 6


@pytest.fixture(scope="module")
def pos_point():
    import astra_line17_scan as A

    from strings4d.hidden_shift_scan import shift_coordinates
    mo = A._model()
    ts, facs = A.setup_point(*POS_Y)
    return mo, shift_coordinates(mo, ts), facs


def test_fast_plane_betas(pos_point):
    """R400: the per-plane b' with cached right-movers equals string_thresholds.plane_betas."""
    import astra_line17_scan as A

    import strings4d.string_thresholds as T
    mo, a, facs = pos_point
    ref = T.plane_betas(mo[0], a, facs, [Fraction(0)] * 24)
    assert np.allclose(A.plane_betas_k(mo[0], a, facs, 3), ref["plane2"], atol=1e-9)
    assert np.allclose(A.plane_betas_k(mo[0], a, facs, 2), ref["plane3"], atol=1e-9)


def test_plane2_split_at_r356(pos_point):
    """R403: at the R356 pair (colour 5, weak 3) the untwisted plane-2 sectors give
    (colour, weak) = (0, 16/3) and the g^3-twisted ones (16/3, 0)."""
    import astra_line17_scan as A
    mo, a, facs = pos_point
    u, t = A.plane_betas_k(mo[0], a, facs, 3, split=True)
    assert np.allclose([u[5], u[3], t[5], t[3]], [0, 16 / 3, 16 / 3, 0], atol=1e-9)


def test_plane2_rule():
    """R401: over all 3375 plane-2 classes, plane-2 b'_3 - b'_2 of every failing copy-1 pair is
    fixed by the copy-0 parity and the <g^3> types of copies 2 and 3; it vanishes exactly for
    odd copy 0 with types DD or EE."""
    rule = {"even AD": -8, "even AE": -24, "odd AA": -16, "odd DD": 0, "odd DE": -32,
            "odd EE": 0}
    assert DATA["plane2_classes"] == 3375
    seen = set()
    for key, vals in DATA["plane2_rule"].items():
        s1, par, types = key.split()
        assert len(vals) == 1, (key, vals)
        assert float(next(iter(vals))) == rule[f"{par} {types}"], key
        seen.add(f"{par} {types}")
    assert seen == set(rule)


def test_running_generalises_r201():
    """R402: top-down running for any k_Y; reproduces R353 (two loops) and ky_prediction
    (one loop) at k_Y = 5/3, and R371 (pure SM, k_Y = 1.2555: sin^2 = 0.2312)."""
    import strings4d.gauge_running as G
    import strings4d.ky_running as K
    d = (32.27, 31.44, 14.90)
    two = K.prediction(5 / 3, 1.0e3, d, True)
    ref = G.string_prediction(G.Setup(m_susy=1.0e3, delta=d, two_loop=True))
    assert abs(two["sin2"] - ref["sin2"]) < 1e-6 and abs(two["alpha_s"] - ref["alpha_s"]) < 1e-5
    one = K.prediction(5 / 3, 1.0e3, d, False)
    ref1 = G.ky_prediction(5 / 3, 1.0e3, delta=d)
    assert abs(one["sin2"] - ref1["sin2"]) < 1e-9
    sm = K.prediction(1.2555, 1.0e30, (0, 0, 0), True)
    assert abs(sm["sin2"] - 0.2312) < 2e-4


def test_scan_counts():
    """R400: every unprotected point was visited by the plane-2 stage; the net-count stage
    covered every point with a failing pair of plane-2 b'_3 - b'_2 >= 0."""
    assert DATA["points"] == 17550
    tf = DATA["three_family_failing"]
    assert all(abs(n) == 3 and db2 >= 0 for *_, n, db2 in tf)
    assert len(DATA["candidates"]) == len(tf)


def test_positive_y_and_hypercharges():
    """R404: the y > 0 pairs (rigid plane-3 constant + X2 (b'_3 - b'_2)) and the k_Y of their
    hypercharges; none has k_Y = 5/3 (see the note for the numbers)."""
    yd = DATA["ydelta"]
    assert all(math.isclose(r["y"], (2.06704 * r["db2"] + r["delta3"][1] - r["delta3"][0])
                            / (4 * math.pi), abs_tol=1e-3) for r in yd)
    kys = {s["ky"] for r in DATA["hyper"] for s in r["sols"]}
    assert "5/3" not in kys


def test_copy_split_floor():
    """R405: every determined hypercharge found splits k_Y = sum over copies 2 |y_c|^2 as
    (0, 1/3, a, b) with 8/3 in copy 2 or 3, so k_Y >= 3 > 5/3; k_min (R330) = k_Y; the rigid
    thresholds leave alpha_s non-perturbative (MSSM and SM-only)."""
    full = DATA["full"]
    assert full
    for r in full:
        res = r["result"]
        split = [Fraction(t) for t in res["kmin"]["copy_split"]]
        assert split[0] == 0 and split[1] == Fraction(1, 3)
        assert Fraction(8, 3) in split[2:]
        assert sum(split) == Fraction(res["ky"]) >= 3
        assert res["kmin"]["kmin_kept"] == res["ky"]
        assert all(v["alpha_s"] is None for v in res["running"].values())
