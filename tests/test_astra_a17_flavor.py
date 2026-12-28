import json

import numpy as np
from agents.astra.scripts.a17_flavor import ROOT, evaluate


def points():
    return json.loads((ROOT / "a17_points.json").read_text())


def test_joint_quark_fit():
    for key, point in points().items():
        result = evaluate(point)
        assert result["residual"] < 1e-11
        assert min(result["gaps"]) > 1e-7
        np.testing.assert_allclose(result["up"], [0.77, 0.00231, 0], atol=1e-10)
        np.testing.assert_allclose(result["down"], [0.00924, 0.00017556, 0.000008778], rtol=1e-6)
        c = result["mixing"]
        np.testing.assert_allclose(
            [c[2, 1], c[1, 0], c[2, 0]],
            [0.225 * np.sqrt(1 - 0.0037**2), 0.044 * np.sqrt(1 - 0.0037**2), 0.0037],
            atol=1e-8,
        )
        assert abs(result["j"] - (0 if key == "real" else 3.3232513474e-5)) < 1e-10


def test_higgs_direction():
    p = points()
    raw = evaluate(p["fit"])
    assert raw["leakage"] > 0.15 and raw["alignment"] > 1e-4
    aligned = evaluate(p["aligned"])
    assert aligned["alignment"] < 1e-11
    np.testing.assert_allclose(aligned["doublets"][2], np.linalg.norm(aligned["down"]), atol=1e-10)


def test_cp_control():
    for key in ("dominant", "real"):
        result = evaluate(points()[key])
        assert result["alignment"] < 1e-11
        np.testing.assert_allclose(result["leakage"], 0.004, atol=1e-10)
        np.testing.assert_allclose(
            result["doublets"][0], np.linalg.norm(result["down"]), atol=1e-10
        )
        assert result["doublets"][1] < 0.0041
        np.testing.assert_allclose(result["gaps"][2], 5e-5, atol=1e-10)


def test_up_lock():
    from agents.astra.scripts.a17_flavor import up_lock

    for k in ("dominant", "real"):
        shape, smallest = up_lock(points()[k])
        assert shape[1] == 27 and smallest > 2.7e-5
