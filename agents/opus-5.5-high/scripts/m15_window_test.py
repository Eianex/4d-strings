# ruff: noqa: E501
r"""Targeted test of m15-window, with files of the repository only: the stored zero of draw 3 at degree 8 (all 28 equations, V < 1e-50, forces, proton, every heavy pair above m_S, top Yukawa), the rank that gives the
ten free complex directions, the condition of the forces, the first terms of the equations of 35.0 and 102.1, and the gradients used in the walk.
Run (from agents/opus-5.5-high/scripts): M15_X=10 python m15_window_test.py      about two minutes
"""

import os

os.environ["M15_X"] = "10"
import json  # noqa: E402

import m15_window as mw  # noqa: E402
import m15_window_branch as br  # noqa: E402
import numpy as np  # noqa: E402
from d_couplings_test import start  # noqa: E402

KEY = "3D9BBDB6B447"


def test_forces():
    """D = need(m_S) + sum L + 2 W and E = need(m_S) + W, D, E, L, W = sums of |ln(m / M_s)|: random masses that obey it give zero miss."""
    c = np.array([[-8 / 3, 1, 1], [-1, 1, 0]]) * 2 * np.pi
    a, rng = np.array([c @ mw.B["d"], c @ mw.B["e"]]).T, np.random.default_rng(0)
    for ms, d0, e0 in ((1e4, 43.9, 37.1), (1e6, 38.6, 21.7), (1e8, 33.2, 6.4)):
        d, e = np.linalg.solve(a, c @ mw.balance({}, ms)[0])
        assert abs(d - d0) < 0.06 and abs(e - e0) < 0.06, (d, e)
        s, w = rng.uniform(0, 5, 2)
        assert mw.balance({"d": -(d + s + 2 * w), "e": -(e + w), "L": -s, "W": -w}, ms)[2] < 5e-3


def test_point(labels):
    o = next(z for z in json.load(open(mw.DATA / "m15_window_points.json"))["points"] if z["point"].startswith("w_seed3.pkl"))
    b = br.Branch(labels, 8, 3, 1e6, 0.51, 9.0, True)
    b.J.dress, b.J.free, n = None, (1e4, 1e9), b.n
    y = np.array([o["vevs"][k] for k in b.T.nm]).T.ravel()
    V, z = br.sharp(b.J.p, y)
    assert V < 1e-50 and np.abs(z - y).max() < 1e-6 and b.J.p.ne == 28, V
    s = np.linalg.svd(b.J.p.every(z)[1], compute_uv=False)
    assert 2 * n - int((s > br.RANK * s[0]).sum()) - 16 == 20
    miss, _, ms = b.J.fit(z)
    assert miss < 0.5, miss
    b.J.now, b.J.top = ms, 1
    e = b.J.excess(z)
    assert e.min() > -0.02, e                                                   # proton limits, top Yukawa, every pair above 3 m_S
    d = np.random.default_rng(1).normal(size=2 * n)
    num = (b.J.forces3(z + 1e-6 * d)[0] - b.J.forces3(z - 1e-6 * d)[0]) / 2e-6
    assert np.abs(num - b.J.forces3(z)[1] @ d).max() < 1e-4 * max(1, np.abs(num).max())
    p, nm = b.J.p, b.T.nm
    for x, first in (("35.0", ("12.0", "41.0", "74.1")), ("102.1", ("74.1", "114.2"))):
        r = p.e[p.r == p.rows.index(p.t.c.name.index(x))]
        assert len(r) and all((r[:, nm.index(v)] > 0).all() for v in first), x


if __name__ == "__main__":
    test_forces()
    d, _ = start()
    test_point(f"{d}/L_{KEY}.pkl")
    print("m15_window: all checks passed")
