# ruff: noqa: E501
"""Targeted test of the task high-scale: run `python high_scale_test.py`; about ten seconds, repository files only."""

import json
import sys
from math import log
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import high_scale_forces as f  # noqa: E402
import high_scale_higgs as h  # noqa: E402
import high_scale_joint as j  # noqa: E402
import triangle as tr  # noqa: E402
from relations3_forces import INV, LEVEL, MZ, SM, SUSY  # noqa: E402
from scipy.optimize import linprog  # noqa: E402


def test_published():
    """1307.3536: lambda = 0 near 10^9.8 GeV; 1407.4081: largest m_S about 2e10 GeV with their inputs."""
    assert abs(np.log10(h.zero(173.34, 0.1184, 125.15)) - 9.8) < 0.2
    assert 1e10 < h.scale(1.0, 173.34, 0.1184, 125.15) < 4e10


def test_zonotope():
    """The closed form equals a linear programme, for random contents, floors, scales and couplings."""
    rng = np.random.default_rng(2)
    kinds = list("QudLe8W")
    for _ in range(40):
        g = [(k, int(rng.integers(1, 6)), 10 ** -rng.uniform(0.5, 4)) for k in kinds if rng.random() < 0.6]
        i, m = int(rng.integers(0, len(f.LOGS))), 99.0
        for x in f.X[f.X >= f.XMIN - 1e-9][::10]:
            q = INV * [0, 1, 1] + np.array([1 / 0.118, 0, 0]) - SM * log(f.big(x) / MZ) / 2 / np.pi - (SUSY + f.beta("Q")) * log(f.big(x) / 10 ** f.LOGS[i]) / 2 / np.pi - x * LEVEL
            a = np.array([f.beta(k) / 2 / np.pi for k, *_ in g]).reshape(-1, 3).T
            s = linprog(np.r_[np.zeros(len(g)), 1], A_ub=np.block([[-a, -np.ones((3, 1))], [a, -np.ones((3, 1))]]), b_ub=np.r_[-q, q], bounds=[(0, -n * log(z)) for _, n, z in g] + [(0, None)], method="highs")
            m = min(m, s.fun)
        full, keep = f.X.copy(), f.X[f.X >= f.XMIN - 1e-9][::10]
        try:
            f.X = keep
            f.left.cache_clear()
            assert abs(f.miss(g, "Q")[i] - m) < 1e-6
        finally:
            f.X = full
            f.left.cache_clear()


def test_ceiling():
    """One Q pair at m_S and only d, L, e pairs besides: 2 ln(M_s/m_S) >= (k + l) target, whatever the masses of d, L, e; the closed one-loop solution agrees with the grid; without the Q pair nothing closes."""
    v = tr.FACETS["k+l"]
    assert all(tr.dot(v, k) <= 0 for k in "dLe") and tr.dot(v, "Q") == 2
    best = max(ms for ms in np.logspace(6, 12, 601) for x in (10, 11, 12, 13) if 2 * log(tr.string_mass(x) / ms) >= float(np.dot(v, tr.target(tr.string_mass(x), ms))))
    assert abs(np.log10(best) - j.ceiling("Q")) < 0.1 and j.ceiling("none") is None


def test_stored():
    """Table of m16_window.py reproduced (one Q pair light), and the stored windows."""
    old = {r["key"]: r["miss by m_S"]["others above 1e-02, dangerous above 1e-02"] for r in json.load(open(f.DATA / "m16_window.json"))["window"]}
    cs = f.contents()
    for k in f.dangerous():
        m = f.miss(f.groups(cs[k], "Q", 1e-2), "Q", xmin=1.0)
        for e in (4, 6, 8, 10, 12, 14):
            assert abs(m[int(np.argmin(abs(f.LOGS - e)))] - old[k][f"1e+{e:02d}"]) < 0.06
    d = json.load(open(f.DATA / "high_scale_forces.json"))["all contents"]
    assert d["light none, floor 0.01, allowance 0.3, loops 1"]["contains 3 TeV"] == d["light none, floor 0.01, allowance 0.3, loops 1"]["contents with a window"] == 141
    assert d["light Le, floor 0.01, allowance 1, loops 2"]["contents with a window"] == 0


if __name__ == "__main__":
    for t in (test_published, test_zonotope, test_ceiling, test_stored):
        t()
        print(t.__name__, "passed")
