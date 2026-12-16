"""Tests for core-33 (R650-R654): R474 exotic masses and running; E7 N = 2 coefficients.

Fast (~20 s): they read the frozen mass-cost data tests/data/core33_r474.json (rebuilt by
scripts/core33_r474.py) and the frozen E7_BETAS (rebuilt by build_e7_betas, ~6 min)."""
from __future__ import annotations

import math
from collections import Counter

import numpy as np
import pytest

from strings4d import core_thirtythree as C


@pytest.fixture(scope="module")
def data():
    return C.load()


def test_r650_rank_and_minimum_cost_matching(data):
    assert (len(data["pos"]), len(data["neg"]), len(data["vevs"])) == (41, 41, 28)
    c = C.cost_matrix(data, "r", 6)
    # structural rank with the R rules: 37 through degree 6, 41 from degree 7 (dot's numbers)
    assert [C.structural_rank(c, n) for n in (4, 5)] == [37, 41]
    assert sum(1 for e in data["r"] if e[2] <= 4) == 517
    assert sum(1 for e in data["r"] if e[2] <= 5) == 599
    p, mt = C.min_matching(c)
    assert p == 154
    # exact: entries not found up to 6 insertions cost >= 7, and that does not lower p
    c7 = np.where(c >= C.BIG, 7, c)
    assert C.min_matching(c7)[0] == 154
    assert Counter(int(c[i, j]) for i, j in mt)[7] == 0
    # charge + twist only (no R): p = 131
    craw = C.cost_matrix(data, "raw", 6)
    assert C.min_matching(np.where(craw >= C.BIG, 7, craw))[0] == 131


def test_r650_tropical_masses_and_no_forced_edge(data):
    c = C.cost_matrix(data, "r", 6)
    e = C.tropical_exponents(c)
    assert len(e) == 41 and sum(e) == 154 and e[-4:] == [7, 7, 7, 7]
    assert Counter(e) == Counter({4: 25, 2: 6, 3: 4, 7: 4, 1: 2})
    f = C.forced_edges(c)
    assert f["p"] == 154 and not f["forced"]          # many minimum-cost matchings
    dup = C.duplicate_labels(data)
    assert dup["pos"]["distinct"] == dup["neg"]["distinct"] == 41
    h = C.hidden_charged(data, f["edges"])
    assert h["charged_ops"] == 41 and h["charged_exotics"] == (34, 39)


def test_r651_split_fit_reproduces_dot_and_exotics_widen_it():
    b0 = C.best_width(0.0, 1e3)
    assert abs(b0["ratio"] / 3.83e11 - 1) < 0.01 and abs(b0["u"] - 25.3493) < 1e-3
    bz = C.best_width(0.0, C.MZ)
    assert abs(bz["ratio"] / 2.72e9 - 1) < 0.01
    w = [C.best_width(x, 1e3)["width"] for x in (0.0, 10.0, 20.0)]
    assert w[0] < w[1] < w[2] and abs((w[2] - w[0]) / 20 - 0.27) < 0.01
    mx = C.max_exotic_x(1e3)
    assert 24.5 < mx["x"] < 25.5
    assert math.isinf(C.best_width(40.0, 1e3)["width"])
    lo, eps_x, eps_m = C.eps_window(154, 7, 1e3, mx["m_string"], mx["x"])
    assert 0.84 < lo < 0.86 and eps_m < 0.01


def test_r653_e7_n2_coefficients():
    b = C.E7_BETAS
    # twisted = 3 x untwisted (G3) and 2 x untwisted (G2) for every factor
    for v in b.values():
        assert v["G3"][1] == 3 * v["G3"][0] and v["G2"][1] == 2 * v["G2"][0]
        assert v["G3"][2] == v["G3"][0] + v["G3"][1]
    # the B3-plane sector is untouched by the B2 enhancement: su(3)_c + su(3)_F = su(3)_B (R522)
    assert b["su3_c"]["G2"][2] + b["su3_F"]["G2"][2] == 24
    bp = C.e7_bprime()
    assert bp["G2"]["dy"] == 0 and bp["G2"]["dx"] < 0      # T_B3 lowers x, leaves y
    assert bp["G3"]["dy"] == -18                          # pinned B2 plane pushes alpha_s up
