"""core-34 (R660-R665): the vev scale of R474 and the Z6-I / Z6-II criterion. Fast subset.

Author: opus-5.5-high. Note: notes/core-34.md.
"""

from __future__ import annotations

import random
from fractions import Fraction as F

import numpy as np
import pytest
import sympy as sp

from strings4d import core_thirtyfour as m


@pytest.fixture(scope="module")
def d33():
    return m.load33()


@pytest.fixture(scope="module")
def bm():
    return m.batch_matrices(m.load34())


def test_r660_no_fi_term_and_sixteen_flat_directions(d33):
    d34 = m.load34()
    assert all(F(x) == 0 for x in d34["anomalous_vector"])
    assert m.trace_qa(d34) == 0 and m.fi_xi(m.trace_qa(d34)) == 0
    assert m.support_rank(d33) == (12, 16)
    assert m.norms_flat(d33, d33["norms"])


def test_r660_r_rule_port_agrees_with_z6ii_flat(d33):
    from strings4d.z6ii_flat import r_rule_allows

    rng = random.Random(3)
    fs = m.fields(d33, "pos") + m.fields(d33, "neg") + m.fields(d33, "vevs")
    for _ in range(300):
        parts = [(1, t, rb) for _, t, rb in rng.sample(fs, rng.randint(3, 7))]
        sym = [(n, t, tuple(sp.Rational(str(x)) for x in rb)) for n, t, rb in parts]
        assert m.r_rule(parts) == r_rule_allows(sym)


def test_r661_batches_reproduce_core33_and_common_cost(d33, bm):
    first = {(i, j): n for i, j, n, _ in d33["r"]}
    for (i, j), mat in bm.items():
        n = int(mat.sum(axis=1).min())
        if n <= d33["nmax"]:
            assert first[i, j] == n
    assert len([k for k, v in first.items() if v <= 6]) == 716
    assert m.tropical_x(bm, np.ones(28)) == pytest.approx(154.0)


def test_r662_individual_vevs_need_order_one_largest_vev(d33, bm):
    assert m.vmax_common_bound() == pytest.approx(0.8502, abs=1e-4)
    assert m.vmax_common_bound(m.X_MAX_MZ) == pytest.approx(0.7130, abs=1e-4)
    n = d33["norms"]
    for v in (0.3, 0.5, 0.85):
        assert m.tropical_x(bm, m.vev_logs(n, v)) >= m.x_common(v) - 1e-9
    assert m.tropical_x(bm, m.vev_logs(n, 0.5)) == pytest.approx(188.0, abs=0.1)
    assert m.vmax_needed(bm, n) == pytest.approx(0.9345, abs=1e-3)
    assert m.vmax_needed(bm, n, m.X_MAX_MZ) == pytest.approx(0.8683, abs=1e-3)
    for s in m.sample_cone(d33, 5, seed=2):
        assert m.norms_flat(d33, s)
        assert m.vmax_needed(bm, s) > 0.9


def test_r663_cubic_selection_toy():
    st = [((1, 0), ["Q"], (1, None)), ((0, 1), ["u"], (1, None)),
          ((-1, -1), ["Hu"], (4, None)), ((-1, -1), ["Hu"], (3, None))]
    r = m.top_cubic(st, lambda parts: sum(k for k, _ in parts) % 6 == 0)
    assert r["triples"] == 1 and r["sectors"] == [(1, 1, 4)]
    assert m.sm_kind(1, 0, 1, F(1, 6), False) == ["Q"]
    assert m.sm_kind(1, 0, 1, F(-1, 6), True) == []
    assert m.sm_kind(0, 1, -1, F(-1, 6), True) == ["Q"]


def test_r664_criterion_table():
    rows = m.load_criterion()
    s = m.criterion_summary(rows)
    assert set(s) == {"Z6-I", "Z6-II"}
    su4 = [r for r in rows if r["point"] == "su4-Z6I" and r.get("full")]
    assert any(F(r["full"]) == F(1151, 192) for r in su4)        # reproduces R603
