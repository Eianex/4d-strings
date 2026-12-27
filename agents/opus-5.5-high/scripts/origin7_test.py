# ruff: noqa: E501, E731, E741
"""Targeted test of origin-7: pytest -o addopts= FILE (PYTHONPATH as in the scripts)."""

import json
from fractions import Fraction as Fr

import numpy as np
import origin6_lattice as la
import origin6_limit as ol
import origin6_other_models as om
import origin7_eight as e8
import origin7_growth as g
import origin7_size as size
import pytest


def test_index():
    assert [g.plane_index(Fr(k, 6)) for k in range(6)] == [1, 3, 1, 3, 1, 3]
    s = g.m1_sectors()
    assert all(v == (9 if m % 2 else 1) for (m, _), v in s.items())
    minus, w = g.m1_witness()
    assert minus == 4 and w and all(r == l and abs(r - round(r)) > 0.1 for l, r in w)


def test_m1_pair():
    d = json.loads((la.DATA / "a2cubed_551D40AD725A_fields.json").read_text())
    q, G = np.array([f["charge"] for f in d["fields"]]) / 432, np.array(d["gram"])
    p, r = q[180], np.array(d["roots"]) / 432
    assert abs(p @ G @ p - 1.5) < 1e-9 and np.abs(r @ G @ p).max() < 1e-9
    along = [i for i, x in enumerate(q) if np.abs(x - (x @ G @ p) / 1.5 * p).max() < 1e-9]
    assert along == [180, 181] and d["fields"][180]["n"] == [3, 0]
    c = g.central(*g.CASES["M1, x on"])
    assert c == Fr(187, 10) and [g.allowed(c, k) for k in (10, 8, 6)] == [False, False, True]


def test_levels():
    norms = {a * a - a * b + b * b for a in range(-9, 10) for b in range(-9, 10)} - {0}
    assert g.eisenstein(13) == [k for k in range(1, 14) if k in norms]


@pytest.mark.parametrize("m, want", [(ol.t3, [(6, 2), (2, 1), (1, 2), (1, 0)]), (lambda: om.t_model(1), [(5, 2), (3, 2), (2, 1)]), (lambda: om.t_model(2), [(4, 2), (2, 1), (2, 1), (1, 0)])])
def test_t_models(m, want):
    assert sorted((r[3], r[5]) for r in g.forms(m())) == sorted(want)


def test_eight():
    s = e8.study()
    assert s["roots"] == 120 and s["tachyonic vectors"] == 66 and len(s["classes (right part, fields, c)"]) == 8
    assert {r[1:] for r in s["classes (right part, fields, c)"]} == {(48, 0)}


def test_size():
    out = size.study()
    assert len(out) == 20
    for _, sm, hid in out:
        assert all(abs((x - 12) / 6 - round((x - 12) / 6)) < 1e-6 for x in (*sm[:2], *(v for _, v in hid)))
    five = [dict(h)["A4"] for _, _, h in out]
    assert (sum(x > 12 for x in five), sum(x == 12 for x in five), sum(x < 12 for x in five)) == (9, 10, 1)
