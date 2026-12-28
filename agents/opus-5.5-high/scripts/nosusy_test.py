# ruff: noqa: E501
"""Focused tests of task nosusy-cubic.  Run: pytest -o addopts= agents/opus-5.5-high/scripts/nosusy_test.py"""
import json
from fractions import Fraction as F
from pathlib import Path

import nosusy_letters as nl
import nosusy_right as nr
import nosusy_torus as nt
import numpy as np


def test_string_b_every_cubic_sees_no_supersymmetry():
    r = nl.check("D4_nosusy_closed")
    assert r["cubics that see no supersymmetry"] == 498 and r["cubics that see one"] == 0
    assert nl.check("D4_closed_a")["scalars in sectors without any gravitino"] == 0


def test_no_susy_strings_without_cubics():
    z = np.zeros(2)
    e8 = nl.fac("E8").short[0]
    v = e8[np.abs((e8**2).sum(1) - 4) < 1e-6][0] / 2
    glue = [((0, 0, *x), x) for x in nl.itertools.product(range(3), repeat=3)]
    m = nl.basis(["E8", "E8", "A2", "A2", "A2"], 3, glue, [([v, v, z, z, z], (1, 0, 0), 2)])
    assert nl.row(*m) == (0, 242, 1452, 4096, -1968, 0, 0)
    assert len(nl.spectrum(*m)["ino"]) == 0


def test_right_side():
    safe = {(D, n) for D, n, _, lo, _, _ in nr.table(dims=(8, 6, 4)) if lo >= 0}
    assert safe == {(6, 2), (4, 2), (4, 3), (4, 4)}
    strict = [(D, v) for D, _, v, _, other, _ in nr.table(dims=(8, 6, 4)) if other > 0]
    assert strict == [(4, (F(1, 3), F(1, 3), -F(2, 3)))]


def test_mean_of_a_folded_angle_is_at_most_a_quarter():
    for n in range(2, 60):
        m = sum(nr.fold(F(j, n)) for j in range(n)) / n
        assert m == (F(1, 4) if n % 2 == 0 else F(n * n - 1, 4 * n * n))


def test_torus_is_modular_and_counts_states():
    p = np.array([.13 + 1.07j])
    a, b, c = (nt.Z(x, .2 + 1.3j)[0] for x in (p, p + 1, -1 / p))
    assert abs(a - b) < 1e-6 * abs(a) and abs(c - a / abs(p[0]) ** 2) < 1e-6 * abs(a)


def test_counts():
    d = json.loads((Path(__file__).resolve().parents[1] / "data" / "nosusy_count.json").read_text())
    assert [d[k]["cubics"] for k in ("610 rational", "607 rational", "2532 rational")] == [9496, 9432, 1272]
    assert all(v["without H"] == v["that see a supersymmetry"] for v in d.values())
    assert all(v["without H"] == 0 for k, v in d.items() if k != "2532 region, plane")
