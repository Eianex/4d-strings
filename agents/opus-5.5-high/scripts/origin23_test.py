# ruff: noqa: E501, E741
"""Directed tests of origin-23 (about 20 s):  python -m pytest -o addopts= agents/opus-5.5-high/scripts/origin23_test.py"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
from origin23_torus import PI, Integrator, Torus, exact, pairs, pieces, scalar_list, table  # noqa: E402

DATA = Path(__file__).parents[1] / "data"


def test_half_integer_charges_give_nothing():
    K, P = table(.13 + 1.07j)[1::2, 1::2], np.eye(4)[::-1]
    assert np.abs(K + K @ P + P @ K + P @ K @ P).max() < 2e-5 < 1 < np.abs(K).max()


def test_two_methods_agree_at_every_tau():
    """Torus two-point function against the rotated lattice of origin22_mass, before integrating."""
    from origin22_mass import Mass, integrand
    r = next(x for x in json.loads((DATA / "origin22_half.json").read_text())["strings"] if x["group"] == "A5+A5+A4+A4" and min((m[2] for m in x["masses"]), default=0) > 20)
    M = exact(r)
    T, m = Torus(M), Mass(M)
    integ = Integrator.__new__(Integrator)
    integ.t = np.array([.13 + 1.07j, .31 + .99j])
    integ.J = np.array([table(t) for t in integ.t])
    seen = set()
    for _, w, k0 in scalar_list(M):
        j = np.flatnonzero((np.abs(m.vec - w).max(1) < 1e-4) & (np.array([x[0] for x in m.W]) == 1))[0]
        co, _ = m.fit("E" if m.gs[j] == 1 else "O", w / np.sqrt(2))
        a = np.array([integrand(t, co).sum().real for t in integ.t])
        if round(a[0]) in seen:
            continue
        seen.add(round(a[0]))
        b = integ.value(T, integ.left(T, T.left(w)), T.right(pieces(k0, pairs(M))[0]))
        assert np.abs(a - b).max() < 1e-2 < 100 < np.abs(a).max()
    assert len(seen) == 2


def test_rule_and_stored_tables():
    D = json.loads((DATA / "origin23_rule.json").read_text())
    V, S, T, y, A = (np.array([x[j] for x in D], float) for j in (3, 4, 5, 6, 7))
    B, s = 16 + 2 * V + S / 2 - T / 2, np.array([x[0] for x in D])
    assert len(D) == 1235 and np.abs(A + 4 * PI * B).max() < 8
    low = {i: (B[s == i].min(), y[s == i].min() > 0) for i in set(s.tolist())}
    assert len(low) == 185 and sum(g for _, g in low.values()) == 22
    assert not any(g for b, g in low.values() if b <= -16) and all(g for b, g in low.values() if b >= 24)


def test_d6_strings_are_supersymmetric_or_have_a_cubic_term():
    D = json.loads((DATA / "origin23_six.json").read_text())
    assert len(D) == 34 and sum(r["susy"] for r in D) == 11
    assert all(r["cubic"] > 1000 and r["lowest"][1] < -100 for r in D if not r["susy"])


def test_no_stored_string_with_three_families_is_stable():
    p = DATA / "origin23_points.json"
    if not p.exists():
        pytest.skip("points")
    D = json.loads(p.read_text())
    assert all(r["lowest"] < -1 for r in D.values() if 3 in [n for v in r["families"].values() for n in v])
