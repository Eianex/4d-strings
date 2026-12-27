# ruff: noqa: E501
"""Targeted test of the task no-partners: `python no_partners_test.py` (or pytest on this file); under a minute, repository files only."""

import json
import sys
from fractions import Fraction as Fr
from math import log
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import no_partners as n  # noqa: E402
import triangle as tr  # noqa: E402

RAW = json.loads((n.DATA / "no_partners_contents.json").read_text())


def test_integers_and_controls():
    """Same integers as triangle.py; complete SU(5) multiplets drop out; published rows of hep-ph/0406088 (table 1) and hep-ph/0503226."""
    for t in ("Q", "u", "d", "L", "e"):
        assert n.KL[t] == tuple(map(Fr, tr.KL[t]))
    for whole in (("Q", "u", "e"), ("d", "L"), ("O", "X", "T"), ("Q", "S", "E")):
        assert tuple(sum(n.KL[t][i] for t in whole) for i in (0, 1)) == (0, 0), whole
    for a, b, here, there, m, m0 in n.giudice():
        assert abs(float(here) - float(there)) < 0.005 and 0.75 < float(m) / float(m0) < 1.0, (a, b)
    assert all(abs(v[0] - v[1]) < 0.4 for k, v in n.barger().items() if k[:4] == "miss")


def test_targets():
    """Two-loop targets at x = 16 and the lack of the contents without weak-colour multiplets."""
    big = tr.string_mass(16)
    t1, t2 = n.target(big, 2)
    assert abs(t1 - 78.4) < 0.1 and abs(t2 + 10.8) < 0.1
    c = {(t, "fermion"): 50 for t in "duLe"}
    assert 7.5 < n.miss(c, ("fermion",))[0] < 8.5
    assert n.miss(c | {("Q", "fermion"): 1, ("O", "fermion"): 1, ("T", "fermion"): 1}, ("fermion",))[0] < 1e-6


def test_contents():
    """Three net families everywhere; the integers of 610 and of the P family; doublets of norm one; equal doublets of opposite momentum."""
    m = n.contents()
    for name, r in RAW.items():
        assert set(r["net"].values()) == {3} and len(r["net"]) == 5, name
        if name[0] != "Z":
            assert set(r["Higgs doublets: q^2 of the 14 charges, number"]) == {"1"}
            assert all({t for t in r[s]} <= {"Q", "u", "d", "L", "e", "O", "T", "X", *n.ALIAS} for s in ("fermions", "scalars"))
    tot = {k: n.total({t: v for t, v in m[k].items() if t[1] == "fermion"}) for k in ("610 gauge", "2532 inner", "P valley", "P2 valley")}
    assert tot == {"610 gauge": (0, 0), "2532 inner": (-8, 8), "P valley": (-8, 0), "P2 valley": (0, 0)}
    for k, c in {"610 gauge": 4, "2532 inner": 1, "P valley": 2, "P2 valley": 1, "P3 valley": 2}.items():
        pairs = RAW[k]["doublets with equal charges"]
        assert len(pairs) == c and all(np.array_equal(np.array(v[0]), -np.array(v[1])) for v in pairs)


def test_equal_masses():
    """610: with one mass per SU(5) multiplet the fermions do nothing; a ratio 10^10 inside a multiplet is not enough; 2532 passes."""
    g = n.TIES["610, region"]
    xs = np.arange(16, 21, 0.5)
    assert 8.5 < min(n.tied(g, 0, x)[0] for x in xs) < 8.7 and 8.5 < n.miss({}, ("fermion",), xs=np.arange(19.5, 21, 0.05))[0] < 8.7
    assert 0.5 < min(n.tied(g, 10 * log(10), x)[0] for x in xs) < 0.9
    assert min(n.tied(n.TIES["2532, inner point"], 0, x, floor=1e8)[0] for x in n.XS) < 1e-6
    assert min(n.tied(n.TIES["2532, inner point"], 0, x, low={"Q": 1e10, "T": 1e10, "O": 1e10})[0] for x in n.XS) > 0.9


def test_proton_and_higgs():
    """Which scalars mediate; light extra fermions keep baryon number; quartic below zero at the string scale."""
    assert set(n.dangerous("scalar")) == {(3, 1, -2), (3, 3, -2), (3, 1, -8)}
    assert set(n.dangerous("vector")) == {(3, 2, -5), (3, 2, 1)}
    assert n.kept(list(n.HEAVY))[0]
    q = n.quartic(big=tr.string_mass(23.6))
    assert -0.0125 < q["lambda"] < -0.011
    assert abs(q["D term"] - q["g_2^2"] * 0.2254) < 0.01
    # one mass: 3Q + d + O
    m = n.one_mass({("Q", "fermion"): 3, ("d", "fermion"): 1, ("O", "fermion"): 1})
    assert 4e11 < m[0] < 5e11 and abs(m[3]) < 0.1


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print("ok", name)
