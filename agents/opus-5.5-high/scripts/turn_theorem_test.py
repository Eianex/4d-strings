# ruff: noqa: E501, E741
"""Focused checks of task turn-theorem (run: python -m pytest -o addopts= -q turn_theorem_test.py)."""
import json
from collections import Counter
from pathlib import Path

import numpy as np
import turn_theorem_check as C
import turn_theorem_right as R
from nosusy_e6_engine import Left, comp
from origin22_half import net
from turn_theorem_e6four import study
from turn_theorem_quarter import Quarter, spectrum
from turn_theorem_spectrum import TOL, String

DATA = json.loads((Path(__file__).parent.parent / "data" / "turn_theorem.json").read_text())


def test_three_turns():
    T = R.turns()
    safe = [f for f in T if any(c["low"] >= 0 for c in R.cases(f))]
    assert len(T) == 30 and [tuple(map(str, f)) for f in safe] == [("1/4", "1/4", "1/2"), ("1/3", "1/3", "1/3"), ("1/2", "1/2", "1/2")]
    assert abs(C.bound() + 1) < 1e-12


def test_literal_title_of_r9522():
    """Asked only from the powers that move the three planes, S >= 1 holds for more turns."""
    n = [f for f in R.turns() if all(sum(R.fold(k * x) for x in f) >= 1 for k in range(1, R.order(f)) if all((k * x) % 1 for x in f))]
    assert len(n) == 11, [tuple(map(str, f)) for f in n]


def test_weyl_turns():
    """det(1 - g) = 1 or 2 has no lattice; the listed ones have det 3 or more."""
    for f in R.turns():
        k = tuple(str(x) for x in f)
        assert k not in R.WEYL or R.det(f) >= 3
    assert len(R.WEYL) == 17


def test_stored_strings():
    for r in DATA["z6i"]["chosen"][:4]:
        s = String("z6i", r["v"]).spectrum()
        assert len(s["fermions"]) == r["weyl"] and {str(k): v for k, v in s["scalars"].items()} == r["scalars"] and "scalar" not in s["neutral"] and "gravitino" not in s["neutral"]
    r = DATA["z9"]["chosen"][0]
    s = String("z9", r["v"]).spectrum()
    assert len(s["fermions"]) == r["weyl"] and sorted(Counter(net(s["fermions"]).values()).items()) == [tuple(x) for x in r["copies"]]


def test_masses_without_third_turn():
    r = DATA["z6i"]["chosen"][0]
    assert not any(k for a, k in r["scalars"].items() if int(a) % 2)
    m = C.mass("z6i", r["v"])["scalars with a mass coupling, by plane"]
    assert m[0] == m[1] > 0


def test_tachyon_seen():
    """A string of the same class with v = root shifts only has the tachyon."""
    L = Left("E8E8E6")
    lab = comp("E6")[4]
    k = next(i for i, x in enumerate(lab) if x[2] == 0 and abs(3 * (x[1] @ x[1]) - round(3 * (x[1] @ x[1]))) < 1e-6 and 0 < x[1] @ x[1] < 5 / 3)
    del k
    bad = [i for i in range(27) if abs(3 * comp("E8")[4][i][1] @ comp("E8")[4][i][1] % 1) < 1e-6]
    assert any(study(L, (i, j, 0)) is None for i in bad for j in bad)
    st = String("z6i", np.zeros((3, 8)))
    assert min(e for *_, b, e in st.right(1) if b) < -TOL


def test_quarter():
    for q in DATA["quarter"].values():
        for r in q["chosen"][:2]:
            M = Quarter(r["point"], [np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
            assert M.odd() == (0, 0)
            f, _, s, n = spectrum(M)
            assert len(f) == r["weyl"] and s == r["scalars"] and "scalar" not in n
