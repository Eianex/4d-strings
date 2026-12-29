# ruff: noqa: E501, E741
"""Focused checks of nosusy-flipped (about three minutes).  Data: data/nosusy_flipped.json.  Run: pytest nosusy_flipped_test.py"""
import json
import pathlib
from functools import cache

import numpy as np
from nosusy_flipped import SU5, charges, halves, k_y
from nosusy_flipped_flat import first, odd_states, pairs, plane
from nosusy_sixth_right import Current
from nosusy_sixth_torus import Torus, scalars
from turn_theorem_sixh import Six

DATA = json.loads((pathlib.Path(__file__).parent.parent / "data/nosusy_flipped.json").read_text())


@cache
def string(n):
    return SU5(DATA["shifts"][n])


def model(n):
    r = DATA["shifts"][n]
    return Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])


def test_families_by_half():
    h = {n: halves(string(n)) for n in "ABCDE"}
    same = {n: all(h[n].get(f"10 half {b}", 0) == h[n].get(f"5bar half {b}", 0) for b in (0, 1)) for n in h}
    assert same == {"A": False, "B": True, "C": False, "D": True, "E": False}


def test_flipped_hypercharge_with_both_scalars_only_in_C():
    for n, free in (("A", ()), ("B", (2, 3)), ("D", (1, 2))):
        X, _, done = charges(string(n), free, ("T", "F"), pair=True)
        assert not X and done
    X = np.array(DATA["X"]["C"])                                         # charges doubled below: some singlets have half-integer X
    s = string("C")
    assert abs(k_y(X) - 5 / 3) < 1e-3 and abs(s.P.sum(0) @ X) < 1e-3
    x = {t: np.round(2 * s.P[(s.d == h).all(1)] @ X).astype(int) for t, h in (("10", [0, 1, 0, 0]), ("5bar", [0, 0, 0, 1]), ("5", [1, 0, 0, 0]), ("1", [0, 0, 0, 0]))}
    assert (x["10"] == 2).all() and len(x["10"]) == 3
    assert all((x["5bar"] == q).sum() - (x["5"] == -q).sum() == 3 * (q == -6) for q in range(-24, 25))
    assert all((x["1"] == q).sum() - (x["1"] == -q).sum() == 3 * (q == 10) for q in range(1, 25))


def test_only_an_exact_pair_with_whole_charges_ends_in_a_tachyon():
    r = DATA["shifts"]["B"]
    w, K, _, pp = pairs(r)
    M = model("B")
    assert pp and all(s for *_, s in pp)
    i = pp[0][0]
    al, com, n = plane(M, K[i], Current(M.x, M.S0[1:], M.order))
    assert com < 1e-9 and n == 24
    t = [first(odd_states(M), w[i], al, a)[0] for a in (0, np.pi / 6)]
    assert np.allclose(t, (.5493, .4356), atol=2e-3)                       # the same as for the neutral Higgs pair of M27
    assert not any(s for n in "ACDE" for *_, s in pairs(DATA["shifts"][n])[3])


def test_two_point_function_has_no_spurious_growth():
    """Rounded characters (before this task) gave a false term e^(2 pi y): 12163 in place of 2369 at Im tau = 3.4."""
    M = model("C")
    s = scalars(M)
    w, K = next((w, k[0]) for (a, *_), (w, k) in s.items() if a == 0 and np.abs(np.abs(w) - np.eye(24)[19] - np.eye(24)[20]).max() < 1e-6)
    T = Torus(M, (2, 2, 8))
    f = T.table(w, 0, [k for k, _ in Current(M.x, M.S0[1:], M.order).raise_(K)][:1])[0][:, 0]
    y = np.array([f[T.i == k].real.mean() for k in range(8)])
    assert abs(y[7] / y[6] - 1) < .1 and abs(y[7] - 2368.8) < 1
