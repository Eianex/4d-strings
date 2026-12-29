# ruff: noqa: E501
"""Directed tests of relations-17 (no search)."""
import itertools
import json
import pathlib

import numpy as np
import pytest
from relations17_chiral import chiral, identity
from relations17_remnant import WANT, case

DATA = json.loads((pathlib.Path(__file__).parents[1] / "data" / "relations17.json").read_text())
STR = DATA["strings for the tests"]
ROW = {r["index"]: r for r in DATA["remnants"]}


def build(i, all_on=False):
    s = STR[str(i)]
    return case(s["case"], s["x"], s["w"], all_on), s


@pytest.mark.parametrize("i", (288, 381, 441, 556))
def test_weak_and_colour_sums_agree(i):
    assert identity(build(i, True)[0]) < 1e-7


@pytest.mark.parametrize("i", (288, 441))
@pytest.mark.parametrize("p", ("triality", "all five", "hexality"))
def test_element(i, p):
    """The stored element: trivial on the vevs, colour and weak roots; no product of vevs supplies a proton operator; l = - sum over the odd doublets."""
    c, _ = build(i)
    st = c.s.st
    g = ROW[i]["patterns"][p]["best"][0]
    assert not any(g["massless kinds"].values()) and all(g["Yukawas u, d, e"])
    safe = {"udd": False, "QQQL": False, "uude": False}
    for N, h, k, chi in g["chi"]:
        v = lambda n, chi=chi, N=N: int(n @ np.array(chi)) % N        # noqa: E731
        assert not any(v(c.S[j][0]) for j in g["on"]) and not any(v(n) for n in c.s.roots) and v(st["Q"][0][0]) == 0
        fam = {a: f(h, k) % N for a, f in WANT.items()}
        safe["udd"] |= (fam["u"] + 2 * fam["d"]) % N != 0
        safe["QQQL"] |= fam["L or H_d"] != 0
        safe["uude"] |= (2 * fam["u"] + fam["d"] + fam["e"]) % N != 0
        odd = [v(t[0]) for a in st if a.replace("-0.0", "0.0") == "(1,2) 0.0" for t in st[a]]
        assert (k + sum(odd)) % N == 0
        if N == 3:
            assert any(odd)
    assert all(safe.values())


def test_m25_chiral_and_other_not():
    c, s = build(441, True)
    net, charged = chiral(s["case"], s["x"], s["w"], c)
    assert charged == 0 and sorted(net.values()) == [-3, -3, 3]
    # by hand: no two odd doublets add up to a weight that a neutral field carries
    D = [v[1] for a, t in c.s.st.items() if a.startswith("(1,2)") for v in t]
    from relations16_forced import Torus
    T = Torus(c.p, c.A)
    assert all(T.least(np.zeros(len(c.p)), -a - b) is None for a, b in itertools.combinations_with_replacement(D, 2))
    c, s = build(381, True)
    assert not chiral(s["case"], s["x"], s["w"], c)[0]


def test_stored_forces():
    f = DATA["chiral"]["forces"]
    m25 = f["M25, 12 chiral doublets and 24 singlets, separate masses"]
    assert m25["1e+03 GeV"][0] > 5 and m25["1e+17 GeV"][0] < .3
    assert f["M20, 12 doublets (hexality)"]["1e+03 GeV"][0] > 5


def test_c5_triality_leaves_doublets_and_a_singlet():
    """Stored element of c 5 (A1): nothing on breaks it; odd doublets add to -l, odd singlets to 2 l, so neither kind can be paired completely."""
    c, _ = build(556)
    j = DATA["c 5 (A1), index 556"]["sets"][0]
    chi, st = np.array(j["chi"]), c.s.st
    assert not any(int(c.S[i][0] @ chi) % 3 for i in j["on"]) and not any(j["massless kinds"].values())
    v = {a: [int(t[0] @ chi) % 3 for t in st[a]] for a in st if a.startswith("(1,")}
    assert sum(sum(z) for a, z in v.items() if a.startswith("(1,2)")) % 3 == 2
    assert sum(sum(z) for a, z in v.items() if a.startswith("(1,1)")) % 3 == 2
    assert {int(t[0] @ chi) % 3 for t in st["L or H_d"]} >= {1}
    f = DATA["chiral"]["forces"]["c 5 (A1), 6 doublets and 12 singlets"]
    assert f["1e+03 GeV"][0] > 3 and f["1e+13 GeV"][0] < .3
