# ruff: noqa: E501, E741
"""Directed tests of origin 24.  Run: python origin24_test.py  (about 3 minutes; the torus tables are made once, 5 minutes more if missing)."""
import json
from pathlib import Path

import numpy as np
from origin24_bound import check
from origin24_lp import Program
from origin24_mass import Masses, Tables
from origin24_modular import CLASSES, Class
from origin24_rule import energies
from origin24_scan import every, neutral
from origin24_string import Left, String, gravity

DATA = json.loads((Path(__file__).parents[1] / "data/origin24_third.json").read_text())


def rebuild(r, C):
    L = Left.__new__(Left)
    L.L, L.name = np.array(r["L"]), r["lattice"]
    L.T = np.array(r["T"])
    B = L.L
    L.G = B @ B.T
    W, new, gl = np.linalg.solve(L.G, B), [np.zeros(B.shape[1])], []   # L*/L
    while new:
        x = new.pop()
        if not any(L.inL(x - y) for y in gl):
            gl.append(x)
            new += [x + w for w in W]
    L.gl = [L.short(x) for x in gl]
    L.det = len(gl)
    return L


def test_energies():
    from fractions import Fraction as Fr
    h = Fr(1, 2)
    assert min(energies((h,))) == -Fr(1, 4) and min(energies((h, h))) == 0 and min(energies((h, h, h))) == Fr(1, 4)


def test_modular():
    """Unitary representations and dimension of the forms = dimension formula, three classes; no turn is excluded by tachyons."""
    for name in ("1/2,1/2 D4", "1/3,1/3 A2^2", "1/4,1/4 D4"):
        P = Program(name)
        assert abs(P.solve(P.tach)[0]) < 1e-3, name


def test_third():
    """The (1/3, 1/3) strings of the data file: rebuilt from the lattice and the shifts, no tachyon, no neutral scalar, no gravitational anomaly; masses and absence of the cubic for the first one."""
    C = Class("1/3,1/3 A2^2")
    for n, r in enumerate(DATA):
        L = rebuild(r, C)
        v, d = np.array(r["v"]) @ L.L / 3, np.array(r["d"]) @ L.L / 2
        ok = False
        for sg in range(4):                                            # the glue map is fixed up to automorphisms: try the images of the first match
            L.rep = L.match(C.cl) if sg == 0 else [L.gl[i] for i in np.random.default_rng(sg).permutation(len(L.gl))]
            if sg and not good(L, C):
                continue
            S = String(C, L, [v, d])
            sp = S.spectrum()
            if all(nr > .999 for x in sp.values() for _, nr, _, _ in x):
                ok = True
                break
        assert ok and neutral(S) == 0 and gravity(sp) == 0 == r["anomaly"]
        if n == 0:
            rows, err = every(Masses(S, Tables(3, 3)))
            assert abs(min(x[1] for x in rows) - min(x[1] for x in r["masses"])) < .1 and max(abs(x[4]) for x in rows) < 10
            assert err[0] < 1e-6


def good(L, C):
    a, b = np.array(L.rep), np.array(C.cl)
    d = a @ a.T - b @ b.T
    return np.abs(d - np.round(d)).max() < 1e-4 and np.abs((np.diag(d) + 1) % 2 - 1).max() < 1e-4


def test_functional():
    """The linear functionals give the known masses of the four-family string (25.945 and 101.942) and the program contains it."""
    r = check()
    assert sorted(round(float(k[0]), 1) for k in r) == [25.9, 101.9]
    for (m, _), (mis, rng) in r.items():
        assert mis < 1e-7 and rng[0] < m < rng[1]


if __name__ == "__main__":
    assert len(CLASSES) == 8
    for f in (test_energies, test_modular, test_third, test_functional):
        f()
        print(f.__name__, "ok", flush=True)
