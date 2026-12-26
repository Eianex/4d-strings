# ruff: noqa: E501, UP031
"""Targeted test of task t3-vacuum (kept here, not in tests/, by the rules of the delegated work).  Run: python FILE   (about two minutes)."""

import json
from pathlib import Path

import mpmath as mp
import numpy as np
from t2_vacuum import Model, summary
from t2_vacuum_hessian import monomials
from t2_vacuum_point import algebra
from t3_vacuum_exact import conditions, left, refine
from t3_vacuum_rule import rule
from t3_vacuum_solve import invariants
from t3_vacuum_split import content_of
from t3_vacuum_unbroken import Group

DATA = Path(__file__).parent.parent / "data"
M = Model(DATA / "t3_vacuum_table.json.gz")
PTS = {k: {int(i): mp.mpc(*x) for i, x in v.items()} for k, v in json.loads((DATA / "t3_vacuum_points.json").read_text()).items()}


def d_max(p):
    """Largest D over all Cartan and root generators of the hidden group."""
    idx = list(M.ne)
    _, mat, _ = algebra(M, idx)
    z = np.array([complex(p.get(i, 0)) for i in idx])
    q = M.q[idx].T @ np.abs(z) ** 2
    return max([np.abs(q).max(), *[abs(z.conj() @ e @ z) for e in mat.values()]])


def test_content():
    assert len(M.fs) == 466 and len(M.ne) == 171
    net = {k: v[0] - v[1] for k, v in summary(M, []).items()}
    print("net content", {k: v for k, v in net.items() if v})
    assert sorted(abs(v) for v in net.values() if v) == [3] * 5


def test_rule():
    r = rule(M)
    assert r["singlets +-1/2 + 1 x doublets (1,2)_0"] == 1 and r["singlets +-1/2 + 1 x triplets (3,1)_1/6"] == 1


def test_points():
    g = Group(M)
    for name, want, tol in (("A", {"D": 2, "t": 1, "L": 1}, 1e-14), ("B", {"e": 1, "u": 1, "d": 1, "f": 3, "D": 6, "t": 1, "L": 1}, 1e-14), ("E", {"f": 24, "D": 16, "t": 8, "d": 5, "L": 3}, 1e-14), ("X", {"f": 24, "D": 16, "t": 8, "d": 5, "L": 3}, 1e-14)):
        p, s = PTS[name], sorted(PTS[name])
        w, xs = M.generates_w(s)
        got = {k: v for k, v in content_of(M, s).items() if v}
        v = np.zeros(len(M.fs), complex)
        v[s] = [complex(p[i]) for i in s]
        print(name, len(s), "fields, W allowed:", w, "| F sources", len(xs), "| content", got, f"| max D {d_max(p):.0e}", "| left", g.left(v))
        assert not w and got == want and d_max(p) < tol and (name != "E" or not xs)


def test_exact_vacuum():
    """X: two sources only, both with cubic terms, rank 2 (transverse); the hidden rest is a simple group of 24 generators and rank 4 and no U(1)."""
    mono = monomials(M, 3)
    s = sorted(PTS["X"])
    z = np.array([complex(PTS["X"][i]) for i in s])
    c = conditions(M, s, z, mono, invariants(M, mono))
    g = left(M, Group(M), s, z)
    _, d, f, v = refine(M, PTS["X"], steps=6)
    print("X: sources, seen, identities, rank, |F| =", c, "| V", mp.nstr(v, 2), "|", g)
    assert c[0] == c[1] == c[3] == 2 and v < 1e-50 and (g["hidden generators left"], g["hidden rank"], g["hidden U(1)s"]) == (24, 4, 0)


def test_no_f_terms():
    """Point A is the D = 0 point of the complexified gauge orbit of a point with only 36 fields on; F = 0 is the same condition along the orbit."""
    s = json.loads((DATA / "t3_vacuum_sets.json").read_text())["A torus"]
    w, xs = M.generates_w(s)
    low = [M.first(s, x, cap=11, limit=60) for x in xs]
    print("orbit of A:", len(s), "fields, W allowed:", w, "| F sources", len(xs), "| with a term of degree 12 or less:", sum(x is not None for x in low))
    assert not w and not any(low)


if __name__ == "__main__":
    test_content()
    test_rule()
    test_points()
    test_exact_vacuum()
    test_no_f_terms()
    print("ok")
