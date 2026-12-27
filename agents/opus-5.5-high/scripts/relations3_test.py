# ruff: noqa: E501
r"""Targeted test of relations-3, with files of the repository only: the integers k and l, the classes, the symmetry that no Standard Model particle feels, the table of contents and the saved zero.
Run (from agents/opus-5.5-high/scripts): M13_SIZES=3D9BBDB6B447 python relations3_test.py
"""

import contextlib
import io
import json
import tempfile
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import relations3_forces as rf

DATA = Path(__file__).resolve().parents[1] / "data"
Y6 = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6, "Hu": 3, "Hd": -3}


def test_slopes_and_classes():
    rf.check()
    # no pair from K: E1 gives 4t = mu; labels with 3t = 0 and mu neutral leave t = 0 only
    assert [t for t in range(3) if 4 * t % 3 == 0] == [0]
    # order 3 with mu from K: k = 1 (mod 3)
    assert [k for k in range(3) if (4 - k) % 3 == 0] == [1]
    # k = 1, l = 1: three solutions of order 3, one without dangerous operators
    z = rf.classes(9, 3, 1, 1)
    assert {o for o, _, _ in z} == {3} and sum(not op for _, op, _ in z) == 1 and len(z) == 3, z


def test_symmetry_unseen_by_the_standard_model():
    """Matter with the class of theta (half of t), Higgs 0: equal, up to hypercharge, to the safe solution; anomalies need k = 4, l = -2 (mod the order of t)."""
    a = dict(zip(Y6, (6, 6, 6, 6, 6, 0, 0), strict=True))
    b = dict(zip(Y6, (0, 3, 3, 6, 6, 0, 0), strict=True))
    assert any(all((a[f] - b[f] - m * Y6[f]) % 9 == 0 for f in Y6) for m in range(9))
    for n in range(2, 40):
        th, t = 1, 2
        op = {"QQQL": 4 * th, "uude": 4 * th, "udd": 3 * th, "QdL": 3 * th, "LHu": th}
        good = {"Yukawa": 2 * th, "LLHuHu": 2 * th}
        assert all((v - t) % n == 0 for v in good.values())
        assert not any((v - t) % n == 0 for v in op.values()) or n == 2
    # gauginos theta, higgsinos - theta, fermions of a pair from K - 2 theta: twice the index of each force, in units of theta
    kinds = rf.KIND
    for k in kinds:
        b3, b2, by = rf.slope(k)
        # difference between forces of the pair's anomaly, against that of gauginos and higgsinos (6 for colour, 4 - 2 for weak, -2 for (3/5) Y^2 normalised as weak)
        assert b2 - b3 == rf.L1[k] and b2 + by - Fr(8, 3) * b3 == -2 * rf.K1[k]
    # universality in units of theta: A_a - sum(b_a) equal at levels (1, 1, 5/3), so sum(b2 - b3) = -2 and sum(b2 + bY - 8/3 b3) = -8
    a3, a2, ay = Fr(3), Fr(1), Fr(-1)
    assert (a2 - a3) == -2 and a2 + ay - Fr(8, 3) * a3 == -8                # l = -2, -2k = -8


def test_table():
    d = json.load(open(DATA / "relations3_table.json"))
    assert d["contents"] == 205 == len({r["key"] for r in d["rows"]}) and sum(d["stop"].values()) == 205
    for r in d["rows"]:
        for p in r["patterns"]:
            k = sum(rf.K1[{"(0, 0, 2, 0)": "W", "(1, 1, 0, 0)": "8"}.get(a, a)] * n for a, n in json.loads(p).items())
            m = sum(rf.L1[{"(0, 0, 2, 0)": "W", "(1, 1, 0, 0)": "8"}.get(a, a)] * n for a, n in json.loads(p).items())
            assert k % 3 == 1 and m % 3 == 1, (r["key"], p)


def test_zero():
    import m13_zero
    import relations3_labels as la

    d = json.load(open(DATA / "relations3_zero3d.json"))
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        la.labels(DATA / "relations3_def_3d9b.json", f"{tmp}/L.pkl")
        for z in d["draws"]:
            last = z["then"][-1]
            p = m13_zero.Zero(f"{tmp}/L.pkl", d["on"], last["degree"], 1 + z["seed"], use=False)
            y = np.array(last["vevs"]).T.ravel()
            assert last["degree"] == 12 and p.ne == last["equations"] and np.abs(p.every(y)[0]).max() < 1e-11
            assert np.exp(y[: p.t.n].max()) < 0.44


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print(name, "ok", flush=True)
