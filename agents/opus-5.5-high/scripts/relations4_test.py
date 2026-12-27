# ruff: noqa: E501
r"""Targeted test of relations-4 with files of the repository: M15 is a zero of its 28 F equations and of D, counts, light spectrum, symmetry of the calculated coefficients.
Run (from agents/opus-5.5-high/scripts): M13_SIZES=3D9BBDB6B447 python relations4_test.py
"""

import contextlib
import io
import json
import tempfile
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


def read(n):
    return json.loads((DATA / f"relations4_{n}.json").read_text())


def test_tables():
    li = read("light")
    good = {o["key"] for o in li if o["light pairs"]}
    assert len({o["key"] for o in li}) == 34 and len(good) == 19
    assert sorted({json.dumps(o["from K"], sort_keys=True) for o in li if o["light pairs"]}) == ['{"L": 1, "e": 1}', '{"Q": 1}']
    c = [o for o in read("count") if o["key"] == "3D9BBDB6B447"]
    s = next(o for o in c if o["set"] == "stored set")
    assert (s["F"], s["identities"], s["equations"], s["unknowns"]) == (28, 3, 25, 26)
    t = {o["key"]: o for o in read("table")}
    assert t["3D9BBDB6B447"]["unknowns - equations"] == 10 and t["B5D572C08D8E"]["unknowns - equations"] == -2


def test_zero():
    """All 28 F to degree 9 and D at the tuned points of M15, coefficients drawn again from the seeds; rank of the conditions = 2 x 25 + 16."""
    import m13_zero
    import relations3_labels as la

    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        la.labels(DATA / "relations3_def_3d9b.json", f"{tmp}/L.pkl")
        for o in read("full")[:3]:
            p = m13_zero.Zero(f"{tmp}/L.pkl", o["on"], 9, o["seed"], use=False)
            y = np.array(o["tuned"]["vevs"]).T.ravel()
            n = p.t.n
            w = np.exp(p.e @ (y[:n] + 1j * y[n:])) * p.val
            f, s = np.zeros(p.ne, complex), np.bincount(p.r, np.abs(w), p.ne)
            np.add.at(f, p.r, w)
            assert p.ne == 28 and n == 51 and np.abs(f / s).max() < 1e-9 and np.abs(p.d(y)[0]).max() < 1e-12
            z = np.array(o["relaxed"]["vevs"]).T.ravel()
            v = np.linalg.svd(p.every(z)[1], compute_uv=False)
            assert int((v > 1e-8 * v[0]).sum()) == 66 == 2 * 25 + 16


def test_coefficients():
    r = {(x["F of"], *sorted(x["vevs"])): x for x in read("3D9BBDB6B447_coefficients")["rows"]}
    g = lambda *v: r["114.0", *sorted((*v, "41.0", "74.1"))]["r"]  # noqa: E731
    a, b, c = g("33.2", "81.0", "102.2"), g("33.2", "81.2", "102.0"), g("33.0", "81.2", "102.2")
    assert abs(a + b + c) < 0.03                                            # linked by the hidden SU(2)
    assert r["53.0", "111.1", "20.0", "48.1", "77.0"]["r"] == -1


if __name__ == "__main__":
    test_tables()
    test_zero()
    test_coefficients()
    print("ok")
