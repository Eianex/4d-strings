# ruff: noqa: E501
"""Targeted test of task m12-higher (python m12_higher_test.py): the symmetrised integrand on stored pieces, and the stored numbers against each other."""

import json
import pathlib

import m12_higher_zero as hz
import numpy as np

D = json.loads((pathlib.Path(__file__).parent.parent / "data" / "m12_higher.json").read_text(encoding="utf8"))


def pieces(q):
    return {tuple((tuple(nm), a, b) for nm, a, b in k): complex(*v) for k, v in q["pieces"]}


def test_zero_and_ratio():
    t = D["test pieces"]
    f = [hz.fingerprint(pieces(q), q["n"], q["twist"]) for q in t]
    assert (np.abs(f[0][:, 0]) < 1e-11 * f[0][:, 1].real).all()                 # (0,5,10,18,20,64): exact zero
    x = f[1][:, 0] / f[2][:, 0]                                                # degree 6 with two twist fields against none: the same coefficient
    assert np.abs(np.abs(x) - 1).max() < 1e-9 and (np.abs(f[1][:, 0]) > 1e-4 * f[1][:, 1].real).all()


def test_values():
    g = D["groups"]
    for q in g:
        if q["exact"] is not None and q["runs"]:
            assert all(abs(v - q["exact"]) < 3.5 * e for v, e, *_ in q["runs"]), q
    assert D["count"]["with a value"] + D["count"]["without"] == 228


def test_flat():
    for r in D["flat supports"]:
        assert sum(r["matched"].values()) <= 17 and float(r["V"]) < 1e-30


if __name__ == "__main__":
    for n, f in list(globals().items()):
        if n.startswith("test_"):
            f()
            print(n, "ok")
