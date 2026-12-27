# ruff: noqa: E501
"""Targeted test of hidden-su3 with files of the repository only.
Run (from agents/opus-5.5-high/scripts): M13_SIZES=1AC4FB002B50 python hidden_su3_test.py
"""

import contextlib
import io
import json
import tempfile
from fractions import Fraction
from math import log
from pathlib import Path

import numpy as np
import relations3_labels as la
from generic_count_lib import Model
from generic_count_sets import Count
from hidden_su3_condensate import gravitino
from hidden_su3_count import ident, light, su3, triplets
from relations3_hidden import dterms

DATA = Path(__file__).resolve().parents[1] / "data"
read = lambda n: json.loads((DATA / f"hidden_su3_{n}.json").read_text())  # noqa: E731


def model(name, tmp):
    p = f"{tmp}/{Path(name).stem}.pkl"
    with contextlib.redirect_stdout(io.StringIO()):
        la.labels(DATA / name, p)
    return p


def test_rule():
    """C_eff = 3 - n_0 - 2 n_1 = 2 (mod 3) in every stored set, so the hidden SU(3) never loses all its triplets; the anomalies of all stored characters agree."""
    n = 0
    for r in read("count"):
        k = r.get("SU(3) pairs without mass from W: sum 0, sum -t, other")
        if r["D = 0"] and r["key"] != "16379E18B17C":
            assert k["other"] == 0 and (3 - k.get("0", 0) - 2 * k.get("-t", 0)) % 3 == 2
            n += 1
    assert n == 10
    t = {(a, b): v for a, b, v in read("anomaly")["table"]}
    assert t["colour = weak", "True"] == 14997 and t["hidden factor = colour, by level", "True"] == 8008 and not any(b == "False" for _, b in t)
    want = {'{"Q": 1}': 2, '{"L": 1, "e": 1}': 0, '{"d": 1, "u": 1}': 2}
    assert all(c == want[p] for p, _, _, c, *_ in read("anomaly")["C_eff mod 3"] if p in want)


def test_sets():
    """M15 and 1AC4FB002B50 rebuilt: singlets of SU(3), D = 0 with the hidden roots, margin +9, one light triplet pair; D5399B351EE1: exact certificate."""
    rows = {(r["key"], r["set"]): r for r in read("count")}
    with tempfile.TemporaryDirectory() as tmp:
        for key, f in (("3D9BBDB6B447", "relations3_def_3d9b.json"), ("1AC4FB002B50", "hidden_su3_def_1ac4.json")):
            r, ct = rows[key, 0], Count(Model(model(f, tmp)))
            lab, name = su3(ct), ct.m.c.name
            on = [name.index(n) for n in r["on"]]
            assert not lab[on].any()
            neu = [int(j) for j in ct.neu]
            assert dterms(ct, [neu.index(j) for j in on])[0] < 1e-20
            free, cl = light(ct, on, lab)
            assert triplets(ct, on, cl, lab) == {"0": 1, "other": 0}
            assert {k: free[k] for k in ("Q", "Qb", "u", "d", "L", "H", "e")} == {"Q": 4, "Qb": 1, "u": 3, "d": 3, "L": 4, "H": 1, "e": 3} and not free["ub"] + free["db"] + free["eb"]
            assert ident(ct, on, [])["unknowns"] == r["unknowns"] and r["margin"] == 9
        ct = Count(Model(model("hidden_su3_def_d539.json", tmp)))
        r, lab, c = rows["D5399B351EE1", 0], su3(ct), ct.m.c
        y = [Fraction(v) for v in r["certificate"]]
        tr = np.array(c.d["trace"], float)
        k = next(k for k in (1, 2, 3, 6, 12) if np.abs(tr * k - np.rint(tr * k)).max() < 1e-6)
        assert sum(-round(float(a) * k) * b for a, b in zip(tr, y, strict=True)) < 0
        good = [i for i, j in enumerate(ct.neu) if not lab[j].any() and sum(int(a) * b for a, b in zip(c.q[j], y, strict=True)) >= 0]
        assert len(good) >= 36 and ct.cone(good) is None                         # every singlet with this charge >= 0: no D = 0 on any set of them


def test_zero():
    """F (32 equations) and D at the stored zero of degree 7, coefficients drawn again from the seed."""
    import m13_zero

    q = read("point")
    with tempfile.TemporaryDirectory() as tmp:
        p = m13_zero.Zero(model("hidden_su3_def_1ac4.json", tmp), q["on"], 7, q["seed"], use=False)
        v = np.array(q["zeros"][0]["vevs"])
        f, j = p.every(v.T.ravel())
        assert p.ne == 32 and np.abs(f).max() < 1e-13
        s = np.linalg.svd(j, compute_uv=False)
        assert int((s > 1e-8 * s[0]).sum()) == 80                                # 116 real numbers: 18 phases of the gauge group and 18 free directions
    assert all(float(z["V"]) < 1e-100 for z in q["zeros"]) and [z["degree"] for z in q["zeros"]] == [7, 8, 9]


def test_condensate():
    """m = [F (m / M_s)^(1/3)] solved, slope exp(-pi x) of C_eff = 2 against exp(-2 pi x / 3)."""
    from hidden_condense_min import single
    from high_scale_forces import big

    m = gravitino(9.0, w0=True)
    assert abs(m / (single(9.0, 1, 3)[1] * (m / big(9.0)) ** (1 / 3)) - 1) < 1e-9
    s = [log(gravitino(9.0, n=n, w0=False) / gravitino(10.0, n=n, w0=False)) for n in (0, 1)]
    assert 1.9 < s[0] < 2.2 and 3.0 < s[1] < 3.3


if __name__ == "__main__":
    for t in (test_rule, test_sets, test_zero, test_condensate):
        t()
        print(t.__name__, "ok", flush=True)
