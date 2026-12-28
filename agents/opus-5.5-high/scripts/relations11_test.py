# ruff: noqa: E501, E741
"""Directed test of relations11.py: seconds, only files of the repository."""

import json
from fractions import Fraction as Fr
from math import log

import numpy as np
import relations11 as r
from triangle import B, string_mass, target

assert r.axion(60)["E - 8/3 N = 2 winding of J"]
# axion of one single pair: E/N
one = {p: r.anomaly(*r.Y6[p], 1) for p in "Qud"}
assert [one[p][1] / one[p][0] for p in "Qud"] == [Fr(5, 3), Fr(8, 3), Fr(2, 3)]
assert r.line("dL") == (1, 1) and r.line("dLe") is None and r.line("dLu") is None and r.line("Qd") is None
# with one more measured coupling (a clean hidden group) nothing new appears unless the kinds have rank 2 without a full multiplet
full = np.array([5 / 3, 1, 1])
for s in ("dLe", "dLu", "dLQ", "dLW", "dL8"):
    assert np.linalg.matrix_rank(np.array([[float(z) for z in B[p]] for p in s])) == 3
assert np.allclose(np.array([float(z) for z in B["d"]]) + [float(z) for z in B["L"]], full[::-1] * [1, 1, 1])
# the floor by hand: with a light Q the last row gives sum d = - T2 + ln(M_s/m_S) + L + 2 W - ...
x, ms = 25.0, 1e9
z = r.programme({"d": 60, "L": 60, "e": 60}, {"Q": 1}, x, ms, {"d": 1.0})
big = string_mass(x)
t = target(big, ms)
assert abs(z[1]["d"] + z[1]["s"] - z[1]["L"] - (log(big / ms) - t[1])) < 0.2 and abs(z[1]["e"] - (2 * log(big / ms) - t.sum())) < 0.2
assert all(abs(q["sine of the angle between the differences"]) > 0.2 for q in r.still())
d = json.loads((r.DATA / "relations11.json").read_text())
assert len(d["lines"]["relation without heavy masses"]) == 8 and d["lines"]["contents"] == 205
f = d["floor"]["M15, error 0.4"]["least sum of the d"][0]
assert all(p["sum of the d"] > f for p in d["M15 window points"] if p["miss"] < 0.5)
print("ok")
