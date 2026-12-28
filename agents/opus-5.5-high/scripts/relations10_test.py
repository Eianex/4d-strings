# ruff: noqa: E501
"""Directed test of relations-10; needs no scratch file.  Seconds.

1. The independent rebuild (relations10_review.py) passes: 42 fields, 28 F, 4 identities, 6 free directions.
2. Why an identity between F equations is there at all: SU(2) doublets a = (a1, a2), X = (X1, X2) and a singlet b.  W = X1 G1 + X2 G2 has G = b (a2, -a1), so a1 G1 + a2 G2 = 0 for every value, and dG has rank 1 at a zero, not 2.
3. Stored zeros (data/relations10_point.json): 12 real flat directions = 6 complex, S = sum w ln m not constant on them.
4. The 36-field set (data/relations10_family.json): one complex flat direction, 7 zeros with V < 1e-50 (an eighth stops at 1e-44 and is not used), S grows by more than 2.9 along the direction.
Run: python FILE
"""

import json
import runpy

import numpy as np
from relations10_point import DATA

runpy.run_path(str(DATA.parent / "scripts" / "relations10_review.py"))
rng = np.random.default_rng(0)
a, b = rng.normal(size=2), 0.7
G = b * np.array([a[1], -a[0]])
assert abs(a @ G) < 1e-15
dG = np.array([[0, b, a[1]], [-b, 0, -a[0]]])                                     # columns a1, a2, b
assert np.linalg.matrix_rank(dG) == 2
at0 = np.array([[0, 0, a[1]], [0, 0, -a[0]]])                                     # at the zero b = 0
assert np.linalg.matrix_rank(at0) == 1
r = json.loads((DATA / "relations10_point.json").read_text())["rows"]
assert {x["real flat directions"] for x in r} == {12}
assert min(x["|dS| on the flat directions"] for x in r) > 0.3
w = [z[0] for x in r for k in x if k.startswith("walk") for z in x[k]]
assert max(w) - min(w) > 15
assert all(float(x["V in 70 digits"]) < 1e-50 for x in r if "V in 70 digits" in x)
f = json.loads((DATA / "relations10_family.json").read_text())["rows"]
good = [x for x in f if float(x["V in 70 digits"]) < 1e-50]
assert len(good) == 7 == len(f) - 1 and {x["real flat directions"] for x in f} == {2}
k = "family: |free field|, S, lightest pair, largest vev"
assert all(x[k][-1][1] - x["S"] > 2.9 for x in good), "S moves along the one free direction left"
print("passes; S on the walks", round(min(w), 1), round(max(w), 1))
