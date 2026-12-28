# ruff: noqa: E501
"""Directed test of relations-9 on the stored integers of content 2 (data/relations9_exact.json) and of the recheck (data/relations9_recheck.json); needs no scratch file.

Toy: J = a / b with equal charges and D = 0 takes every value although no neutral product exists.  Content 2: the stored set is pointed, D = 0 holds with every field on, every heavy pair has a product, and the F equations have rank 9 for 11 equations.
Limit: along any path of the stored set to smaller neutral products nothing blows up (Gordan, checked by the positive charge y).
Run: python FILE
"""

import json

import numpy as np
from relations9_full import Products, wall
from relations9_recheck import DATA
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

# toy: charges 1, 1 and D = |a|^2 + |b|^2 = 1: J = a / b goes from 0 to infinity on the compact set of zeros of D
t = np.linspace(0.01, np.pi / 2 - 0.01, 9)
assert np.ptp(np.log(np.sin(t) / np.cos(t))) > 9 and np.allclose(np.sin(t) ** 2 + np.cos(t) ** 2, 1)

d = json.loads((DATA / "relations9_exact.json").read_text())
z, s = d["content 2, integers"], d["set with every mass"]
C = np.array(z["charges of the class-0 fields"])[[z["names"].index(n) for n in s["fields"]]]
T, n = np.array(z["sum of all charges"]), len(C)
y = linprog(np.zeros(C.shape[1]), A_ub=-C, b_ub=-np.ones(n), bounds=[(None, None)] * C.shape[1])
assert y.status == 0, "a charge positive on every field: no neutral product"
assert y.x @ T < 0, "that charge holds the anomalous one"
v = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[C.T, np.zeros(C.shape[1])], b_eq=-T / (48 * np.pi**2), A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * (n + 1))
assert v.status == 0 and v.x[-1] > 1e-3, "D = 0 with every field on"


def product(h):
    return milp(np.ones(n), constraints=LinearConstraint(C.T.astype(float), h, h), integrality=np.ones(n), bounds=Bounds(0, 80)).x is not None


for kind, w, need, h in z["blocks: kind, class, needed, charges of (field + partner)"]:
    m = np.array([[int(product(-np.array(x))) for x in r] for r in h])
    assert (maximum_bipartite_matching(csr_matrix(m)) >= 0).sum() >= need, (kind, w)
    assert all(np.array(x) @ y.x < 0 for r, q in zip(h, m, strict=True) for x, k in zip(r, q, strict=True) if k), "a pair with a mass has negative y"
P, rng, rows = Products(C, 8), np.random.default_rng(5), []
for x, h in z["class-t singlets"].items():
    if wall(C, list(range(n)), -np.array(h, float)) is None and len(e := P(-np.array(h), 2)):
        assert len(e) > 1, x
        rows.append(rng.normal(size=len(e) - 1) @ (e[1:] - e[0]))
assert (len(rows), np.linalg.matrix_rank(np.array(rows)), n - np.linalg.matrix_rank(C)) == (11, 9, 12)
f = {tuple(p.split()): c for p, c in s["F: product, calculated coefficient (None: not calculated)"]["53.0"]}
assert sorted(abs(c) > 1e-6 for c in f.values()) == [False, False, True], "F(53.0) keeps one term"
r = {x["key"]: x for x in json.loads((DATA / "relations9_recheck.json").read_text())["rows"]}
assert [r[k]["partners with no mass at all"] for k in ("F73D172E8E3C", "0F40EF42D72E", "3F54F075AE7B", "FC476E787E1E")] == [2, 2, 7, 0]
print("passes")
