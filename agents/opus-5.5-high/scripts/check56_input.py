# ruff: noqa: E501, E741
r"""CORE-60: writes the DEFINITION of M56 as small tables of fractions; the only file here that imports the first program.

Every vector of the left lattice is given by its products with 22 fixed vectors: for each of the five D4 the simple roots (centre, and the three outer ones named by the class v = 1, s = 2, c = 3 of their weight), and b1, b2 of K = complement of an A2 in the sixth D4.
Run: PYTHONPATH=../../../src:. CORE_DATA=<data folder> python check56_input.py OUT.json
"""
import json
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import sixth_shifts_engine as S
from one_heavy_shifts import Child, E
from sixth_lattices_tests import model

D = json.loads((Path(os.environ["CORE_DATA"]) / "m43_shift.json").read_text())
p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == 51)
M = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
L = M.L
C = Child(L, tuple(p["V"]), np.array(r["l"]) / 3, 3, 0)
f = lambda x, d=36: str(Fraction(round(x * d), d)) if abs(x * d - round(x * d)) < 1e-4 else x    # noqa: E731
nodes = []
for i, t in enumerate(L.types[:5]):
    s = E.comp(t)[1]
    G = np.round(s @ s.T).astype(int)
    c = int(np.argmin(G.sum(1)))
    w = np.linalg.pinv(s).T
    o = sorted((j for j in range(4) if j != c), key=lambda j: E.klass(t, w[j]))
    assert [E.klass(t, w[j]) for j in o] == [1, 2, 3]
    nodes += [np.pad(s[j], (L.off[i], L.off[-1] - L.off[i + 1])) for j in (c, *o)]
nodes += [np.pad(x, (L.off[5], 0)) for x in E.comp("K")[1]]
N = np.array(nodes)
out = {"V": [f(x) for x in N @ C.v], "d": [f(x) for x in N @ C.d], "u": [f(x) for x in N @ C.u], "k": r["k"], "Y stored": (N @ np.array(r["Y"])).tolist(),
       "colour": np.round(N @ M.c.T).astype(int).T.tolist(), "weak": np.round(N @ M.w.T).astype(int).T.tolist()}
json.dump(out, open(sys.argv[1], "w"), indent=1)
print(json.dumps(out))
assert S.TOL
if len(sys.argv) > 2:                                                   # spectra of the first program for the three torsions, products x 36, only to be compared
    X = {}
    for k in range(3):
        c = Child(L, tuple(p["V"]), np.array(r["l"]) / 3, 3, k)
        X[k] = {"roots": np.round(36 * c.gauge() @ N.T).astype(int).tolist(), "chirals": [[a, *np.round(36 * N @ q).astype(int).tolist()] for a, q, _, _ in c.chirals()]}
        assert max(np.abs(36 * N @ q - np.round(36 * N @ q)).max() for _, q, _, _ in c.chirals()) < 1e-4
    json.dump(X, open(sys.argv[2], "w"))
