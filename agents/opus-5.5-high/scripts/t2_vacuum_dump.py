# ruff: noqa: E501, E741, E731, UP031, B007
"""Exact field table of T1 and T2 (task t2-vacuum) from the census engine, for the integer selection rules.

T1 = A3^8 #8 at k_Y = 8/3, T2 = A3^8 #8 at k_Y = 11/3 (R1, R2 of reports/t0-top.md).  Output (JSON, exact strings):
fields = [charge q (22), twist sector, scalar H-momenta (3), right momentum (7 Cartesian sixths), (colour, colour, weak, Y)], roots of the
gauge group (charges), Gram inverse of the charge basis, hypercharge, colour and weak roots, number of vertices per charge.
Run: CENSUS_PKL=DIR PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE BEST.json INDEX OUT.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

import sympy as sp
from t0_top_vacuum import setup

from strings4d.niemeier_a5d4_cubic import PhaseVertices

b = json.loads(Path(sys.argv[1]).read_text())[int(sys.argv[2])]
cm, e, y, lab = setup(b)
left = cm.b1[:, :24]
ph = PhaseVertices(cm.m, sp.Matrix([cm.a]) * left / 6)
vert, num = {}, Counter()
for k in range(1, 6):
    for v in ph.matter_vertices(k):
        q = tuple(str(x) for x in sp.Matrix([v.left]) * cm.m.form[:24, :24] * left.T)
        num[q] += 1
        vert[q] = (k, v)
fs = []
for q, x in zip(cm.M.fields, lab, strict=True):
    k, v = vert[tuple(map(str, q))]
    assert k == cm.twist[q] and tuple(map(str, v.scalar_h)) == tuple(map(str, cm.hmom[q])), (k, cm.twist[q], v.scalar_h, cm.hmom[q])
    fs.append({"q": [str(c) for c in q], "t": k, "h": [str(c) for c in v.scalar_h], "r": [int(c) for c in v.right], "sm": [str(c) for c in x]})
out = {"model": {k: b[k] for k in ("lattice", "plane", "roots", "a", "class", "kY")}, "Y": [str(c) for c in y], "colour and weak": [[str(c) for c in z] for z in e],
       "vertices per charge": dict(Counter(num.values())), "charges with a vertex that is no field": len(set(num) - {tuple(f["q"]) for f in fs}),
       "gi": [[str(c) for c in r] for r in cm.M.gi] if hasattr(cm.M, "gi") else None,
       "roots": [[str(c) for c in r] for r in cm.M.roots], "fields": fs}
Path(sys.argv[3]).write_text(json.dumps(out))
print(out["model"], out["vertices per charge"], out["charges with a vertex that is no field"], len(fs), len(out["roots"]), out["gi"] is None)
