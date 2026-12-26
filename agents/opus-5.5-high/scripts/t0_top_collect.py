# ruff: noqa: E501
"""Collect the outputs of t0_top_rigid.py and t0_top_semisimple.py in agents/opus-5.5-high/data/t0_top.json.

Run: python agents/opus-5.5-high/scripts/t0_top_collect.py DIR   (DIR holds free, h0, h1, exact0, block0, higher, sm0, sm3a, sm2e .json)
"""

import json
import sys
from collections import Counter
from pathlib import Path

d = Path(sys.argv[1])


def load(n):
    f = d / f"{n}.json"
    return json.loads(f.read_text()) if f.exists() else []


free, h0, h1 = load("free"), load("h0"), load("h1")
trip = {(m["lattice"], m["plane"], tuple(m["a"])): m["classes (net Q, by charge, by rules, sectors)"] for m in free["models"] if m["T=0"]}
one = {(m["lattice"], m["plane"], tuple(m["a"])): m for m in h1}
rows = []
for m in h0:
    k = (m["lattice"], m["plane"], tuple(m["a"]))
    ys = {}
    for c in m["classes"]:
        for y in c["Y"]:
            if not y["imposed"]:
                ys[y["kY"], y["dim"], y["top by rules"], json.dumps(y["D = 0 leaves"])] = json.dumps(y["multiplets"], sort_keys=True)
    f = one.get(k)
    rows.append({"lattice": m["lattice"], "plane": m["plane"], "roots": m["roots"], "a": m["a"],
                 "embedding classes": len(m["classes"]), "net Q": sorted({abs(c["net Q"]) for c in m["classes"]}),
                 "max triples QqH by rules": max(x[2] for x in trip[k].values()),
                 "Y with K=0 (kY, free parameters, top components, D=0 leaves, multiplets)": [[*z[:3], json.loads(z[3]), json.loads(v)] for z, v in sorted(ys.items())],
                 "cut K=0": sum(c["cut faces"] for c in m["classes"]),
                 "K=1 with top imposed (kY, free parameters, top, D=0 leaves)": None if f is None else sorted(
                     {json.dumps([y["kY"], y["dim"], y["top by rules"], y["D = 0 leaves"]]) for c in f["classes"] for y in c["Y"] if y["face"] and y["top by rules"]}),
                 "cut K=1": None if f is None else sum(c["cut faces"] for c in f["classes"])})
out = {"about": "task t0-top; D=0 leaves = [neutral fields, fields that can be on, roots of the colour factor, roots of the weak factor, U(1)s, roots of every factor]; 6 and 2 = Standard Model",
       "all three-family rigid models (T=0, semisimple, triple allowed): number": free["table (T=0, semisimple, cubic allowed)"],
       "rigid T=0": rows, "cubic top: exact check": load("exact0"), "cubic top: rules": load("block0"), "top with one or two neutrals": load("higher"),
       "K=1 with a top: D=0 with the hidden non-abelian factors": load("sv1"), "vacua (monomials through degree 4)": load("vacA") + load("vacB"),
       "R1, R2, R3: exact spectrum and cubic terms": load("exact_best"), "R1, R2, R3: vacua through degree 5": load("vac5") + load("vacR2b"),
       "top inside the vacua": load("final"),
       "semisimple E6^3 A2^2, K=0": load("sm0"), "SU(3)^7, K<=3": load("sm3a"), "E6xE6xSU(3), K<=2": load("sm2e")}
f = Path(__file__).parent.parent / "data/t0_top.json"
f.write_text(json.dumps(out, separators=(",", ":")).replace('{"lattice"', '\n{"lattice"') + "\n")
print(f.stat().st_size, len(rows), Counter(bool(r["Y with K=0 (kY, free parameters, top components, D=0 leaves, multiplets)"]) for r in rows))
