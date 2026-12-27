# ruff: noqa: E501
"""Compact data of each content for zero-scan: whole-number charges, label group, 6 r_B, types and cubic top couplings.
`labels` (since 27 Dec 2026): a name for each component that does not depend on the machine (stable_labels.py); `comp` does.

Definitions: one file made by `other_torsions.py defs` (branch local-other-torsions), published torsion only.
Output: one JSON line for each content. The process stops itself above 200 MB.
Run: python FILE DEFS.json OUT.jsonl [KEY,KEY...]
"""

import json
import sys
import time
from math import gcd
from pathlib import Path

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
import stable_labels as sl


def compact(f):
    g = ps.Group(f)
    co.load = lambda _: (f, g)
    m = co.Model("x")
    a = np.vstack([m.q, m.t]).astype(object)[:, m.col]
    for c in range(a.shape[1]):
        a[:, c] //= gcd(*(int(x) for x in a[:, c]))
    study = co.pv.rt.Study(f, 0)
    at = {tuple(c): i for i, c in enumerate(g.comp)}
    tr = study.triples(*(study.comps(t) for t in (ps.Q, ps.U, ps.HU)))
    top = [[at[tuple(z)] for z in k] for k in tr]
    ys = {}
    for (q, u, h), z in zip(top, tr.values(), strict=True):
        ys.setdefault(h, {})[q, u] = z
    rank = {}
    for h, y in ys.items():
        r, c = sorted({a for a, _ in y}), sorted({b for _, b in y})
        x = np.zeros((len(r), len(c)), complex)
        for (a_, b_), z in y.items():
            x[r.index(a_), c.index(b_)] = z
        rank[h] = int(np.linalg.matrix_rank(x, tol=1e-9))
    return {"comp": [[int(x) for x in c] for c in g.comp], "type": [list(t) for t in g.type], "q": a[:-1].astype(int).tolist(), "t": a[-1].astype(int).tolist(),
            "r": m.r.astype(int).tolist(), "co": [[int(x) for x in r] for r in g.co], "div": [int(x) for x in g.div], "w": [int(x) for x in g.w],
            "eaten": [list(t) for t in g.eat_type], "eaten labels": [[int(x) for x in r] for r in g.eat], "top": top, "rank of H_u": {str(k): v for k, v in rank.items()},
            "labels": sl.labels(f),
            "sectors": [list(map(int, f.mult[i]["g"])) for i, _ in g.comp], "hidden": [[int(fac.rank), len(fac.irrep(tuple(int(i == 0) for i in range(fac.rank)))[0])] for fac in f.factors]}  # fmt: skip


def main(defs, out, which=""):
    ms = json.loads(Path(defs).read_text(encoding="utf8"))["models"]
    done = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for i, d in enumerate(ms):
        if d["key"] in done or which and d["key"] not in which.split(","):
            continue
        t0 = time.time()
        r = {"key": d["key"], "list": d["list"]}
        try:
            r |= compact(rf.load(defs, i, d["order"], d["torsion"]))
        except Exception as e:  # noqa: BLE001  the error is kept in the file
            r["error"] = repr(e)[:300]
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(r, separators=(",", ":")) + "\n")
        print(d["key"], r.get("error", ""), len(r.get("comp", [])), "rank of H_u", r.get("rank of H_u"), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        if cm.memory() > 200:
            sys.exit("memory")


if __name__ == "__main__":
    main(*sys.argv[1:])
