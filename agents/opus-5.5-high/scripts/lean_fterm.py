# ruff: noqa: E501
"""The strong necessary condition for F = 0 of local-triality-old @ 90aef9d3 on the classes of task lean-fine.

A set of vevs fails (generic coefficients) if some term of W has all its fields on and one rational weight y has y.t = 1 for every term that is on:
then dW = 0 gives W = 0 (Euler), and W = dW = 0 with nonzero vevs is impossible (Bertini). If the weight exists with every invariant field on, it exists for every subset.
For each class: the terms of W up to DEG with every invariant neutral field on, and for each degree whether the weight exists; the same for the published sets in SETS (jsonl with "set").
Run: python FILE DEFS.json SYM.json OUT.json DEG CLASS,CLASS,... [SETS.jsonl]
"""

import json
import sys
import time
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import alist_orders as al
import numpy as np
import triality_old_terms as tt
import triality_old_weights as tw
from b8_thresholds import guard


def check(terms, n, deg):
    out = {}
    for d in range(3, deg + 1):
        t = [[*np.bincount(z, minlength=n).tolist(), 1] for z in terms if len(z) <= d]
        y, rank = tw.solve(t, n) if t else (None, 0)
        ok = y is not None and all(sum(a * b for a, b in zip(v[:n], y, strict=True)) == 1 for v in t)
        out[str(d)] = {"terms on": len(t), "rank": rank, "weight exists": ok, "fails": bool(t) and ok}
        if t and not ok:
            break  # more terms cannot bring the weight back
    return out


def main(defs, sym, out, deg, which, sets=None):
    guard(119)
    d, s = (json.loads(Path(p).read_text(encoding="utf8")) for p in (defs, sym))
    d, deg = d["models"][0], int(deg)
    f = al.st.rf.load(defs, 0, *d["engine (order of planes, torsion)"])
    g = ps.Group(f)
    m = al.st.model(f, g, d["key"])
    p = Path(out)
    res = json.loads(p.read_text(encoding="utf8")) if p.exists() else {}
    for c in which.split(","):
        t0, cl = time.time(), s["classes"][int(c)]
        m.symmetry([(np.array(cl["chi"], dtype=object), 3)])
        w = [z for *_, z in tt.Terms(m, deg).w(deg)]
        r = {"kind": cl["kind"], "invariant": cl["invariant"], "all on": check(w, len(m.vev), deg), "sets": []}
        at = {tuple(int(x) for x in g.comp[i]): n for n, i in enumerate(m.vev)}
        for line in Path(sets).read_text(encoding="utf8").splitlines() if sets else []:
            q = json.loads(line)
            if q["key"] == d["key"] and "set" in q and all(tuple(x) in at for x in q["set"]):
                on = {at[tuple(x)] for x in q["set"]}
                r["sets"].append({"what": q["what"], "orders": q["K, KE, KY, DEG"], "fields": len(on), **check([z for z in w if on.issuperset(z)], len(m.vev), deg)})
        res[f"{d['key']} {c}"] = r
        print(d["key"], c, cl["invariant"], json.dumps(r), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
        p.write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
