# ruff: noqa: E501, E741
"""Which proton-safe sets cannot have every field on: F conditions with a single term (task t3-proton).

For every set of the scans that is safe (t3_proton_pick.level and no path through an extra d pair) and every source x: all products of fields of S, to degree DEGREE, with a non-zero component in some
invariant tensor (t3_small_solve.Solver.monomials).  Only one product: F_x = c * product = 0 switches a field off, so the set has no point with all fields on unless terms of higher degree cancel it, which needs
vevs of order one.  Run: python FILE OUT.json DEGREE SCAN.json ...
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import k_masses as km
from t2_vacuum import Model
from t3_proton_pick import level
from t3_proton_rules import pairs
from t3_small_solve import Solver

if __name__ == "__main__":
    m, deg, t0 = Model(km.DATA / "t3_vacuum_table.json.gz"), int(sys.argv[2]), time.time()
    sol, sets = Solver(m), {}
    for p in sys.argv[3:]:
        for r in json.loads(Path(p).read_text()):
            lv = [y for y in r["rules"] if y["up"][0] and level(y["ops"]) == "safe"]
            if lv and not sum(pairs(km.table_model(m, r["S"])).values()):
                y = max(lv, key=lambda y: y["up"][0] + y["down"][0] + y["lepton"][0])
                sets.setdefault(tuple(sorted(r["S"])), {"content": r["content"], "weight": r["weight"], "ranks": [y[k][0] for k in ("up", "down", "lepton")], "ops": {a: list(b.values()) for a, b in y["ops"].items()}})
    out, n = [], Counter()
    for S, r in sorted(sets.items(), key=lambda x: x[1]["weight"]):
        xs = m.generates_w(S)[1]
        tm = sol.monomials(S, xs, deg)
        one = {x: [int(i) for i in l[0]] for x, l in tm.items() if len(l) == 1}
        no = [int(x) for x in xs if x not in tm]
        n[json.dumps([r["content"], r["ranks"]]), bool(one)] += 1
        out.append({"S": list(S)} | r | {"sources": len(xs), "single": {str(x): u for x, u in one.items()}, "no term": no})
        Path(sys.argv[1]).write_text(json.dumps(out))
    for (k, b), c in sorted(n.items()):
        print(k, "blocked" if b else "OPEN", c)
    print(len(out), "sets", sum(not r["single"] for r in out), "open", round(time.time() - t0), "s")
