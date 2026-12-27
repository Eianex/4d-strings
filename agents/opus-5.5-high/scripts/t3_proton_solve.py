# ruff: noqa: E501, E741
"""F = D = 0 with every allowed term up to a given degree on sets of T3 without proton decay (task t3-proton).

Solver of t3_small_solve.py (all products allowed by the exact rules whose invariant tensors do not vanish, cubic coefficients exact, the others of modulus one).  A set counts only if every pair stays in K at the point
and the rank equals the number of conditions; `dead` = conditions without any term up to that degree.
Run: python FILE LIST.json OUT.json DEGREE STARTS SECONDS_PER_SET [FIRST LAST]
"""

import json
import sys
import time
from pathlib import Path

import k_masses as km
from t2_vacuum import Model
from t3_small_solve import Solver

if __name__ == "__main__":
    m, t0, path = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time(), Path(sys.argv[2])
    s, out = Solver(m), json.loads(path.read_text()) if path.exists() else []
    rows = json.loads(Path(sys.argv[1]).read_text())
    a, b = (int(x) for x in sys.argv[6:8]) if len(sys.argv) > 7 else (0, len(rows))
    for n in range(a, b):
        r = rows[n]
        print(n, r["content"], "on", len(r["S"]), "sources", r["sources"], r.get("degrees"), round(time.time() - t0), "s", flush=True)
        for q in s.solve(r["S"], int(sys.argv[3]), int(sys.argv[4]), seconds=float(sys.argv[5])):
            out.append({"n": n, "S": sorted(r["S"]), "rules": r["rules"]} | {k: q[k] for k in ("on", "K", "content", "broken", "need", "rank", "dead", "residual", "smallest", "D", "v")} | {"z": [[float(x.real), float(x.imag)] for x in q["z"]]})
        path.write_text(json.dumps(out))
