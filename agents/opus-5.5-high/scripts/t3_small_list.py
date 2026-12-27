# ruff: noqa: E501
"""The protected sets of T3 where every pair massless in W can get a mass from K, ordered by light content and by the degrees at which their F conditions start (task t3-small).

For each set of the lists of t3_point_index.py and t3_point_scan.py with that property (test of k_masses_scan.py): sources by lowest degree of an allowed term (exact integer rules, Model.first),
number of conditions, classes.  A set whose sources all start at degree 3 needs no unknown coefficient.
Run: python FILE OUT.json LIST.json ...
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import k_masses as km
from t2_vacuum import Model
from t3_point_exact import WEIGHT


def in_k(m, s):
    """(every pair in K, content) of the set s."""
    p = km.table_model(m, s).pairs()
    return all(r["massless in W"] == r["mass from K"] for r in p.values()), {k: r["massless in W"] for k, r in p.items()}


if __name__ == "__main__":
    m, t0, seen, out = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time(), set(), []
    for p in sys.argv[2:]:
        for r in json.loads(Path(p).read_text()):
            n, s = (r["N"], r["S"]) if isinstance(r, dict) else (r[0], r[3])
            if tuple(s) in seen:
                continue
            seen.add(tuple(s))
            ok, c = in_k(m, s)
            if ok:
                out.append({"N or kernel": n, "list": Path(p).name, "content": c, "S": s, "weight": sum(WEIGHT.get(k, 9) * v for k, v in c.items())})
    print(len(seen), "sets,", len(out), "with every pair in K", round(time.time() - t0), "s", flush=True)
    for r in out:
        w, xs = m.generates_w(r["S"])
        assert not w
        d = {x: (m.first(r["S"], x, limit=5) or ("none",))[0] for x in xs}
        r["sources"], r["degrees"] = len(xs), dict(sorted(Counter(map(str, d.values())).items()))
        r["degree"] = {str(x): v for x, v in d.items()}
        Path(sys.argv[1]).write_text(json.dumps(out))
    out.sort(key=lambda r: (r["weight"], r["sources"]))
    for r in out:
        print(r["content"], r["N or kernel"], r["list"], len(r["S"]), "sources", r["sources"], r["degrees"], flush=True)
    Path(sys.argv[1]).write_text(json.dumps(out))
