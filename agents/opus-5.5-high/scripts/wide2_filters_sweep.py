# ruff: noqa: E501
"""Runs wide2_filters_joint.py once for every class of characters and every cubic top of a model, one process at a time (task wide2-filters).

First everything together (MNFUDLm); only if that is infeasible, smaller sets of conditions, to say which one fails. If a process stops at its memory limit, the same with smaller orders (printed).
Classes: characters with the same number of invariant fields and the same bounds in the ceiling file, which lists them in the order of wide2_filters_joint.py.
Run: python wide2_filters_sweep.py TREE CEILING.jsonl OUT.jsonl K KE KY DEG SECONDS KEYS LOG      (what LOG already has is not repeated)
"""

import json
import subprocess
import sys
from pathlib import Path

LESS = ("MNF", "MNFm", "MNFUDL", "MNFU", "MNFD", "MNFL")


def main(tree, ceiling, out, k, ke, ky, deg, seconds, keys, log):
    rows = {}
    for x in Path(ceiling).read_text(encoding="utf8").splitlines():
        d = json.loads(x)
        if d["K"] == 6:
            rows.setdefault(d["key"], {})[json.dumps(d["chi"])] = d
    run = str(Path(__file__).with_name("wide2_filters_run.py"))
    p = Path(out)
    old = Path(log).read_text(encoding="utf8") if Path(log).exists() else ""
    for key in keys.split(","):
        seen = {}
        for no, d in enumerate(rows[key].values()):
            seen.setdefault(json.dumps([d[z] for z in ("symmetry", "invariant", "pairs", "rank up, down, lepton; generic Higgs", "the same up to order", "tops")]), [no, 0, d])[1] += 1
        for no, many, d in seen.values():
            for top in range(len(d["tops"])):
                if f"{key} character {no} x {many} fields {d['invariant']} top {top} " in old:
                    continue
                res, e, orders = {}, {}, [k, ke, ky, deg]
                for less in ((k, ke, ky, deg), (k, ke, "4", "5"), ("5", "5", "4", "5"), ("4", "4", "3", "4")):  # smaller orders only if the process went over its memory limit
                    orders = list(less)
                    for what in ("MNFUDLm", *LESS):
                        n = len(p.read_text(encoding="utf8").splitlines()) if p.exists() else 0
                        q = subprocess.run([sys.executable, run, "run", tree, "wide2_filters_joint", out, key, f"i{no}", *less, seconds, what, str(top)], stdin=subprocess.DEVNULL, capture_output=True, text=True, check=False)
                        x = p.read_text(encoding="utf8").splitlines() if p.exists() else []
                        e = json.loads(x[-1]) if len(x) > n else {"status": "memory" if "STOP" in q.stdout else q.stderr[-300:]}
                        res[what] = e["status"]
                        if e["status"] == "memory" or (what == "MNFUDLm" and e["status"] != "infeasible"):
                            break
                    if "memory" not in res.values():
                        break
                    res = {}
                print(key, "character", no, "x", many, "fields", d["invariant"], "top", top, "K, KE, KY, DEG", orders, res, e.get("peak MB"), "MB", e.get("seconds"), "s", file=open(log, "a", encoding="utf8", newline="\n"), flush=True)  # noqa: SIM115


if __name__ == "__main__":
    main(*sys.argv[1:])
