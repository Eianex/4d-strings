# ruff: noqa: E501
"""First necessary test of the contents that pass the forces: with every neutral field on, which extra pairs have no product of at most 2, 3, 4 vevs, and are there cubic tops (task controlled-sets).
Any set of vevs has at least these pairs without mass, whatever F and D do.  Run: python FILE FORCES.json WORK_DIR OUT.json [MOST PAIRS]      (label files KEY.pkl are made in WORK_DIR)"""

import json
import os
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def one(labels):
    import controlled_sets_classes as cc
    from generic_count_lib import Model
    from generic_count_sets import Count

    ct = Count(Model(labels))
    tb = cc.Tables(ct, 4)
    s = cc.bits(range(len(ct.neu)))
    return {"neutral": len(ct.neu), "without mass, by most vevs": {k: cc.ceiling(tb, s, k) for k in (2, 3, 4)}, "tops by vevs": dict(Counter(z[3] for z in tb.top)), "H_u with a cubic top": len({z[2] for z in tb.top if not z[3]}), "hidden Weyl group": len(ct.weyl)}


def main(forces, work, out, most=20):
    d = json.load(open(forces))["contents"]
    todo = sorted((k for k, v in d.items() if v["miss at best m_S"] <= 0.5 and v["P"] <= int(most)), key=lambda k: d[k]["P"])
    res = json.load(open(out)) if os.path.exists(out) else {}
    for k in todo:
        if k in res:
            continue
        t0, f = time.time(), f"{work}/{k.replace(':', '_')}.pkl"
        if ":" in k or len(k) < 12:
            res[k] = {"skipped": "label program needs another definition"}
            continue
        if not os.path.exists(f):
            r = subprocess.run([sys.executable, HERE / "allorders_labels.py", k, f], capture_output=True, text=True, timeout=900)
            if r.returncode:
                res[k] = {"labels failed": r.stderr[-300:]}
                print(k, res[k], flush=True)
                continue
        r = subprocess.run([sys.executable, __file__, "one", f], capture_output=True, text=True, timeout=900)
        res[k] = json.loads(r.stdout.splitlines()[-1]) if not r.returncode else {"failed": r.stderr[-300:]}
        print(k, d[k]["P"], res[k], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    if sys.argv[1] == "one":
        print(json.dumps(one(sys.argv[2])))
    else:
        main(*sys.argv[1:])
