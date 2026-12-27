# ruff: noqa: E501
r"""All the contents that pass the forces: R classes, then the most extra pairs that can weigh with F under control (task controlled-sets, part 2).

For each content: controlled_sets_classes.py, then for each class the programme of controlled_sets_support.py with the products of W to degree 5 (a bound: more products only take pairs away),
"flat" and "balanced".  If every pair fits, or all but SHORT, the products to degree TOP are added.
Run: python FILE CEILING.json WORK_DIR OUT.jsonl K T TOP MOST_PAIRS SHORT [SECONDS PER PROGRAMME]     resumes from OUT
"""

import json
import os
import pickle
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def one(labels, classes, key, out, k, t, top, short, seconds, lows="0,4", only=None):
    import controlled_sets_support as cs

    with open(classes, "rb") as h:
        recs = pickle.load(h)
    s = cs.Search(labels, int(k))
    s.strict = False
    nm = [s.c.name[j] for j in s.ct.neu]
    for i, rec in enumerate(recs):
        if only and str(i) not in only.split(","):
            continue
        t0 = time.time()
        s.setup(rec)
        want = sum(max(a - e - (q == "L"), 0) for q, (a, _, e, _) in s.mass.items())
        for low in map(int, lows.split(",")):
            o = {"key": key, "class": i, "fields": len(rec["on"]), "excess": rec["excess"], "tops": rec["tops"], "mu": rec["mu"], "low": low, "K": int(k), "T": float(t), "wanted": want}
            r = s.solve(low, float(t), slack=99, seconds=float(seconds))
            if r is None:
                o["result"] = "no set at all" if s.status == 2 else "time"
            else:
                n = sum(map(len, r[2].values()))
                o |= {"result": "ok", "pairs, W to degree 5": n, "bound": int(-r[3][1] / 4.6 + 0.02), "vevs of the masses": r[2]}
                if n >= want - int(short):
                    e = dict(s.eq)
                    st, q, rounds = s.lazy(low, int(top), float(t), 6 * float(seconds), slack=99)
                    s.eq = e
                    o |= {"with all products to degree": int(top), "lazy": st, "rounds": rounds}
                    if q:
                        o |= {"pairs": sum(map(len, q[2].values())), "bound of it": int(-q[3][1] / 4.6 + 0.02), "vevs": q[2], "on": [nm[z] for z in q[0]], "size": [float(x) for x, z in zip(q[1], rec["on"], strict=True) if z in set(q[0])],
                              "F terms": {s.c.name[j]: [z[0] for z in v] for j, v in q[4].items()}, "U(1) left": s.ct.leftover(q[0])}
            o["seconds"] = round(time.time() - t0)
            with open(out, "a") as h:
                h.write(json.dumps(o) + "\n")
            print("  ", {z: v for z, v in o.items() if z in ("class", "fields", "excess", "low", "wanted", "result", "pairs, W to degree 5", "bound", "pairs", "bound of it", "lazy", "seconds", "U(1) left", "vevs")}, flush=True)


def main(ceiling, work, out, k, t, top, most, short, seconds=30):
    forces = json.load(open(f"{work}/forces.json"))["contents"]
    done = set()
    if os.path.exists(out + ".done"):
        done = set(open(out + ".done").read().split())
    c = json.load(open(ceiling))
    keys = [q for q, v in c.items() if "tops by vevs" in v and v["tops by vevs"] and forces[q]["P"] <= int(most) and not v["without mass, by most vevs"][str(min(int(k), 4))]]
    for q in sorted(keys, key=lambda q: forces[q]["P"]):
        if q in done:
            continue
        t0 = time.time()
        f = f"{work}/{q}_classes{k}.pkl"
        print(q, forces[q]["P"], forces[q]["pairs"], flush=True)
        if not os.path.exists(f):
            r = subprocess.run([sys.executable, HERE / "controlled_sets_classes.py", f"{work}/{q}.pkl", f, k], capture_output=True, text=True)
            print("  ", (r.stdout.splitlines() or [r.stderr[-300:]])[-1], flush=True)
        if os.path.exists(f):
            r = subprocess.run([sys.executable, __file__, "one", f"{work}/{q}.pkl", f, q, out, k, t, top, short, str(seconds)])
        with open(out + ".done", "a") as h:
            h.write(q + "\n")
        print("  ", f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "one":
        one(*sys.argv[2:])
    else:
        main(*sys.argv[1:])
