# ruff: noqa: E501, E731, E741, B007, B905
"""core-review1: verdict of the general zero rule of the repository (generic_count_zeros.Rule, not of core_fair1.py) on the mass and Yukawa products of my own list, to K values.
Run: LABELS=... WORK=... FPKL=f.pkl CACHE=zc.json python core_review1_rule.py K [SECONDS]  |  neutral K [SECONDS]      -> ../data/core_review1.json"""
import itertools
import json
import os
import pickle
import sys
import time
import warnings
from collections import Counter

import core_review1 as c1
import core_review1_terms as ct
import numpy as np

warnings.filterwarnings("ignore")


def main(K, secs=50):
    from generic_count_zeros import Rule
    t0, out = time.time(), c1.HERE / "core_review1.json"
    d = json.loads(out.read_text()) if out.exists() else {"rule": {}}
    r = Rule(os.environ.get("FPKL", "/tmp/m1-joint/f.pkl"), os.environ.get("CACHE", "/tmp/m1-joint/zc.json"))
    f0 = r.symmetric
    r.symmetric = lambda ids, _=0: f0(ids, .5)
    todo = sorted((k, b, f, p) for (b, k), v in pickle.loads((ct.WORK / "list.pkl").read_bytes()).items() if k <= int(K) for f, p in v)
    tab = {tuple(sorted(t)): x for t, x, _ in c1.TERMS if abs(x) > 1e-6}
    for k, b, f, p in todo:
        key = f"{b} {' '.join(ct.NAME[j] for j in f)} | {' '.join(ct.NAME[ct.ON[i]] for i in p)}"
        if key in d["rule"]:
            continue
        if time.time() - t0 > float(secs):
            break
        rest = [ct.ON_RAW[i] for i in p]
        goal = -c1.Q[rest].sum(0) if rest else np.zeros(22, int)
        steps = [[ct.STATE[(*(ct.W[j] - x * ct.SM[0] - y * ct.SM[1] - z * ct.SM[2]).tolist(), *(-ct.RB[j]).tolist())] for x in range(3) for y in range(3) for z in range(3)] for j in f]
        pick = [w for w in itertools.product(*[[s[0] for s in x if len(s) == 1] for x in steps]) if (c1.Q[list(w)].sum(0) == goal).all()]
        if len(f) + k <= 4:
            v = "computed, not zero" if any(tuple(sorted([*w, *rest])) in tab for w in pick) else "computed, zero"
        else:
            v = r([tuple(c1.Q[i].tolist()) for i in [*pick[0], *rest]]) if pick else "none"
        d["rule"][key] = v
    out.write_text(json.dumps(d, indent=0) + "\n")
    print(len(d["rule"]), "of", len(todo), Counter(d["rule"].values()), round(time.time() - t0), "s")
    print({b: dict(Counter(v for q, v in d["rule"].items() if q.split()[0] == b)) for b in ct.BLOCK})


def neutral(K=8, secs=45):
    """the same rule on the neutral products of five to K fields that enter the equations F = 0 of the point (WORK/four.pkl)"""
    from generic_count_zeros import Rule
    t0, out = time.time(), c1.HERE / "core_review1.json"
    d = json.loads(out.read_text())
    done = d.setdefault("neutral", {})
    r = Rule(os.environ.get("FPKL", "/tmp/m1-joint/f.pkl"), os.environ.get("CACHE", "/tmp/m1-joint/zc.json"))
    f0 = r.symmetric
    r.symmetric = lambda ids, _=0: f0(ids, .5)
    todo = set()
    for j, z in pickle.loads((ct.WORK / "four.pkl").read_bytes()).items():
        for k, _, e in z:
            if 4 < k <= int(K):
                todo.add((k, tuple(sorted([j, *(ct.ON[i] for i in np.repeat(np.arange(len(ct.ON)), e.astype(int)))]))))
    for _, f in sorted(todo):
        key = " ".join(ct.NAME[j] for j in f)
        if key in done:
            continue
        if time.time() - t0 > float(secs):
            break
        done[key] = r([tuple(ct.W[j].tolist()) for j in f])
    out.write_text(json.dumps(d, indent=0) + "\n")
    print("neutral products", len(done), "of", len(todo), sorted(Counter((len(q.split()), v) for q, v in done.items()).items()), round(time.time() - t0), "s")


if __name__ == "__main__":
    neutral(*sys.argv[2:]) if sys.argv[1] == "neutral" else main(*sys.argv[1:])
