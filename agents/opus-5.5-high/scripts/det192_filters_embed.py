# ruff: noqa: E501
"""Rewrite colour, weak and F of the entries (2, 2, 10/3) of data/index_audit.json in the frame of this machine.

The audit stored root positions and F in coordinates that depend on the linear algebra library. An entry is kept when the six
half roots have the right products and F reproduces its stored content; F alone is searched again when only F moved; otherwise the
search of index_audit_scan is repeated in the same shift class and the first embedding with the stored content is taken.
Run: PYTHONPATH=<repo>/src:. python FILE OUT.jsonl [i ...]
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import index_audit_rank22 as r22
import index_audit_scan as sn
import index_audit_y as iy
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
WANT = np.zeros((6, 6), int)
WANT[:2, :2] = WANT[2:4, 2:4] = [[2, -1], [-1, 2]]
WANT[4, 4] = WANT[5, 5] = 2


def pairs(c):
    bar = iy.ly.bar
    out = {str(tuple(int(z) for z in t)): int(min(k, c.get(bar(t), 0)) if t != bar(t) else k)
           for t, k in c.items() if t >= bar(t) and t != (0, 0, 0, 0)}
    return {k: v for k, v in out.items() if v}


def good(x, f, want):
    try:
        c = x.content(x.y(f))
    except (AssertionError, KeyError):
        return False
    return iy.ly.families(iy.ly.net(c)) and pairs(c) == want


def rebuild(r):
    r22.classes = lambda d, t: {r["class"]: np.array(r["216 h"]) / 216}
    want = {k: v for k, v in r["pairs before breaking"].items() if v}
    row = {"type": r["lattice"], "class": r["class"], "levels": [2, 2], "colour": r["colour"], "weak": r["weak"]}
    x = iy.Hit("", row)
    t = x.roots[r["colour"] + r["weak"]]
    if (np.round(t @ t.T) == WANT).all():
        f = np.array(r["F (14 | 8)"])
        if good(x, f, want):
            return "stored", r["colour"], r["weak"], f.tolist()
        for f in x.fs():
            if good(x, f, want):
                return "F", r["colour"], r["weak"], f.tolist()
    s, roots = iy.Hit.memo[1][:2]
    q, n = r22.net(s, iy.Hit.lift.keys)
    ro = sn.Roots(roots)
    la = np.vstack([np.round(sn.gram(a, roots)).astype(np.int8) for a, _ in s.values()])
    for lv, col, w in sn.model(q, n, ro, Counter()):
        if lv != (2, 2) or 0 in sn.ties(la, col, w):
            continue
        row = {**row, "colour": [int(z) for z in col], "weak": [int(z) for z in w]}
        x = iy.Hit("", row)
        for f in x.fs():
            if good(x, f, want):
                return "searched", row["colour"], row["weak"], f.tolist()
    return "not found", None, None, None


if __name__ == "__main__":
    es = json.loads((DATA / "index_audit.json").read_text())["three families at (2, 2, 10/3)"]
    for i in [int(z) for z in sys.argv[2:]] or range(len(es)):
        t0 = time.time()
        how, c, w, f = rebuild(es[i])
        with open(sys.argv[1], "a") as o:
            o.write(json.dumps({"entry": i, "how": how, "colour": c, "weak": w, "F": f and np.round(f, 9).tolist()}) + "\n")
        print(i, es[i]["lattice"], es[i]["class"], how, round(time.time() - t0, 1), flush=True)
