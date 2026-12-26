# ruff: noqa: E501
"""LABELS file of allorders_labels.py for 0D0A9B9832EE with the names of data/real_w_second_labels.json (task m2-redo): the order of a few multiplets changes from run to run.

Run in agents/opus-5.5-high: python scripts/FILE IN.pkl OUT.pkl
"""

import json
import pickle
import sys


def main(src, out):
    with open(src, "rb") as h:
        d = pickle.load(h)
    rows = json.load(open("data/real_w_second_labels.json"))["labels"]
    want = {}
    for z in rows:
        i, a = map(int, z["name"].split("."))
        want.setdefault(i, {})[a] = tuple(z["charges"])
    have = [tuple(tuple(int(x) for x in q) for q in m["high"]) for m in d["mult"]]
    used, perm = set(), []
    for i in range(len(have)):
        w = tuple(want[i][a] for a in range(len(want[i])))
        # multiplets with equal charges (the three singlets of zero weight) keep their order
        j = next(j for j, x in enumerate(have) if x == w and j not in used)
        used.add(j)
        perm.append(j)
    start, n = [], 0
    for m in d["mult"]:
        start.append(n)
        n += len(m["high"])
    comp = [start[j] + h for j in perm for h in range(len(have[j]))]
    print("multiplets moved", {i: j for i, j in enumerate(perm) if i != j}, "entries", {k: (len(v) if hasattr(v, "__len__") else v) for k, v in d.items() if k != "mult"})
    d["mult"] = [d["mult"][j] for j in perm]
    for c in d["chars"]:
        for k, v in c.items():
            if isinstance(v, list) and len(v) == n:
                c[k] = [v[j] for j in comp]
    with open(out, "wb") as h:
        pickle.dump(d, h)


if __name__ == "__main__":
    main(*sys.argv[1:])
