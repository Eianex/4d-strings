# ruff: noqa: E501
"""m = least number of single masses to be chosen by hand for a content, any vacuum (task wide-2). Same test as wide_tests_bound.least
(task wide-tests, k <= 4 vevs, one loop, miss <= 0.5), stopped as soon as the answer is known to be 0, 1 or more than 1.
Contents are written as in wide2_index.cs: "l1,l2,2T,6Y:number ...". Results are kept in a JSON file.
Run: python FILE MEMO.json HITS.jsonl ...      prints the contents with m <= 1
"""

import json
import sys
import time
from pathlib import Path

import a2cubed_rank_tests as rt
import numpy as np
import wide_tests_bound as wb

GOAL = 0.5
CELLS = np.arange(5.5, 25, 1.0)


def parse(c):
    out = {}
    for x in c.split():
        k, n = x.split(":")
        out[tuple(int(v) for v in k.split(","))] = int(n)
    return out


def reach(pairs, chosen):
    """wb.miss <= GOAL for some cell of 1/alpha_st; the cells are tried from the usual ones outwards."""
    keep = np.arange
    try:
        for x0 in sorted(CELLS, key=lambda x: abs(x - 11)):
            np.arange = lambda *a, x=x0: np.array([x]) if a == (5.5, 25, 1.0) else keep(*a)
            if wb.miss(pairs, chosen, 4) <= GOAL:
                return True
    finally:
        np.arange = keep
    return False


def least(pairs):
    """0, 1, 2 (= two or more) or None (no masses fit)."""
    if not reach(pairs, tuple(pairs.values())):
        return None
    n = len(pairs)
    if not any(reach(pairs, tuple(int(i == j) for j in range(n))) for i in range(n)):
        return 2
    return 0 if reach(pairs, (0,) * n) else 1


class Memo:
    def __init__(self, path):
        self.path = Path(path)
        self.d = json.loads(self.path.read_text()) if self.path.exists() else {}

    def __call__(self, content):
        if content not in self.d:
            p = parse(content)
            unknown = [k for k in p if min(k[:3]) < 0]
            assert not unknown
            self.d[content] = least(p)
        return self.d[content]

    def save(self):
        self.path.write_text(json.dumps(self.d, indent=0) + "\n")


def main(memo, *files):
    f, t0, best = Memo(memo), time.time(), {}
    for name in files:
        for x in open(name, encoding="utf8"):
            r = json.loads(x)
            if r["P"] <= 25 and any(not k.startswith(("0,0,1,-3", "1,0,0,2", "1,0,0,-4", "0,0,0,6")) for k in r["content"].split()):
                best.setdefault(r["content"], [r["P"], 0])[1] += 1
    print(len(best), "contents", flush=True)
    for i, (c, _) in enumerate(sorted(best.items(), key=lambda t: t[1][0])):
        f(c)
        if i % 100 == 99:
            f.save()
            print(i + 1, f"{time.time() - t0:.0f} s", flush=True)
    f.save()
    for c, (p, n) in sorted(best.items(), key=lambda t: (t[1][0], t[0])):
        if f(c) in (0, 1):
            print(f(c), p, n, c)


if __name__ == "__main__":
    main(*sys.argv[1:])
