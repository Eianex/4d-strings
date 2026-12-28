# ruff: noqa: E501, E741
r"""Join the rows of origin16_census under renaming of the lines and of the point called zero (task origin-16): one representative per model, with its size and gauge group.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CENSUS.json OUT.json
"""

import json
import sys
from collections import Counter

import numpy as np
import wminus_flags as W

MOVES = [((1, 1, 0), (0, 1, 0), (0, 0, 1)), ((1, 0, 0), (0, 1, 1), (0, 0, 1)), ((1, 0, 0), (0, -1, 0), (0, 0, 1)), ((1, 0, 0), (0, 0, 1), (0, 1, 0))]


def canon1(x):
    c = sorted(map(tuple, (np.array(x) % 3).T.tolist()))
    return tuple(tuple(int(q[k]) for q in c) for k in range(3))


def classes(o, keep):
    trip = [t[:3] for t in o["triples"]]
    act = [{t: W.canon(o, *(np.array(m) @ W.ALL[list(t)]))[0] for t in trip} for m in MOVES]
    row = {(canon1(e["v,a,b"]), tuple(e["second"])): tuple(e["row"]) for e in keep}
    left, out = set(row), []
    while left:
        x = left.pop()
        fr, size, best = [x], 1, x
        while fr:
            f, t = fr.pop()
            for m, a in zip(MOVES, act, strict=True):
                y = (canon1(np.array(m) @ np.array(f)), a[t])
                assert row[y] == row[x], "the row must not change under renaming"
                if y in left:
                    left.discard(y)
                    fr.append(y)
                    size += 1
                    best = min(best, y)
        out.append({"v,a,b": best[0], "second": best[1], "size": size, "row": row[x]})
    return sorted(out, key=lambda e: (e["row"], e["v,a,b"], e["second"]))


if __name__ == "__main__":
    out = classes(W.orbits(), json.load(open(sys.argv[1])))
    print("different models", len(out))
    for r, c in sorted(Counter(tuple(e["row"]) for e in out).items()):
        print(r[:3], r[3:5], r[5:7], r[7], ":", c)
    json.dump(out, open(sys.argv[2], "w"))
