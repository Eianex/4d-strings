# ruff: noqa: E501, E741
r"""Third turn (1/3, 1/3, 1/3) at the point E6: from which sector do the three quark doublets come?  (task turn-theorem, step 3)

Reads the stored list of nosusy_e6_list.py (strings with SU(3) x SU(2) x U(1) on N(E6^4) minus an A2), drops tachyons and counts for every colour and weak factor with net three Q the net number of each power k of the turn.
Run: python FILE LIST.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_z3_class import algebra


def split(p, K, c, w):
    a, b = np.round(p @ c.T).astype(int), np.round(p @ w[0]).astype(int)
    s = ((a == (1, 0)).all(1) & (b == 1)).astype(int) - ((a == (0, 1)).all(1) & (b == 1)).astype(int)
    return tuple(int(s[K[:, 0] == k].sum()) for k in range(3))


if __name__ == "__main__":
    L = Left("E6E6E6A2A2")
    c, pat, best, net, out = Counter(), Counter(), Counter(), Counter(), []
    for V in json.load(open(sys.argv[1]))["sm"]:
        if states(L, V, ("tachyon",))["tachyon"]:
            c["tachyon"] += 1
            continue
        s = states(L, V, ("gauge", "fermion"))
        al = algebra(s["gauge"])
        K, p, _ = s["fermion"]
        kinds = set()
        for n, col in al:
            for m, wk in al:
                if n == "A2" and m == "A1":
                    x = split(p, K, col, wk)
                    x = tuple(y * (1 if sum(x) >= 0 else -1) for y in x)
                    net[sum(x)] += 1
                    if sum(x) == 3:
                        pat[x] += 1
                        u, t = x[0], x[1] + x[2]
                        kinds.add("untwisted" if (u, t) == (3, 0) and not x[1] else "twisted" if u == 0 else "mixed")
        c["strings"] += 1
        if kinds:
            c["with net three Q"] += 1
            best["+".join(sorted(kinds))] += 1
    r = {"count": dict(c), "net Q of every pair": sorted(net.items()), "pairs by power of the turn (0, 1, 2)": sorted(((list(k), v) for k, v in pat.items()), key=lambda z: -z[1]), "strings by kind": dict(best)}
    print(json.dumps(r))
    json.dump(r, open(sys.argv[2], "w"))
