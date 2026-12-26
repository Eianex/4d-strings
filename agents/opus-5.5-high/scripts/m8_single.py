# ruff: noqa: E501
"""28:666 with the triality: complete tree for "no F equation has exactly one product" when W is cut at degree DEG.

As fields go off the products of an equation only disappear, so an equation with one minimal product stays so until a field of that product
is off: branching on those fields is complete. Leaves are the largest sets with D = 0 (Cartan), rank 15, the ties and no single-term equation
among the 54 neutral singlets. No leaf: the cut superpotential has no vacuum with only the Standard Model group, whatever its coefficients.
Run: PYTHONPATH=<repo>/src:. python FILE DEG SECONDS OUT.json
"""

import json
import sys
import time
from collections import Counter

from m8_common import M8
from m8_exact_f import Search


def run(m, n, deg, seconds):
    b = Search(m, n, 1e9, 99, deg=deg - 1)
    bit = {i: 1 << k for k, i in enumerate(n)}
    t0, st, seen, out = time.time(), Counter(), set(), {}

    def go(s, keep):
        st["nodes"] += 1
        if time.time() - t0 > seconds:
            st["out of time"] = 1
            return
        s = b.flat(s)
        if not s or not keep <= set(s) or 38 not in s or not {22, 24} & set(s):
            st["cut"] += 1
            return
        k = tuple(s), keep
        if k in seen:
            return
        seen.add(k)
        mask = sum(bit[i] for i in s)
        one = [v[0] for v in ([a for a in q if a & ~mask == 0] for q in b.low.values()) if len(v) == 1]
        if not one:
            out[tuple(s)] = b.missing(s)
            return
        opt = min(([i for i in s if a & bit[i] and i not in keep] for a in one), key=len)
        done = set(keep)
        for i in opt:
            go([j for j in s if j != i], frozenset(done))
            done.add(i)
    go(n, frozenset())
    mx = [k for k in out if not any(set(k) < set(q) for q in out)]
    print("degree of W", deg, dict(st), "leaves", len(out), "maximal", len(mx), round(time.time() - t0), "s", flush=True)
    r = sorted(({"vevs": k, "massless": out[k]} for k in mx), key=lambda r: sum(v for a, v in r["massless"].items() if a != "mu"))
    for z in r[:6]:
        print("   ", len(z["vevs"]), z["massless"], [i for i in n if i not in z["vevs"]], flush=True)
    return r


if __name__ == "__main__":
    m = M8()
    r = run(m, m.neutral(m.kept[0]), int(sys.argv[1]), float(sys.argv[2]))
    json.dump(r, open(sys.argv[3], "w"))
