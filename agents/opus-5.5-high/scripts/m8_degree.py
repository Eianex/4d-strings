# ruff: noqa: E501
"""28:666 with the triality: how far F = 0 can go when W is cut at a degree, by selection rules only.

For W up to degree DEG (F products of at most DEG - 1 vevs) a set T of vevs is "not obstructed" when D = 0 (Cartan), rank 15 and the ties
hold and no F equation of the 54 neutral singlets has exactly one minimal product. Walk over T (a search). For the sets found:
  out = equations of fields that are off, with some product;  inn = independent invariants among the products of W inside T;
  excess = out + inn - room (room as in m8_count.py). Excess <= 0 is necessary for a generic solution.
Run: PYTHONPATH=<repo>/src:. python FILE DEG SECONDS OUT.jsonl [SEED]
"""

import itertools
import json
import sys
import time
from collections import defaultdict

import numpy as np
from m8_common import M8
from m8_count import linked
from m8_exact_f import Search


def terms(m, n, deg):
    """Products of W of degree <= deg on the fields n, as exponent vectors."""
    x, out = m.x, set()
    half = {}
    for k in range(deg - deg // 2 + 1):
        c = list(itertools.combinations_with_replacement(range(len(n)), k))
        s = np.array([x[[n[i] for i in z]].sum(0) for z in c]) if k else np.zeros((1, 17), int)
        half[k] = c, s
    for d in range(2, deg + 1):
        h = defaultdict(list)
        for z, v in zip(*half[d // 2], strict=True):
            h[v[0] % 3, *v[1:].tolist()].append(z)
        c, s = half[d - d // 2]
        for z, v in zip(c, (m.w - s).tolist(), strict=True):
            for y in h.get((v[0] % 3, *v[1:]), ()):
                out.add(tuple(sorted((*z, *y))))
    e = np.zeros((len(out), len(n)), int)
    for r, z in zip(e, sorted(out), strict=True):
        np.add.at(r, list(z), 1)
    return e


def main(deg, seconds, path, seed):
    m = M8()
    n = m.neutral(m.kept[0])
    base = Search(m, n, 1e9, 99, deg=deg - 1)
    e = terms(m, n, min(deg, 6))
    d = e.sum(1)
    print("W up to degree", deg, "| terms by degree", {int(k): int((d == k).sum()) for k in np.unique(d)}, "| equations with products", sum(bool(v) for v in base.low.values()), flush=True)
    esup = [sum(1 << int(i) for i in np.flatnonzero(r)) for r in e]
    lk, sup = linked(m, n), base.low
    rng, memo, best, t0 = np.random.default_rng(seed), {}, {}, time.time()

    def look(mask):
        if mask in memo:
            return memo[mask]
        memo[mask] = None
        t = [n[i] for i in range(len(n)) if mask >> i & 1]
        y = base.flat(t)
        if len(y) != len(t) or 38 not in t or not {22, 24} & set(t):
            return None
        c = {i: sum(a & ~mask == 0 for a in v) for i, v in sup.items()}
        dead = [i for i, k in c.items() if k == 1]
        out = sum(k > 0 for i, k in c.items() if i not in t)
        inn = [r for r, q in zip(e, esup, strict=True) if q & ~mask == 0]
        inn = int(np.linalg.matrix_rank(np.array(inn))) if inn else 0
        room = len(t) - 15 - sum(any(q & ~mask == 0 for q in p) + all((q & mask) in (0, q) for q in p) for p in lk if any(q & mask for q in p))
        memo[mask] = out + inn - room, len(dead), out, inn, room
        if not dead:
            ms = base.missing(t)
            k = sum(v for a, v in ms.items() if a != "mu")
            if k not in best or best[k][0][0] > memo[mask][0]:
                best[k] = memo[mask], t, ms
        return memo[mask]
    top = (1 << len(n)) - 1
    while time.time() - t0 < seconds:
        cur = top
        v = look(top)
        c = v[0] + 3 * v[1]
        for step in range(600):
            nx = cur ^ (1 << int(rng.integers(len(n))))
            if rng.random() < .4:
                nx ^= 1 << int(rng.integers(len(n)))
            v = look(nx)
            if v and (v[0] + 3 * v[1] <= c or rng.random() < np.exp((c - v[0] - 3 * v[1]) / (2.5 * (1 - step / 600) + .05))):
                cur, c = nx, v[0] + 3 * v[1]
            if time.time() - t0 > seconds:
                break
    good = [v for v in memo.values() if v]
    print("sets looked at", len(memo), "with D = 0", len(good), "| fewest single-term equations", min(v[1] for v in good), flush=True)
    for k, (v, t, ms) in sorted(best.items()):
        print("  not obstructed: lost", k, "excess", v[0], "out", v[2], "inn", v[3], "room", v[4], "vevs", len(t), ms, flush=True)
        with open(path, "a") as h:
            h.write(json.dumps({"degree": deg, "lost": k, "excess": v[0], "out": v[2], "inn": v[3], "room": v[4], "massless": ms, "vevs": t}) + "\n")


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), float(a[2]), a[3], int(a[4]) if len(a) > 4 else 0)
