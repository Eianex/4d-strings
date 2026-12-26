# ruff: noqa: E501
"""28:666: equations against directions for the subsets of the all-order R-symmetric sets of m8_rsets.py.

For a set S (W = 0 at any order) and every F equation that can be non-zero, the minimal supports of products of at most DEG vevs are listed. For a
subset T of S with D = 0 (Cartan), rank 15 and ties:
  active(T)  equations with some product inside T (the best subsets are checked again at any order by integer programmes);
  dead       equations with exactly one minimal product;
  room(T) = |T| - 15 - (positive hidden roots that join two fields of T: one complex D each) - (those that map T to itself);
  excess = active - room.
Excess <= 0 is necessary for a generic solution with all of T on. The walk over T is a search (steps: one field off or on), not complete.
Run: PYTHONPATH=<repo>/src:. python FILE RSETS.json OUT.json SECONDS_PER_SET MISS [first last]
"""

import itertools
import json
import sys
import time

import numpy as np
from m8_common import M8
from m8_exact_f import Search, Span
from m8_orders import Least

DEG = 6


def linked(m, s):
    """Positive hidden roots that join two fields of the same sector and right labels: [(mask of pairs)]."""
    f, st = m.f, m.g.states
    r = f.roots
    sm = np.vstack([f.halves, f.halves[0] + f.halves[1], f.halves[2] + f.halves[3]])
    pos = [a for a in r if a @ np.arange(1, 23) ** 1.3 > 0 and min(min(np.abs(a - b).max(), np.abs(a + b).max()) for b in sm) > 1e-5]
    out = []
    for a in pos:
        p = [1 << i | 1 << j for i, j in itertools.permutations(range(len(s)), 2) if f.k[st[s[i]][0]] == f.k[st[s[j]][0]]
             and any(np.abs(f.p[u] + a - f.p[v]).max() < 1e-5 and np.abs(f.pr[u] - f.pr[v]).max() < 1e-5 and (f.r[u] == f.r[v]).all()
                     for u in st[s[i]] for v in st[s[j]])]
        if p:
            out.append(p)
    return out


def study(m, base, s, seconds, miss, seed=0):
    rng, t0 = np.random.default_rng(seed), time.time()
    sp = Span(m.x[s])
    eqs = [i for i in base.n if i not in s and sp.has(m.w - m.x[i])[0]]
    pos = {i: k for k, i in enumerate(s)}
    inn = [pos.get(i) for i in base.n]
    sup = {}
    for i in eqs:
        v = [[inn[k] for k in range(len(base.n)) if a >> k & 1] for a in base.low[i]]
        sup[i] = [sum(1 << k for k in q) for q in v if None not in q]
    lk = linked(m, s)
    memo, best = {}, {}

    def look(mask):
        if mask not in memo:
            t = [s[i] for i in range(len(s)) if mask >> i & 1]
            y = base.flat(t)
            if len(y) != len(t) or 38 not in t or not {22, 24} & set(t):
                memo[mask] = None
            else:
                ms = base.missing(t)
                lost = sum(v for k, v in ms.items() if k != "mu")
                n = [sum(a & ~mask == 0 for a in v) for v in sup.values()]
                act, dead = sum(k > 0 for k in n), sum(k == 1 for k in n)
                room = len(t) - 15 - sum(any(q & ~mask == 0 for q in p) + all((q & mask) in (0, q) for q in p) for p in lk if any(q & mask for q in p))
                memo[mask] = None if lost > miss else (act - room, dead, lost, act, room, ms)
                if memo[mask]:
                    k = lost, dead
                    if k not in best or best[k][0][0] > act - room:
                        best[k] = memo[mask], t
        return memo[mask]
    top = (1 << len(s)) - 1
    t1 = time.time()
    first = look(top)
    while time.time() - t1 < seconds and first is not None:
        cur = top
        cost = lambda v: v[0] + v[1] + v[2]                                                                        # noqa: E731
        c = cost(first)
        for step in range(400):
            nx = cur ^ (1 << int(rng.integers(len(s))))
            if rng.random() < .3:
                nx ^= 1 << int(rng.integers(len(s)))
            v = look(nx)
            if v and (cost(v) <= c or rng.random() < np.exp((c - cost(v)) / (1.5 * (1 - step / 400) + .05))):
                cur, c = nx, cost(v)
            if time.time() - t1 > seconds:
                break
    for v, t in best.values():
        least = Least(m, t)
        v[5]["at any order"] = sum(bool(least.fields(m.w - m.x[i])) for i in eqs)
    return {"set": s, "equations": eqs, "supports": {i: len(v) for i, v in sup.items()}, "whole": first and first[:5],
            "looked": len(memo), "best": [{"lost": k[0], "single terms": k[1], "excess": v[0], "active": v[3], "room": v[4], "massless": v[5], "vevs": t} for k, (v, t) in sorted(best.items())],
            "s": round(time.time() - t0)}


if __name__ == "__main__":
    m = M8()
    base = Search(m, m.neutral(m.kept[0]), 1e9, 99, deg=DEG)
    sets = sorted(json.load(open(sys.argv[1])), key=lambda s: -len(s))
    a, b = (int(v) for v in (sys.argv[5:7] or (0, len(sets))))
    with open(sys.argv[2], "a") as h:
        for s in sets[a:b]:
            r = study(m, base, s, float(sys.argv[3]), int(sys.argv[4]))
            h.write(json.dumps(r) + "\n")
            h.flush()
            print(len(s), "vevs", len(r["equations"]), "eq", r["supports"], "whole", r["whole"], "looked", r["looked"], r["s"], "s")
            for z in r["best"]:
                print("    lost", z["lost"], "single terms", z["single terms"], "excess", z["excess"], "active", z["active"], "room", z["room"], "vevs", len(z["vevs"]), z["massless"], flush=True)
