# ruff: noqa: E501
"""Search of zero_scan.py started from sets that already hold the hard part, found with the exact cuts of mu_nogo_cuts3.py (mu-nogo, third part).

The hard part is the up matrix of rank 3 with H_u protected. Its products are kept on; zero_scan then builds the other matrices around them.
Never a proof of absence. A set that comes out complete is counted again with whole-number products.
Run: python FILE CACHE.jsonl OUT.jsonl KEY SECONDS [SEED] [EVEN.json|-] [H_u|-] [hard,matrices]      EVEN: only these components may be on
"""

import json
import sys
import time

import mu_nogo_cuts3 as mc
import numpy as np
import zero_scan as zs


def starts(c, h, hd, seed, even, seconds, hard=("up",)):
    """Vevs of the products of a protected set in which the hard matrices are complete, or None."""
    m = mc.Master(c, h, hd, even, [t for t in c.matrices(h, hd) if t not in hard], True, seed)
    m.cuts, t0 = [], time.time()
    y = m.rng.normal(size=m.x.shape[1]) * 0.02
    base = m.milp
    m.milp = lambda cost, fix, s, gap=0.0: base(np.r_[y, cost[len(y) :]] if not fix else cost, fix, s, 0.9 if not fix else gap)
    while time.time() - t0 < seconds:
        a, s, used = m.solve(40)
        if s is None:
            return a
        new, _ = m.look(s, set(used))
        if not new:
            fs = [m.on[i] for i in s]
            keep = set()
            for k in used:
                p = c.product(m.ids[k], fs, np.exp(m.rng.normal(size=len(fs))), 5)
                keep |= set(p or {})
            return sorted(keep), fs
    return "time"


def run(c, seconds, seed=0, even=None, hu="-", hard=("up",)):
    if even is not None:
        c.vev = [i for i in c.vev if c.name[i] in even]
        c.static = {}
        rel = [[c.div[a] if a == b else 0 for b in range(-c.qi.shape[1], len(c.div))] for a in range(len(c.div))]
        c.base = zs.ps.echelon([[*map(int, c.qi[i]), *map(int, c.co[i])] for i in c.vev] + rel)
    rng, t0 = np.random.default_rng(seed), time.time()
    hs = [c.name.index(hu)] if hu != "-" else sorted(h for h, k in c.top.items() if k == 1)
    ls, best, n, notes = c.st(zs.L), None, 0, {}
    while time.time() - t0 < seconds:
        h, hd = int(rng.choice(hs)), int(rng.choice(ls))
        s = starts(c, h, hd, int(rng.integers(1 << 30)), even, 100, hard)
        if isinstance(s, str):
            notes[c.name[h] + " " + s] = notes.get(c.name[h] + " " + s, 0) + 1
            if s == "impossible":
                hs = [x for x in hs if x != h]
                if not hs:
                    break
            continue
        core, pool, t1 = s[0], [], time.time()
        while time.time() - t1 < min(60, seconds / 6):
            if pool and rng.random() < 0.7:
                _, d, on = pool[min(len(pool) - 1, int(rng.exponential(1.2)))]
                r = 0.3 + 0.65 * rng.random()
                start = list(dict.fromkeys([*core, *(i for i in on if rng.random() < r)]))
            else:
                d, start = int(rng.choice(ls)), core
            n += 1
            a = zs.attempt(c, h, d, rng, {}, start)
            if a is None or not a[1] or not a[2]:
                k = "start" if a is None else "D = 0" if not a[1] else "a U(1) stays"
                notes[k] = notes.get(k, 0) + 1
                continue
            z, on, _ = a
            pool = sorted([*pool, (z, d, on)], key=lambda x: x[0][:2])[:6]
            if best is None or z[:2] < best[0][:2]:
                real = zs.score(c.matrices(h, d), zs.ranks(c, h, d, on))
                if best is None or real[:2] < best[0][:2]:
                    best = real, h, d, on, n
                    print("  ", c.name[h], c.name[d], len(on), real, round(time.time() - t0), "s", flush=True)
                if real[0] == 0:
                    break
        if best and best[0][0] == 0:
            break
    r = {"key": c.key, "list": c.list, "seed": seed, "draws": n, "seconds": round(time.time() - t0), "notes": notes}
    if best:
        s, h, hd, on, at = best
        r |= {"M": s[0], "P": s[1], "F": s[2], "massless": s[3], "ranks": s[4], "H_u": c.name[h], "H_d": c.name[hd], "vevs": len(on), "found at": at, "names": [c.name[i] for i in on]}
    return r


def main(cache, out, key, seconds, seed="0", even="-", hu="-", hard="up"):
    c = next(zs.cache(cache, {key}))
    r = run(c, float(seconds), int(seed), None if even == "-" else set(json.load(open(even, encoding="utf8"))), hu, hard.split(","))
    with open(out, "a", encoding="utf8") as f:
        f.write(json.dumps(r | {"even": even}, default=lambda z: z.item()) + "\n")
    print({k: v for k, v in r.items() if k != "names"}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
