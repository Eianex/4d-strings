# ruff: noqa: E501
"""A stored set that is short of one pair with the right count of eaten pairs: search around it (parts of the set are kept, the rest drawn again as in zero_scan.search). Task old-checks.
Run: python FILE CACHE.jsonl SETS.jsonl OUT.jsonl SECONDS SEED KEY ...
"""

import json
import sys
import time

import numpy as np
import zero_scan as zs


def main(cache, sets, out, seconds, seed, *keys):
    old = {r["key"]: r for r in map(json.loads, open(sets, encoding="utf8"))}
    for c in zs.cache(cache, set(keys)):
        s, rng, t0, n, best = old[c.key], np.random.default_rng(int(seed)), time.time(), 0, None
        at = {x: i for i, x in enumerate(c.name)}
        h, hd, on = at[s["H_u"]], at[s["H_d"]], [at[x] for x in s["names"]]
        pool, weight, ls = [((9, 9), on)], {}, c.st(zs.L)
        while time.time() - t0 < float(seconds):
            base = pool[min(len(pool) - 1, int(rng.exponential(1.5)))][1]
            keep = rng.uniform(0.4, 0.97)
            d = hd if rng.random() < 0.7 else int(rng.choice(ls))
            n += 1
            a = zs.attempt(c, h, d, rng, weight.setdefault(d, {}), [i for i in base if rng.random() < keep])
            if a is None or not a[1] or not a[2]:
                continue
            p, new, _ = a
            pool = sorted([*pool, (p[:2], new)], key=lambda z: z[0])[:6]
            if best is None or p[:2] < best[0][:2]:
                real = zs.score(c.matrices(h, d), zs.ranks(c, h, d, new))
                if best is None or real[:2] < best[0][:2]:
                    best = real, d, new, n, round(time.time() - t0)
                if real[0] == 0:
                    break
        if best is None:
            print(c.key, "nothing", n, flush=True)
            continue
        p, d, new, k, sec = best
        r = {"key": c.key, "M": p[0], "P": p[1], "F": p[2], "massless": p[3], "ranks": p[4], "H_u": c.name[h], "H_d": c.name[d], "vevs": len(new), "found at": [k, sec], "draws": n, "names": [c.name[i] for i in new]}
        with open(out, "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(r, default=lambda z: z.item()) + "\n")
        print({k: v for k, v in r.items() if k != "names"}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
