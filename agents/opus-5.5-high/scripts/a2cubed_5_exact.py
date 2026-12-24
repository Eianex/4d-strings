"""Does any set of vevs of content 5 have a protected top H_u and given fermion masses? Exact cuts (a2cubed-5).

Variables: covectors y (one, or one for each L with multi=1), a 0-1 variable s_v for each neutral component (s_v = 1
needs y.q_v >= 0 for all y) and the matchings of a2cubed_5_cone.py. D = 0 enters by cuts that hold for all sets:
  "one of T": if S is not flat, T is the complement of a largest non-flat set that contains S;
  the same T for "the vevs that can be on at the flat points of S have rank 8".
real=K: each entry used also needs a real term with at most K vevs (cuts, no longer exact for "no").
Status 2 = no set at all, up to DELTA (covector margin, |y_i| <= 1) and rounding. Otherwise a set for all of it.
Run: python FILE FIELDS H=id.comp need=.. [multi=1] [delta=] [seconds=] [rounds=] [seed=] [push=1] [real=K] [single=1] [out=FILE]
"""

import json
import sys
import time

import a2cubed_5_best as best
import a2cubed_5_cone as cone
import a2cubed_5_hit as hit
import a2cubed_5_lib as lib
import numpy as np


def real(d, base, on, top):
    """A term of `base` with at most `top` vevs of `on` that obeys all rules."""
    if not d.lp(base, on)[0]:
        return False
    m = d.term(base, on, top, seconds=10)
    return m not in (None, "time") and (len(base) > 2 or d.real(base, m))


def main(fields, *args):
    o = dict(a.split("=", 1) for a in args)
    d = lib.Data(fields)
    h = d.at[tuple(map(int, o["H"].split(".")))]
    rng = np.random.default_rng(int(o.get("seed", 0)))
    p, ys = cone.build(d, h, o["need"].split(","), float(o.get("delta", 0.01)), rng, "multi" in o)
    for c in ys[0]:
        p.cost[c] = 0
    s = dict(zip(d.vev, p.var(len(d.vev), 0, 1, True), strict=True))
    for v in d.vev:
        p.cost[s[v]] = -float(rng.random()) * float(o.get("push", 0))
        q = d.q[v] / d.sc
        for y in ys:
            p.add([*y, s[v]], [*q, -np.abs(q).sum()], -np.abs(q).sum(), np.inf)
    if "single" in o:  # one component of each multiplet
        by = {}
        for v in d.vev:
            by.setdefault(d.id[v][0], []).append(s[v])
        for k in by.values():
            p.add(k, [1] * len(k), 0, 1)
    g = hit.Hit(d, h, [], int(o.get("seed", 0)))
    t0 = time.time()
    for n in range(int(o.get("rounds", 100))):
        r = p.solve(float(o.get("seconds", 100)), 1.0)
        if r.x is None:
            print(o, "round", n, "status", r.status, round(time.time() - t0), "s", flush=True)
            return
        y = r.x[: d.nc * len(ys)].reshape(-1, d.nc)
        on = [v for v in d.vev if (y @ d.q[v] / d.sc).min() >= -1e-7]  # everything the covectors allow
        good = d.usable(on) if on else None
        rank = d.rank(good) if good else 0
        if n % 5 == 0:
            print(n, round(time.time() - t0), "s; on", len(on), "usable", len(good or []), "rank", rank, flush=True)
        if good is None:
            for _ in range(3):
                t = g.grow(on, lambda x: d.wall(x) is not None)
                p.add([s[v] for v in t], [1] * len(t), 1, np.inf)
        elif rank < 8:
            for _ in range(2):  # the rank of the usable part grows with the set
                t = g.grow(on, lambda x: (lambda u: u is None or d.rank(u) < 8)(d.usable(x)))
                p.add([s[v] for v in t], [1] * len(t), 1, np.inf)
        elif "real" in o and (bad := [
            (e, f) for e, f in p.entries if r.x[e] > 0.5 and not real(d, f, good, int(o["real"]))
        ]):
            for e, f in bad:
                t = best.more(d, f, good)
                p.add([e, *(s[v] for v in t)], [1] + [-1] * len(t), -np.inf, 0)
            if n % 3 == 0:
                print("   without a real term:", [tuple(d.nm(i) for i in f) for _, f in bad], flush=True)
        else:
            pos = on
            print(o, "round", n, "FOUND", len(good), "allowed", len(pos), round(time.time() - t0), "s")
            if "out" in o:
                with open(o["out"], "w", encoding="utf8") as fo:
                    json.dump({"H_u": d.id[h], "y": y.tolist(), "vevs": [d.id[v] for v in d.usable(pos)]}, fo)
            return
    print(o, "rounds used up")


if __name__ == "__main__":
    main(*sys.argv[1:])
