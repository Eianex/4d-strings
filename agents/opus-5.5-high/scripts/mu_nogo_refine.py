# ruff: noqa: E501
"""Local search around the maximal protected sets of mu_nogo_maximal.py: take out a few vevs, fill again at random, keep what leaves
fewer fields massless. The up matrix, weak triplets, octets and sextets are looked at first (fast rejection). Same limits as there.
Run: python FILE DEFINITIONS CHECK|KEYS CONTENT MAXIMAL.jsonl OUT.jsonl SECONDS SEED
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import mu_nogo_cuts as mc
import mu_nogo_program as mp
import numpy as np
from mu_nogo_maximal import flat
from mu_nogo_sizes import Products, matrix

ps = co.ps


def quick(m, g, v, h):
    p, st = Products(m, g, v), lambda t: co.sets(m, t)
    bars, qb = set(st(ps.bar(co.U))), set(st(ps.bar(co.Q)))
    r = matrix(p, [*st(co.Q), *bars], [*st(co.U), *qb], lambda x, z: (None if z in qb else (x, z)) if x in bars else ((x, z) if z in qb else (x, z, h)))[0]
    lack = r[1] - r[0]
    for t in m.set:
        if t != ps.ONE and (t == ps.bar(t) or t[0] == 2 or t == co.E):
            a, b = matrix(p, st(ps.bar(t)), st(t), lambda x, z: (x, z))[0]
            lack += b - a
    return lack


def fill(m, g, v, h, ls, rng):
    cov = {j: mc.farkas(m, v, (h, j), True) for j in ls}
    if any(c is None for c in cov.values()):
        return None
    used = {g.comp[i][0] for i in v}
    for i in rng.permutation(m.vev):
        i = int(i)
        if g.comp[i][0] in used:
            continue
        new = {}
        for j, c in cov.items():
            if m.qf[i] @ c[:-3] + m.rf[i] @ c[-3:] < -1e-9:
                new[j] = mc.farkas(m, [*v, i], (h, j), True)
                if new[j] is None:
                    break
        else:
            cov |= new
            v = [*v, i]
            used.add(g.comp[i][0])
    return v


def main(defs, check, name, sets, out, seconds, seed):
    m, _, g = mp.model(defs, check, name)
    at, t0, rng, ls = {m.name(i): i for i in range(len(g.comp))}, time.time(), np.random.default_rng(int(seed)), co.sets(m, co.L)
    pool = []
    for line in open(sets, encoding="utf8"):
        r = json.loads(line)
        if r["content"] == name:
            pool.append((r["missing"], r["massless pairs"], at[r["H_u"]], at[r["H_d"]], [at[x] for x in r["names"]]))
    pool.sort(key=lambda z: z[:2])
    pool, tried, looked = pool[:4], 0, 0
    while time.time() - t0 < float(seconds) and cm.memory() < 195:
        miss, _, h, hd, v = pool[int(rng.integers(len(pool)))]
        out_ = set(rng.choice(v, int(rng.integers(1, 9)), replace=False).tolist())
        w = [i for i in v if i not in out_]
        if not flat(m, w) or np.linalg.matrix_rank(m.qf[w], tol=1e-8) < np.linalg.matrix_rank(m.qf[m.vev], tol=1e-8):
            continue
        w = fill(m, g, w, h, ls, rng)
        tried += 1
        if w is None or set(w) == set(v) or quick(m, g, w, h) > pool[-1][0]:
            continue
        looked += 1
        d, _ = mc.deficits(m, g, w, h, hd)
        e = (mc.missing(d), sum(n - r for t, (r, n, _) in d.items() if t not in ("up", "down", "lepton")))
        if e <= pool[-1][:2] and flat(m, w) and all(set(w) != set(z[4]) for z in pool):
            old = pool[0][:2]
            pool = sorted([*pool, (*e, h, hd, w)], key=lambda z: z[:2])[:4]
            r = {"content": name, "H_u": m.name(h), "H_d": m.name(hd), "vevs": len(w), "missing": e[0], "massless pairs": e[1], "ranks": d}
            with open(out, "a", encoding="utf8") as fo:
                fo.write(json.dumps(r | {"names": [m.name(i) for i in w]}) + "\n")
            print(json.dumps(r) if e < old else e, tried, looked, round(time.time() - t0), "s", flush=True)
            if e[0] == 0:
                break
    print("end", [z[:2] for z in pool], "tried", tried, "looked at", looked, round(time.time() - t0), "s", f"{cm.memory():.0f} MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
