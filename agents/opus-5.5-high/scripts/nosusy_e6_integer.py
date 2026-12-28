# ruff: noqa: E501, E741
r"""Hypercharges for which every massless state has an electric charge that fits its colour  (task nosusy-e6).

w = (c0 + 2 c1)/3 + a/2 + Y (c colour roots, a weak root).  The charges are right exactly when w.p is an integer for every massless p.
Every root of L is a massless state (gauge boson, scalar or fermion), so w lies in the dual of the root lattice of L: a finite list below a bound, k_Y = 2 w^2 - 7/3.
A state of sector (k, a) and word g is in g + m V + root lattice, m = 4k + 3a, so one product per pair (g, m) decides.
Run: python FILE LATTICE LIST.json OUT.json [k_Y maximum]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, comp, lattice, states
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra


def dual(t):
    """All weight vectors of the component up to the stored norm."""
    return np.vstack([lattice(t, g) for g in ((0,) if t == "E8" else (0, 1, 2))])


DUAL = {}


def candidates(L, al, c, a, cap):
    """All w in the dual of the root lattice with w^2 <= cap, w.c = (0, 1), w.a = 1, w.(other simple roots) = 0."""
    s = np.vstack([t for _, t in al])
    want = np.zeros(len(s))
    n = 0
    for _, t in al:
        if t is c or t is a:
            want[n:n + len(t)] = (0, 1) if t is c else (1,)
        n += len(t)
    out = np.zeros((1, 0))
    for i, t in enumerate(L.types):
        lo, hi = L.off[i], L.off[i + 1]
        k = np.abs(s[:, lo:hi]).max(1) > 1e-6
        if t not in DUAL:
            DUAL[t] = dual(t)
        x = DUAL[t]
        x = x[(np.abs(x @ s[k, lo:hi].T - want[k]) < 1e-6).all(1)] if k.any() else x
        i1, j1 = np.nonzero((out * out).sum(1)[:, None] + (x * x).sum(1)[None] < cap + 1e-6)
        out = np.hstack([out[i1], x[j1]])
    return out


def massless_classes(L, V, s):
    """Offsets g + m V of the massless states: one weight of each class modulo the root lattice."""
    p = np.vstack([s["fermion"][1], s["scalar"][1]])
    m = np.concatenate([(4 * s[x][0][:, 0] + 3 * s[x][0][:, 1]) % 6 for x in ("fermion", "scalar")])
    r = np.hstack([p * 0 + p, m[:, None]])
    # classes: products with the fundamental coweights of every component modulo 1
    w = np.vstack([np.pad(comp(t)[3], ((0, 0), (L.off[c], L.off[-1] - L.off[c + 1]))) for c, t in enumerate(L.types)])
    key = np.round(r[:, :-1] @ w.T, 4) % 1
    key = np.where(key > .9995, 0, key)
    _, i = np.unique(np.round(key @ np.random.default_rng(6).normal(size=len(w)), 3), return_index=True)
    return p[i]


def families(p, c, a, Y):
    """Net numbers {(species, hypercharge): n} minus three families; empty = exact."""
    x, y = np.round(p @ c.T).astype(int), np.round(p @ a[0]).astype(int)
    q = np.round(p @ Y, 4)
    n = Counter()
    for k, u, v, z in (("Q", (1, 0), (0, 1), 1), ("T", (0, 1), (1, 0), 0)):
        for h in q[(x == u).all(1) & (y == z)]:
            n[k, float(h) + 0.] += 1
        for h in q[(x == v).all(1) & (y == z)]:
            n[k, float(-h) + 0.] -= 1
    for k, z in (("L", 1), ("E", 0)):
        for h in q[(x == 0).all(1) & (y == z)]:
            if abs(h) > 1e-6:
                n[k, abs(float(h))] += 1 if h > 0 else -1
    for k, m in ((("Q", .1667), 3), (("T", -.6667), 3), (("T", .3333), 3), (("L", .5), -3), (("E", 1.), 3)):
        n[k] -= m
    return {k: v for k, v in n.items() if v}


def study(L, V, kmax):
    s = states(L, V)
    al = algebra(s["gauge"])
    p, sc = s["fermion"][1], s["scalar"][1]
    cl = massless_classes(L, V, s)
    out = {"V": [int(i) for i in V], "algebra": [n for n, _ in al], "tachyons": s["tachyon"], "fermions": len(p), "scalars": len(sc) // 2, "classes": len(cl), "sm": []}
    for i, (n1, c) in enumerate(al):
        for j, (n2, a) in enumerate(al):
            if n1 != "A2" or n2 != "A1":
                continue
            c2, nq = orient(p, c, a)
            for cc in ([c2] if nq else [c]):
                al2 = [(n, cc if t is c else t) for n, t in al]
                w = candidates(L, al2, cc, a, (kmax + 7 / 3) / 2)
                d = w @ cl.T
                w = w[(np.abs(d - np.round(d)) < 1e-4).all(1)] if len(cl) else w
                r = {"c": i, "w": j, "nQ": nq, "candidates": len(d), "sol": []}
                for x in w:
                    Y = x - (cc[0] + 2 * cc[1]) / 3 - a[0] / 2
                    miss = families(p, cc, a, Y)
                    d = np.abs(np.vstack([p, sc]) @ x)
                    assert np.abs(d - np.round(d)).max(initial=0) < 1e-4
                    r["sol"].append({"kY": round(float(2 * Y @ Y), 4), "miss": sum(abs(v) for v in miss.values()), "exotic": sorted((k[0], k[1], v) for k, v in miss.items()), "Y": Y.round(5).tolist()})
                r["sol"].sort(key=lambda z: z["miss"])
                out["sm"].append(r)
    return out


if __name__ == "__main__":
    L = Left(sys.argv[1])
    todo = json.loads(open(sys.argv[2]).read())["sm"]
    kmax = float(sys.argv[4]) if len(sys.argv) > 4 else 17 / 3
    out, t0 = [], time.time()
    for i, v in enumerate(todo):
        out.append(study(L, v, kmax))
        if i % 500 == 0 or i == len(todo) - 1:
            z = [r for o in out for r in o["sm"]]
            print(i, round(time.time() - t0), "s; choices", len(z), "index 3:", sum(r["nQ"] == 3 for r in z), "with integer charges", sum(bool(r["sol"]) for r in z), "index 3 and integer", sum(r["nQ"] == 3 and bool(r["sol"]) for r in z),
                  "exact", sum(any(x["miss"] == 0 for x in r["sol"]) for r in z), "k_Y", Counter(x["kY"] for r in z for x in r["sol"]).most_common(6), flush=True)
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)
