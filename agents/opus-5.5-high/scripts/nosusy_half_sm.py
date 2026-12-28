# ruff: noqa: E501, E741
r"""The stored half-turn string with three net Standard Model families (number 41 of origin22_points.json, right point A1^6): content by power of g, charges, scalars and their one-loop masses  (task nosusy-half).

Needs origin23_torus.py (branch origin-23) in the path for the masses.   Run: python FILE content CONTENT.json | python FILE masses CONTENT.json TABLES.npz OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_scan import orient
from nosusy_half_points import content, snap, stored
from origin21_quarter import niemeier
from origin22_half import Left
from origin22_points import model

INDEX = 247                                                             # 206 spectra at D6, then the list of origin22_points


def load():
    r = stored()[INDEX][1]
    L = Left(niemeier(r["lattice"])[0], np.array(r["frame"]))
    return r, model(L, snap(L, np.array(r["v"]), 4), [snap(L, np.array(x), 2) for x in r["T"]])


def label(p, c, a, Y):
    x, y = np.round(p @ c.T).astype(int), np.round(p @ a[0]).astype(int)
    q = np.round(p @ Y, 4) + 0.
    names = {(1, 0): "3", (0, 1): "3b", (0, 0): "1"}
    return [None if min(i) < 0 or j < 0 else (names[tuple(i)], j + 1, float(k)) for i, j, k in zip(x.tolist(), y.tolist(), q, strict=True)]


def show(M, e):
    _, (s, p, sec, al, B) = content(M)
    c, a = al[e["c"]][1], al[e["w"]][1]
    c, _ = orient(p, c, a)
    for y in e["Y"]:
        Y = np.array(y["Y"])
        lab = label(p, c, a, Y)
        net, by = Counter(), {}
        for l, k in zip(lab, sec, strict=True):
            if l is None or l == ("1", 1, 0.):
                continue
            by.setdefault(l, [0] * 4)[k] += 1
        for l, n in by.items():
            o = ({"3": "3b", "3b": "3", "1": "1"}[l[0]], l[1], -l[2] + 0.)
            net[l] = sum(n) - sum(by.get(o, [0]))
        frac = lambda l: (l[2] + (l[1] - 1) / 2 + {"3": -2 / 3, "3b": 2 / 3, "1": 0}[l[0]]) % 1   # noqa: E731
        print("k_Y", y["kY"], "| net", {str(k): v for k, v in net.items() if v > 0})
        print("  fractional multiplets", sum(sum(n) for l, n in by.items() if min(frac(l), 1 - frac(l)) > 1e-3), "of", sum(sum(n) for n in by.values()), "| singlets", sum(l == ("1", 1, 0.) for l in lab))
        for l, n in sorted(by.items(), key=str):
            print("   ", l, "by power of g", n)
        w = np.array([x for _, x in s["scalars"]])
        print("  scalars", {str(k): v for k, v in Counter(l for l in label(w, c, a, Y) if l).items()})
        yield c, a, Y


if __name__ == "__main__":
    r, M = load()
    e = next(x for x in json.loads(open(sys.argv[2]).read()) if x["index"] == INDEX)
    print(r["lattice"], e["group"], "U(1)", e["U(1)"], "weyl", r["weyl"], "scalars", r["scalars"])
    e = next(x for x in e["net 3"] if x["Y"])
    sm = list(show(M, e))
    sys.stdout.flush()
    if sys.argv[1] == "masses":
        from origin23_torus import Integrator, Torus, pairs, pieces, scalar_list
        I, T, P, rows, done = Integrator(sys.argv[3]), Torus(M), pairs(M), [], {}
        for _, w, k0 in scalar_list(M):
            y = []
            for v, n in zip(T.vec, T.norm, strict=True):
                m = v @ w if len(v) else np.zeros(0)
                y += [x for z in range(T.top + 1) for x in ((m * m)[n == z].sum(), abs(m[n == z].sum()))]
            key = tuple(np.abs(k0)), hash(tuple(np.round(y, 2)))          # w and -w, k0 and -k0 have the same mass
            if key not in done:
                m = I.mass(T, w, pieces(k0, P)[:1])
                done[key] = round(float(m[0][0]), 2)
                print("  new", len(done), done[key], [str(label(w[None], *g)[0]) for g in sm], "misfits", [f"{x:.0e}" for x in m[2:5]], flush=True)
            rows.append((done[key], [str(label(w[None], *g)[0]) for g in sm]))
        c = Counter((m, *l) for m, l in rows)
        for k, v in sorted(c.items(), key=str):
            print(v, *k)
        x = np.array([m for m, _ in rows])
        print("scalars", len(x), "negative", int((x < 0).sum()), "lowest", x.min(), "highest", x.max())
        with open(sys.argv[4], "w") as f:
            json.dump([[*k, v] for k, v in sorted(c.items(), key=str)], f)
