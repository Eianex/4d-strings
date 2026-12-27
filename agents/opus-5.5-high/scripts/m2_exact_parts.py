# ruff: noqa: E501
r"""Sets of vevs of 0D0A9B9832EE (M2) and all their parts, by symmetry only (task m2-exact): the tree of m1_exact_parts.py with three ways to keep a light Higgs pair.

K   one pair of doublets without mass from W at any degree, mu of class 0 (a mass from K), no other light pair;
T   no pair without mass: a pair of the class of W is tuned light with one condition on the flat directions (that condition is taken from the excess);
D, Q  as K, and one d (Q) pair without mass in W whose bilinear has class 0 (a mass of order m_S from K): the way out that the identity of m2_exact_identity.py leaves for three massive families;
    only sets with down and leptons of rank 3 are walked.
A set where a root with Standard Model charge stays unbroken is left out.
Run: python FILE LABELS.pkl LIST.pkl OUT.json FIELDS.pkl CACHE.json MODE(K, T, D or Q) TOP SECONDS_PER_SET [ALL_SECONDS [1]]  (1: only sets where u d d or all of Q d L, L L e, L H_u are forbidden)     LIST.pkl of generic_count_sets.py
"""

import json
import pickle
import sys
import time
from collections import Counter

import m1_exact_parts as pa
import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count
from generic_count_zeros import Rule

MODE = {"m": "K"}
WANT = {"K": {"L": 1}, "T": {}, "D": {"L": 1, "d": 1}, "Q": {"L": 1, "Q": 1}}
WAYS = ("QdL", "LLe", "udd", "QQQL", "uude")


def broken(ct, red):
    m = ct.m
    for k, g in ct.gold.items():
        have, need = Counter(red(m.x[j]) for j, z in enumerate(m.type) if z == k), Counter(red(r) for r in g)
        if any(need[v] > have[v] for v in need):
            return False
    return True


def classes(ct, on, full=False):
    m, mode = ct.m, MODE["m"]
    b = m.lattice(ct.neu[list(on)])
    lost, light = ct.massless(b)
    want = WANT[mode]
    if {k: v for k, v in lost.items() if v} != want:
        return None
    red = lambda *v: reduce(b, sum(np.array(z) for z in v))  # noqa: E731
    if ct.leftover(on)[0] or not broken(ct, red):
        return None
    w, zero = red(m.t), red(0 * np.array(m.t))
    flat = lambda k: [np.array(c) for c, n in light[k].items() for _ in range(n)]  # noqa: E731
    if mode == "T":
        a, c = ct.blocks["L"]
        ls = {red(m.x[j]) for j in c}
        pairs = [(h, red(m.t - np.array(h))) for h in {red(m.x[j]) for j in a} if red(m.t - np.array(h)) in ls]
        le = flat("L")
    else:
        pairs = [(h, d) for h in light["H"] for d in light["L"] if red(h, d) == zero]
    if mode in "DQ" and not any(red(x, y) == zero for x in light[mode.replace("D", "d") + "b"] for y in light[mode.replace("D", "d")]):
        return None
    out, last = None, None
    st = lambda k, c: [j for j, z in enumerate(m.type) if z == k and red(m.x[j]) in c]  # noqa: E731
    memo = {}

    def least(f):
        q = tuple(sum(m.gauge[j] for j in f).tolist())
        if q not in memo:
            memo[q] = ct.vevs(on, q)
        return memo[q]

    for hu, hd in pairs:
        if mode != "T":
            le = flat("L")
            le.pop(next(i for i, z in enumerate(le) if tuple(z) == tuple(hd)))
        rk = lambda x, y, h: pa.matched([[red(p, q, h) == w for q in y] for p in x])  # noqa: E731, B023
        r = rk(flat("Q"), flat("u"), hu), rk(flat("Q"), flat("d"), hd), rk(le, flat("e"), hd)
        if mode == "D":                                                      # the partner db and the three Q share the four d
            r = r[0], pa.matched([*[[red(p, q, hd) == w for q in flat("d")] for p in flat("Q")], *[[red(p, q) == zero for q in flat("d")] for p in flat("db")]]) - 1, r[2]
        if not r[0] or (mode in "DQ" and r[1:] != (3, 3)):
            continue
        x = {"ranks by classes": r}
        if full or MODE.get("safe"):
            li = {k: list(light[k]) for k in "Qude"} | {"L": list({tuple(z) for z in le})}
            bad = []
            for tag in WAYS:
                s = {zero}
                for k in tag:
                    s = {red(x1, y) for x1 in s for y in li[k]}
                bad += [tag] * (w in s)
            bad += ["LHu"] * any(red(z, hu) == w for z in li["L"])
            if MODE.get("safe") and "udd" in bad and set(bad) & {"QdL", "LLe", "LHu"}:
                continue
            x["allowed by classes"] = bad
        if full:
            if last is None:
                last = positive(ct, on, red, w, lost, mode)
                if last is None:
                    return None
            low = {}
            for tag, (p, q, h) in {"up": (st("Q", light["Q"]), st("u", light["u"]), st("H", [hu])), "down": (st("Q", light["Q"]), st("d", light["d"]), st("L", [hd])), "lepton": (st("L", {tuple(z) for z in le}), st("e", light["e"]), st("L", [hd]))}.items():
                z = [least((i, j, k)) for i in p for j in q for k in h if red(m.x[i], m.x[j], m.x[k]) == w]
                low[tag] = min((v for v in z if v is not None), default=None)
            if low["up"] is None:
                continue
            x |= {"least vevs of the first Yukawa": low, "least vevs of the last mass": last}
            if mode == "T":
                z = [least((i, j)) for i in st("H", [hu]) for j in st("L", [hd])]
                x["least vevs of mu"] = min((v for v in z if v is not None), default=None)
                x["H_u, H_d"] = [[m.c.name[j] for j in st("H", [hu])], [m.c.name[j] for j in st("L", [hd])]]
        if out is None or sum(r) > sum(out["ranks by classes"]):
            out = x
    return out


def positive(ct, on, red, w, lost, mode):
    """m1_exact_parts.positive with the number of pairs that the mode leaves light."""
    m, out, memo = ct.m, {}, {}
    for k, (a, c) in ct.blocks.items():
        want = len(a) - (len(ct.gold.get(m.type[a[0]], [])) if k not in ("8", "W") else 0) - lost[k] - (k == "L" and mode == "T")
        n = np.full((len(a), len(c)), np.inf)
        for i, x in enumerate(a):
            for j, y in enumerate(c):
                if red(m.x[x], m.x[y]) == w:
                    q = tuple((m.gauge[x] + m.gauge[y]).tolist())
                    if q not in memo:
                        memo[q] = ct.vevs(on, q)
                    if memo[q] is not None:
                        n[i, j] = memo[q]
        for z in np.unique(n[np.isfinite(n)]):
            if pa.matched(n <= z) >= want:
                out[k] = float(z)
                break
        else:
            if want:
                return None
    return out


def main(labels, sets, out, fields, cache, mode, top=8, seconds=60, total=1e9, safe=0):
    MODE["m"], MODE["safe"], pa.classes = mode, int(safe), classes
    t0, ct = time.time(), Count(Model(labels))
    with open(sets, "rb") as h:
        rows = pickle.load(h)
    n0, todo, seen = len(rows), [], set()
    want = WANT[mode]
    for r in rows:
        if {k: v for k, v in r["massless"].items() if v} == want and tuple(r["on"]) not in seen:
            seen.add(tuple(r["on"]))
            if c := classes(ct, r["on"]):
                todo.append((r, c))
    print(n0, "sets;", len(seen), "of mode", mode, ";", len(todo), "pass", Counter(c["ranks by classes"] for _, c in todo).most_common(), f"{time.time() - t0:.0f} s", flush=True)
    todo.sort(key=lambda z: (-z[1]["ranks by classes"][0], -sum(z[1]["ranks by classes"]), -z[0]["excess"]))
    rule = Rule(fields, cache)
    rule.symmetric = lambda ids, limit=1.0, f=rule.symmetric: f(ids, limit)
    res, tot, done = [], Counter(), 0
    for i, (r, _) in enumerate(todo):
        if time.time() - t0 > float(total):
            print("stopped by the clock at", i, "of", len(todo))
            break
        done = i + 1
        names = [ct.m.c.name[ct.neu[j]] for j in r["on"]]
        if tuple(sorted(r["on"])) in pa.Tree.SEEN:
            continue
        t = pa.Tree(labels, ct, names, int(top), 0, (rule, 6), float(seconds))
        t.walk(tuple(range(len(names))))
        g = t.report()
        tot += t.stat
        for x in g:
            res.append(x | {"from": i, "excess of the whole": int(r["excess"])})
        for x in sorted(g, key=lambda x: (-sum(x["ranks by classes"]), max(x["least vevs of the last mass"].values())))[:3]:
            print(i, "of", len(todo), "|", len(g), "|", len(x["names"]), "vevs, removed", x["removed"], "| ranks", x["ranks by classes"], x["allowed by classes"], x["least vevs of the first Yukawa"], "mu", x.get("least vevs of mu"), "last mass", x["least vevs of the last mass"], "| excess", x["excess to every degree"], "eq", x["equations"], "of", x["equations to every degree"], "weight", x["with the Fayet-Iliopoulos term"], "too many", list(x["too many conditions by degree"].values()), "flat", x["flat"], f"{time.time() - t0:.0f} s", flush=True)
        if i % 25 == 0:
            print("   ", i, "of", len(todo), dict(tot), len(res), f"{time.time() - t0:.0f} s", flush=True)
            rule.save()
            with open(out, "w") as h:
                json.dump({"counts": tot, "parts": res}, h)
    with open(out, "w") as h:
        json.dump({"sets": n0, "of the mode": len(seen), "that pass": len(todo), "trees done": done, "counts": tot, "parts": res}, h)
    print(dict(tot), len(res), "trees", done, f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])
