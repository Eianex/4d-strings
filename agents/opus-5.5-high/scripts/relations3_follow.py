# ruff: noqa: E501
r"""The characters kept by relations3_order9.py (one class per kind, none of QQQL, uude, udd, QdL, LHu in W, D = 0 with every charge broken) against the forces and the count of F equations (task relations-3).

forces   least miss in 1/alpha at one loop, no string thresholds: the pairs with mass from K (and the superpartners) between 1 and 10 TeV, every other extra pair between LOW and 1 string scale; free masses, so a lower bound
masses   for each content and pattern the characters with most free vevs over F equations: least number of vevs in each F equation and each entry of the mass matrices (integer programme in the exact label group), rank of the matrices with at most KM vevs against the number of pairs that must be heavy
Run: python FILE forces CACHE.jsonl FOUND.jsonl OUT.json
     python FILE masses CACHE.jsonl FOUND.jsonl OUT.json KM EACH [KEY,KEY]
"""

import json
import sys
from collections import Counter
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import numpy as np
from relations3_order9 import FAM, HU, ONE, D, E, L, Q, U, bar
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

NAME = {"Q": Q, "u": U, "d": D, "L": L, "e": E}
GRID = np.arange(1, 26.1, 0.5)


def kind(k):
    return NAME.get(k) or tuple(int(v) for v in k.strip("()").split(","))


def pairs(r):
    """Extra pairs of a content (single fields for real kinds), Higgs pair and eaten pairs taken off."""
    n, e, out = Counter(tuple(t) for t in r["type"]), Counter(tuple(t) for t in r["eaten"]), {}
    for t in n:
        if t == ONE or t in (HU, tuple(bar(Q)), bar(U), bar(D), bar(E)) or bar(t) in out:
            continue
        if t == bar(t):
            out[t] = n[t] - e[t]
        else:
            out[t] = min(n[t] - e[t], n[bar(t)] - e[bar(t)]) - (t == L)
            assert t not in FAM or n[t] - e[t] - n[bar(t)] + e[bar(t)] == (3 if t != L else 3), (t, n)
    return {t: v for t, v in out.items() if v}


def miss(all_, light, low, ms=(1e3, 1e4)):
    b = {t: np.array(rt.db(t), float).reshape(-1) / 2 / pi for t in all_}
    heavy = {t: n - light.get(t, 0) for t, n in all_.items() if n > light.get(t, 0)}
    assert all(light[t] <= all_.get(t, 0) for t in light), (light, all_)
    ts, best = list(heavy), (99.0,)
    lt = sum((n * b[t] for t, n in light.items()), np.zeros(3))
    for x0 in GRID:
        big = 5.27e17 * sqrt(4 * pi / x0)
        r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi
        g = np.c_[np.array([b[t] for t in ts]).reshape(-1, 3).T, rt.SUSY / 2 / pi + lt, rt.K, np.zeros(3)]
        m = np.c_[np.zeros((3, len(ts) + 2)), np.ones(3)]
        s = linprog(np.r_[np.zeros(len(ts) + 2), 1], A_ub=np.r_[g - m, -g - m], b_ub=np.r_[r, -r], method="highs",
                    bounds=[(0, heavy[t] * log(1 / low)) for t in ts] + [(log(big / ms[1]), log(big / ms[0])), (x0 - 0.25, x0 + 0.25), (0, None)])
        if s.status == 0 and s.x[-1] < best[0] - 1e-9:
            best = round(float(s.x[-1]), 3), round(float(s.x[-2]), 2)
    return best


def forces(cache, found, out):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    res = []
    for r in map(json.loads, open(found)):
        c = Counter((json.dumps(f["from K"], sort_keys=True), f["mu from K"]) for f in r["found"] if f["D"] == "every charge broken")
        p = pairs(cs[r["key"]]) if c else {}
        for (k, mu), n in c.items():
            light = {kind(a): v for a, v in json.loads(k).items()}
            res.append({"key": r["key"], "from K": json.loads(k), "mu from K": mu, "characters": n, "pairs": {str(a): b for a, b in p.items()}, "miss above 0.01": miss(p, light, 0.01), "miss above 1e-4": miss(p, light, 1e-4)})
    res.sort(key=lambda z: z["miss above 0.01"][0])
    json.dump(res, open(out, "w"), indent=0)
    for z in res[:40]:
        print(z["key"], z["from K"], "mu", "K" if z["mu from K"] else "W", z["characters"], "miss", z["miss above 0.01"], z["miss above 1e-4"])


def lowest(r, on, labels, cap):
    """Least number of vevs of the fields ON that make the product of LABELS an allowed term of W, and the monomial; None if there is none up to CAP."""
    co, d = np.array(r["co"]), np.array(r["div"])
    tgt, tor, n = np.array(r["w"]) - sum(labels), np.flatnonzero(d), len(on)
    z = np.zeros((len(d), len(tor)))
    z[tor, range(len(tor))] = -d[tor]
    c = np.r_[np.ones(n), np.zeros(len(tor))]
    s = milp(c, constraints=[LinearConstraint(np.c_[co[on].T, z], tgt, tgt), LinearConstraint(c[None], 0, cap)], integrality=np.ones(len(c)), bounds=Bounds(-99 * (1 - c), 99 - (99 - cap) * c), options={"time_limit": 30})
    if s.status == 0:
        x = np.round(s.x[:n]).astype(int)
        return int(x.sum()), {int(on[i]): int(x[i]) for i in np.flatnonzero(x)}
    assert s.status == 2, s.message
    return None


def structure(r, on, targets, cap):
    """Degrees of the F equations of TARGETS and, for each charged kind, the matrix of least degrees and its rank."""
    co, ty = np.array(r["co"]), [tuple(t) for t in r["type"]]
    f = {j: lowest(r, on, [co[j]], cap) for j in targets}
    out = {"F": {str(j): v and v[0] for j, v in f.items()}, "mass": {}}
    for k in dict.fromkeys(t if t not in {bar(x) for x in (*FAM, (1, 1, 0, 0))} else bar(t) for t in ty):
        if k == ONE or (k[3] < 0 and bar(k) in (E,)):
            continue
        a, b = [i for i, t in enumerate(ty) if t == k], [i for i, t in enumerate(ty) if t == bar(k)]
        memo = {}
        m = [[None if i == j and k == (1, 1, 0, 0) else memo.setdefault((tuple(co[i]), tuple(co[j])), 0) for j in b] for i in a]
        for x, y in memo:
            v = lowest(r, on, [np.array(x), np.array(y)], cap)
            memo[x, y] = v and v[0]
        m = [[memo[tuple(co[i]), tuple(co[j])] for j in b] for i in a]
        z = csr_matrix(np.array([[v is not None for v in x] for x in m], int).reshape(len(a), len(b)))
        out["mass"][str(k)] = {"size": [len(a), len(b)], "rank": int((maximum_bipartite_matching(z) >= 0).sum()) if len(b) else 0, "degrees": m}
    return out


def masses(cache, found, out, km, each, keys=""):
    cs, res = {r["key"]: r for r in map(json.loads, open(cache))}, []
    for f in map(json.loads, open(found)):
        if keys and f["key"] not in keys.split(","):
            continue
        r, seen = cs[f["key"]], {}
        q = np.array(r["q"], float)
        for x in f["found"]:
            if x["D"] == "every charge broken":
                k = json.dumps(x["from K"], sort_keys=True)
                free = len(x["vevs"]) - int(np.linalg.matrix_rank(q[x["vevs"]]))
                seen.setdefault(k, []).append((len(x["class t"]) - free, free, x))
        need = pairs(r)
        for k, xs in seen.items():
            xs.sort(key=lambda z: z[0])
            for ex, free, x in xs[: int(each)]:
                s = structure(r, x["vevs"], x["class t"], int(km))
                left = {}
                for t, m in s["mass"].items():
                    t = tuple(int(v) for v in t.strip("()").split(","))
                    n = need.get(t, 0) + (t == L) * (not x["mu from K"])
                    n -= next((v for a, v in x["from K"].items() if kind(a) == t), 0)
                    if m["rank"] < n:
                        left[str(t)] = n - m["rank"]
                res.append({"key": f["key"], "from K": x["from K"], "mu from K": x["mu from K"], "x": x["x"], "classes": x["classes Q u d L e Hu Hd"], "vevs": len(x["vevs"]), "free": free, "F": len(x["class t"]), "F without term": sum(v is None for v in s["F"].values()), "pairs without mass": left, **{"detail": s}})
                print({a: b for a, b in res[-1].items() if a not in ("detail", "x")}, "F degrees", sorted(Counter(v for v in s["F"].values() if v is not None).items()), flush=True)
                json.dump(res, open(out, "w"))


if __name__ == "__main__":
    {"forces": forces, "masses": masses}[sys.argv[1]](*sys.argv[2:])
