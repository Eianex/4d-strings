# ruff: noqa: E501, E741
r"""Which stored strings have a gauged U(1) X that acts like B + L and is broken by few neutral values?  One pass by charges  (task b-plus-l, step 2)

Input: rows {list, V, c, w, y | l, n, k, Y, kY}.  For every matter parity with a cubic top, D = 0 with even neutral fields and no U(1) left besides Y:
  candidates X: directions under which all the even neutral kinds that can be on are neutral except a set C of 2 or 3 kinds (cocircuits of their charges, found with the projector on the column space: X exists iff det(1 - G_CC) = 0);
  tests: Yukawas of three families neutral with one Higgs pair, the Higgs of the cubic top among them; every Q Q Q L and u u d e of these families charged; D = 0 still solvable with C off.
Written for every hit: least number of breaking values in Q Q Q L, u u d e and (L H_u)^2 (99: impossible at any order in W, by the sign or the size of the charges; the same over all odd copies), the charge of mu, D = 0 with C off, and the pairs that have no mass while X is exact.
Run: python FILE OUT.json ROWS.json [m_S key, e.g. 1e+09 | all] [LIST names, comma | -] [largest number of parities per string]
"""
import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from relations16_forced import Torus
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from sixth_susy_parity import Even, pairs, parities, species
from sixth_susy_vacuum import Vac, centre

MOST, KMAX, TRIES = 400, 3, 6


def load(r):
    if r["list"] in ("S1", "S3"):
        from sixth_shifts_tests import model
        return model(r["list"], r, r)
    from sixth_lattices_tests import model
    return model(r["list"], r | {"y": np.array(r["y"]), "V": tuple(r["V"])})


def rank(x):
    return int(np.linalg.matrix_rank(np.vstack(x), tol=1e-6))


def left(v):
    """U(1)s besides Y left whole by the fields that are on."""
    M, on = v.M, v.p[v.i]
    whole = M.g[np.abs(M.g @ on.T).max(1) < 1e-6]
    return rank([M.P, M.g]) - rank([M.Y[None], whole, on])


def cocircuits(p, kmax=KMAX):
    """[(C, charges of all kinds)]: minimal sets C, 2 <= |C| <= kmax, that carry a direction of the charge space alone."""
    U, s, _ = np.linalg.svd(p, full_matrices=False)
    U = U[:, s > 1e-6]
    n, G = len(U), np.eye(len(U)) - U @ U.T
    out, single = [], set(np.flatnonzero(np.diag(G) < 1e-9).tolist())
    for k in range(2, min(kmax, n) + 1):
        C = np.array(list(itertools.combinations([i for i in range(n) if i not in single], k)))
        if not len(C):
            continue
        for a in range(0, len(C), 200000):
            c = C[a:a + 200000]
            d = np.linalg.det(G[c[:, :, None], c[:, None, :]])
            for x in c[np.abs(d) < 1e-10]:
                if any(set(o) <= set(x.tolist()) for o, _ in out):
                    continue
                w, e = np.linalg.eigh(G[np.ix_(x, x)])
                q = np.zeros(n)
                q[x] = e[:, 0]
                if w[0] < 1e-8 and np.abs(e[:, 0]).min() > 1e-6:
                    out.append((tuple(x.tolist()), q))
    return out, single


def r3(x):
    return np.round(np.asarray(x, float), 4) + 0.


def net(a, b):
    """Charges a (fields) against -b (mirrors): (left over in a, left over in -b)."""
    a, b = Counter(r3(a).tolist()), Counter(r3(-np.asarray(b, float)).tolist())
    return sorted((a - b).elements()), sorted((b - a).elements())


def match(T):
    return int((maximum_bipartite_matching(csr_matrix(T)) >= 0).sum())


def steps(q, c, top=12):
    """Least number of values with charges c whose sum is -q; 0: neutral; 99: none."""
    if abs(q) < 1e-3:
        return 0
    seen = {0.}
    for n in range(1, top + 1):
        seen = {round(a + x, 4) for a in seen for x in c}
        if any(abs(a + q) < 1e-3 for a in seen):
            return n
    return 99


def families(M, odd, X, tops, c):
    """Sets of three light families with neutral Yukawas: (q, u, d, l, e, hu, hd) by charges."""
    a = M.at
    f = lambda n, o=True: X[a[n][odd[a[n]] == o]]                        # noqa: E731
    sp = [net(f("Q+"), f("~Q-")), net(f("u"), f("~u")), net(f("d"), f("~d")), net(f("L-"), f("Hu+")), net(f("e"), f("~e"))]
    if max(len(x[1]) for x in sp) > 3:
        return []
    trip = [[t for t in sorted(set(itertools.combinations(x[0], 3))) if rest(x, t, c)] for x in sp]
    HU = sorted({float(r3(X[h])) for i, j, h in tops if odd[i] and odd[j] and not odd[h]})
    HD = sorted(set(r3(f("L+", False)).tolist()))
    ok = lambda A, B, h: match(np.abs(np.add.outer(A, B) + h) < 1e-3) == 3   # noqa: E731
    out = []
    for hu, hd in itertools.product(HU, HD):
        for q in trip[0]:
            U, D = [u for u in trip[1] if ok(q, u, hu)], [d for d in trip[2] if ok(q, d, hd)]
            if U and D:
                out += [(q, u, d, l, e, hu, hd) for u in U for d in D for l in trip[3] for e in trip[4] if ok(l, e, hd)]
    return out


def rest(x, t, c):
    """The fields that are not light must find their mirrors with the breaking values c."""
    r = Counter(x[0])
    r.subtract(Counter(t))
    r = list(r.elements())
    return not r or match(np.array([[steps(a - b, c) < 99 for b in x[1]] for a in r])) == len(r)


def copies(M, odd, X, c):
    """Least number of breaking values in Q Q Q L and u u d e over ALL odd copies of the fields: nothing assumed on which copies are light."""
    q, u, d, l, e = (sorted(set(r3(X[M.at[k][odd[M.at[k]]]]).tolist())) for k in ("Q+", "u", "d", "L-", "e"))
    return [min(steps(x, c) for x in {round(sum(a) + b, 4) for a in itertools.combinations_with_replacement(q, 3) for b in l}), min(steps(x, c) for x in {round(sum(a) + b + g, 4) for a in itertools.combinations_with_replacement(u, 2) for b in d for g in e})]


def judge(F, c):
    """Orders of the breaking in Q Q Q L, u u d e and (L H_u)^2 of one family set, or None if some proton operator is neutral."""
    q, u, d, l, e, hu, hd = F
    A = {round(q[i] + q[j] + q[k] + x, 4) for i, j, k in itertools.combinations_with_replacement(range(3), 3) if not i == j == k for x in l}
    B = {round(u[i] + u[j] + x + y, 4) for i, j in itertools.combinations(range(3), 2) for x in d for y in e}
    if min(abs(x) for x in A | B) < 1e-3:
        return None
    T = np.array([[steps(x + y + 2 * hu, c) for y in l] for x in l])
    n = next((n for n in range(13) if match(T <= n) >= 2), 99)
    return {"QQQL": min(steps(x, c) for x in A), "uude": min(steps(x, c) for x in B), "majorana": n, "mu": steps(hu + hd, c), "uniform": len(set(q)) == len(set(l)) == len(set(u)) == len(set(d)) == 1,
            "charges q u d l e hu hd": [list(x) for x in F[:5]] + [hu, hd]}


def massless(M, odd, X, F):
    """Extra pairs that have no mass while X is exact, {(rep, 6Y): [number, sum of the charges of the mass terms]}; X with charge 0 for the light H_u.  Families and light Higgs pair taken out."""
    P, out = M.P, {}
    q, u, d, l, e, hu, hd = F
    X = X - 2 * hu * P @ M.Y                                             # H_u has Y = 1/2
    fam = {("(3,2)", 1.): sum(q) - hu, ("(3,1)", 4.): sum(u) + 4 * hu, ("(3,1)", -2.): sum(d) - 2 * hu, ("(1,2)", 3.): sum(l) + 3 * hu + hd + hu, ("(1,1)", 6.): sum(e) - 6 * hu}
    for nm, y, I, J in species(M):
        if nm in ("(1,2)", "(3,2)"):                                     # mirrors with the opposite weak component
            J = np.flatnonzero((np.abs(6 * P @ M.Y + y) < .02) & (np.round(P @ M.w[0]) == -1) & (np.round(P @ M.c.T) == ((-1, 0) if nm == "(3,2)" else (0, 0))).all(1))
        n = 0
        for o in (True, False):
            a, b = net(X[I[odd[I] == o]], X[J[odd[J] == o]])
            n += min(len(a), len(b))
        t = X[I].sum() + X[J].sum() - fam.get((nm, float(y)), 0)
        if (nm, y) == ("(1,2)", 3.) and abs(hu + hd) > 1e-3:
            n -= 1                                                       # the light Higgs pair itself
        if n or abs(t) > 1e-2:
            out[f"{nm} {y:g}"] = [n, round(float(t), 2) + 0.]
    I = np.flatnonzero((np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.round(P @ M.w[0]) == 1))
    a = net(X[I], X[I])[0]
    if a:
        out["(1,2) 0"] = [len(a) / 2, round(float(X[I].sum()), 2)]
    return out


def lost(v, odd):
    """Extra pairs that never get a mass with every allowed value on: [(rep, 6Y, number)]."""
    M, P = v.M, v.M.P
    out = [(a, b, m) for a, b, _, m in pairs(v, odd) if m]
    I = np.flatnonzero((np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.abs(P @ M.w[0]) > .5))
    n = 0.
    for o in (True, False):
        A, B = (I[(np.round(P[I] @ M.w[0]) == s) & (odd[I] == o)] for s in (1, -1))
        n += (len(A) - v.match(v.table(A, B))) / 2
    return out + ([("(1,2)", 0., n)] if n else [])


def study(r, most=MOST, kmax=KMAX):
    M = load(r)
    C = centre(M)
    if not C:
        return {"stop": "charges not confinable"}
    for names, _ in C[:12]:
        v = Vac(M, names)
        if len(v.p) and v.solvable():
            break
    else:
        return {"stop": "no D = 0 with the confining groups whole"}
    _, X, Z = parities(M)
    a, seen, res, cnt = M.at, set(), [], Counter()
    tops = [(a["Q+"][i], a["u"][j], a["Hu-"][l]) for i, j, l in M.cubic(a["Q+"], a["u"], a["Hu-"])]
    fam = np.concatenate([a["N"], *[a[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")]])
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = odd[fam].tobytes()
        if k not in seen:
            seen.add(k)
            if any(odd[i] and odd[j] and not odd[h] for i, j, h in tops):
                res.append((odd, z))
    cnt["parities, cubic top"] = len(res)
    if len(res) > most:
        cnt["cut"] = 1
        res = [res[i] for i in np.random.default_rng(0).permutation(len(res))[:most]]
    hits, done, memo = {}, set(), {}
    for odd, z in res:
        k = odd[a["N"]].tobytes()
        if k not in memo:
            v = Even(M, odd, names)
            if not len(v.p) or not v.solvable():
                memo[k] = None
            else:
                v.prepare()
                memo[k] = (v, left(v), *cocircuits(v.p[v.i], kmax))
        if memo[k] is None:
            continue
        v, lo, cc, _ = memo[k]
        cnt["D = 0"] += 1
        if lo:
            continue
        cnt["no U(1) left"] += 1
        cnt["with a candidate X"] += bool(cc)
        p = v.p[v.i]
        for C, q in cc:
            x = np.linalg.lstsq(p, q, rcond=None)[0]
            f = M.P @ x
            s = 2 / np.abs(q[list(C)]).min()
            f, c = f * s, (q[list(C)] * s).tolist()
            fk = (np.round(np.abs(f), 3).tobytes(), odd[fam].tobytes())
            if fk in done:
                continue
            done.add(fk)
            best = F0 = None
            for F in families(M, odd, f, tops, c):
                j = judge(F, c)
                if j and (best is None or (j["majorana"] > 12, -min(j["QQQL"], j["uude"]), j["majorana"]) < (best["majorana"] > 12, -min(best["QQQL"], best["uude"]), best["majorana"])):
                    best, F0 = j, F
            if not best:
                continue
            cnt["hits"] += 1
            on = [i for i in range(len(p)) if i not in C]
            t = Torus(p[on], v.A)
            y = 3 * f                                                   # charges in units where a value has 6
            best |= {"QQQL, uude over all copies": copies(M, odd, f, c), "values": [round(z, 3) for z in c], "fields": [[int(i) for i in v.kinds[v.i[k]]] for k in C], "kinds on": len(p), "least size of the largest breaking value": round(v.T.largest(list(C), v.b), 4), "D = 0 with X exact": t.least(np.zeros(len(on)), v.b) is not None,
                     "anomaly (weak, colour, grav)": [round(float((f * ((M.P @ g[0])**2)).sum()), 3) for g in (M.w, M.c)] + [round(float(f.sum()), 3)],
                     "massless while X is exact": massless(M, odd, f, F0), "parity is X mod 2": bool(np.abs(y - np.round(y)).max() < 1e-2 and ((np.round(y).astype(int) % 2 == 1) == odd).all()), "z": z.tolist(), "X": (x * s).tolist()}
            key = json.dumps([best[k] for k in ("QQQL", "uude", "QQQL, uude over all copies", "majorana", "mu", "uniform", "D = 0 with X exact", "massless while X is exact")])
            o = hits.setdefault(key, best | {"times": 0, "never massive": None})
            o["times"] += 1
            if o["never massive"] != [] and o["times"] <= TRIES:             # a parity with every pair massive, a bounded number of tries
                n = lost(v, odd)
                if o["never massive"] is None or sum(x[2] for x in n) < sum(x[2] for x in o["never massive"]):
                    hits[key] = best | {"times": o["times"], "never massive": n}
    out = {"confining": names, "counts": dict(cnt)}
    out["hits"] = sorted(hits.values(), key=lambda h: (len(h["never massive"]) > 0, not h["D = 0 with X exact"] and min(h["QQQL, uude over all copies"]) < 99, h["majorana"] > 12, len(h["values"]), -min(h["QQQL"], h["uude"]), h["mu"] == 0))[:12]
    out["exact"] = sum(min(h["QQQL, uude over all copies"]) > 98 for h in hits.values())
    return out


if __name__ == "__main__":
    D, res, t0 = json.load(open(sys.argv[2]))["rows"], [], time.time()
    ms = sys.argv[3] if len(sys.argv) > 3 else "1e+09"
    ls = sys.argv[4].split(",") if len(sys.argv) > 4 and sys.argv[4] != "-" else None
    most = int(sys.argv[5]) if len(sys.argv) > 5 else MOST
    TRIES = 6 if most == MOST else most
    D = [r for r in D if (ms == "all" or r["forces"][ms]) and r["ranks"]["up"][0] > 0 and (ls is None or r["list"] in ls)]
    tot = Counter()
    for i, r in enumerate(D):
        o = study(r, most)
        res.append(r | o)
        n, h = o.get("counts", {}), o.get("hits", [])
        tot["strings"] += 1
        for k in ("parities, cubic top", "D = 0", "no U(1) left", "with a candidate X", "hits"):
            tot[k] += n.get(k, 0) > 0
        tot["hits, D = 0 with X exact"] += any(x["D = 0 with X exact"] for x in h)
        tot["the same, Majorana"] += any(x["D = 0 with X exact"] and x["majorana"] < 13 for x in h)
        print(i, len(D), r["list"], r.get("V", r.get("l")), round(r["kY"], 3), r.get("extra [Q, u, d, H, e]"), o.get("stop", ""), n, [(x["never massive"], x["QQQL"], x["uude"], x["QQQL, uude over all copies"], x["majorana"], x["mu"], x["values"], x["D = 0 with X exact"], x["massless while X is exact"]) for x in h[:2]], round(time.time() - t0), flush=True)
        json.dump({"count": dict(tot), "rows": res}, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
    print(dict(tot))
