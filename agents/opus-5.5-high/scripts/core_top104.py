# ruff: noqa: E501, E731, E741, B023
r"""core-top104: with field 104.0 on, can 51.0, the doublet of the exact top coupling, be the light Higgs of M1 (551D40AD725A)?  (report core-top104.md, R15640 to R15659; criterion written before: core-top104-criterion.md)

lifts        : every mass product 51.0 H_d of one, two or three values, of ANY neutral field, that contains 104.0 or 104.1, with its coefficient
points       : the block of doublets at the stored points of core-dpair with 104.0 on; weight of 51.0 in the light vector when ONE entry is tuned, sizes only and with every size a factor 3 either way
sets SECS    : the 514 stored supports with 104.0 added: D = 0, extra U(1), one-term equations to seven fields; resumable -> WORK/sets104.json
blocks SECS  : of those that keep everything, values in every entry of the block (by charges) and the mixture after one tuning; resumable -> WORK/blocks104.json
room         : is that tuning available?  the same sets without 3.0, least 3.0 by D = 0, and the room that D = 0 leaves at P1, P2
one K        : the set of the list whose mixture fits: its block, its other masses by charges, what D = 0 allows
zero         : why the product that gave the top at P1 and P2 has no coefficient
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=<folder> OUT=<folder> PYTHONPATH=../../../src:. python core_top104.py <command>
"""
import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import core_fair1 as c
import core_lighthiggs as l
import numpy as np
from scipy.optimize import linprog

MINE, BIG = Path(__file__).resolve().parents[1] / "data" / "core_top104.json", 1e4
TOP = ("34.0", "98.0", "51.0")
J = lambda n: c.m.c.name.index(n)
A, F = c.WORK / "sets104.json", c.WORK / "blocks104.json"


def store(**new):
    d = json.loads(MINE.read_text()) if MINE.exists() else {}
    MINE.write_text(json.dumps(d | new, indent=0) + "\n")


def lifts():
    import m1_m4_physics as ph
    G, q, out = c.gr.Terms(str(c.SCR / "L.pkl"), 0, c.nm), ph.Physics(None, None, None, 100, True, c.mv.Zero(str(c.SCR / "L.pkl"), c.nm, 3)), []
    for h in c.T["H"]:
        for d in c.T["L"]:
            for k in (1, 2, 3):
                for r in G.rows([h, d], k):
                    n = [c.nm[i] for i in r]
                    if c.m.c.name[h] == "51.0" and any(x[:4] == "104." for x in n):
                        out.append([c.m.c.name[d], " ".join(n), round(float(abs(q.coef([h, d, *(G.on[i] for i in r)], 2))), 3) if k < 3 else None])
    for z in sorted(out, key=lambda z: (len(z[1].split()), z)):
        print("51.0", *z)
    print("products of 51.0 with 104.0 or 104.1 to three values:", Counter(len(z[1].split()) for z in out))
    store(lifts=out)


def on104(k, S, less=()):
    return sorted({*(c.at[n] for n in S[k]["on"].split()), c.at["104.0"]} - {c.at[n] for n in less})


def room(top=".5"):
    """is the tuning available?  (a) the sets whose mixture fits, without 3.0: D = 0, extra U(1), one-term equations; (b) least 3.0 that D = 0 allows; (c) the 38 fields of P1, P2: largest ratio of the entries 14.0 39.1 and 51.0 39.1 that D = 0 (22 charges) allows"""
    S, B, n, low, small, q4 = json.loads((c.HERE / "core_lighthiggs_closing.json").read_text())["sets"], json.loads(F.read_text()), Counter(), Counter(), Counter(), {}
    def least(on, v104=.05):
        q = c.RAWQ[[c.back[i] for i in on]] / 432.
        r = linprog((np.array(on) == c.at["3.0"]).astype(float), A_eq=q.T, b_eq=-c.TR, bounds=[(v104**2,) * 2 if i == c.at["104.0"] else (0, float(top)**2) for i in on])
        return round(float(r.fun)**.5, 2) if r.status == 0 else None
    for k, z in B.items():
        on, N = on104(k, S), np.array(z["orders"])
        a = z["Hu"].index("51.0")
        j = [i for i, d in enumerate(z["Hd"]) if N[a, i] == 2]
        fixed = mix(N, a, [(a, i) for i in j])                                  # entries 51.0 H_d = 3.0 104.0 not tuned
        q4[k] = fixed
        n["3.0 on" if c.at["3.0"] in on else "3.0 off", "parity" if z["parity and nine masses, by classes"] else "no parity", "fits" if z["mix"] and z["mix"][0] < 2 else "does not", None if fixed is None else fixed[0]] += 1
        if c.at["3.0"] in on:
            small[least(on)] += 1
            if z["mix"] and z["mix"][0] < 2:
                o = on104(k, S, ("3.0",))
                b = c.ct.cone(o)
                d = b is not None and len(b) == len(o)
                low["D = 0" if d else "no D = 0", str(l.lone(o)) if d else "-"] += 1
    print("(3.0, parity, mixture as written, values lost if 3.0 104.0 is not tuned): sets", *sorted(n.items(), key=str), "sets that fit, without 3.0:", *low.items(), "least 3.0 by D = 0 at 104.0 = 0.05:", *sorted(small.items(), key=str), sep="\n   ")
    P, out = [i for i in json.loads((c.HERE / "core_dpair.json").read_text())["P1+0.05"]["names"] if i not in ("94.1", "87.1", "124.0")], {}
    q, ix = c.RAWQ[[c.back[c.at[i]] for i in P]] / 432., [P.index(i) for i in ("2.0", "65.0", "80.0")]
    for v in (.05, .2):
        b = [(v**2,) * 2 if i == "104.0" else (0, float(top)**2) for i in P]
        x = np.mean([linprog(-np.eye(len(P))[i], A_eq=q.T, b_eq=-c.TR, bounds=b).x for i in ix], 0)
        for k in range(300):                                                    # Frank-Wolfe on the sum of logarithms
            g = np.zeros(len(P))
            g[ix] = 1 / np.maximum(x[ix], 1e-12)
            x += (linprog(-g, A_eq=q.T, b_eq=-c.TR, bounds=b).x - x) * 2 / (k + 3)
        out[v] = round(15.69 * float(x[ix].prod()**.5) / 1.987 / v, 2)
    print("38 fields of P1, P2: largest (14.0 39.1) / (51.0 39.1) by D = 0 alone, size of the four-value coefficient 15.69 assumed:", out)
    store(room={"sets": [[*k, v] for k, v in n.items()], "without 3.0": [[*k, v] for k, v in low.items()], "least 3.0": [[k, v] for k, v in small.items()], "largest ratio by D": out},
          blocks={k: z | {"mix without tuning 3.0 104.0": q4[k]} for k, z in B.items()}, sets=json.loads(A.read_text()))


def one(k="283"):
    """the set whose mixture fits without touching 3.0 104.0: short products of its block with coefficients, every other mass by charges, and what D = 0 allows"""
    import m1_m4_physics as ph
    S, z = json.loads((c.HERE / "core_lighthiggs_closing.json").read_text())["sets"], json.loads(F.read_text())[k]
    on, H, L = on104(k, S), c.T["H"], c.T["L"]
    nm = [c.nm[i] for i in on]
    G, q, out = c.gr.Terms(str(c.SCR / "L.pkl"), 0, nm), ph.Physics(None, None, None, 100, True, c.mv.Zero(str(c.SCR / "L.pkl"), nm, 3)), {"on": nm, "stored, without 104.0": S[k]}
    for h, d in itertools.product(z["Hu"], z["Hd"]):
        if r := [[" ".join(nm[i] for i in r), round(float(abs(q.coef([J(h), J(d), *(G.on[i] for i in r)], 2))), 3)] for n in range(1, 5) for r in G.rows([J(h), J(d)], n)]:
            out[f"{h} {d}"] = r
    out["exact top coupling allowed"] = bool(G.c.allowed([J(n) for n in TOP]))
    U, D = [H.index(J(n)) for n in z["Hu"]], [L.index(J(n)) for n in z["Hd"]]
    M, stop, _ = l.charge_orders(on, U, D, secs=.5)
    ho, lep = [i for i in range(len(H)) if i not in U], [i for i in range(len(L)) if i not in D]
    out |= {"block": l.match(M["L"][np.ix_(U, D)]), "odd L": l.match(M["L"][np.ix_(ho, lep)]), "stopped": stop} | {x: l.match(M[x]) for x in "Qde8W"}
    out["light"] = c.Orders.__new__(c.Orders).one({x: np.where(v < BIG, v, c.BIG) for x, v in M.items()}, U, D)
    out["50.0 30.1, values"] = float(M["d"][c.T["db"].index(J("50.0")) if J("50.0") in c.T["db"] else 0, c.T["d"].index(J("30.1"))]) if J("30.1") in c.T["d"] else None
    A_ = c.RAWQ[[c.back[i] for i in on]] / 432.
    for v in (.02, .05, .1, .2):                                                 # largest r with 1.405 v7 v111 = r 1.987 v3 v104: 3.0 on a grid, the product of the other two by Frank-Wolfe
        best = 0.
        for v3 in (.02, .05, .1, .15, .2, .25, .3, .4):
            b = [(v**2,) * 2 if n == "104.0" else (v3**2,) * 2 if n == "3.0" else (1e-6, .25) for n in nm]
            ix, f = [nm.index("7.0"), nm.index("111.0")], lambda w: linprog(w, A_eq=A_.T, b_eq=-c.TR, bounds=b)
            r = [f(-np.eye(len(nm))[i]) for i in ix]
            if any(y.status for y in r):
                continue
            x = (r[0].x + r[1].x) / 2
            for i in range(60):
                g = np.zeros(len(nm))
                g[ix] = 1 / np.maximum(x[ix], 1e-9)
                x += (f(-g).x - x) * 2 / (i + 3)
            best = max(best, 1.405 * float(x[ix].prod()**.5) / (1.987 * v3 * v))
        out.setdefault("largest 37.0 39.1 / 51.0 39.1 by D = 0", {})[v] = round(best, 2)
    for x, v in out.items():
        print(x, v)
    store(**{f"set {k}": out})


def zero():
    """the product 41.0 42.0 14.0 52.0 109.0 131.0: scalar products of the momenta, and the integrand with 41.0 and 42.0 exchanged (needs core_topmass.py of the branch core-topmass)"""
    import core_m1ideal as I
    import core_m1vac as v
    import core_topmass as tm
    out = {}
    for case in ("top", "pair0"):
        w, m = tm.names(*tm.FOUR[case]).split(), v.M1()
        al = m.amp.al
        t, E = [x for x in w if al.tw[m.idx[x]]], np.array([al.e(al.vec(m.idx[n])) for n in w])
        G, i, j = E[:, :22] @ (al.met[:22, :22] / 432**2) @ E[:, :22].T, w.index(t[0]), w.index(t[1])
        p = list(range(len(w)))
        p[i], p[j] = j, i
        same = bool(np.allclose(G, G[np.ix_(p, p)]) and np.allclose(E[i, 22:], E[j, 22:]))
        I.TEN[case] = (" ".join(t), " ".join(x for x in w if x not in t))
        I.table(case, 0)
        e, r = I.Eng(case), np.random.default_rng(1)
        z = r.normal(size=(e.n + 1, 200)) + 1j * r.normal(size=(e.n + 1, 200))
        x, y = z[0], z[1:]
        q = e.corr(x / (x - 1), list((x - y) / (x - 1))) * abs(x - 1)**(-4. - 2 * e.n) / e.corr(x, list(y))
        out[case] = {"exchanged": t[:2], "same momenta products": same, "ratio of the integrand, median": [float(np.nanmedian(q.real)), float(np.nanmedian(abs(q.imag)))], "largest distance from -1, 90 per cent of the points": float(np.nanquantile(abs(q + 1), .9))}
        print(case, w, out[case])
    store(zero=out)


def null(M):
    """light vector when column j is the one tuned: orthogonal to the others.  M real sizes, phases free: returned as sizes of the minors (largest term, 2 x 2 or less)"""
    n = len(M)
    return [max((np.prod([M[r, k] for r, k in zip(p, range(n - 1), strict=True)]) for p in itertools.permutations([r for r in range(n) if r != i])), default=1.) for i in range(n)]


def points():
    import core_dpair as D
    import m1_m4_physics as ph
    D.base()
    st, out = json.loads((c.HERE / "core_dpair.json").read_text()), {}
    U, L = l.EVEN_H, l.EVEN_L
    for tag, z in st.items():
        if not (isinstance(z, dict) and "draws" in z):
            continue
        G, y = c.gr.Terms(str(c.SCR / "L.pkl"), 0, z["names"]), np.array(z["log values"], float)
        v, q = np.exp(y[:, 0]), ph.Physics(None, None, None, 100, True, c.mv.Zero(str(c.SCR / "L.pkl"), z["names"], 3))
        M, W = np.zeros((3, 3)), [["-"] * 3 for _ in U]
        for (i, h), (j, d) in itertools.product(enumerate(U), enumerate(L)):
            for k in range(6):
                for r in G.rows([J(h), J(d)], k):
                    a = float(abs(q.coef([J(h), J(d), *(G.on[t] for t in r)], 2)) * np.prod([v[t] for t in r]))
                    if a > M[i, j]:
                        M[i, j], W[i][j] = a, " ".join(z["names"][t] for t in r)
        def weight(M):
            """largest over the tuned entry: (weight of 51.0, tuned entry, size it needs / natural size)"""
            w = []
            for j in range(3):
                h = np.array(null(np.delete(M, j, 1)))
                if h[2] == 0:
                    continue
                for i in range(3):
                    if M[i, j] > 0 and h[i] > 0:
                        need = max(h[r] * M[r, j] for r in range(3) if r != i) / h[i] / M[i, j]
                        w.append((h[2]**2 / (h**2).sum(), U[i] + " " + L[j], need))
            return max((t for t in w if t[2] <= 3), default=None)
        best = max((x for s in itertools.product((1 / 3, 3), repeat=9) if (x := weight(M * np.reshape(s, (3, 3))))), key=lambda t: t[0])
        out[tag] = {"sizes, rows 14.0 37.0 51.0": [[float(f"{x:.2g}") for x in r] for r in M], "products": W, "weight of 51.0": weight(M), "best, sizes free by a factor 3": best}
        print(tag, *[f"{h} | " + " | ".join(f"{x:.1e} ({p})" for x, p in zip(r, w, strict=True)) for h, r, w in zip(U, M, W, strict=True)], f"weight of 51.0 after one tuning {weight(M)}", f"sizes free by a factor 3: {best}", sep="\n   ", flush=True)
    store(points=out)


def sets(secs="50"):
    done, t0 = json.loads(A.read_text()) if A.exists() else {}, time.time()
    S = json.loads((c.HERE / "core_lighthiggs_closing.json").read_text())["sets"]
    for k, z in S.items():
        if k in done:
            continue
        if time.time() - t0 > float(secs):
            break
        old = [c.at[n] for n in z["on"].split()]
        on = sorted({*old, c.at["104.0"]})
        r = {"had 104.0": len(on) == len(old), "104.1": c.at["104.1"] in old}
        b = c.ct.cone(on)
        r["D"], r["U1"] = b is not None and len(b) == len(on), int(c.ct.leftover(on)[0])
        r["lone"] = l.lone(on) if r["D"] and not r["U1"] else None
        done[k] = r
    A.write_text(json.dumps(done))
    print(len(done), "of", len(S), "| {(had 104.0, has 104.1, D = 0, extra U(1), first one-term equation): sets}", sorted(Counter((r["had 104.0"], r["104.1"], r["D"], r["U1"], str(r["lone"] and r["lone"][0])) for r in done.values()).items()), round(time.time() - t0), "s")


def mix(N, a, fixed=()):
    """orders N (rows H_u, columns H_d; BIG = no product under 25 values), a = row of 51.0.  After tuning one entry (i, j) the light vector is orthogonal to the other columns:
    (values that 51.0 loses to the best doublet, or that the tuned entry would exceed its natural size, the larger; loss alone; entry), the best case; None if 51.0 has no part in any light vector"""
    n, m, out = *N.shape, []
    cost = lambda X: 0. if not X.size else X[l.lsa(X)].sum() if min(X.shape) == len(X) else BIG
    for j in range(m):
        K = np.delete(N, j, 1)
        if n < m and cost(K) < BIG:                                        # the other columns already pair every H_u: no single entry leaves one light
            continue
        h = np.array([cost(np.delete(K, i, 0)) for i in range(n)])
        for i in range(n):
            if (i, j) not in fixed and h[a] < BIG and N[i, j] < BIG and h[i] < BIG:
                need = min([h[r] + N[r, j] for r in range(n) if r != i] or [np.inf]) - h[i]
                out.append((float(max(h[a] - h.min(), N[i, j] - need, 0)), float(h[a] - h.min()), (i, j)))
    return min(out, default=None)


def under(q, r, most=24, secs=2.):
    """least number of values with charge r if it is at most MOST; BIG if there is none; (value, proved)"""
    L, r = q.L, np.array(r, float)
    z = l.milp(np.r_[np.ones(q.n), np.zeros(L.k)], constraints=[l.LinearConstraint(L.a, r, r), l.LinearConstraint(np.r_[np.ones(q.n), np.zeros(L.k)], 0, most)], integrality=np.ones(q.n + L.k),
               bounds=l.Bounds(np.r_[np.zeros(q.n), np.full(L.k, -1e4)], np.r_[np.full(q.n, most), np.full(L.k, 1e4)]), options={"time_limit": secs})
    return (BIG, True) if z.status == 2 else (float(round(z.fun)), True) if z.status == 0 else (float(np.ceil((z.mip_dual_bound or 0) - 1e-6)), False)


def blocks(secs="45"):
    done, t0, x = json.loads(F.read_text()) if F.exists() else {}, time.time(), c.m.x
    S, R = json.loads((c.HERE / "core_lighthiggs_closing.json").read_text())["sets"], json.loads(A.read_text())
    H, L, T, name = c.T["H"], c.T["L"], c.T, c.m.c.name
    for k, r in R.items():
        if k in done or not r["lone"] or r["lone"][0] is not None:
            continue
        if time.time() - t0 > float(secs):
            break
        on = sorted({*(c.at[n] for n in S[k]["on"].split()), c.at["104.0"]})
        q, lat, open_, memo = l.Charges(on), c.m.lattice(c.ct.neu[on]), [0], {}
        red = lambda v: c.reduce(lat, v)
        w, h51 = red(c.m.t), red(x[J("51.0")])
        U, D = [j for j in H if red(x[j]) == h51], [j for j in L if red(x[j] + x[J("51.0")]) == w]
        def cost(*g):
            t = c.m.t - sum(x[j] for j in g)
            if red(t) != red(0 * t):
                return BIG
            if (key := tuple(t.tolist())) not in memo:
                memo[key], ok = under(q, t)
                open_[0] += not ok
            return memo[key]
        N, a = np.array([[cost(u, d) for d in D] for u in U]).reshape(len(U), len(D)), U.index(J("51.0"))
        q4, z = {name[j]: cost(T["Qb"][0], j) for j in T["Q"]}, c.look(lat)["higgs"]
        done[k] = {"Hu": [name[j] for j in U], "Hd": [name[j] for j in D], "orders": N.tolist(), "not proved": open_[0], "Q": q4, "parity and nine masses, by classes": any(map(c.chosen, z)), "conditions": len(D) - len(U) + 1,
                   "row of 51.0, least": float(N[a].min()), "34.0 loses": max(0., min(v for n, v in q4.items() if n != "34.0") - q4["34.0"]), "mix": mix(N, a)}
        F.write_text(json.dumps(done))
    n = sum(bool(r["lone"]) and r["lone"][0] is None for r in R.values())
    count = Counter((z["parity and nine masses, by classes"], len(z["Hu"]), len(z["Hd"]), z["row of 51.0, least"], z["mix"] and z["mix"][0], z["34.0 loses"]) for z in done.values())
    print(len(done), "of", n, "| not proved", sum(z["not proved"] for z in done.values()), "| (parity kept, H_u, H_d, least values in a mass of 51.0, values lost after one tuning, 34.0 loses): sets", *sorted(count.items(), key=str), round(time.time() - t0), sep="\n   ")


if __name__ == "__main__":
    c.load()
    globals()[sys.argv[1]](*sys.argv[2:])
