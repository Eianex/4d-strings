# ruff: noqa: E501, E741
"""Directions of M30 whose light Higgs contains the doublets of top, bottom and tau  (task m30-direction)

clean set: D = 0 (hidden groups included, no two fields joined by a root), every F zero term by term up to six fields (or five).  F = 0 beyond that is NOT solved.
Orders: least number of neutral values (fine rule, necessary; sizes not computed).  Exponent of y: power of a common value eps, from the cheapest assignment (tropical determinant).
Run: python m30_direction.py CACHE.pkl sample SEED N OUT.pkl | score OUT.pkl ... | study NAME
"""

import itertools
import pickle
import sys
import time
from collections import defaultdict

import mpmath as mp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp
from scipy.sparse import coo_matrix
from sixth_shifts_orders import least

lsa = linear_sum_assignment
ms, tab, W, E = pickle.load(open(sys.argv[1], "rb"))
s, M, odd, inv = ms.s, ms.M, ms.odd, np.argsort(ms.perm)
right = {}
for _i in E:
    right.setdefault(tuple(np.round(np.r_[s.q[_i], s.H[_i]] * 1000).astype(int) + 0), []).append(_i)
RS = {tuple(r) for r in np.round(s.gauge * 1000).astype(int).tolist()}
RP = [(v[a], v[b]) for v in right.values() for a in range(len(v)) for b in range(a) if tuple(np.round((s.P[v[a]] - s.P[v[b]]) * 1000).astype(int).tolist()) in RS]
pos = {f: i for i, f in enumerate(E)}
n = len(E)
Q12 = s.P[E] @ np.linalg.svd(s.P[E], full_matrices=False)[2][:12].T


def solve(top=6, force=(), off=(), anyof=(), notboth=(), cuts=(), time_limit=100, least=2e-3, weights=None, extra=(), field=None):
    mass = []
    S = set()
    for (nm, par), (_a, _b, e) in tab.items():
        if (nm, par) == ("H", 0):
            continue
        d = defaultdict(set)
        for x, y, f, _c, p in e:
            if not p:
                d[x, y].add(frozenset(f))
        for (x, y), l in d.items():
            mass.append(((nm, par), x, y, l))
            S |= l
    S = list(S)
    zi = {x: 2 * n + k for k, x in enumerate(S)}
    nm0 = 2 * n + len(S)
    nv = nm0 + len(mass)
    r, c, v, lo, hi = [], [], [], [], []
    k = 0

    def add(d, a, b):
        nonlocal k
        for i, x in d.items():
            r.append(k)
            c.append(i)
            v.append(x)
        lo.append(a)
        hi.append(b)
        k += 1

    for x in S:
        for f in x:
            add({zi[x]: 1, pos[f]: -1}, -np.inf, 0)
    for o in range(3, top + 1):
        for t in W[o]:
            d = defaultdict(int)
            for f in t:
                d[pos[f]] += 1
            add(dict(d), 0, o - 2)
    for a, b in [*RP, *notboth]:
        add({pos[a]: 1, pos[b]: 1}, 0, 1)
    for t in cuts:
        add({pos[f]: 1 for f in t}, 0, len(t) - 1)
    for d, a, b in extra:
        add({pos[f]: x for f, x in d.items()}, a, b)
    for j in range(12):
        add({n + i: Q12[i, j] for i in range(n) if abs(Q12[i, j]) > 1e-9}, 0, 0)
    for i in range(n):
        add({n + i: 1, i: -1}, -np.inf, 0)
        add({n + i: 1, i: -least}, 0, np.inf)
    for g in anyof:
        add({pos[f]: 1 for f in g}, 1, np.inf)
    use = defaultdict(list)
    for e, (q, x, y, l) in enumerate(mass):
        d = {zi[z]: -1 for z in l}
        d[nm0 + e] = 1
        add(d, -np.inf, 0)
        use[q, 0, x].append(e)
        use[q, 1, y].append(e)
    for l in use.values():
        add({nm0 + e: 1 for e in l}, 0, 1)
    lb, ub = np.zeros(nv), np.ones(nv)
    for f in force:
        lb[pos[f]] = 1
    for f in off:
        ub[pos[f]] = 0
    c0 = np.zeros(nv)
    c0[:n] = -1e-2
    if field is not None:
        c0[:n] = field
    for e, (q, *_) in enumerate(mass):
        c0[nm0 + e] = -(weights or {}).get(q[0], 1)
    integ = np.zeros(nv)
    integ[:n] = 1
    z = milp(c0, constraints=LinearConstraint(coo_matrix((v, (r, c)), shape=(k, nv)).tocsr(), lo, hi), bounds=Bounds(lb, ub), integrality=integ, options={"time_limit": time_limit, "mip_rel_gap": 0.01})
    if z.x is None:
        return z.status, None
    on = [E[i] for i in range(n) if z.x[i] > 0.5]
    got = defaultdict(float)
    for e, (q, *_) in enumerate(mass):
        got[q] += z.x[nm0 + e]
    return z.status, {"on": on, "X": [round(float(z.x[n + pos[f]]), 4) for f in on], "rank": int(np.linalg.matrix_rank(s.P[on], tol=1e-6)), "mass": {f"{a}{b}": round(g, 1) for (a, b), g in got.items()}}


# light Hd contains 154: nothing but row 129 may give it a mass of two values
NB = [(174, 303), (175, 302), (183, 264), (184, 263), (81, 184), (89, 175), (81, 183), (89, 174)]


def order(fs, on, top=14):
    return least(M, [np.array([int(inv[i])]) for i in fs], np.array([int(inv[i]) for i in on]), top)[0]


def table(a, b, on, extra=(), top=14):
    T = np.full((len(a), len(b)), 99)
    for x, i in enumerate(a):
        for y, j in enumerate(b):
            z = order((i, j, *extra), on, top)
            T[x, y] = 99 if z is None else z
    return T


def assign(T):
    i, j = lsa(T.astype(float))
    return int(T[i, j].sum()), [(int(a), int(b), int(T[a, b])) for a, b in zip(i, j, strict=False)]


def higgs(T, a, b):
    tot, _ = assign(T)
    r = [(assign(np.delete(np.delete(T, x, 0), y, 1))[0], a[x], b[y]) for x in range(len(a)) for y in range(len(b))]
    m = min(r)[0]
    return {"det": tot, "seven": m, "light": [x[1:] for x in r if x[0] == m], "mu order": tot - m}


def exps(T, a, b):
    A = np.array([[assign(np.delete(np.delete(T, x, 0), y, 1))[0] for y in range(len(b))] for x in range(len(a))])
    m = A.min()
    six = min(assign(np.delete(np.delete(T, [x, X], 0), [y, Y], 1))[0] for x in range(8) for X in range(x) for y in range(8) for Y in range(y))
    hu = {i: int(v - m) for i, v in zip(a, A.min(1), strict=False)}
    hd = {i: int(v - m) for i, v in zip(b, A.min(0), strict=False)}
    return {"mu": assign(T)[0] - int(m), "next": int(m) - six, "top": min(hu[245], hu[246]), "b": hd[154], "tau": min(hd[324], hd[325]), "Hu": hu, "Hd": hd}


SU = dict(off=[365], an=[(356, 360, 364), (355, 359, 363)], nb=[(363, 364), (359, 360), (355, 356)])

SETS = {
    "D1": [11, 34, 58, 89, 93, 96, 136, 173, 176, 279, 280, 283, 302, 356, 363, 374, 380, 382, 429],
    "D2": [9, 32, 60, 89, 92, 97, 136, 173, 177, 279, 280, 283, 303, 355, 364, 375, 380, 382, 428, 429],
    "D3": [11, 20, 31, 58, 89, 93, 136, 172, 176, 184, 264, 274, 286, 302, 359, 364, 374, 380, 382, 428, 429],
    "D4": [11, 20, 32, 57, 89, 93, 136, 172, 183, 273, 286, 302, 303, 359, 364, 375, 379, 381, 429],
}


def lightrows(T, a):
    """exponent with which each row enters the light space (more rows than columns)."""
    m = assign(T)[0]
    return {i: (assign(np.delete(T, x, 0))[0] - m) for x, i in enumerate(a)}


odd_L = [i for i in s.comp(("1", 2, -3), (0, 0), -1) if odd[i]]
up = tab["H", 1][1]
wk = s.weak[0]
part = {}  # L with T3 = -1  ->  same doublet, T3 = +1
for i in odd_L:
    j = [k for k in up if min(np.abs(s.P[k] - s.P[i] - wk).max(), np.abs(s.P[k] - s.P[i] + wk).max()) < 1e-6 and np.abs(s.q[k] - s.q[i]).max() < 1e-6 and np.abs(s.H[k] - s.H[i]).max() < 1e-6]
    assert len(j) == 1
    part[i] = j[0]


def score(on, top=16, T=None):
    a, b, _ = tab["H", 0]
    T = table(a, b, on, top=top) if T is None else T
    x = exps(T, a, b)
    out = {k: x[k] for k in ("mu", "next")}
    lr = {}
    for k in (("u", 1), ("d", 1), ("e", 1), ("H", 1)):
        a, b, _ = tab[k]
        U = table(a, b, on, top=top)
        out[k[0] if k[0] != "H" else "L"] = sorted(z[2] for z in assign(U)[1])
        lr[k[0]] = lightrows(U, a) if k[0] != "H" else lightrows(U.T, b)
    for k in (("d", 0), ("u", 0), ("Q", 0), ("e", 0)):
        a, b, _ = tab[k]
        out[k[0] + "+"] = sorted(z[2] for z in assign(table(a, b, on, top=top))[1])
    hu, hd = x["Hu"], x["Hd"]
    out["yt"] = min(lr["u"][316] + hu[246], lr["u"][317] + hu[245])
    out["yb"] = min(lr["d"][406] + hd[155], lr["d"][407] + hd[154])
    out["ytau"] = lr["e"][352] + min(lr["H"][part[347]] + hd[324], lr["H"][part[346]] + hd[325])
    out["light"] = {"Hu": hu, "Hd": hd, **lr}
    return out


BIG = 99


def F(on, cands, top=14):
    o = {}
    for i in cands:
        z = order((i,), on, top)
        o[i] = z
    return o


def study(on, top=12, ops=True):
    t0 = time.time()
    a, b, _ = tab["H", 0]
    TH = table(a, b, on, top=20)
    x = exps(TH, a, b)
    hu, hd = x["Hu"], x["Hd"]
    print("mu", x["mu"], "next pair", x["next"], "Hu", {k: v for k, v in hu.items() if v < 4}, "Hd", {k: v for k, v in hd.items() if v < 4})
    Q = s.comp(("3", 2, 1), (1, 0), 1)
    Q = [i for i in Q if odd[i]]
    Qd = [i for i in s.comp(("3", 2, 1), (1, 0), -1) if odd[i]]

    def yuk(rows, cols, H):
        T = np.full((len(rows), len(cols)), BIG)
        for h, eh in H.items():
            if eh > 6:
                continue
            T = np.minimum(T, table(rows, cols, on, extra=(h,), top=top) + eh)
        return T

    out = {}

    def spectrum(name, Y, m):  # rows: matter left (3) ; mass rows m (mirrors)
        B = np.vstack([Y, m])
        n0 = assign(m)[0]
        full = [min(assign(B[[*c, *range(len(Y), len(B))]])[0] for c in itertools.combinations(range(len(Y)), k)) for k in (1, 2, 3)]
        full = [full[0] - n0, full[1] - full[0], full[2] - full[1]]
        print(name, "orders of the three masses", full)
        out[name] = full

    U, Ub, _ = tab["u", 1]
    D, Db, _ = tab["d", 1]
    mu_ = table(U, Ub, on, top=16).T
    md_ = table(D, Db, on, top=16).T
    lu, ld = lightrows(mu_.T, U), lightrows(md_.T, D)
    Yu, Yd = yuk(Q, U, hu), yuk(Qd, D, hd)
    print("u light", {k: v for k, v in lu.items() if v < 4}, "d light", {k: v for k, v in ld.items() if v < 4})
    print("Y_u (rows Q", Q, ")\n", np.minimum(Yu + np.array([lu[i] for i in U]), 99), "\nY_d\n", np.minimum(Yd + np.array([ld[i] for i in D]), 99))
    spectrum("up", Yu, mu_)
    spectrum("down", Yd, md_)
    e, eb, _ = tab["e", 1]
    Lb, Lp, _ = tab["H", 1]
    Lm = [{v: k for k, v in part.items()}[i] for i in Lp]  # L with T3 -1 in the order of its partners
    me = table(e, eb, on, top=16)
    mL = table(Lb, Lp, on, top=16)
    Ye = yuk(e, Lm, hd)
    le, lL = lightrows(me, e), lightrows(mL.T, Lp)
    # rows: e (14) | Lb (10); columns: L (13) | eb (11).  take k of the light ones: remove 3-k rows of e and columns of L
    n0 = assign(np.block([[me]]))[0] + assign(mL)[0]
    B = np.block([[Ye, me], [mL, np.full((len(Lb), len(eb)), BIG * 3)]])

    def dk(k):
        # append 3-k free slots: dummy rows/columns of cost 0 that absorb the light e and L left out
        d = 3 - k
        C = np.full((len(B) + d, len(B) + d), BIG * 3)
        C[: len(B), : len(B)] = B
        for q in range(d):
            C[len(B) + q, : len(Lm)] = 0
            C[: len(e), len(B) + q] = 0
        return assign(C)[0]

    v = [dk(k) - n0 for k in range(4)]
    print("lepton orders", [v[i + 1] - v[i] for i in range(3)], "check", v[0])
    out["lepton"] = [v[i + 1] - v[i] for i in range(3)]
    print("e light", {k: v for k, v in le.items() if v < 4}, "L light", {Lm[Lp.index(k)]: v for k, v in lL.items() if v < 4}, round(time.time() - t0), "s", flush=True)
    N = [i for i in s.comp(("1", 1, 0), (0, 0), 0)]
    Fo = F(on, [i for i in N if not odd[i]])
    print("F terms: least number of values", sorted(collections_count(Fo).items(), key=str))
    out["F"] = collections_count(Fo)
    No = [i for i in N if odd[i]]
    NN = table(No, No, on, top=8)
    LN = np.full((len(Lp), len(No)), BIG)
    for h, eh in hu.items():
        if eh <= 4:
            LN = np.minimum(LN, table(Lp, No, on, extra=(h,), top=8) + eh)
    r = len(No)
    sym = np.where(np.minimum(NN, NN.T) < 99, np.minimum(NN, NN.T), BIG * 3)
    rN = sum(x[2] < 99 for x in assign(sym)[1])
    BB = np.full((23 + r, 23 + r), BIG * 3)
    nL = len(Lp)
    mm = np.where(mL < 99, mL, BIG * 3)
    BB[:nL, nL : nL + 10] = mm.T
    BB[nL : nL + 10, :nL] = mm
    ln = np.where(LN < 99, LN, BIG * 3)
    BB[:nL, 23:] = ln
    BB[23:, :nL] = ln.T
    BB[23:, 23:] = sym
    tot, l = assign(BB)
    miss = sum(x[2] >= 99 for x in l)
    print("odd neutral", r, "massive among themselves", rN, "| with L H_u: missing", miss, "of", 23 + r, round(time.time() - t0), "s", flush=True)
    out["nu"] = (r, rN, miss)
    if ops:
        C = [(-1, 0), (1, -1), (0, 1)]
        def key(i):
            return tuple(np.round(np.r_[s.q[i], s.H[i], s.P[i] - s.P[i] @ np.linalg.pinv(s.colour) @ s.colour] * 1000).astype(int) + 0)

        # same multiplet, other colour
        def other(lst, kind, c):
            m = {key(j): j for j in s.comp(kind, c, 0)}
            return {i: m[key(i)] for i in lst}

        u2 = other(U, ("3b", 1, -4), C[1])
        d3 = other(D, ("3b", 1, 2), C[2])
        best = {}
        for i, j in itertools.permutations(U, 2):
            base = lu[i] + lu[j]
            if base > 6:
                continue
            for d in D:
                for ee in e:
                    c = base + ld[d] + le[ee]
                    if c > 6:
                        continue
                    z = order((i, u2[j], d3[d], ee), on, max(1, 6 - c))
                    if z is not None:
                        k = tuple(sorted((i, j)))
                        best[k] = min(best.get(k, (99,)), (c + z, z, d, ee))
        print("uude by pair of u components: (total order, values, d, e)", best, round(time.time() - t0), "s", flush=True)
        out["uude"] = best
    return out


def collections_count(d):
    o = {}
    for v in d.values():
        o[v] = o.get(v, 0) + 1
    return o


if __name__ == "__main__":
    cmd = sys.argv[2]
    if cmd == "sample":
        rng, out = np.random.default_rng(int(sys.argv[3])), []
        for it in range(int(sys.argv[4])):
            c, su = it % 2, it % 4 < 3
            st, r = solve(6 if it % 3 else 5, force=[136, 302 + c, 374 + c], off=SU["off"] if su else [], notboth=NB + (SU["nb"] if su else []), anyof=SU["an"] if su else [], field=rng.normal(size=n) * 0.7, weights=dict(Q=1, u=1, d=1, e=0.3, H=0.5), time_limit=40)
            if r:
                a, b, _ = tab["H", 0]
                T = table(a, b, r["on"], top=14)
                x = exps(T, a, b)
                out.append((r, T, x))
                print(it, "rank", r["rank"], {k: v for k, v in x.items() if k not in ("Hu", "Hd")}, r["on"], flush=True)
        pickle.dump(out, open(sys.argv[5], "wb"))
    elif cmd == "score":
        for f in sys.argv[3:]:
            for r, _, x in pickle.load(open(f, "rb")):
                if max(x["top"], x["b"], x["tau"]) <= 1:
                    print({k: v for k, v in score(r["on"]).items() if k != "light"}, r["on"], flush=True)
    elif cmd == "check":  # exponents against singular values with coefficients of size one drawn once
        mp.mp.dps = 60
        rng = np.random.default_rng(0)
        for nm in ("D2", "D4"):
            a, b, _ = tab["H", 0]
            T = table(a, b, SETS[nm], top=20)
            C = np.exp(2j * np.pi * rng.random(T.shape)) * rng.uniform(0.5, 2, T.shape)
            r = []
            for eps in (0.1, 0.03):
                u, w, v = mp.svd_c(mp.matrix([[mp.mpc(C[i, j]) * mp.mpf(eps) ** int(T[i, j]) for j in range(8)] for i in range(8)]))
                r.append((float(mp.log(w[7]) / mp.log(eps)), float(mp.log(w[6]) / mp.log(eps)), {b[j]: round(float(abs(v[7, j])), 3) for j in range(8)}, {a[i]: round(float(abs(u[i, 7])), 3) for i in range(8)}))
            print(nm, exps(T, a, b), r)
    else:
        cmd = sys.argv[3]
        print(cmd, SETS[cmd])
        study(SETS[cmd])
