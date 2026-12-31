# ruff: noqa: B007, B023, E501, E701, E702, E731, E741
"""build-m1su3: M1 with its hidden SU(3) whole (report build-m1su3.md).  Commands parities to forces use charges only; walk and after, the exact couplings.

parities [NAME [C]] : every matter parity of the string (complete list of allorders_labels.py) with the hidden force of size C whole: is D = 0 possible with even neutral fields, and how many forces are left
rules [NAME [C [p]]] : every rule of prime order p on the neutral fields that do not feel the hidden force (all characters of the lattice of their charges and of their sector numbers), protecting the proton or not: with how many is D = 0 possible
forces : what the forces ask of the pairs, the octet and the triplet of M1 (one loop)
terms 6, exact : products to six fields and the exact table to four, -> WORK/M1.terms.pkl, exact.pkl (first, for all that follows)
allon, orders : do the seven hidden pairs find a product, with all even fields on: to six values; at any order (classes of charges)
sets, signed, whole, solve : integer programmes for sets of fields and a solution on them (slow, not used for the results; kept because they show the clash of signs)
fit : the four asks with free sizes and only D = 0
walk PARITY SECS SEED : random starts of D = F = 0 with W exact to four fields, -> WORK/walk.*.pkl
top, slide, zeros, late : at those points: the top and the scale; products of five and six fields and free directions; the exact zero rule; where W = 0 breaks (needs build_longweak.py of branch build-phase3 on the path)
names, then late : write data/build_m1su3_sets.json
Needs CORE_TMP/<NAME>.pkl from allorders_labels.py, WORK/551D40AD725A.pkl (the same file as M1.pkl) and WORK/f.pkl (data/core_octet_inputs.tar.gz).  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m1su3.py COMMAND
"""

import functools
import itertools
import os
import pickle
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from build_anombrake import blocks, data, kind
from scipy.optimize import linprog


def load(nm="M1", C0=3):
    """exact integer charges of every component, neutral fields that do not feel H, trace, all in one frame"""
    d = pickle.loads((Path(os.environ["CORE_TMP"]) / f"{nm}.pkl").read_bytes())
    _, P, _, R, ne, hr, _, A, _ = data(nm)[0]
    H = next((h for h in blocks(R[hr]) if kind(h)[1] == int(C0)), None) if int(C0) else np.zeros((1, 22))
    s = ne & (np.abs(P @ H.T) < 1e-6).all(1)
    q = np.array([h for x in d["mult"] for h in x["high"]], dtype=np.int64)
    g = np.array([x["g"] for x in d["mult"] for _ in x["high"]], dtype=np.int64)
    al = np.array(d["sm"], float); w, V = np.linalg.eigh(np.array(d["gram"], float)); E = V * np.sqrt(np.clip(w, 0, None)) / d["U"]
    our = np.linalg.matrix_rank(np.vstack([al @ E, np.array(d["y"], float) @ E * d["U"]]), tol=1e-6)
    return d, P, A, s, ne, q, g, H, np.linalg.matrix_rank(P, tol=1e-4) - np.linalg.matrix_rank(H, tol=1e-6) - 1, our


def flat(F, A):
    """(D = 0 possible, rank of the fields that can be on together)"""
    if not len(F): return False, 0
    F = F[np.unique(np.round(F, 5), axis=0, return_index=True)[1]]
    u = np.linalg.svd(F, full_matrices=False); B = u[2][u[1] > 1e-3]
    if np.abs(A - (A @ B.T) @ B).max() > 1e-3: return False, 0
    f = F @ B.T; n = len(f)
    # largest number of fields on at once: x = t * (solution of the cone), y <= 1 counts them
    z = linprog(np.r_[np.zeros(n + 1), -np.ones(n)], A_eq=np.c_[f.T, B @ A / 12, np.zeros((len(B), n))], b_eq=np.zeros(len(B)),
                A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1, None)] + [(0, 1)] * n)
    if z.status: return False, 0
    return True, int(np.linalg.matrix_rank(f[z.x[n + 1:] > .5], tol=1e-4))


def parities(nm="M1", C0=3):
    d, P, A, s, ne, _, _, _, need, _ = load(nm, C0)
    out = Counter(); full = Counter(); good = []
    for i, z in enumerate(d["chars"]):
        even = np.array(z["field"]) == 0
        ok, r = flat(P[s & even], A); full[flat(P[ne & even], A)[0]] += 1
        out[z["symmetry"], ok, r if ok else None] += 1
        if ok and r == need: good.append(i)
    print(nm, "hidden force of size", C0, "whole:", len(d["chars"]), "parities; even neutral fields that do not feel it", dict(Counter(int((s & (np.array(z["field"]) == 0)).sum()) for z in d["chars"])))
    print("  (rule, D = 0 possible, directions broken): number", dict(out), "| control, hidden force free to break:", dict(full))
    print("  pass with only our forces and the hidden one left:", len(good), "of", need, "directions:", *good)
    return good


def rules(nm="M1", C0=3, p=2):
    from generic_count_lib import hnf
    p = int(p); d, P, A, s, _, q, g, _, need, _ = load(nm, C0)
    Q = q[s]; b = hnf(Q.tolist()); co = []
    for v in Q.tolist():
        x = []
        for c, e in b:
            k = v[c] // e[c]; x.append(k); v = [a - k * t for a, t in zip(v, e, strict=True)]
        assert not any(v); co.append(x)
    co = np.array(co, dtype=np.int64) % p; sec = [g[s][:, 0] % p] + ([g[s][:, 1] % 3] if p == 3 else [])
    X = np.c_[co, np.array(sec).T]
    print(nm, "size", C0, "order", p, ":", len(Q), "fields, characters", p ** X.shape[1])
    seen = {}
    for lo in range(0, p ** X.shape[1], 4096):
        ch = np.array(list(itertools.islice(itertools.product(range(p), repeat=X.shape[1]), lo, lo + 4096)))
        for c, v in zip(ch, (X @ ch.T % p == 0).T, strict=True): seen.setdefault(v.tobytes(), (c, v))
    res = [(c, v, *flat(P[s][v], A)) for c, v in seen.values()]
    print("  different sets of fields", len(res), "| D = 0 possible:", sum(r[2] for r in res), "| directions broken, number of sets", dict(sorted(Counter(r[3] for r in res if r[2]).items())), "of", need)
    return X, s, res


def tools():
    """the lister and the integer programme of core_m62 with only the neutral fields that do not feel the hidden SU(3), and one more block X: the hidden matter without charges of ours"""
    import core_m62 as cm
    from generic_count_lib import Model
    from generic_count_sets import Count
    d, P, _, sing, ne, *_, H, _, _ = load()
    at = {(i, h): k for k, (i, h) in enumerate((i, h) for i, x in enumerate(d["mult"]) for h in range(len(x["high"])))}
    l = cm.Lister(cm.NAME["M1"]); c = l.c
    row = [at[tuple(int(v) for v in z)[:2]] for z in c.comp]
    old = l.neu; assert all(ne[row[j]] for j in old)
    ct = Count(Model(str(cm.WORK / f"{cm.NAME['M1']}.pkl"))); assert list(ct.neu) == list(old)
    keep = np.array([k for k, j in enumerate(old) if sing[row[j]]])
    l.neu, l.h = old[keep], c.h[old[keep]]
    ct.neu, ct.dq = l.neu, ct.dq[keep]
    w = {j: P[row[j]] @ H.T for j in old if not sing[row[j]]}
    w0 = next(iter(w.values()))
    c.type = list(c.type)
    l.T["X"] = [j for j, v in w.items() if np.allclose(v, w0, atol=1e-6)]; l.T["Y"] = [j for j, v in w.items() if np.allclose(v, -w0, atol=1e-6)]
    cm.B["X"] = ("X", "Y")
    if len(l.T["X"]) != len(l.T["Y"]): print("X against Y", len(l.T["X"]), len(l.T["Y"]))
    l.ct = ct
    print("neutral fields", len(l.neu), "| pairs of hidden matter without our charges", len(l.T["X"]), "|", {k: len(v) for k, v in l.T.items()}, flush=True)
    return cm, l


def terms(K=4):
    cm, l = tools(); cm.Lister = lambda _: l
    cm.lister("M1", K)


def todo(l):
    """the parities that pass, one for each different action on neutral fields and on ours"""
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()): good = parities()
    seen = {}
    for i in good:
        z = l.c.d["chars"][i]; even = {k for k, j in enumerate(l.neu) if z["field"][j] == 0}
        seen.setdefault(str((sorted(even), z["phases"], [z["field"][j] for b in ("Q", "u", "d", "e", "L", "H", "Qb", "db", "eb") for j in l.T[b]])), i)
    print(len(good), "parities,", len(seen), "different on the fields that count")
    return list(seen.values())


def cost(l, d, on, X=None, extra=()):
    """number of values that each pair costs with these fields on (X None), or minus its logarithm with values of size X in units of M_P^2 / (4 pi y)"""
    from scipy.optimize import linear_sum_assignment
    on = set(on); out = {}
    for b in ("X", "Q", "8", "W", "e", "d", "L"):
        U, V = (l.T["X"], l.T["Y"]) if b == "X" else [l.T[t] for t in __import__("core_m62").B[b]]
        M = np.full((len(U), len(V)), 1e4)
        for f, r in d["blocks"][b]:
            if set(r) <= on: M[U.index(f[0]), V.index(f[1])] = min(M[U.index(f[0]), V.index(f[1])], len(r) if X is None else sum(X[k] for k in r) + extra)
        i, k = linear_sum_assignment(M); v = sorted(M[i, k])
        out[b] = v[:-1] if b == "L" else v                                      # one Higgs pair is tuned light by hand
    return out


def sets(K=4, KQ=6, q0=0, t0=0, secs=4, start=0, step=1):
    """for every parity that passes: a set with D = 0, only our forces and SU(3), no F equation with one product to four fields, hidden, d, e, L pairs with a mass at K values or fewer; no Q mass before q0 values, no octet mass before t0"""
    import time
    t, K, KQ, q0, t0 = time.time(), int(K), int(KQ), int(q0), int(t0)
    cm, l = tools(); full = alive(cm); stat, out = Counter(), {}
    d = full | {"blocks": {b: [(f, r) for f, r in v if len(r) <= (min(KQ, {"Q": q0, "8": t0, "W": t0}[b] - 1) if b in "Q8W" and {"Q": q0, "8": t0, "W": t0}[b] else K)] for b, v in full["blocks"].items()}}
    lo = {b: v for b, v in (("Q", q0), ("8", t0), ("W", t0)) if v}
    B = dict(cm.B); ban = {b: d["blocks"].pop(b) for b in lo}                     # only forbidden, not asked for: their masses come later
    for b in lo: del cm.B[b]
    every = todo(l)
    for a, i in enumerate(every):
        if a < int(start) or a % int(step): continue
        s = cm.Set("M1", i, 4, K, {}, l=l, d=d)
        for b in ban:
            for r in {frozenset(r) for _, r in ban[b] if set(r) <= set(s.even)}: s.rows.append(({s.at[k]: 1. for k in r}, -np.inf, len(r) - 1.))
        r = s.solve(float(secs)); stat[s.status] += 1
        if r:
            cm.B.update(B); c = cost(l, full, r[0]); out[i] = r
            for b in lo: del cm.B[b]
            print(i, len(s.even), "even |", len(r[0]), "on", " ".join(d["names"][k] for k in r[0]), "| values:", {b: [int(x) if x < 1e3 else "none" for x in v] for b, v in c.items()}, flush=True)
        if time.time() - t > 80: print("clock: start again at", a + 1, "of", len(every)); break
    print("K", K, "Q from", q0, "octet from", t0, dict(stat), round(time.time() - t), "s")
    cm.keep(f"sets.{K}.{q0}.{t0}.{start}.pkl", out)


class Sizes:
    """1/alpha asked by each of our three forces and by the brake, as a function of the sizes u = ln X of the values (|phi|^2 = X M_P^2 / (4 pi y), y = 1/alpha / 2).
    mass = c M s^n for a product of n values, s = 4 |phi| / M_P; every block pays its cheapest assignment; D = 0 is asked as an equation, F = 0 is not"""
    B3 = {"Q": (1 / 5, 3, 2), "d": (2 / 5, 0, 1), "L": (3 / 5, 1, 0), "e": (6 / 5, 0, 0), "8": (0, 0, 3), "W": (0, 2, 0)}
    LOST = 16.                                                                   # cost given to a pair with no product in the list: ln(M/m)

    def __init__(s, l, d, i, mS=1e8, light=True, cap=.15, c=1., boost=1., rng=None, on=None):
        z = l.c.d["chars"][i]; s.l = l
        s.ev = [k for k, j in enumerate(l.neu) if z["field"][j] == 0 and (on is None or k in on)]; at = {k: a for a, k in enumerate(s.ev)}
        s.dq, s.dt = l.ct.dq[s.ev].T, l.ct.dt / 12                               # X = 48 pi^2 v^2 / 12
        u, w, vt = np.linalg.svd(s.dq, full_matrices=False); g = w > 1e-6 * w[0]
        s.D, s.t = vt[g], (u.T @ s.dt)[g] / w[g]
        s.b = {}
        for b in ("X", "Q", "8", "W", "e", "d", "L"):
            U, V = (l.T["X"], l.T["Y"]) if b == "X" else [l.T[t] for t in __import__("core_m62").B[b]]
            iu, iv = {x: a for a, x in enumerate(U)}, {x: a for a, x in enumerate(V)}
            r = [(iu[f[0]] * len(V) + iv[f[1]], [at[k] for k in t]) for f, t in d["blocks"][b] if all(k in at for k in t)]
            r.sort(key=lambda x: x[0])
            E = np.zeros((len(r), len(s.ev)), np.int8)
            for a, (_, t) in enumerate(r):
                for k in t: E[a, k] += 1
            co = np.zeros(len(r)) if rng is None else np.log(rng.uniform(.5, 1.5, len(r)))
            s.b[b] = np.array([x[0] for x in r], int), E, (len(U), len(V)), co
        s.mS, s.light, s.cap, s.c, s.boost = mS, light, cap, np.log(c), boost
        s.last = None

    def masses(s, u, y):
        """{block: (ln(M/m) of each pair, gradient of the sum in u)}"""
        from scipy.optimize import linear_sum_assignment
        ls = np.log(4) + .5 * (u - np.log(4 * np.pi * y)); out = {}
        for b, (cell, E, sh, co) in s.b.items():
            v = -(E @ ls) - co - s.c; M = np.full(sh[0] * sh[1], s.LOST); arg = np.full(len(M), -1)
            o = np.lexsort((v, cell)); first = np.r_[True, cell[o][1:] != cell[o][:-1]] if len(o) else np.zeros(0, bool)
            o = o[first]; M[cell[o]] = np.minimum(v[o], s.LOST); arg[cell[o]] = np.where(v[o] < s.LOST, o, -1)
            i, k = linear_sum_assignment(M.reshape(sh)); f = i * sh[1] + k
            if b == "L": f = np.delete(f, np.argmax(M[f]))
            out[b] = np.maximum(M[f], 0.), -.5 * sum((E[a].astype(float) for a, m in zip(arg[f], M[f], strict=True) if a >= 0 and m > 0), np.zeros(len(u)))
        return out

    def ask(s, u, y):
        """1/alpha asked by hypercharge, weak, colour and by the brake; gradients in u"""
        from build_anombrake import K0
        M = 5.27e17 * np.sqrt(4 * np.pi / y); m = s.masses(u, y)
        a0, sm, su = np.array([59.0, 29.6, 8.45]), np.array([41 / 10, -19 / 6, -7.]), np.array([33 / 5, 1., -3.])
        r = a0 - (sm * np.log(s.mS / 91.2) + su * np.log(M / s.mS)) / 2 / np.pi - (np.array([0, 4 / 3 * np.log(20), 2 * np.log(10)]) / 2 / np.pi if s.light else 0)
        J = np.zeros((4, len(u)))
        for b, h in s.B3.items():
            r = r - np.array(h) * m[b][0].sum() / 2 / np.pi; J[:3] -= np.outer(h, m[b][1]) / 2 / np.pi
        lnP = -m["X"][0].sum() / 3
        yb = y
        for _ in range(40): yb = max(3 / 2 / np.pi * (np.log(K0 * s.boost / s.mS) + .5 * np.log(yb) + lnP), 1e-3)
        J[3] = -2 * 3 / 2 / np.pi * m["X"][1] / 3
        return np.r_[r, 2 * yb], J, m

    def res(s, z):
        u, y = z[:-1], np.exp(z[-1]); a, J, _ = s.ask(u, y)
        X = np.exp(u); top = np.log(s.cap**2 * 4 * np.pi * y)
        over = np.maximum(u - top, 0)
        f = np.r_[a - 2 * y, 6 * (s.D @ X - s.t), 3 * over]
        G = np.zeros((len(f), len(z))); G[:4, :-1] = J; G[4:4 + len(s.t), :-1] = 6 * s.D * X; G[4 + len(s.t):, :-1] = 3 * np.diag(over > 0)
        G[:4, -1] = -2 * y; G[4 + len(s.t):, -1] = -3 * (over > 0)
        return f, G

    def best(s, seed, n=60):
        """least miss: least squares from a random point of the cone D = 0"""
        from scipy.optimize import least_squares, linprog
        rng = np.random.default_rng(seed); k = len(s.ev)
        o = linprog(np.zeros(k), A_eq=s.D, b_eq=s.t, bounds=(1e-3, 6))
        if o.status: return None, np.full(8, 99.)
        X = sum(linprog(rng.exponential(size=k), A_eq=s.D, b_eq=s.t, bounds=(1e-3, 6)).x * w for w in rng.dirichlet(np.ones(6)))
        z = np.r_[np.log(np.maximum(X, 1e-3)), np.log(10.)]
        o = least_squares(lambda z: s.res(z)[0], z, jac=lambda z: s.res(z)[1], bounds=(np.r_[np.full(k, -16.), np.log(6)], np.r_[np.full(k, 3.), np.log(16)]), max_nfev=n)
        return o.x, s.res(o.x)[0]


def fit(mS=1e8, light=1, boost=1, start=0, tries=6, cap=.15, *only):
    """for every parity that passes: can the three forces and the brake ask the same 1/alpha with D = 0, the sizes free?  A relaxation: F = 0 is not asked"""
    import time
    t = time.time(); cm, l = tools(); d = alive(cm); d["blocks"] = {b: [x for x in v if len(x[1]) <= (6 if b in "Q8W" else 5)] for b, v in d["blocks"].items()}
    every = [int(x) for x in only] or todo(l); out = []
    for a, i in enumerate(every):
        if a < int(start): continue
        s = Sizes(l, d, i, float(mS), bool(int(light)), float(cap), boost=float(boost)); b = None
        for seed in range(int(tries)):
            z, f = s.best(seed); g = float(np.abs(f[:4]).max()), float(np.abs(f[4:]).max())
            if b is None or max(g) < max(b[0]): b = g, z
        y = np.exp(b[1][-1]); ask, _, m = s.ask(b[1][:-1], y); X = np.exp(b[1][:-1])
        print(i, len(s.ev), f"miss {b[0][0]:.2f} D {b[0][1]:.2f} | 1/alpha {2 * y:.1f}; hypercharge, weak, colour, brake ask", np.round(ask, 1).tolist(), "| on", int((X > .003).sum()), f"largest |phi|/M_P {np.sqrt(X.max() / 4 / np.pi / y):.2f}", "| log10 masses", {k: np.round(np.log10(5.27e17 * np.sqrt(4 * np.pi / y)) - v[0] / 2.3026, 1).tolist() for k, v in m.items()}, flush=True)
        out.append((i, b)); cm.keep(f"fit.{mS}.{light}.{boost}.{start}.pkl", out)
        if time.time() - t > 80: print("clock: start again at", a + 1, "of", len(every)); break


def exact():
    """exact coefficients of three and four fields (table of higher_couplings, same frame): which products of the lists are zero; written to dead.pkl"""
    from m1_m4_vacuum import Exact
    cm, l = tools(); d = cm.get("M1.terms.pkl"); ex = Exact(l.c, cm.NAME["M1"]); st, val = Counter(), {}
    for t in d["W"]:
        if len(t) <= 5:
            v = ex([int(l.neu[k]) for k in t]); st["W", len(t), "unknown" if v is None or isinstance(v, str) else "zero" if abs(v) < 1e-7 else "not zero"] += 1
            if v is not None and not isinstance(v, str): val[t] = float(v)
    gone = {}
    for b, z in d["blocks"].items():
        for f, r in z:
            if len(f) + len(r) <= 5:
                v = ex([*f, *(int(l.neu[k]) for k in r)]); st[b, len(f) + len(r), "unknown" if v is None or isinstance(v, str) else "zero" if abs(v) < 1e-7 else "not zero"] += 1
                if v is not None and not isinstance(v, str): gone.setdefault(b, {})[f, r] = float(v)
    for k, v in sorted(st.items()): print(*k, v)
    cm.keep("exact.pkl", {"W": val, "blocks": gone}); cm.keep("M1.dead.pkl", {t for t, v in val.items() if abs(v) < 1e-7})


def alive(cm):
    """lists of products without the exact zeros"""
    d, x = cm.get("M1.terms.pkl"), cm.get("exact.pkl")
    return {"names": d["names"], "W": [t for t in d["W"] if abs(x["W"].get(t, 1)) > 1e-7],
            "blocks": {b: [(f, r) for f, r in z if abs(x["blocks"].get(b, {}).get((f, r), 1)) > 1e-7] for b, z in d["blocks"].items()}}


def equations(d, on, N=6):
    """F equations on a set: {field: products}, to N fields"""
    on = set(on); e = {}
    for t in d["W"]:
        if len(t) <= N:
            for f in set(t):
                r = list(t); r.remove(f)
                if set(r) <= on: e.setdefault(f, set()).add(tuple(sorted(r)))
    return e


def clashes(d, x, on, N=4):
    """pairs of two-term F equations that fix the same ratio of values at two different numbers: [(f, f', fields that must be on, other products of f and f')]"""
    at = {k: n for n, k in enumerate(on)}; seen, out = {}, []
    for f, v in equations(d, on, N).items():
        if len(v) != 2: continue
        p, q = sorted(v); r = np.zeros(len(on), int)
        for k in p: r[at[k]] += 1
        for k in q: r[at[k]] -= 1
        tp, tq = tuple(sorted((*p, f))), tuple(sorted((*q, f)))
        if tp not in x["W"] or tq not in x["W"]: continue
        c = -x["W"][tq] * tq.count(f) / (x["W"][tp] * tp.count(f)); lead = r[np.flatnonzero(r)[0]]
        if lead < 0: r, c = -r, 1 / c
        for c2, f2, u2 in seen.get(tuple(r), []):
            if abs(c / c2 - 1) > 1e-4: out.append((f, f2, set(p) | set(q) | u2))
        seen.setdefault(tuple(r), []).append((c, f, set(p) | set(q)))
    return out


def allon():
    """every parity with all its even fields on: which pairs still have no product up to six values"""
    cm, l = tools(); d = alive(cm); st = {}
    for i in todo(l):
        z = l.c.d["chars"][i]; on = [k for k, j in enumerate(l.neu) if z["field"][j] == 0]; c = cost(l, d, on)
        st.setdefault(str({b: sum(v > 1e3 for v in w) for b, w in c.items() if max(w) > 1e3} or "all have a mass"), []).append((i, max(max(w) for w in c.values() if w and max(w) < 1e3)))
    for k, v in sorted(st.items(), key=lambda q: -len(q[1])): print(len(v), "parities, pairs without a product:", k, "| (parity, longest)", [(a, int(b)) for a, b in v])


def orders():
    """hidden pairs that no product of any length can make heavy, by classes of charges (lattice of the even fields and of every selection rule)"""
    from generic_count_lib import hnf, inside
    from scipy.optimize import linear_sum_assignment
    _, l = tools(); m = l.ct.m; st = {}
    for i in todo(l):
        z = l.c.d["chars"][i]; B = hnf([*m.x[[j for j in l.neu if z["field"][j] == 0]].tolist(), *m.mods]); r = {}
        for b in ("X", "Q", "8", "W", "e", "d"):
            U, V = (l.T["X"], l.T["Y"]) if b == "X" else [l.T[t] for t in __import__("core_m62").B[b]]
            ok = np.array([[inside(B, m.t - m.x[a] - m.x[c]) for c in V] for a in U], int); k = linear_sum_assignment(-ok); r[b] = min(len(U), len(V)) - int(ok[k].sum())
        st.setdefault(str({b: v for b, v in r.items() if v} or "none"), []).append(i)
    for k, v in sorted(st.items(), key=lambda q: -len(q[1])): print(len(v), "parities; pairs with no mass at any order:", k, v)


class Walk:
    """D = F = 0 with all the even fields of one parity available and W exact to four fields (string units, g = 1.12)"""

    def __init__(s, l, d, x, i, N=4):
        z = l.c.d["chars"][i]; s.ev = [k for k, j in enumerate(l.neu) if z["field"][j] == 0]; at = {k: a for a, k in enumerate(s.ev)}; n = s.n = len(s.ev)
        s.z = Sizes(l, d, i); s.z.LOST = 60.; s.l, s.i = l, i; s.fs, I, C, G = [], [], [], []
        for f, ps in sorted(equations(d, s.ev, N).items()):
            for r in ps:
                t = tuple(sorted((*r, f))); v = x["W"].get(t)
                if v is None: continue                                          # the only unknown one of four fields has oscillators
                I.append([at[k] for k in r] + [n] * (3 - len(r))); C.append(v * t.count(f)); G.append(len(s.fs))
            s.fs.append(f)
        s.I, s.C, s.G = np.array(I), np.array(C), np.array(G); s.m = len(s.fs)
        # generators that join two even fields (roots of a broken hidden SU(2)) are met by D of the whole multiplet
        c = l.c; s.R = []
        for a in range(n):
            for b in range(n):
                if a != b and c.comp[l.neu[s.ev[a]]][0] == c.comp[l.neu[s.ev[b]]][0]:
                    s.R.append((a, b, tuple((c.q[l.neu[s.ev[a]]] - c.q[l.neu[s.ev[b]]]).tolist())))
        s.roots = sorted({r for _, _, r in s.R if r > tuple(-v for v in r)})

    def F(s, v, J=False):
        p = np.r_[v[:s.n] + 1j * v[s.n:], 1.]; m = p[s.I]; f = np.zeros(s.m, complex); np.add.at(f, s.G, s.C * m.prod(1))
        k = 48 * np.pi**2 / 12; X = k * abs(p[:s.n])**2; dt = s.z.D @ X - s.z.t
        rt = [sum(p[a].conj() * p[b] for a, b, r in s.R if r == q) * 40 for q in s.roots]; res = np.r_[30 * f.real, 30 * f.imag, dt, np.real(rt), np.imag(rt)]
        if not J: return res
        A = np.zeros((s.m, s.n + 1), complex)
        for q in range(3): np.add.at(A, (s.G, s.I[:, q]), s.C * m[:, [w for w in range(3) if w != q]].prod(1))
        A = A[:, :s.n] * 30; jr = np.zeros((2 * len(s.roots), 2 * s.n))
        for h, q in enumerate(s.roots):
            for a, b, r in s.R:
                if r == q:
                    g = np.zeros(2 * s.n, complex); g[a] += p[b]; g[s.n + a] += -1j * p[b]; g[b] += p[a].conj(); g[s.n + b] += 1j * p[a].conj(); jr[h] += 40 * g.real; jr[len(s.roots) + h] += 40 * g.imag
        return np.vstack([np.c_[A.real, -A.imag], np.c_[A.imag, A.real], 2 * k * np.c_[s.z.D * p[:s.n].real, s.z.D * p[:s.n].imag], jr])

    def go(s, seed):
        from scipy.optimize import least_squares
        rng = np.random.default_rng(seed); off = rng.random(s.n) < rng.uniform(.2, .6)
        v = rng.normal(size=(2, s.n)) * rng.choice([.05, .1]) * ~off
        o = least_squares(s.F, v.ravel(), lambda q: s.F(q, True), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=150)
        return o.x, float(np.abs(o.fun).max())

    def polish(s, v, on):
        """solve again with only the fields ON"""
        from scipy.optimize import least_squares
        k = np.flatnonzero(np.r_[on, on]); full = np.zeros(2 * s.n)
        def put(q): full[:] = 0; full[k] = q; return full
        if not len(k): return full, 1.
        o = least_squares(lambda q: s.F(put(q)), v[k], lambda q: s.F(put(q), True)[:, k], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=100)
        return put(o.x).copy(), float(np.abs(o.fun).max())


def at_point(w, v):
    """what the four ask at a point, nothing moved: 1/alpha from the mean of our three forces, and what the brake asks there"""
    a = abs(v[:w.n] + 1j * v[w.n:]); u = 2 * np.log(np.maximum(a, 1e-7)) + np.log(4 * np.pi**2); y = 10.
    for _ in range(60): y = .5 * y + .25 * float(np.mean(w.z.ask(u, y)[0][:3]))
    r, _, m = w.z.ask(u, y); return r, m, y


def walk(i=2, secs=45, first=0, small=3e-3):
    """many starts of the exact D = F = 0 (to four fields): values under SMALL are not accepted (off, or the zero does not count); how many leave only our forces and SU(3), how many give every pair a product to six values, and what the forces and the brake ask there"""
    import time
    t = time.time(); cm, l = tools(); d, x = alive(cm), cm.get("exact.pkl"); w = Walk(l, d, x, int(i)); n, st, out = 0, Counter(), []
    e, y, h = np.random.default_rng(1).normal(size=2 * w.n), np.random.default_rng(0).normal(size=2 * w.n) * .1, 1e-6
    assert np.abs((w.F(y + h * e) - w.F(y - h * e)) / 2 / h - w.F(y, True) @ e).max() < 1e-4, "jacobian"
    while time.time() - t < float(secs):
        try: v, r = w.go(int(first) + n)
        except np.linalg.LinAlgError: n += 1; continue
        n += 1
        for _ in range(8):                                                      # tiny values are switched off for good and the rest solved again
            a = abs(v[:w.n] + 1j * v[w.n:]); tiny = (a > 0) & (a < float(small))
            if not tiny.any(): break
            v, r = w.polish(v, a >= float(small))
        if r > 1e-9: st["no zero"] += 1; continue
        a = abs(v[:w.n] + 1j * v[w.n:])
        if ((a > 1e-7) & (a < float(small))).any(): st["zero with tiny values"] += 1; continue
        on = [k for k, b in zip(w.ev, a, strict=True) if b > float(small)]; rk = int(np.linalg.matrix_rank(w.z.D[:, a > float(small)], tol=1e-5))
        if rk < 12: st["zero, a force left"] += 1; continue
        c = cost(l, d, on); left = sum(u > 1e3 for q in c.values() for u in q); st["only our forces and SU(3), " + ("some pair without mass" if left else "every pair with mass")] += 1
        if not left:
            ask, m, yy = at_point(w, v); out.append((on, v, ask, c)); st["1/alpha within 2"] += np.ptp(ask) < 2
    out.sort(key=lambda o: np.ptp(o[2]))
    print("parity", i, w.n, "fields,", w.m, "F equations,", n, "starts", dict(st), "| fields on, where all pass:", dict(sorted(Counter(len(o[0]) for o in out).items())))
    if out: print("  spread of what the four ask, least median most", np.round(np.percentile([np.ptp(o[2]) for o in out], [0, 50, 100]), 1).tolist())
    for on, v, ask, c in out[:2]: a = abs(v[:w.n] + 1j * v[w.n:]); print("  ", len(on), "on | hypercharge, weak, colour, brake ask", np.round(ask, 1).tolist(), "| values", f"{a[a > 1e-4].min():.3f} to {a.max():.3f}", {b: "".join(str(int(v)) for v in q) for b, q in c.items()}, " ".join(d["names"][k] for k in on))
    cm.keep(f"walk.{i}.{first}.pkl", out)


def slide(top=6):
    """at the points of `walk`: products of five to TOP fields that stand alone in an F equation (with no shorter one); free directions; and whether moving along D = F = 0 the four can ask the same 1/alpha"""
    from scipy.optimize import least_squares
    cm, l = tools(); d, x = alive(cm), cm.get("exact.pkl"); keep = []
    for fn in sorted(cm.WORK.glob("walk.*.pkl")):
        i = int(fn.name.split(".")[1]); w = Walk(l, d, x, i)
        for on, v, _, _ in cm.get(fn.name):
            ask = at_point(w, v)[0]; m0 = at_point(w, v)[1]
            alone = {}
            for n in range(5, int(top) + 1):
                for f, ps in equations(d, on, n).items():
                    if f not in alone and f not in equations(d, on, 4) and len(ps) == 1 and all(len(p) == n - 1 for p in ps): alone[f] = n
            still = [f for f in alone if len(equations(d, on, int(top))[f]) == 1]
            k = np.flatnonzero(np.isin(w.ev, on)); k = np.r_[k, k + w.n]
            J = w.F(v, True)[:, k]; sv = np.linalg.svd(J, compute_uv=False); free = len(k) - int((sv > 1e-7 * sv[0]).sum()) - 12
            def put(q, k=k, n=w.n): z = np.zeros(2 * n); z[k] = q; return z
            q, half = v[k], len(k) // 2
            def soft(q, y, jac=False, k=k, half=half):
                h2 = q[:half]**2 + q[half:]**2; z = put(q); a2 = np.full(w.n, 1e-14); a2[k[:half]] = np.maximum(h2, 1e-14)
                r, J, _ = w.z.ask(np.log(a2) + np.log(4 * np.pi**2), y)
                if not jac: return np.r_[w.F(z), .02 * (r - r.mean())]
                J = J[:, k[:half]]; J = J - J.mean(0); return np.vstack([w.F(z, True)[:, k], .02 * np.c_[J * 2 * q[:half] / a2[k[:half]], J * 2 * q[half:] / a2[k[:half]]]])
            for _ in range(8):
                y = at_point(w, put(q))[2]; q = least_squares(lambda q, y=y: soft(q, y), q, lambda q, y=y: soft(q, y, True), max_nfev=25).x
            u, r = w.polish(put(q), np.isin(w.ev, on))
            a = abs(u[:w.n] + 1j * u[w.n:]); a = a[a > 0]; b, m, _ = at_point(w, u)
            print("parity", i, len(on), "on | alone at five to", top, "fields:", {d["names"][f]: n for f, n in alone.items()}, "still alone", len(still), "| free real directions", free, "| asked, nothing moved", np.round(ask, 1).tolist(), {q: np.round(np.log10(6e17) - z[0] / 2.3026, 1).tolist() for q, z in m0.items()}, "| moved along D = F = 0", np.round(b, 1).tolist(), f"error {r:.0e} values {a.min():.4f} to {a.max():.2f}", "masses", {q: np.round(np.log10(6e17) - z[0] / 2.3026, 1).tolist() for q, z in m.items()}, flush=True)
            keep.append((i, on, v, u, ask, b, r, free, alone))
    cm.keep("slide.pkl", keep)


def top():
    """at every stored point of `walk`: the direct top (is its Q left out of the heavy Q, can its Higgs be the one tuned light), size of W to four fields, F to four fields again, and the least spread of the four when every mass may be MARGIN times larger or smaller"""
    from scipy.optimize import linear_sum_assignment, linprog
    cm, l = tools(); d, x = alive(cm), cm.get("exact.pkl"); print("m_S 4e7, 1e8, 1e9 GeV: 1/alpha asked by hypercharge, weak, colour, brake")
    for fn in sorted(cm.WORK.glob("walk.*.pkl")):
        i = int(fn.name.split(".")[1]); w = Walk(l, d, x, i); ph = l.c.d["chars"][i]; z = ph["phases"]
        tops = [f for f, r in d["blocks"]["yu"] if not r and [ph["field"][k] for k in f] == [z["Q"], z["u"], z["Hu"]]]
        for on, v, *_ in cm.get(fn.name):
            a = np.maximum(abs(v[:w.n] + 1j * v[w.n:]), 1e-12); lg = dict(zip(w.ev, np.log(4) + np.log(a * np.sqrt(4 * np.pi**2) / np.sqrt(4 * np.pi * 9.)), strict=True)); s = set(on); note = []
            for q0, _, h0 in tops:
                m = {}
                for f, r in d["blocks"]["Q"]:
                    if set(r) <= s: m[f[1]] = max(m.get(f[1], -99), sum(lg[k] for k in r))
                U, V = l.T["H"], l.T["L"]; M = np.full((len(U), len(V)), 99.)
                for f, r in d["blocks"]["L"]:
                    if set(r) <= s: M[U.index(f[0]), V.index(f[1])] = min(M[U.index(f[0]), V.index(f[1])], -sum(lg[k] for k in r))
                rest = [k for k, j in enumerate(U) if j != h0]; r1, c1 = linear_sum_assignment(M[rest])
                q = f"{np.exp(m[q0] - max(m.values())):.1e}" if q0 in m else "0"; o = [np.exp(-M[U.index(h0)].min() + max(M[a, b] for a, b in zip(np.array(rest)[r1], c1, strict=True)))]
                note.append(f"share of the top's Q in the heavy Q {q}; the other five Higgs pairs {'have' if M[rest][r1, c1].max() < 90 else 'lack'} a mass; strongest mass of the top's Higgs over the weakest of the rest {o[0]:.1e}")
            W = [t for t in d["W"] if len(t) <= 4 and set(t) <= s]; asks = []
            for mS in (4e7, 1e8, 1e9):
                w.z.mS = mS; ask, m, y = at_point(w, v); asks.append(np.round(ask, 1).tolist())
                if mS != 1e8: continue
                span = {}
                for marg in (1.5, 3):
                    # ask + sum of shifts: every pair of a block moves alone within ln(marg)/2pi
                    n = {b: len(m[b][0]) for b in m}; g = np.log(marg) / 2 / np.pi; B = {b: np.r_[h, 0] for b, h in Sizes.B3.items()} | {"X": np.r_[0, 0, 0, 2 * 3 / 2 / np.pi / 3 * 2 * np.pi]}
                    A = np.array([-B[b] for b in B]).T; bd = [(-n[b] * g, n[b] * g) for b in B]
                    r = linprog(np.r_[np.zeros(len(B)), -1, 1], A_ub=np.r_[np.c_[-A, np.ones(4), np.zeros(4)], np.c_[A, np.zeros(4), -np.ones(4)]], b_ub=np.r_[ask, -ask], bounds=[*bd, (None, None), (None, None)]); span[marg] = round(float(r.fun), 1)
            w.z.mS = 1e8
            print("parity", i, len(on), "on |", *asks, "| least spread with every mass free within a factor", span, "| terms of W among the fields that are on, to four fields", len(W), "| F and D error", f"{np.abs(w.F(v)).max():.0e}", "|", *note, "|", " ".join(d["names"][k] for k in on), flush=True)


def zeros(secs=55, most=10, *only):
    """the exact zero rule (generic_count_zeros.Rule; fields of the string in WORK/f.pkl, unpacked from data/core_octet_inputs.tar.gz) on the products that give the masses at the stored points: the product that rules each pair is tested;
    if it is zero it is taken away and the next one rules, until nothing changes; where nothing is left, products of up to MOST values among the fields that are on (octet, triplet, Q; 8 for d and L).  many: four or more fields of order-two type, no test.  Then what the four ask"""
    import time
    from collections import Counter

    import coefficient_rule_pictures as cp
    from generic_count_zeros import Rule
    from scipy.optimize import linear_sum_assignment
    cm, l = tools(); d, x = alive(cm), cm.get("exact.pkl"); c = l.c; R = Rule(str(cm.WORK / "f.pkl"), str(cm.WORK / "zero.json")); sym = R.symmetric; R.symmetric = lambda ids: sym(ids, 3.); t0 = time.time(); del cp
    key = lambda q: tuple(int(v) for v in q)
    neu = [int(j) for j in l.neu]

    @functools.lru_cache(None)
    def rule(f, r):
        if len(r) > 6 and not (len(r) == 8 and f[0] == f[1] == l.T["T1,1,0,0"][0]): return "not tested"       # minutes each
        ch, nt = [int(j) for j in f], [neu[k] for k in r]; goal = -c.q[nt].sum(0)
        legs = [list(c.legs[j]) if c.legs[j] is not None else [key(c.q[j])] for j in ch]
        for ws in itertools.product(*legs):
            if (np.sum(ws, 0) == goal).all():
                q = [*ws, *(key(c.q[j]) for j in nt)]; z = R(q)
                if z != "none": return z
        return "none"
    for fn in sorted(cm.WORK.glob("walk.*.pkl")):
        i = int(fn.name.split(".")[1]); w = Walk(l, d, x, i); at = {k: a for a, k in enumerate(w.ev)}
        for n, (on, v, *_) in enumerate(cm.get(fn.name)):
            if only and f"{i}:{len(on)}" not in only: continue
            a = np.maximum(abs(v[:w.n] + 1j * v[w.n:]), 1e-12); u = 2 * np.log(a) + np.log(4 * np.pi**2); b0, m0, y = at_point(w, v); ls = np.log(4) + .5 * (u - np.log(4 * np.pi * y)); s = set(on); note, dead = {}, set()
            full, more = True, {b: [] for b in d["blocks"]}; o = list(l.neu), l.h, l.tab; l.neu, l.h, l.tab = l.neu[on], l.h[on], {}
            for b, (cell, E, sh, co) in list(w.z.b.items()):
                U, V = (l.T["X"], l.T["Y"]) if b == "X" else [l.T[t] for t in __import__("core_m62").B[b]]; iu, iv = {q: k for k, q in enumerate(U)}, {q: k for k, q in enumerate(V)}
                best = {}
                for f, r in d["blocks"][b]:
                    if set(r) <= s: best.setdefault((iu[f[0]], iv[f[1]]), []).append((-sum(ls[at[k]] for k in r), f, r))
                for z in best.values(): z.sort(key=lambda q: q[0])
                gone, top = Counter(), 6
                while True:
                    M = np.full(sh, 60.)
                    for k, z in best.items():
                        if z: M[k] = min(z[0][0], 60.)
                    p, q = linear_sum_assignment(M); again = False; got = []
                    for k in zip(p, q, strict=True):
                        if not best.get(k): got.append("no product"); continue
                        if time.time() - t0 > float(secs): full = False; got.append("not looked at"); continue
                        z = rule(best[k][0][1], best[k][0][2])
                        if z == "zero": dead.add(best[k].pop(0)[1:]); gone[b] += 1; again = True
                        got.append(f"{z} {len(best[k][0][2]) if best[k] else 0}")
                    if again: continue
                    if "no product" not in got or top >= (int(most) if b in "8WQ" else 8) or b == "X": break
                    top += 1
                    for f in itertools.product(U, V):
                        for r in l.rows(f, top):
                            r = tuple(on[k] for k in r); best.setdefault((iu[f[0]], iv[f[1]]), []).append((-sum(ls[at[k]] for k in r), f, r)); more[b].append((f, r))
                    for z in best.values(): z.sort(key=lambda q: q[0])
                note[b] = dict(Counter(got)) | ({"zero, taken away": gone[b]} if gone[b] else {})
            R.save(); l.neu, l.h, l.tab = np.array(o[0]), o[1], o[2]; d2 = d | {"blocks": {b: [t for t in (*z, *more[b]) if t not in dead and set(t[1]) <= s] for b, z in d["blocks"].items()}}
            cm.keep(f"after.{fn.stem}.{n}.pkl", {b: [t for t in z if set(t[1]) <= s] for b, z in d2["blocks"].items()} | {"dead": dead})
            w2 = Walk(l, d2, x, i); b2, m2, _ = at_point(w2, v)
            print("parity", i, len(on), "on | products that rule the pairs (answer, values):", note, "| asked before", np.round(b0, 1).tolist(), "with the zeros", np.round(b2, 1).tolist(), "" if full else "NOT ALL LOOKED AT", "| stopped by the clock", R.cut, round(time.time() - t0), "s", flush=True)


def late(secs=100):
    """at the stored points: by charges, at every order, the number of fields at which W = 0 stops being forced (class Rule of build_longweak.py, branch build-phase3), and the largest product of values x = 4 |phi| / M_P among the products that break it; -> data/build_m1su3_sets.json"""
    import json
    import time

    import build_longweak as lw
    from e62f_set_rules import Content
    from scipy.optimize import Bounds, LinearConstraint, milp
    cm, l = tools(); d, x = alive(cm), cm.get("exact.pkl"); c = Content(str(Path(os.environ["CORE_TMP"]) / "M1.pkl"), 0); neu = np.array(l.neu); t0, out = time.time(), []
    def largest(R, lg, row, lo, hi):
        cut = []
        while len(cut) < 7:
            z = milp(np.r_[-lg, np.zeros(R.e)], integrality=np.ones(R.k + R.e), bounds=Bounds(R.lo, R.hi), constraints=[LinearConstraint(R.A, R.b, R.b), LinearConstraint(R.G, 0, np.inf), LinearConstraint(np.r_[np.ones(R.k), np.zeros(R.e)][None], 1, 30), LinearConstraint(row, lo, hi), *cut], options={"time_limit": 20})
            if z.x is None: return None
            n = np.round(z.x[:R.k]).astype(int)
            if R.c.allowed([a for a, m in zip(R.F, n, strict=True) for _ in range(m)]): return n
            on = np.flatnonzero(n); v = np.zeros(R.k + R.e); v[on] = -1; w = np.ones(R.k + R.e); w[R.k:] = 0; w[on] = 0; cut.append(LinearConstraint(v[None], 1 - n.sum(), np.inf) if not w.any() else LinearConstraint(w[None], 1, np.inf))
    for fn in sorted(cm.WORK.glob("walk.*.pkl")):
        i = int(fn.name.split(".")[1]); w = Walk(l, d, x, i)
        for on, v, *_ in cm.get(fn.name):
            if time.time() - t0 > float(secs): print("to be continued"); return
            b, _, y = at_point(w, v); a = 4 * abs(v[:w.n] + 1j * v[w.n:]) * np.sqrt(np.pi / y); val = dict(zip(w.ev, a, strict=True)); on = sorted(on); lg = np.log([val[k] for k in on]); R = lw.Rule(c, neu[on])
            rows, first, rng, share = np.zeros((0, R.k + 1)), [], np.random.default_rng(1), None
            while True:
                nl = np.linalg.svd(rows, full_matrices=True)[2][np.linalg.matrix_rank(rows, tol=1e-7):] if len(rows) else np.eye(R.k + 1)
                if abs(nl[:, -1]).max() < 1e-7: break
                u = rng.normal(size=len(nl)) @ nl; share = -u / u[-1]; best, sure = None, True
                for q in (u, -u):
                    m, ok = R.find([LinearConstraint(np.r_[q[:R.k], np.zeros(R.e)][None], 1e-3 - q[R.k], np.inf)], 40 if best is None else best[0], 5, first[-1] if first else 1); sure &= ok
                    if m is not None and (best is None or m.sum() < best[0]): best = (int(m.sum()), m)
                assert sure; rows = np.vstack([rows, np.r_[best[1], 1]]); first.append(best[0])
            s, big = np.r_[share[:R.k], np.zeros(R.e)][None], []
            for lo, hi in ((1.001, 99), (-99, .999)):
                for _ in range(2):
                    m = largest(R, lg, s, lo, hi)
                    if m is None: break
                    p = float(share[:R.k] @ m); big.append([round(p, 2), int(m.sum()), float(f"{np.exp(m @ lg):.1e}"), {d["names"][on[k]]: int(m[k]) for k in np.flatnonzero(m)}])
                    if lo > 1: lo = p + .01
                    else: hi = p - .01
            row = dict(parity=i, on=[d["names"][k] for k in on], v=[[round(float(v[w.ev.index(k)]), 9), round(float(v[w.n + w.ev.index(k)]), 9)] for k in on], asks_1_over_alpha=dict(zip(("hypercharge", "weak", "colour", "brake"), np.round(b, 1).tolist(), strict=True)), independent_products=first, W_free_up_to=first[-1] - 1, breaking=big); out.append(row)
            print("parity", i, len(on), "on | x from", np.round(np.exp(lg.min()), 3), "to", np.round(np.exp(lg.max()), 2), "| orders of the independent products", first, "| W = 0 forced up to", first[-1] - 1, "fields | largest that break it (weight, fields, product of x)", [q[:3] for q in big], round(time.time() - t0), "s", flush=True)
    p = Path(__file__).parents[1] / "data/build_m1su3_sets.json"; j = json.loads(p.read_text()); j["points"] = out; j["points_note"] = "D = F = 0 with the exact three- and four-field couplings; v = real and imaginary part in string units (48 pi^2 v^2 = 12 X, |phi|^2 = X M_P^2 / (4 pi y)); weights: common weight 1 of all shorter products"; p.write_text(json.dumps(j, indent=0) + "\n")


def names():
    """store the parities that pass (all hidden and extra pairs with a mass at some order) with their even neutral fields by name -> data/build_m1su3_sets.json"""
    import json
    cm, l = tools(); full = cm.get("M1.terms.pkl"); out = {"key": cm.NAME["M1"], "note": "parity = number in chars of allorders_labels.py; fields = component names of Content; all are neutral and do not feel the hidden SU(3)", "parities": {}, "sets": []}
    for i in (2, 3, 12, 72, 76, 77, 78, 79, 92):
        z = l.c.d["chars"][i]; out["parities"][i] = {"even": [full["names"][k] for k, j in enumerate(l.neu) if z["field"][j] == 0], "chi": [int(v) for v in z["chi"]]}
    for f in sorted(cm.WORK.glob("signed4.*.pkl")):
        i = int(f.name.split(".")[1])
        for on, b, r, got in cm.get(f.name)[0]:
            out["sets"].append({"parity": i, "fields": [full["names"][k] for k in on], "D = F = 0 to four fields solved": len(got)}) if got else None
    for f in sorted(cm.WORK.glob("walk.*.pkl")):
        for on, *_ in cm.get(f.name):
            out["sets"].append({"parity": int(f.name.split(".")[1]), "fields": [full["names"][k] for k in on], "D = F = 0 to four fields solved": 1})
    out["sets"].sort(key=lambda s: len(s["fields"]))
    p = Path(__file__).resolve().parents[1] / "data" / "build_m1su3_sets.json"; p.write_text(json.dumps(out, indent=0) + "\n")
    print("parities", len(out["parities"]), {i: len(v["even"]) for i, v in out["parities"].items()}, "sets", len(out["sets"]))


def signed(q0=0, t0=0, i=2, many=3, K=4, secs=8, N=6, least=.2, clock=80):
    """as `whole`, and no two exact F equations may ask different numbers for the same ratio (cuts added as they appear); then D = F = 0 is solved with the exact coefficients"""
    import time
    t = time.time(); cm, l = tools(); full, x = alive(cm), cm.get("exact.pkl"); i, K, lo = int(i), int(K), {b: v for b, v in (("Q", int(q0)), ("8", int(t0)), ("W", int(t0))) if v}
    d = full | {"blocks": {b: [(f, r) for f, r in v if len(r) <= K] for b, v in full["blocks"].items()}}; B = dict(cm.B)
    for b in lo: d["blocks"].pop(b); del cm.B[b]
    s = cm.Set("M1", i, int(N), K, {}, l=l, d=d, least=float(least)); cm.B.update(B)
    for b, v in lo.items():
        for r in {frozenset(r) for _, r in full["blocks"][b] if len(r) < v and set(r) <= set(s.even)}: s.rows.append(({s.at[k]: 1. for k in r}, -np.inf, len(r) - 1.))
    fit6 = full | {"blocks": {b: [z for z in v if len(z[1]) <= 6] for b, v in full["blocks"].items()}}
    fn = f"signed4.{i}.{q0}.{t0}.{K}.pkl"; out, cuts = cm.get(fn) if (cm.WORK / fn).exists() else ([], [])
    row = lambda c: s.rows.append(({s.at[k]: 1. for k in c[0]} | {s.y(frozenset(p)): -1. for p in c[1]}, -np.inf, len(c[0]) - 1.))
    for f, v in equations(full, s.even, 4).items():                             # an equation that has products of three or four fields must balance among them
        y = [s.y(frozenset(p)) for p in v]
        for a in y: s.rows.append(({a: -1.} | {b: 1. for b in y if b != a}, 0., np.inf))
    for c in cuts: row(c)
    for on, *_ in out: s.ban(on)
    n = 0
    while n < int(many) and time.time() - t < float(clock):
        r = s.solve(float(secs))
        if not r: print("no more:", s.status); break
        on = r[0]; bad = clashes(full, x, on)
        if bad:
            allp = {}
            for w in full["W"]:
                if len(w) <= 4:
                    for f in set(w):
                        z = list(w); z.remove(f); allp.setdefault(f, set()).add(tuple(sorted(z)))
            for f, g, u in bad:
                third = {p for h in (f, g) for p in allp[h] if not set(p) <= u and all(k in s.at for k in p)}
                c = (sorted(u), sorted({tuple(sorted(set(p))) for p in third})); cuts.append(c); row(c)
            continue
        s.ban(on); n += 1; c = cost(l, full, on); z = Sizes(l, fit6, i, on=on); b = min((z.best(k) for k in range(3)), key=lambda q: np.abs(q[1]).max())
        g = Flat(l, fit6, x, i, on, 4); got = []
        for seed in range(6):
            q, v, _ = g.go(b[0][:-1] if b[0] is not None else np.log(np.maximum(r[1] / 12, 1e-2)), seed)
            if v < 1e-9: got.append(q)
        out.append((on, b[0], b[1], got))
        print(len(on), "on", " ".join(full["names"][k] for k in on), "|", {b: "".join(str(int(v)) if v < 1e3 else "-" for v in w) for b, w in c.items()}, "| F equations", len(g.eq), "| miss with free sizes", f"{np.abs(b[1][:4]).max():.1f}", "| exact zeros", len(got), "of 6" + (f", free directions {g.free(got[0])}" if got else f", smallest {v:.1e}"), flush=True)
    print("parity", i, "Q from", q0, "octet from", t0, "K", K, "| sign cuts", len(cuts), "| status", s.status, round(time.time() - t), "s"); cm.keep(fn, (out, cuts))


def whole(q0=2, t0=5, i=2, many=12, K=4, start=0, secs=6):
    """several sets for one parity (each new one leaves out the sets found before), with the sizes fitted inside each: miss between forces and brake, number of F equations, directions left"""
    import time
    t = time.time(); cm, l = tools(); full = alive(cm); i, K, lo = int(i), int(K), {b: v for b, v in (("Q", int(q0)), ("8", int(t0)), ("W", int(t0))) if v}
    d = full | {"blocks": {b: [(f, r) for f, r in v if len(r) <= K] for b, v in full["blocks"].items()}}
    B = dict(cm.B)
    for b in lo: d["blocks"].pop(b); del cm.B[b]
    s = cm.Set("M1", i, 6, K, {}, l=l, d=d); cm.B.update(B)
    for b, v in lo.items():
        for r in {frozenset(r) for _, r in full["blocks"][b] if len(r) < v and set(r) <= set(s.even)}: s.rows.append(({s.at[k]: 1. for k in r}, -np.inf, len(r) - 1.))
    fit6 = full | {"blocks": {b: [x for x in v if len(x[1]) <= 6] for b, v in full["blocks"].items()}}
    out = cm.get(f"whole.{i}.pkl") if (cm.WORK / f"whole.{i}.pkl").exists() else []
    for on, *_ in out: s.ban(on)
    for _ in range(int(many)):
        r = s.solve(float(secs))
        if not r: print("no more:", s.status); break
        on = r[0]; s.ban(on); e = equations(full, on)
        z = Sizes(l, fit6, i, on=on); b = min((z.best(k) for k in range(4)), key=lambda x: np.abs(x[1]).max())
        out.append((on, b[0], b[1])); c = cost(l, full, on)
        one = {n: min((len(v) for f, v in equations(full, on, n).items()), default=0) for n in (4, 5, 6)}
        ask = z.ask(b[0][:-1], np.exp(b[0][-1]))[0] if b[0] is not None else []
        print(len(on), "on, F equations", {n: len(equations(full, on, n)) for n in (3, 4, 5, 6)}, "fewest products", one, "| left", len(on) - 12 - len(e), "| miss", f"{np.abs(b[1][:4]).max():.1f} D {np.abs(b[1][4:]).max():.1f}", "ask", np.round(ask, 1).tolist(), "|", {b: "".join(str(int(x)) if x < 1e3 else "-" for x in v) for b, v in c.items()}, " ".join(full["names"][k] for k in on), flush=True)
        if time.time() - t > 85: break
    cm.keep(f"whole.{i}.pkl", out)


class Flat:
    """D = 0 and F = 0 to N fields on one set, F with the exact coefficients (three, four fields and the known ones of five; others: 1 or a draw)"""

    def __init__(s, l, d, x, i, on, N=4, rng=None, mS=1e8, light=True):
        s.z = z = Sizes(l, d, i, mS=mS, light=light, on=on); s.on = on; at = {k: a for a, k in enumerate(z.ev)}; s.n = len(on)
        s.eq, s.unknown = [], 0; draw = {}
        for f, ps in equations(d, on, N).items():
            E, c = [], []
            for r in ps:
                t = tuple(sorted((*r, f)))
                if t in x["W"]: v = x["W"][t]
                else:
                    if t not in draw: draw[t] = 1.5 if rng is None else rng.uniform(.5, 1.5) * rng.choice([-1, 1])
                    v = draw[t]
                e = np.zeros(s.n)
                for k in r: e[at[k]] += 1
                E.append(e); c.append(v * t.count(f))
            s.eq.append((d["names"][f], np.array(E), np.array(c)))
        s.unknown = len(draw)

    def F(s, z):
        """each F over the sum of its terms, and the D equations"""
        u, th = z[:s.n], z[s.n:]; lv = .5 * u + .5 * np.log(12 / 48 / np.pi**2); out = []
        for _, E, c in s.eq:
            a = c * np.exp(E @ lv + 1j * (E @ th)); w = a.sum() / np.abs(a).sum(); out += [w.real, w.imag]
        return np.r_[out, s.z.D @ np.exp(u) - s.z.t]

    def go(s, start, seed, soft=0.):
        from scipy.optimize import least_squares
        rng = np.random.default_rng(seed); z = np.r_[np.clip(start + rng.normal(size=s.n) * .5 * (seed > 0), -13, 2.5), rng.uniform(-np.pi, np.pi, s.n)]
        o = least_squares(lambda q: np.r_[s.F(q), soft * np.minimum(q[:s.n] + 9, 0)], z, bounds=(np.r_[np.full(s.n, -14), np.full(s.n, -50)], np.r_[np.full(s.n, 3), np.full(s.n, 50)]), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200)
        return o.x, float(np.abs(s.F(o.x)).max()), o

    def free(s, z):
        J = np.array([(s.F(z + h) - s.F(z - h)) / 2e-6 for h in np.eye(2 * s.n) * 1e-6]).T
        sv = np.linalg.svd(J, compute_uv=False); r = int((sv > 1e-6 * sv[0]).sum())
        return 2 * s.n - r - np.linalg.matrix_rank(s.z.D, tol=1e-6)               # the phases moved by the broken charges do not count


def solve(i=2, N=4, tries=6, first=0, many=99):
    """D = F = 0 with exact coefficients on the stored sets of `whole`, starting from the sizes that fit; then what the four ask, nothing moved"""
    import time
    t = time.time(); cm, l = tools(); d, x = alive(cm), cm.get("exact.pkl"); d["blocks"] = {b: [z for z in v if len(z[1]) <= 6] for b, v in d["blocks"].items()}
    keep = []
    for a, (on, b, f) in enumerate(cm.get(f"whole.{i}.pkl")):
        if a < int(first) or a >= int(first) + int(many) or b is None: continue
        g = Flat(l, d, x, int(i), on, int(N)); got = []
        for seed in range(int(tries)):
            z, v, _ = g.go(b[:-1], seed)
            if v < 1e-9:
                y = 10.
                for _ in range(60): y = .5 * y + .5 * float(np.mean(g.z.ask(z[:g.n], y)[0][:3])) / 2
                ask, _, m = g.z.ask(z[:g.n], y); got.append((float(np.ptp(ask)), z, y, ask))
        got.sort(key=lambda q: q[0])
        print(a, len(on), "on | miss with sizes free", f"{np.abs(f[:4]).max():.1f} | F equations {len(g.eq)}, zeros {len(got)} of {tries}", *([f"free directions {g.free(got[0][1])} | spread of what the four ask {got[0][0]:.1f} to {got[-1][0]:.1f}; best", np.round(got[0][3], 1).tolist(), "X", np.round(np.exp(got[0][1][:g.n]), 3).tolist()] if got else ["smallest", f"{v:.1e}"]), flush=True)
        keep += [(a, on, *q) for q in got]
        if time.time() - t > 85: print("clock: next", a + 1); break
    cm.keep(f"solve.{i}.{N}.pkl", keep)


def forces():
    """what the forces ask of M1 with superpartners at m_S and gauginos of the brake (wino 0.05, gluino 0.1, bino as the wino, in units of m_S) or all at m_S.  One loop.  q, d, l, e, t = sum of ln(M/m)/2pi over the Q, d, L, e pairs and the octet = triplet"""
    M = 5.27e17 * np.sqrt(4 * np.pi / 11.)
    a0, sm, su = np.array([59.0, 29.6, 8.45]), np.array([41 / 10, -19 / 6, -7.]), np.array([33 / 5, 1., -3.])
    for mS in (4e7, 1e8, 1e9):
        for nm, g in (("all at m_S", (1, 1)), ("gauginos of the brake", (.05, .1))):
            r = a0 - (sm * np.log(mS / 91.2) + su * np.log(M / mS)) / 2 / np.pi - np.array([0, 4 / 3 * np.log(1 / g[0]), 2 * np.log(1 / g[1])]) / 2 / np.pi
            qt = ((r[1] - r[0]) + .4 * (r[2] - r[1])) / 2.4                      # q + t (with e = 0), whatever d and l are
            dl = r[2] - r[1]                                                     # d - l = q - t + dl
            print(f"m_S {mS:.0e} {nm}: 1/alpha {np.round(r, 1)} | q + t = {qt:.2f} + e/2: geometric mean of the Q and octet masses {M * np.exp(-np.pi * qt):.1e} GeV | d - l = q - t + {dl:.2f} | 1/alpha = {r[0] - .4 * dl - .1 * qt:.1f} - l at q = t | l for 23.1, 20.9: {r[0] - .4 * dl - .1 * qt - 23.1:.1f} {r[0] - .4 * dl - .1 * qt - 20.9:.1f}, in factors of ten {(r[0] - .4 * dl - .1 * qt - 23.1) * 2.73:.0f} {(r[0] - .4 * dl - .1 * qt - 20.9) * 2.73:.0f}")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
