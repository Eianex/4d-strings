# ruff: noqa: E501
"""core-pairs61: the two pairs of M61 (7FC8358B7819, point of 38 values) without mass product to twelve fields  (report core-pairs61.md, R16898 to R16917)

Nothing is solved, moved or drawn.
charges : for every entry of the Q and e blocks: is there an integer solution of the linear part of all rules with values of any sign (if not: a symmetry forbids), with none negative (a product of W), and the shortest of each
products: useful entries, shortest and largest product, each through the full rules
listed B K SECS : second program, every product of the block B = Q | e to K values
groups A B N ... : all products of one entry with N values, added inside each set tied by the hidden groups; which contain no monomial of the F equations (these F = 0 cannot remove)
broken  : largest factor of a term A B in the Kahler function, conjugate values allowed
forces D MS, limit D MS : miss of the three forces with the two pairs at several masses, and the heaviest mass that passes (D = 8 or 11: d masses to that many values)
top MS  : top mass with the pairs at those masses
Run: WORK=<folder with 7FC8358B7819.pkl, made by generic_count_labels.py 7FC8358B7819:0:2> PYTHONPATH=../../../src:. python core_pairs61.py <command>     (each under 75 seconds)
"""
import copy
import itertools
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

import core_m62 as C
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

HERE = Path(__file__).resolve().parents[1] / "data"
DATA = Path(os.environ.get("CORE_DATA", HERE))
F, MS = 1.12 * 2.235260532105804, 1.12 * 1.217e18            # g_st Lambda per further field, mass unit of the line in GeV
J = lambda f: json.loads((DATA / f).read_text())             # noqa: E731
L = C.Lister("7FC8358B7819")
c = L.c
AT = {n: i for i, n in enumerate(c.name)}
NM, V = J("core_m61_w.json")["names"], J("core_m61vac.json")
ON = [AT[NM[i]] for i in V["raw38"]]                         # same order as the stored values
SIZE = np.exp(np.array(V["log values 38"], float)[:, 0])
ON38 = {c.name[j] for j in ON}
PAR = next(z["field"] for z in c.d["chars"] if z["symmetry"] == "matter parity" and all(z["field"][j] == 0 for j in ON))


def shortest(f, signed=False, kahler=False, weigh=False, only=None, cost=None, long=None):
    """fewest values n_a with sum n_a q_a = -q(f) and the linear part of all rules (charges, twist sectors, three planes, right-moving roots).
    SIGNED: the conjugate of a value may be used too (n_a = up - down); KAHLER: sum r = -6 m instead of -6 - 6 m, no sign on the root numbers; WEIGH: largest product of the stored values instead of the fewest"""
    on = np.array(ON if only is None else only)
    n, ur = len(on), int(c.d["UR"])
    N, rows, lo, hi = 2 * n + 12, [], [], []

    def add(low, high, x=None, **k):
        r, b = np.zeros(N), 0
        if x is not None:
            r[:n], r[n:2 * n], b = x[on], -x[on], -float(x[f].sum())
        for i, v in k.items():
            r[2 * n + int(i[1:])] = v
        rows.append(r), lo.append(low + b), hi.append(high + b)

    for i in range(c.p.shape[1]):
        add(0, 0, c.p[:, i])
    off = 0 if kahler else -6                                # v0 v1 v2 = m, v3 v4 sectors, v5 v6 = n1 - n3, n2 - n3, v7 = n3 / 3, v8 v9 and v10 v11 the first two planes
    for i in range(3):
        add(off, off, c.r[:, i], **{f"v{i}": 6})
    add(0, 0, c.g[:, 0], v3=-6), add(0, 0, c.g[:, 1], v4=-3)
    add(0, 0, c.pr[:, 4], v5=ur), add(0, 0, c.pr[:, 5], v6=ur)
    add(0, 0, v2=1, v5=-1, v6=-1, v7=-3)
    for i in (0, 1):
        add(0, 0, c.pr[:, 2 * i] + c.pr[:, 2 * i + 1], **{f"v{8 + i}": -ur})
        add(0, 0, **{f"v{i}": 1, f"v{8 + i}": -1, f"v{10 + i}": -3})
    if not kahler:
        add(0, np.inf, v5=1, v7=1), add(0, np.inf, v6=1, v7=1)
        for i in (0, 1):
            add(0, np.inf, **{f"v{i}": 1, f"v{10 + i}": -1})
    if long:
        rows.append(np.r_[np.ones(2 * n), np.zeros(12)]), lo.append(long), hi.append(long)
    low, up = np.zeros(N), np.full(N, np.inf)
    low[2 * n if kahler else [2 * n + i for i in (3, 4, 5, 6, 8, 9)]] = -np.inf
    if kahler:
        low[2 * n:] = -np.inf
    if not signed:
        up[n:2 * n] = 0
    w = cost if cost is not None else -np.log(F * SIZE) if weigh else np.ones(n)
    o = milp(np.r_[w, w, np.zeros(12)], constraints=LinearConstraint(np.array(rows), lo, hi), bounds=Bounds(low, up), integrality=np.ones(N), options={"time_limit": 120})
    if o.x is None:
        return o.message[:70]
    x = np.rint(o.x[:n] - o.x[n:2 * n]).astype(int)
    assert not (c.p[f].sum(0) + x @ c.p[on]).any()           # whole numbers
    return int(abs(x).sum()), {c.name[j]: int(k) for j, k in zip(on, x, strict=True) if k}


def size(n, x):
    s = dict(zip((c.name[j] for j in ON), SIZE, strict=True))
    return float(np.prod([(F * s[a])**abs(k) for a, k in x.items()]))


def charges():
    print("rank of the charges of the 38 values", np.linalg.matrix_rank(c.p[ON].astype(float)), "| of all neutral fields", np.linalg.matrix_rank(c.p[L.neu].astype(float)))
    for a, b in (("Qb", "Q"), ("eb", "e")):
        for i, j in itertools.product(L.T[a], L.T[b]):
            f = [i, j]
            if PAR[i] != PAR[j]:
                print(a, c.name[i], c.name[j], "| forbidden by the matter parity; signed, linear rules:", shortest(f, True, True), flush=True)
                continue
            print(a, c.name[i], c.name[j], "parity", PAR[i])
            for t, k in (("product of W", {}), ("W, conjugates too", {"signed": True}), ("Kahler, conjugates too", {"signed": True, "kahler": True})):
                r = shortest(f, **k)
                print("    ", t, r, "" if isinstance(r, str) else f"factor {size(*r):.1e}", flush=True)


def gev(x):
    return size(0, x) / F * MS


def products(tries="10", secs="55"):
    """useful entries: products of W, shortest and largest at the stored values (coefficient 1), several of the shortest length by random costs; each through the full rules"""
    import time
    t0 = time.time()
    rng = np.random.default_rng(61)
    for a, b in (("26.0", "111.0"), ("90.0", "91.0"), ("90.0", "49.0"), ("62.1", "49.0"), ("62.1", "91.0"), ("90.1", "6.0")):
        f = [AT[a], AT[b]]

        def ok(x, f=f):
            return L.ok([*f, *(AT[k] for k, n in x.items() for _ in range(n))])
        n, x = shortest(f)
        m, y = shortest(f, weigh=True)
        print(a, b, "| shortest", n, x, f"{gev(x):.1e} GeV, full rules {ok(x)} | largest at any length", m, y, f"{gev(y):.1e} GeV, full rules {ok(y)}", flush=True)
        got = {}
        for _ in range(int(tries)):
            if time.time() - t0 > float(secs):
                print("CLOCK")
                break
            m, y = shortest(f, cost=1 + rng.random(len(ON)) / (n + 1) / 1.01)     # total cost of one of length n stays under n + 1
            got[tuple(sorted(y.items()))] = m
        for y, m in sorted(got.items(), key=lambda z: -gev(dict(z[0]))):
            print("     ", m, " ".join(k + (f"^{v}" if v > 1 else "") for k, v in y), f"{gev(dict(y)):.1e}", ok(dict(y)))


def every(f, n):
    """all products of the entry f with exactly n values: first the least number of times each value must appear (integer programme), then a full list of the rest"""
    must = []
    for j in ON:
        r = shortest(f, long=n, cost=(np.array(ON) == j) + 0.)
        if isinstance(r, str):
            return [], []
        must += [j] * r[1].get(c.name[j], 0)
    if n - len(must) > 11:
        return must, None
    e = copy.copy(L)
    e.neu, e.tab, e.memo, e.h = np.array(ON), {}, {}, c.h[ON]
    return must, [sorted([*must, *(ON[i] for i in r)]) for r in e.rows([*f, *must], n - len(must))]


def signs():
    """sign of every component between the stored table and the frame of Content (as m1_m4_vacuum.Exact), from the stored generators"""
    back = {AT[n]: i for i, n in enumerate(NM)}
    gen = [{(b, a): v for a, b, v in ((r[0], r[1], r[2]) for r in g)} for g in J("core_m61_w.json")["generators"]]
    link = defaultdict(list)
    for i in range(len(c.d["mult"])):
        for e in c.raising(i):
            for a, b in zip(*np.nonzero(e), strict=True):
                x, y = c.at[i, int(a)], c.at[i, int(b)]
                if x not in back or y not in back:
                    continue
                z = [g.get((back[x], back[y])) or g.get((back[y], back[x])) for g in gen]
                z = [v for v in z if v]
                if not z:                                    # oscillator states are not in the stored table
                    assert c.name[x] not in ON38 and c.name[y] not in ON38, (c.name[x], c.name[y])
                    continue                                 # E and its transpose: one overall sign for each hidden SU(2), which no invariant sees
                k = np.sign(z[0]) * np.sign(e[a, b])
                link[x].append((y, k)), link[y].append((x, k))
    s = {}
    for j in back:
        if j not in s:
            s[j], todo = 1, [j]
            while todo:
                x = todo.pop()
                for y, k in link[x]:
                    if y not in s:
                        s[y] = k * s[x]
                        todo.append(y)
                    assert s[y] == k * s[x], "signs do not close"
    return s


def equations():
    """monomials of the F equations of the point to six fields, with coefficient not zero: {field: [products]}"""
    w = J("core_m61_w.json")
    t = [[NM[i] for i in q] for k in ("C3", "lam") for q, v in w[k] if abs(v) > 1e-6] + [q for q, re, im, *_ in V["W38"] if abs(complex(re, im)) > 1e-6]
    on, out = {c.name[j] for j in ON}, defaultdict(list)
    for q in t:
        for x in set(q):
            r = list(q)
            r.remove(x)
            if set(r) <= on:
                out[x].append(r)
    return out


def groups(a="26.0", b="111.0", *lengths):
    """per set of multiplets: products tied by the hidden groups, their sum at the point (largest that coefficients of size one or less, allowed by the hidden groups, can give), and which products contain no monomial of any F equation"""
    f, s = [AT[a], AT[b]], signs()
    t = dict(zip(ON, np.exp(np.array(V["log values 38"], float) @ [1, 1j]) * [s[j] for j in ON], strict=True))
    E = [Counter(r) for v in equations().values() for r in v]
    for n in map(int, lengths):
        must, z = every(f, n)
        if not z:
            print(a, b, n, "values: ", "none" if z is not None else f"too many, always present {len(must)}", flush=True)
            continue
        o, tot, free = defaultdict(list), [], []
        for r in z:
            o[tuple(c.comp[j][0] for j in r)].append(r)
        for q in o.values():
            A = np.array([c.vector([*f, *r]) for r in q], float)
            x = np.array([np.prod([F * t[j] for j in r]) for r in q]) / F * MS
            u, w, _ = np.linalg.svd(A, full_matrices=False)
            u = u[:, w > 1e-9 * w[0]]                       # coefficients allowed by the hidden groups = u k
            best, y = 0., x / abs(x).max()
            for ph in np.exp(1j * np.linspace(0, np.pi, 24, endpoint=False)):
                k = linprog(-np.real(ph * y @ u), A_ub=np.vstack([u, -u]), b_ub=np.ones(2 * len(u)), bounds=(None, None))
                assert k.status == 0, k.message
                best = max(best, -k.fun * abs(x).max())
            clean = [r for r in q if not any(all(Counter(c.name[j] for j in r)[y] >= m for y, m in e.items()) for e in E)]
            tot.append(best)
            free += [best] if clean else []
            print("   ", f"alone {abs(x).max():.1e} | together at most {best:.1e} | {len(q)} products, {u.shape[1]} coefficients, {len(clean)} without any F monomial |", " ".join(c.name[j] for j in q[abs(x).argmax()]))
        print(a, b, n, "values:", len(z), "products,", len(o), f"groups | largest group {max(tot):.1e} GeV | largest group that F = 0 cannot remove", f"{max(free):.1e}" if free else "none", flush=True)


def broken():
    """after supersymmetry breaking conjugate values may enter: largest factor times m_S for a term A B (values, conjugates) of the Kahler function, coefficient one"""
    for a, b in (("26.0", "111.0"), ("90.0", "91.0"), ("90.0", "49.0")):
        n, x = shortest([AT[a], AT[b]], signed=True, kahler=True, weigh=True)
        print(a, b, n, x, f"{size(n, x):.1e}")


CASES = {"both at m_S": (1., 1.), "both at m_S / 10 (fermions only)": (.1, .1), "both at 10 m_S": (10., 10.), "fermions at 3 TeV": (3e3, 3e3), "sizes of the products of W": (5.8e13, 1.7e13), "those / 10": (5.8e12, 1.7e12), "those x 10": (5.8e14, 1.7e14)}


def sets(d="8"):
    """stored masses of the eight draws without the two pairs; D = 8: as core_m61vac.json (d masses to eight values), 11: d masses to eleven values (core_proton.json)"""
    z = V["draws 38"]
    k = next(v for q, v in J("core_proton.json").items() if q == "M61, 38 values")["draws"]
    return [[(a, q) for a in "QdeL8W" for q in (k[i]["d pairs, GeV"] if a == "d" and d == "11" else r[a]) if q] for i, r in enumerate(z)]


def miss(p, pair, ms, f):
    """(least error of 1/alpha at M_Z over the common strength x, x).  core_recheck conventions; the two pairs (Q, e) held at the mass asked; below m_S only their fermions (two thirds of the push) are light"""
    import core_forces1 as cf
    import core_recheck as R
    S, m, K = R.runs(p, cf.K1, cf.PUSH)

    def high(s, g, x):
        r, top = cf.high(s, g, x)
        for a, q in zip("Qe", pair, strict=True):
            t = np.array(cf.PUSH[a], float) / 2 / np.pi
            r = r - t * np.log(top / max(q, s)) - (2 / 3 * t * np.log(s / q) if q < s else 0)
        return r, top
    return R.free(lambda x: R.miss(S, m, K, ms, x, f, f, high=high))


def forces(d="8", scales="1e8"):
    for ms in map(float, scales.split()):
        for n, q in CASES.items():
            pair = [v * ms if v <= 10 else v for v in q]
            out = []
            for f in (1, 3):
                r = [miss(p, pair, ms, f) for p in sets(d)]
                e, x = np.array(r).T
                out.append(f"factor {f}: {e.min():.2f} to {e.max():.2f}, pass {sum(e <= .5)} of 8, alpha at the string {1 / 2 / x.max():.4f} to {1 / 2 / x.min():.4f}")
            print(f"d masses to {d} values | m_S {ms:.0e} | {n} (Q {pair[0]:.0e}, e {pair[1]:.0e}) |", " | ".join(out), flush=True)


def limit(d="8", ms="1e8"):
    """heaviest mass of the two pairs for a miss of 0.5 with factor 3: both together, and one of them with the other at its size from W"""
    ms, P = float(ms), sets(d)
    q0, e0 = CASES["sizes of the products of W"]
    for n, pair in (("both", lambda M: (M, M)), ("Q, with e at 1.7e13", lambda M: (M, e0)), ("e, with Q at 5.8e13", lambda M: (q0, M))):
        out = []
        for p in P:
            lo, hi = np.log10(ms), 16.
            if miss(p, pair(10**lo), ms, 3)[0] > .5:
                out.append("fails even at m_S")
                continue
            for _ in range(7):
                c0 = (lo + hi) / 2
                lo, hi = (c0, hi) if miss(p, pair(10**c0), ms, 3)[0] <= .5 else (lo, c0)
            out.append(f"{10**lo:.0e}")
        print(f"d masses to {d} values | m_S {ms:.0e} | {n}: heaviest mass that passes", out, flush=True)


def top(scales="1e8", *only):
    """top mass from the exact products alone (0.403 g_st, R15744), pairs as in the table"""
    import core_forces1 as cf
    import core_topmass as T
    P0 = [(np.array(cf.PUSH[a]) * (.6, 1, 1), float(np.median(q))) for a in "QdeL8W" for q in zip(*([v for k, v in p if k == a] for p in sets()), strict=True)]
    for ms in map(float, scales.split()):
        for n in only or ("both at m_S", "both at 10 m_S", "sizes of the products of W"):
            q = [v * ms if v <= 10 else v for v in CASES[n]]
            T.pairs = lambda *_, q=q: P0 + [(np.array(cf.PUSH[a]) * (.6, 1, 1), v) for a, v in zip("Qe", q, strict=True)]
            for y in (.403, .337, .519):
                o = T.solve(lambda g, y=y: y * g, ms, "x")
                print(f"m_S {ms:.1e} | {n} | {y} g_st: top {o[0]:.1f} GeV, tan beta {o[1]:.2f}", flush=True)


def listed(block="e", top="10", secs="50"):
    """second program: every product by the full rules (e62f_set_rules.Content), one by one, to TOP values; stops by the clock"""
    import time
    e, t0 = copy.copy(L), time.time()
    e.neu, e.tab, e.memo = np.array(ON), {}, {}
    e.h = c.h[ON]
    a, b = {"e": ("eb", "e"), "Q": ("Qb", "Q")}[block]
    pairs = [f for f in itertools.product(L.T[a], L.T[b]) if PAR[f[0]] == PAR[f[1]]]
    for k in range(int(top) + 1):
        n = Counter()
        for f in pairs:
            if time.time() - t0 > float(secs):
                return print("CLOCK at", k, "values")
            n[f"{c.name[f[0]]} {c.name[f[1]]}"] += len(e.rows(list(f), k))
        print(block, k, "values:", dict(n), round(time.time() - t0, 1), "s", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
