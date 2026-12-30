# ruff: noqa: E501, E731, E741, B023
r"""core-m1both: can M1 (551D40AD725A) have its families AND its three forces at one point?  (report core-m1both.md, R13260 to R13279)

Uses core_fair1.py (tables of W, masses, neutrinos, proton), core_forces1.py (running) and, for F beyond four fields, core_review1_terms.py (a second program).

old          : R7824 and R7833 under the rule 'one Higgs tuned by hand': classes to every order, forces left, largest octet products of ANY length
levers       : point A of core-fair1: which values are in every octet product, least values that D = 0 allows, and how far the octet can go down
sets A B N   : parents A ... B-1 in steps of N of the list of core-fair1 without one-term equation (one per parent): is an octet below 1e14 GeV compatible with D, F?   (mixed-integer programme)
solve TAG V T: values with 60.0 = V and every octet product, of any length, below 10^-T; then 40 digits and ranks with core_fair1.point
lists TAG    : mass products to 11 values and, entry by entry, the largest of any length
masses TAG   : eight draws, forces with the masses of the point (octet and triplet each with its own)
strong TAG   : strong couplings at M_Z that the same freedom would accept
higher TAG K : D and F to K fields with 124.0 on, coefficients drawn from five fields on, three draws (exact zeros of core_review1.json out)
after TAG    : masses and forces at those points of 38 values
second TAG   : D, F and generators at the point with the program of core-review1
heavy TAG    : forces with m_S from 1e10 to 1e11 GeV;  light TAG K SEED : neutrinos;  proton TAG : as in core_fair1.py
Size of a product of k values: (2.5 v1) ... (2.5 vk) / 2.5 x 2 x 1.36e18 GeV for the octet.  Every bound on the octet is WITHOUT the 1 / n! of repeated fields; the drawn masses have it.
Run: SCRATCH=/tmp/m1-joint WORK=... PYTHONPATH=../../../src:. python core_m1both.py <command>     (WORK holds long A 11 and sort of core_fair1.py)     each about a minute
"""
import itertools
import json
import os
import sys
import time
import warnings
from collections import Counter, defaultdict
from math import factorial

import core_fair1 as c
import core_forces1 as cf
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, least_squares, linprog, milp

A0, OUT = c.STORE["A"], c.HERE / "core_m1both.json"
c.OUT, c.STORE = OUT, json.loads(OUT.read_text()) if OUT.exists() else {}
LN, L25 = np.log(10), np.log(2.5)
cf.PUSH["8o"] = cf.PUSH["8"]                                    # the octet with its own mass, not tied to the triplet
OLD = ("A2", "end point 23")


def old_values():
    d = json.loads((c.HERE / "s551d_levers_points_quoted.json").read_text())
    F = [f["name"].strip("()").replace(", ", ".") for f in d[next(k for k in d if k.startswith("fields ("))]]
    return {t: {n: complex(float(a), float(b)) for n, (a, b) in zip(F, d["points"][t]["v (re, im)"], strict=True) if abs(complex(float(a), float(b))) > 1e-14} for t in OLD}


# ---------------------------------------------------------------- products of any length: integer programme over the charges
class Entry:
    def __init__(s, on, f, most=40, loose=False):
        import m4_exact_scale as sl
        s.on, s.f, s.most, s.loose = sorted(on), list(f), most, loose
        s.ids = [int(c.ct.neu[i]) for i in s.on]
        s.L, s.r = sl.Least(c.m, s.ids), (c.m.t - sum(c.m.x[j] for j in f)).astype(float)
        s.g = c.gr.Terms(str(c.SCR / "L.pkl"), 0, [c.nm[i] for i in s.on])

    def __call__(s, b, k=1, secs=5, cap=1e9):
        """the K largest products: (-log10 of the product of 2.5 v, fields); b = field -> -log10(2.5 v)"""
        from core_octet import solve as ilp
        got, out, co = [], [], np.array([b[i] for i in s.on]) + 1e-4
        for _ in range(k + 6):
            if len(out) >= k:
                break
            e, _st = ilp(s.L, co, s.r, len(s.on), got, s.most, secs)
            if e is None:
                break
            v = float(np.dot([b[i] for i in s.on], e))
            if v > cap:
                break
            got.append(e)
            w = tuple(i for i, n in zip(s.on, e, strict=True) for _ in range(n))
            if s.loose or s.g.ok([*s.f, *(int(c.ct.neu[i]) for i in w)]):
                out.append((v, w))
        return out


octet = lambda on, k="8", loose=False: Entry(on, [c.T[c.B[k][0]][0]] * 2, loose=loose)      # loose: every product the charges allow counts, a stricter bound
sizes = lambda on, y: {f: -(y[i] + L25) / LN for i, f in enumerate(on)}
gev = lambda b: 2 * c.MS / 2.5 * 10**-b


# ---------------------------------------------------------------- can the sizes balance?  mixed-integer programme
def table():
    global W, X, DEG
    W = c.W3 + c.get("osc.pkl") + c.get("words.pkl")
    X = np.zeros((len(W), len(c.nm)), np.int16)
    for a, t in enumerate(W):
        for i in t:
            X[a, i] += 1
    DEG = X.sum(1)


def equations(on, top):
    off = np.ones(len(c.nm), bool)
    off[on] = False
    n, e = X[:, off].sum(1), defaultdict(list)
    for a in np.flatnonzero((n <= 1) & (DEG <= top)):
        for j in np.flatnonzero(X[a] * off) if n[a] == 1 else np.flatnonzero(X[a]):
            z = X[a].copy()
            z[j] -= 1
            e[int(j)].append(z[on])
    return {j: np.unique(np.array(v), axis=0) for j, v in e.items()}


def balance(on, target, octs, top, limit=8, tol=.5, low=-.15, cut=1., high=7.):
    """sizes b = -log10(2.5 v): the largest term of every F equation comes at least twice (to a factor 3), D = 0, the listed octet products below 10^-target; least total size"""
    on, n = sorted(on), len(on)
    pos, E, q = {f: i for i, f in enumerate(on)}, equations(on, top), c.RAWQ[[c.back[i] for i in on]] / 432.
    if any(len(t) == 1 for t in E.values()):
        return None, "one term"
    nv, rows, ints, lo, hi = 3 * n, [], [0] * n + [1] * n + [0] * n, [low] * n + [0] * 2 * n, [high] * n + [1] * n + [.36] * n
    add = lambda d, a, b: rows.append((d, a, b))
    w = lambda b: .16 * 10**(-2 * b)                            # v^2
    g = (w(low) - w(cut)) / (cut - low)
    for i in range(n):                                          # b, big or small, v^2 (chord above, tangents below)
        add({i: 1, n + i: cut}, cut, np.inf)
        add({i: 1, n + i: high - cut}, -np.inf, high)
        add({2 * n + i: 1, n + i: -.36}, -np.inf, .0016)
        add({2 * n + i: 1, i: g, n + i: 5 * g}, -np.inf, w(low) + g * low + 5 * g)
        for b in (-.1, .1, .35, .7):
            add({2 * n + i: 1, i: 2 * LN * w(b)}, w(b) * (1 + 2 * LN * b), np.inf)
    for k in range(22):
        if d := {2 * n + i: q[i, k] for i in range(n) if q[i, k]}:
            add(d, -c.TR[k], -c.TR[k])
    for t in E.values():
        m, p = nv, [nv + 1 + k for k in range(len(t))]
        nv += 1 + len(t)
        ints, lo, hi = ints + [0] + [1] * len(t), lo + [-2.] + [0] * len(t), hi + [60.] + [1] * len(t)
        for k, r in zip(p, t, strict=True):
            d = {i: int(x) for i, x in enumerate(r) if x} | {m: -1}
            add(d, 0, np.inf)
            add(d | {k: 60.}, -np.inf, 60. + tol)
        add(dict.fromkeys(p, 1), 2, np.inf)
    for r in {tuple(sorted(Counter(r).items())) for r in octs}:
        add({pos[f]: k for f, k in r}, target, np.inf)
    M = sp.lil_matrix((len(rows), nv))
    for a, (d, _, _) in enumerate(rows):
        for k, x in d.items():
            M[a, k] = x
    r = milp(np.r_[np.ones(n), np.zeros(nv - n)], constraints=LinearConstraint(M.tocsr(), [z[1] for z in rows], [z[2] for z in rows]), bounds=Bounds(lo, hi), integrality=ints, options={"time_limit": limit, "mip_rel_gap": .05})
    return (None, "infeasible" if r.status == 2 else "clock") if r.x is None else (dict(zip(on, r.x[:n], strict=True)), "")


def lazy(on, target, top, octs=(), secs=40, loose=False):
    """octet products are found one after another, the largest first, until none is above the bound"""
    O, octs, t0 = octet(on, loose=loose), list(octs), time.time()
    while time.time() - t0 < secs:
        b, why = balance(on, target, octs, top)
        if b is None:
            return None, why, octs
        z = O(b)
        if not z or z[0][0] >= target - .05:
            return b, "", octs
        octs.append(z[0][1])
    return None, "clock", octs


def least_by_D(on):
    q, o = c.RAWQ[[c.back[i] for i in on]] / 432., {}
    for k in range(len(on)):
        r = linprog(np.eye(len(on))[k], A_eq=q.T, b_eq=-c.TR, bounds=[(1e-9, .4)] * len(on))
        if r.fun > 1e-4:
            o[c.nm[on[k]]] = round(r.fun**.5, 3)
    return o


def levers():
    table()
    on, L = [c.at[n] for n in A0["names"]], c.get("longA.pkl")
    o8 = sorted({r for _, r in L["8"]}, key=len)
    print("octet products to 11 values", len(o8), "| in every one:", [c.nm[i] for i in set.intersection(*map(set, o8))], "| shortest", [c.nm[i] for i in o8[0]])
    print("least values that D = 0 allows in the 37 fields:", least_by_D(on))
    print("60.0 in the octet products", any(c.at["60.0"] in r for r in o8), "| in the F equations to four fields", any(t[:, sorted(on).index(c.at["60.0"])].any() for t in equations(sorted(on), 4).values()))
    print("largest octet products of any length at the point of core-fair1", [(f"{gev(v):.0e}", len(w)) for v, w in octet(on)(sizes(on, np.array(A0["log values"], float)[:, 0]), 5)])
    print("smallest products with 60.0 in", {k: (sum(c.at["60.0"] in r for _, r in L[k]), len(L[k])) for k in L})
    octs = []
    for T in (3.4, 4.4, 5.4):
        b, why, octs = lazy(on, T, 4, octs)
        print(f"every octet product below 10^-{T} = {gev(T):.0e} GeV, F to four fields:", why or "possible, small values " + str({c.nm[i]: round(float(10**-x / 2.5), 5) for i, x in b.items() if x > 1.5}), flush=True)


def sets(a, b, step=1):
    """one support per parent (stored set + one field), the one with most values; every STEP-th parent"""
    table()
    fn, par = c.WORK / "sets.json", defaultdict(list)
    for z in c.get("sort.pkl"):
        if z[0] == 8 and z[1] == 22:
            par[z[5]].append(z)
    old, t0 = json.loads(fn.read_text()) if fn.exists() else {}, time.time()
    for p in sorted(par)[int(a):int(b):int(step)]:
        key = f"{p[0]} {c.nm[p[1]]}"
        if key not in old and time.time() - t0 < 60:
            on = max(par[p], key=lambda z: len(z[4]))[4]
            r, why, octs = lazy(on, 4., 7, secs=12, loose=True)
            old[key] = [why or "possible", len(on), len(octs), sorted(c.nm[i] for i, x in (r or {}).items() if x > 1.5), min(map(len, octs), default=0)]
            fn.write_text(json.dumps(old))
    print(len(par), "parents of", sum(map(len, par.values())), "supports | done", len(old), Counter(v[0] for v in old.values()))
    c.store("sets", parents=len(par), result=old)
    print("small values needed", Counter(" ".join(v[3]) for v in old.values() if v[0] == "possible").most_common(12))


# ---------------------------------------------------------------- the point
def solve(tag, v60, T):
    """zeros of D and F (exact, four fields) with 60.0 given and every octet product below 10^-T"""
    table()
    on, T, n = [c.at[x] for x in A0["names"]], float(T), len(A0["names"])
    p, O, pos = c.Point(A0["raw"]), octet(on), {f: i for i, f in enumerate(on)}
    b, why, octs = lazy(on, T + .2, 4)
    y0, k = np.r_[[-LN * b[f] - L25 for f in on], np.random.default_rng(2).uniform(-np.pi, np.pi, n)], pos[c.at["60.0"]]
    y, octs, t0 = y0, set(octs), time.time()
    while time.time() - t0 < 60:
        E = np.array([np.bincount([pos[f] for f in w], minlength=n) for w in octs], float)

        def fun(q, pull):
            r, J = p.every(q)
            u, I = E @ (q[:n] + L25) + (T + .05) * LN, np.eye(2 * n)
            return np.concatenate([r, .3 * np.maximum(u, 0), [.3 * (q[k] - np.log(float(v60)))], pull * (q[:n] - y0[:n])]), np.vstack([J, .3 * np.c_[E * (u > 0)[:, None], 0 * E], .3 * I[[k]], pull * I[:n]])
        for pull in (.02, .002, 0.):
            r = least_squares(lambda q: fun(q, pull)[0], y, lambda q: fun(q, pull)[1], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300, bounds=(np.r_[np.full(n, -20), np.full(n, -80)], np.r_[np.full(n, np.log(.6)), np.full(n, 80)]))
            y = r.x
        z = O(sizes(on, y))[0]
        print("cost", f"{2 * r.cost:.0e}", "| octet products bounded", len(octs), f"| largest of any length {gev(z[0]):.0e} GeV with {len(z[1])} values", flush=True)
        if z[0] >= T:
            break
        octs.add(z[1])
    c.keep(f"zero{tag}.pkl", (on, (63, c.at["60.0"]), 1, [y]))
    c.point(tag)
    c.store(tag, given={"60.0": float(v60), "octet bound, GeV": float(f"{gev(T):.2g}")}, values={x: float(f"{np.exp(v):.3g}") for x, v in zip(A0["names"], y, strict=False)}, exact_zeros=A0["exact_zeros"])


def lists(tag, base="A", K=11):
    """products to 11 values plus the three largest of any length of every entry of the pair matrices (fifteen for octet and triplet)"""
    z, t0 = c.STORE[tag], time.time()
    on = [c.at[x] for x in z["names"]]
    b, new = sizes(on, np.array(z["log values"], float)[:, 0]), 0
    if base == "A":
        L = c.get("longA.pkl")
    else:
        L, K = c.listing(on, int(K), list(c.B), 60)
    lat = c.m.lattice(c.ct.neu[sorted(on)])
    w = c.reduce(lat, c.m.t)
    for k in "8WQeLd":
        have = {(f, tuple(sorted(r))) for f, r in L[k]}
        for f in itertools.product(*[c.T[x] for x in c.B[k]]):
            if c.reduce(lat, sum(c.m.x[j] for j in f)) == w:
                for _, r in Entry(on, f, 30)(b, 15 if k in "8W" else 3, 2, 8.5):
                    if (f, tuple(sorted(r))) not in have:
                        L[k].append((f, tuple(sorted(r))))
                        have.add(L[k][-1])
                        new += 1
    c.keep(f"long{tag}.pkl", L)
    c.store(tag, reach=int(K))
    print(tag, "complete to", K, "values | longer products added", new, round(time.time() - t0), "s")


GRID = np.arange(6, 20, .5)


def joined(R, ms, f, grid=GRID):
    v = [cf.best([(k, q) for k in "QdeL" for q in r[k]] + [("8o", r["8"][0]), ("W", r["W"][0])], ms, 3e3, grid, up=f, down=f)[0] for r in R]
    return [round(min(v), 2), round(max(v), 2), f"{sum(x < .5 for x in v)} of {len(v)}"]


def masses(tag, seeds=8):
    s = c.At(tag)
    R = [s.draw(k) for k in range(100, 100 + int(seeds))]
    for k in ("8", "W", "tuned", "Q", "d", "e", "L", "up", "down", "leptons", "mixing"):
        print("  ", k, [c.rng2([r[k][i] for r in R]) for i in range(len(R[0][k]))])
    F = {f"m_S {ms:.0e}, factor {f}": joined(R, ms, f) for ms in (1e7, 1e8, 1e9, 5e9) for f in (1, 3)}
    print("   largest error of 1/alpha at M_Z, gauginos 3 TeV", F, flush=True)
    c.store(tag, forces=F, draws=[{k: [float(f"{x:.3g}") for x in v] for k, v in r.items()} for r in R])


def strong(tag):
    a = cf.A0.copy()
    for f in (1, 3):
        for r in c.STORE[tag]["draws"][:3]:
            ok = []
            for s in np.arange(.06, .31, .01):
                cf.A0 = np.array([a[0], a[1], 1 / s])
                if joined([r], 1e8, f, np.arange(6, 20, 1.))[0] < .5:
                    ok.append(round(float(s), 2))
            print(tag, "factor", f, "| strong couplings at M_Z that pass:", (ok[0], ok[-1]) if ok else "none", flush=True)
    cf.A0 = a


# ---------------------------------------------------------------- beyond four fields, with the program of core-review1
def higher(tag, K=7, seeds=3):
    os.environ["EXTRA"] = "124.0"
    os.environ["WORK"] = str(c.WORK)
    import core_review1 as c1
    import mpmath as mp
    z = c.STORE[tag]
    c1.values = lambda: (list(z["raw"]), [mp.exp(mp.mpc(a, b)) for a, b in z["log values"]])
    import core_review1_terms as r
    r.four(8 if int(K) > 7 else 7)
    eq, n, names = c.pickle.loads((c.WORK / "four.pkl").read_bytes()), len(r.ON), [r.NAME[j] for j in r.ON]
    r.X[-1] = 1e-3
    zero = {k for k, v in json.loads((c.HERE / "core_review1.json").read_text())["neutral"].items() if v == "zero"}
    at, gens = {s: i for i, s in enumerate(r.ON_RAW)}, [np.diag(c1.Q[r.ON_RAW, a] / 432) for a in range(22)]
    for _, gen in c1.Q4["generators"]:
        M = np.zeros((n, n))
        for e in gen:
            if e[0] in at and e[1] in at:
                M[at[e[0]], at[e[1]]] += e[2]
        if M.any():
            gens.append(M)
    tr, y0 = np.r_[c1.Q.sum(0) / 432 / (48 * np.pi**2), np.zeros(len(gens) - 22)], np.r_[np.log(abs(r.X)), np.angle(r.X)]
    pin = [names.index(x) for x in ("60.0", "111.0")]
    for s in range(int(seeds)):
        ph, rows = {}, []
        for a, (j, v) in enumerate(sorted(eq.items())):
            for k, co, e in v:
                ids = [j, *(r.ON[i] for i in np.repeat(np.arange(n), e.astype(int)))]
                if k > int(K) or " ".join(r.NAME[q] for q in sorted(ids)) in zero:
                    continue
                if k > 4:                                       # one random factor per content of multiplets
                    tot = tuple(sorted(Counter(r.C[q][0] for q in ids).items()))
                    g = np.random.default_rng([s, *[x for q in tot for x in q]])
                    co = co * ph.setdefault(tot, complex(g.normal(), g.normal()) / 2**.5)
                rows.append((a, co, e))
        used = sorted({a for a, *_ in rows})
        ix, co, e = np.array([used.index(a) for a, *_ in rows]), np.array([q[1] for q in rows]), np.array([q[2] for q in rows], float)

        def fun(y, pull):
            w = co * np.exp(e @ (y[:n] + 1j * y[n:]))
            x, f, a = np.exp(y[:n] + 1j * y[n:]), np.zeros(len(used), complex), np.bincount(ix, abs(w), len(used))
            np.add.at(f, ix, w)
            d = np.array([x.conj() @ M @ x for M in gens]) + tr
            return np.r_[(f / a).real, (f / a).imag, 30 * d.real, 30 * d.imag, .3 * (y[pin] - y0[pin]), pull * (y - y0)[:n - 1]]
        y = y0
        for pull in (.03, .003, 0.):
            o = least_squares(fun, y, args=(pull,), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
            y = o.x
        x = np.exp(y[:n] + 1j * y[n:])
        g = np.linalg.svd(c1.moved(dict(zip(r.ON_RAW, x, strict=True))), compute_uv=False)
        top = octet([c.at[q] for q in names])(sizes([c.at[q] for q in names], y))[0]
        print(tag, "to", K, "fields, draw", s, "| equations", len(used), "| cost", f"{2 * o.cost:.0e}", "| sizes changed by a factor", f"{np.exp((y - y0)[:n - 1]).min():.2f} to {np.exp((y - y0)[:n - 1]).max():.2f} | 124.0 = {abs(x[-1]):.1e} | generators broken", int((g > 1e-9 * g[0]).sum()), f"(22nd {g[21]:.0e}, 23rd {g[22]:.0e}) | largest octet product {gev(top[0]):.0e} GeV", flush=True)
        if 2 * o.cost < 1e-18:
            c.store(f"{tag} to {K} fields, draw {s}", names=names, raw=[int(q) for q in r.ON_RAW], **{"log values": [[repr(float(u)), repr(float(v))] for u, v in zip(y[:n], y[n:], strict=True)], "cost": float(f"{2 * o.cost:.1g}"), "exact_zeros": A0["exact_zeros"]})


def after(tag):
    lists(tag, "", 9)
    masses(tag, 4)


def second(tag):
    """D, F of all 272 states and the generators at the point, with the program of core-review1"""
    import core_review1 as c1
    import mpmath as mp
    z = c.STORE[tag]
    c1.values = lambda: (list(z["raw"]), [mp.exp(mp.mpc(a, b)) for a, b in z["log values"]])
    c1.point()
    c1.forces()


def heavy(tag):
    """forces with the heavier superpartners that proton decay asks for"""
    F = {f"m_S {ms:.0e}, factor {f}": joined(c.STORE[tag]["draws"], ms, f) for ms in (1e10, 3e10, 1e11) for f in (1, 3)}
    print(tag, F, flush=True)
    c.store(tag, forces=c.STORE[tag]["forces"] | F)


def light(tag, K=9, seed=100):
    """neutrinos with one draw of the coefficients (about two minutes)"""
    f = c.At.draw
    c.At.draw = lambda x, _: f(x, int(seed))
    c.neutrinos(tag, K)
    c.At.draw = f
    z = c.STORE[tag]
    c.store(tag, neutrinos=z.get("neutrinos", {}) | {f"draw {seed}, to {K} values": {"three light, eV": z.pop("neutrinos_eV"), "lightest N, GeV": z.pop("lightest_N_GeV")}})


# ---------------------------------------------------------------- the two old points
def old():
    import sympy
    for tag, v in old_values().items():
        on = sorted(c.at[k] for k in v)
        x = np.zeros(len(c.FL), complex)
        for k, q in v.items():
            x[c.back[c.at[k]]] = q
        print("\n", tag, len(on), "values", f"{min(map(abs, v.values())):.0e} to {max(map(abs, v.values())):.2f}; under 1e-3:", {k: f"{abs(q):.0e}" for k, q in v.items() if abs(q) < 1e-3})
        lat = c.m.lattice(c.ct.neu[on])
        for h in c.look(lat)["higgs"]:
            print("   one tuned pair, every order:", h)
        g = c.m.gauge
        s = np.linalg.svd(np.array(c.moved(x)), compute_uv=False)
        print("   hidden charges broken", sympy.Matrix(np.unique(g[c.ct.neu[on]], axis=0).tolist()).rank(), "of 14 | hidden generators broken", int((s > 1e-9 * s[0]).sum()), "of 22; roots that no value feels:", [q for q, (_, G) in enumerate(c.q4["generators"][:8]) if not any(x[e[0]] or x[e[1]] for e in G)], "| extra U(1), of them on matter", c.ct.leftover(on)[::-1])
        print("   one-term equations to four fields:", [(c.nm[i], " ".join(c.nm[q] for q in t)) for i, t in c.single(set(on), c.W3 + c.get("osc.pkl")).items()])
        ys = np.array([np.log(abs(v[c.nm[i]])) for i in on])
        print("   largest octet products (GeV, GeV with 1/n!, values):", [(f"{gev(b):.0e}", f"{gev(b) / np.prod([factorial(q) for q in Counter(w).values()]):.0e}", len(w)) for b, w in octet(on)(sizes(on, ys), 6)], flush=True)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    c.load()
    k = sys.argv[1]
    {"proton": c.proton}.get(k, globals().get(k))(*sys.argv[2:])
