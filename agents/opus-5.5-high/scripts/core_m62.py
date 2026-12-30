# ruff: noqa: E501, E731, E741
r"""core-m62: M62 (8F71D8187AE6) and M63 (58BFA92ACD0F), two sisters of M1, with the yardstick of core-fair1 and core-review1  (report core-m62.md)

list KEY K   : every product of W with one block of charged fields and up to K neutral fields, and every neutral product of 3 to 5 fields, by all known selection rules -> WORK/KEY.terms.pkl
structure KEY K N SECS START LOW... : integer programme, one per matter parity
exact KEY    : exact coefficients of three and four fields (needs real_w.py fields and quartic) in the format of m1_m4_vacuum.py, with the gauge identity
zeros KEY SETS k : zeros of D and F on one set
orders KEY SETS : what every mass costs
hunt KEY PARITY K N SECS SEED LOW... : set after set until one has a zero
points KEY FILE K : masses, couplings and forces at the zeros of a file
control : the forces of M1 at its stored point with these programs
higher KEY FILE TOP : do the zeros survive the products of five to TOP fields
dead KEY : products of five fields that the exact rule makes zero
five KEY SAMPLES PRODUCT... : exact coefficients of products of five fields
trim KEY FILE DEPTH : the same sets with fields switched off, asked for six fields
swap KEY a b PRODUCTS : symmetry of the exact table that takes a to b, and the sign it gives to longer products
rest KEY FILE k K : neutrinos and proton
scatter KEY FILE : forces at every zero of a file
sharp KEY FILE : 70 digits, products of three to five fields exact, exact rank of the charges
forces_left KEY : is one more force left whatever is on; fewest values for every pair
wide KEY PARITY MOST : integer programme without the restrictions of the search
WORK = own scratch folder with KEY.pkl made by allorders_labels.py (run it in a full checkout: it reads data/wide2_c.json)
Run: PYTHONPATH=../../../src:. WORK=... python core_m62.py <command>
"""
import itertools
import os
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, linear_sum_assignment

WORK = Path(os.environ.get("WORK", "."))
NAME = {"M62": "8F71D8187AE6", "M63": "58BFA92ACD0F", "M1": "551D40AD725A"}
B = {"Q": ("Qb", "Q"), "d": ("db", "d"), "e": ("eb", "e"), "L": ("H", "L"), "8": ("T1,1,0,0",) * 2, "W": ("T0,0,2,0",) * 2, "yu": ("Q", "u", "H"), "yd": ("Q", "d", "L"), "ye": ("L", "e", "L")}


def keep(name, x):
    (WORK / name).write_bytes(pickle.dumps(x))


def get(name):
    return pickle.loads((WORK / name).read_bytes())


class Lister:
    """products by hash join of sums of charges; every candidate goes through the full rules of e62f_set_rules.Content"""
    def __init__(s, key):
        from e62f_set_rules import Content
        from wide2_chosen import normalise
        s.c = c = Content(str(WORK / f"{key}.pkl"), 0)
        normalise(c)
        s.neu = np.array([j for j, t in enumerate(c.type) if t == "1"])
        s.T = {k: [j for j, z in enumerate(c.type) if z == k] for k in set(c.type)}
        s.h, s.tab, s.memo = c.h[s.neu], {}, {}

    def table(s, k):
        if k not in s.tab:
            t = np.array(list(itertools.combinations_with_replacement(range(len(s.neu)), k)), np.int16).reshape(-1, k) if k else np.zeros((1, 0), np.int16)
            with np.errstate(over="ignore"):
                h = s.h[t].sum(1) if k else np.zeros(1, np.int64)
            o = np.argsort(h, kind="stable")
            s.tab[k] = h[o], t[o]
        return s.tab[k]

    def ok(s, f):
        k = tuple(sorted(f))
        if k not in s.memo:
            v = s.c.vector(f) if s.c.allowed(f) else None
            s.memo[k] = v is not None and bool(abs(v).max(initial=0) > 1e-9)
        return s.memo[k]

    def rows(s, f, k):
        f, a = [int(x) for x in f], (k + 1) // 2
        (h, t), (hb, tb) = s.table(a), s.table(k - a)
        with np.errstate(over="ignore"):
            z = -s.c.h[f].sum() - hb if f else -hb
        lo, hi = np.searchsorted(h, z), np.searchsorted(h, z, "right")
        n = hi - lo
        i = np.repeat(np.arange(len(z)), n)
        if not len(i):
            return []
        x, y = tb[i], t[np.arange(len(i)) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)]
        if k > a:
            g = x[:, -1] <= y[:, 0]
            x, y = x[g], y[g]
        r = np.c_[x, y]
        v = s.neu[r]
        G, m = s.c.g[f].sum(0) + s.c.g[v].sum(1), -s.c.r[f].sum(0) - s.c.r[v].sum(1) - 6
        r = r[(G[:, 0] % 6 == 0) & (G[:, 1] % 3 == 0) & (m >= 0).all(1) & (m % 6 == 0).all(1)]
        return [tuple(int(q) for q in w) for w in r if s.ok([*f, *(int(j) for j in s.neu[w])])]


def lister(name, K):
    t0, K, l = time.time(), int(K), Lister(NAME[name])
    out = {}
    for b, z in B.items():
        if not all(x in l.T for x in z):
            continue
        out[b] = []
        for f in itertools.product(*(l.T[x] for x in z)):
            if (b == "ye" and f[0] >= f[2]) or (b in "8W" and f[0] > f[1]):
                continue
            for k in range(K + 1 if b[0] != "y" else K):
                out[b] += [(f, r) for r in l.rows(f, k)]
        print(b, "terms by number of values", sorted(Counter(len(r) for _, r in out[b]).items()), round(time.time() - t0, 1), "s", flush=True)
    neutral = set()
    for k in (3, 4, 5, 6):
        neutral |= set(l.rows([], k))
        print("neutral products to", k, "fields", len(neutral), round(time.time() - t0, 1), "s", flush=True)
    keep(f"{name}.terms.pkl", {"blocks": out, "W": sorted(neutral), "names": [l.c.name[j] for j in l.neu]})


def matter_parities(l, d):
    """matter parities with D = 0 among the even fields, one for each pattern (number of even products of every block at every order): [(index, how many share it)]"""
    c, seen = l.c.d, {}
    for i, z in enumerate(c["chars"]):
        if z["symmetry"] == "matter parity" and c["classes"][z["class"]]["flat"]:
            even = {k for k, j in enumerate(l.neu) if z["field"][j] == 0}
            p = [sorted(Counter(len(r) for _, r in v if set(r) <= even).items()) for v in d["blocks"].values()]
            seen.setdefault(str((len(even), p, Counter(len(t) for t in d["W"] if set(t) <= even))), []).append(i)
    return [(v[0], len(v)) for v in seen.values()]


class Set:
    """integer programme: which fields are on.  Structure only, no coefficient.
    x on/off, one component of a hidden doublet at most; z = 48 pi^2 |value|^2 with D = 0 (Cartan, Fayet-Iliopoulos term in);
    F = 0: no equation with exactly one product, to N fields (with c1 in LOW also at most fields on - 14 equations); masses: a perfect matching of every block with products to K values;
    LOW = {block: least number of values}: every shorter product in that block must be off; t = K: the Q and the H of the direct top (number n of the list) have no mass product under K values and no part in the heavy pairs;  cuts: every hidden U(1) broken"""
    def __init__(s, name, char, N=4, K=4, low=None, top=100., least=.2, l=None, d=None):
        from generic_count_lib import Model
        from generic_count_sets import Count
        s.name, s.l, s.d = name, l or Lister(NAME[name]), d or get(f"{name}.terms.pkl")
        s.ct = getattr(s.l, "ct", None) or Count(Model(str(WORK / f"{NAME[name]}.pkl")))
        s.l.ct = s.ct
        ph = s.l.c.d["chars"][char]["field"]
        s.ph, s.char = ph, char
        s.even = [k for k, j in enumerate(s.l.neu) if ph[j] == 0]
        s.low, s.N, s.K, s.zt, s.zl = low or {}, N, K, top, least
        s.build()

    def build(s):
        n, at = len(s.even), {k: i for i, k in enumerate(s.even)}
        s.at, s.n = at, n
        s.lb, s.ub, s.int, s.rows = [0.] * n + [0.] * n, [1.] * n + [s.zt] * n, [1] * n + [0] * n, []
        s.cost = np.zeros(2 * n).tolist()
        s.prod = {}
        # D = 0
        A = s.ct.dq[s.even].T
        for a, t in zip(A, s.ct.dt, strict=True):
            if abs(a).max() > 1e-12:
                s.rows.append(({n + i: v for i, v in enumerate(a) if abs(v) > 1e-12}, t, t))
        for i in range(n):
            s.rows += [({n + i: 1., i: -s.zt}, -np.inf, 0.), ({n + i: 1., i: -s.zl}, 0., np.inf)]
        by = {}
        for i, k in enumerate(s.even):
            by.setdefault(s.l.c.comp[s.l.neu[k]][0], []).append(i)
        for v in by.values():
            if len(v) > 1:
                s.rows.append(({i: 1. for i in v}, -np.inf, 1.))
        # F = 0
        e = {}
        gone = get(f"{s.name}.dead.pkl") if (WORK / f"{s.name}.dead.pkl").exists() else ()
        for t in s.d["W"]:
            if len(t) > s.N or t in gone:
                continue
            for f in set(t):
                r = list(t)
                r.remove(f)
                if all(k in at for k in r):
                    e.setdefault(f, set()).add(frozenset(r))
        act = {i: -1. for i in range(n)}
        s.e = e
        for v in e.values():
            y = [s.y(p) for p in v]
            a0 = s.var(0, 1, 0, .1)                  # equation present; no more of them than fields on - 14 hidden charges
            act[a0] = 1.
            s.rows += [({a0: 1., a: -1.}, 0., np.inf) for a in y]
            for a in y:
                s.rows.append(({a: -1.} | {b: 1. for b in y if b != a}, 0., np.inf))
        if "c" in s.low:
            s.rows.append((act, -np.inf, -14.))
        # masses
        s.T = {b: [s.l.T[t] for t in z] for b, z in B.items() if all(t in s.l.T for t in z)}
        ph = s.ph
        s.h2 = None
        for b in s.T:
            if b[0] == "y":
                continue
            U, V = s.T[b]
            z = s.l.c.d["chars"][s.char]["phases"]
            s.tops = [f for f, r in s.d["blocks"]["yu"] if not r and [ph[f[0]], ph[f[1]], ph[f[2]]] == [z["Q"], z["u"], z["Hu"]]]
            q0, u0, h0 = s.tops[s.low.get("n", 0)] if s.tops else (None,) * 3
            en = {}
            for f, r in s.d["blocks"][b]:
                if len(r) > s.K or not all(k in at for k in r):
                    continue
                if len(r) < s.low.get(b, 0) or (len(r) < s.low.get("t", 0) and {"Q": f[-1] == q0, "L": f[0] == h0}.get(b)):
                    s.rows.append(({at[k]: 1. for k in set(r)}, -np.inf, len(set(r)) - 1.))
                else:
                    en.setdefault(f, {}).setdefault(len(r), set()).add(frozenset(r))
            need = [(U, V, len(U))]
            if b == "L":                         # Higgs block (parity of H_u) : one pair is tuned light
                q = s.l.c.d["chars"][s.char]["phases"]["Hu"]
                Hp, Hm = [j for j in U if ph[j] == q], [j for j in U if ph[j] != q]
                Lp, Lm = [j for j in V if ph[j] == q], [j for j in V if ph[j] != q]
                s.blocks = len(Hp), len(Lp), len(Hm), len(Lm)
                need = [(Hp, Lp, min(len(Hp), len(Lp)) - 1), (Hm, Lm, len(Hm))]
            if "t" in s.low:                     # the Q and the H of the direct top stay out of the heavy pairs
                need = [([j for j in u if j != h0], [j for j in v if (b, j) != ("Q", q0)], m) for u, v, m in need]
            for u, v, m in need:
                row, col, tot = {}, {}, {}
                for f, o in en.items():
                    if f[0] in u and f[1] in v:
                        for k, ps in o.items():
                            w = s.var(0, 1, 0, .01 * k)
                            s.rows.append(({w: 1.} | {s.y(p): -1. for p in ps}, -np.inf, 0.))
                            for g, c in ((row, f[0]), (col, f[1])):
                                g.setdefault(c, {})[w] = 1.
                            tot[w] = 1.
                s.rows += [(g, -np.inf, 1.) for g in (*row.values(), *col.values())]
                if m > 0:
                    s.rows.append((tot, float(m), np.inf))

    def var(s, lo, hi, whole, c=0.):
        s.lb.append(lo), s.ub.append(hi), s.int.append(whole), s.cost.append(c)
        return len(s.lb) - 1

    def y(s, p):
        """product on: y = 1 exactly when every field of p is on"""
        if p not in s.prod:
            if len(p) == 1:
                s.prod[p] = s.at[next(iter(p))]
            else:
                w = s.prod[p] = s.var(0, 1, 0)
                s.rows += [({w: 1., s.at[k]: -1.}, -np.inf, 0.) for k in p]
                s.rows.append(({w: 1.} | {s.at[k]: -1. for k in p}, 1. - len(p), np.inf))
        return s.prod[p]

    def solve(s, secs=20):
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import csr_array
        for _ in range(12):
            i = [a for a, (r, *_) in enumerate(s.rows) for _ in r]
            A = csr_array(([v for r, *_ in s.rows for v in r.values()], (i, [k for r, *_ in s.rows for k in r])), shape=(len(s.rows), len(s.lb)))
            o = milp(np.array(s.cost), constraints=LinearConstraint(A, [r[1] for r in s.rows], [r[2] for r in s.rows]), bounds=Bounds(s.lb, s.ub), integrality=np.array(s.int), options={"time_limit": secs})
            s.status = o.message.split("(")[0].strip()[:60] if o.x is None else "found"
            if o.x is None:
                return None
            on = [i for i in range(s.n) if o.x[i] > .5]
            g = s.ct.m.gauge[s.ct.neu]
            u = np.linalg.svd(g[[s.even[i] for i in on]].astype(float))
            r = int((u[1] > 1e-6 * u[1][0]).sum())
            full = np.linalg.matrix_rank(g.astype(float))
            if r == full:
                s.last = o.x
                return [s.even[i] for i in on], o.x[s.n:2 * s.n][on]
            miss = np.zeros(s.n, bool)         # a U(1) is left: at least one field charged under it must be on
            v = g[s.even].astype(float) @ (u[2][r:].T @ np.random.default_rng(_).normal(size=(len(u[2]) - r)))
            miss = abs(v) > 1e-6 * abs(v).max()
            s.rows.append(({i: 1. for i in np.flatnonzero(miss)}, 1., np.inf))
        return None

    def ban(s, on):
        s.rows.append(({s.at[k]: 1. for k in on} | {i: -1. for i in range(s.n) if s.even[i] not in on}, -np.inf, len(on) - 1.))


def structure(name, K="4", N="4", secs="5", start="0", *low):
    """for every matter parity: is there a set of fields with D = 0, no one-term F equation to N fields, all pairs with mass at K values or fewer, and none before LOW (e.g. Q3 d3 L2)"""
    t0, l, d = time.time(), Lister(NAME[name]), get(f"{name}.terms.pkl")
    lo, out, seen, t0 = {z[0]: int(z[1:]) for z in low}, [], {}, time.time()
    every = matter_parities(l, d)
    for a, (c, many) in enumerate(every):
        if a < int(start):
            continue
        s = Set(name, c, int(N), int(K), lo, l=l, d=d)
        s.status = "direct top forbidden by this parity"
        r = s.solve(float(secs)) if s.tops or "t" not in lo else None
        seen.setdefault(s.status, []).append(c)
        if r:
            out.append((c, r[0], r[1]))
            print(c, "x", many, len(s.even), "even | Higgs block", s.blocks, "|", len(r[0]), "on, values", f"{(r[1].min() / 474)**.5:.3f} to {(r[1].max() / 474)**.5:.3f}", " ".join(d["names"][k] for k in r[0]), flush=True)
        if time.time() - t0 > 50:
            print("clock: start again at", a + 1, "of", len(every))
            break
    print(name, "K", K, "N", N, "low", lo, {k: len(v) for k, v in seen.items()}, round(time.time() - t0), "s")
    f = f"{name}.sets.{K}.{N}.{'.'.join(low)}.pkl"
    keep(f, (get(f) if int(start) and (WORK / f).exists() else []) + out)


def exact(name):
    """real_w.py output -> tables in the format that m1_m4_vacuum.Exact reads (three and four fields, generators of the gauge group), with the gauge identity as control"""
    import json

    import b565_top_rule_couplings as bc
    import higher_couplings_run as hr
    import real_w
    amp, d, new, osc = real_w.load(WORK / f"{name}.f.pkl")
    r, old = get(f"{name}.q.pkl"), {k: i for i, k in new.items()}
    lam = {q: v[0] / 2 / np.pi for q, v in r["val"].items()}
    ntw = lambda t: sum(amp.al.tw[i] for i in t)
    print(name, "largest spread over pictures and positions, by twisted fields", {k: f"{max((max(abs(x - v[0]) for x in v) for q, v in r['val'].items() if ntw(q) == k), default=0):.1e}" for k in (0, 2, 4)})
    w = hr.Ward(amp, d["vec"])
    print("cubic", len(r["c3"]), "quartic", len(lam), "non-zero", sum(abs(z) > 1e-5 for z in lam.values()), "| oscillator states left out", len(osc), "| gauge identity (largest violation, equations): cubic", w.violation(r["c3"]), "quartic", w.violation(lam))
    ng = [q for q, z in lam.items() if abs(z) > 1e-5 and any(j in q for g in w.gen for j, _ in g)]
    print("  the same with one sign changed, least of a sample", min(w.violation({**lam, q: -lam[q]})[0] for q in ng[::max(1, len(ng) // 25)]))
    real = lambda z: 0.0 if abs(z) < 1e-5 else float(hr.phase(z) * abs(z))
    def snap(z):
        """quartics are known to 1e-7 by integration; their exact sizes are Lambda 2^(k/6) or a third of that (rule of real_w.py)"""
        x = real(z)
        if not x:
            return x
        best = min((hr.LAM * 2**(round(6 * np.log2(abs(x) * q / hr.LAM)) / 6) / q for q in (1, 3)), key=lambda v: abs(v - abs(x)))
        off.append(abs(best / abs(x) - 1))
        return float(np.sign(x) * best)
    off = []
    back, nu = lambda t: [int(old[i]) for i in t], np.array(d["nu"])
    al = amp.al
    gen = [[(432 * (v[:22] + v[:22] @ nu) / 2).round().astype(int).tolist(), [[old[j], old[i], round(complex(z).real, 12), 0] for (j, i), z in g.items()]] for v, g in zip(bc.roots_of(d, al), w.gen, strict=True)]
    (WORK / f"{name}.quartic.json").write_text(json.dumps({"C3": [[back(t), real(z)] for t, z in r["c3"].items()], "lambda": [[back(t), snap(z)] for t, z in sorted(lam.items())], "generators": gen}))
    print("  largest relative distance of a quartic to the exact sizes Lambda 2^(k/6), Lambda 2^(k/6) / 3:", f"{max(off):.1e}")
    with open(WORK / f"{name}.f.pkl", "rb") as h:
        f = pickle.load(h)["f"]
    (WORK / f"a2cubed_{NAME[name]}_fields.json").write_text(json.dumps({"fields": [{"charge": [int(x) for x in z[1]], "r": [int(x) for x in z[5]]} for z in f]}))


def vacuum(name):
    import m1_m4_vacuum as mv
    mv.DATA, mv.QUARTIC = WORK, {NAME[name]: f"{name}.quartic.json"}
    if not hasattr(mv, "plain"):
        mv.plain = mv.Exact

        class Exact(mv.plain):                       # with the products of five fields computed here
            def __init__(s, c, key):
                super().__init__(c, key)
                f = WORK / f"{name}.five.pkl"
                if f.exists():
                    L2 = mv.LAM**2                    # closed forms: Lambda^2 2^(k/6) / q
                    for t, (mu, _) in pickle.loads(f.read_bytes()).items():
                        best = min((L2 * 2**(round(6 * np.log2(abs(mu) * q / L2)) / 6) / q for q in (1, 3)), key=lambda v: abs(v - abs(mu))) if abs(mu) > 1e-6 else 0.
                        s.five[t] = mv.GST**2 * (np.sign(mu) * best if abs(best - abs(mu)) < 1e-6 else mu)
        mv.Exact = Exact
    return mv


def zeros(name, sets, k="0", starts="20", N="4"):
    """D = 0 (Cartan and roots) and F = 0 to N fields with the exact coefficients on the k-th set of a file of structure"""
    mv, d = vacuum(name), get(f"{name}.terms.pkl")
    c, on, _ = get(sets)[int(k)]
    p = mv.Zero(str(WORK / f"{NAME[name]}.pkl"), [d["names"][i] for i in on], int(N))
    print(name, "parity", c, len(on), "on | terms", dict(p.stat), f"misfit of the exact ones to hidden invariants {p.worst:.1e} | equations F", p.ne, "fewest terms", min(Counter(p.r.tolist()).values()))
    s = p.solve(int(starts), up=np.log(.7), log=False, low=1e-3)
    print("zeros", len(s), "of", starts)
    if not s:
        rng = np.random.default_rng(1)
        for part in ("D", "F"):                  # each half alone
            i = slice(0, 2 * p.ne) if part == "F" else slice(2 * p.ne, None)
            r = [least_squares(lambda y, i=i: p.every(y)[0][i], np.r_[np.log(rng.uniform(.03, .4, p.t.n)), rng.uniform(-3, 3, p.t.n)], lambda y, i=i: p.every(y)[1][i], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300,
                 bounds=(np.r_[np.full(p.t.n, -9), np.full(p.t.n, -60)], np.r_[np.full(p.t.n, np.log(.7)), np.full(p.t.n, 60)])) for _ in range(4)]
            print("  ", part, "alone: least sum of squares", f"{min(2 * z.cost for z in r):.1e}", "smallest value there", f"{np.exp(min(r, key=lambda z: z.cost).x[:p.t.n].min()):.1e}")
    for top, y in s[:5]:
        x = np.exp(y[:p.t.n])
        print(f"  values {x.min():.3f} to {top:.3f} | free real directions, conditions, ..., generators broken", p.flat(y)[:4])
    keep(f"{name}.zero.{k}.pkl", ([d["names"][i] for i in on], c, [y for _, y in s]))


def fair(name):
    """core_fair1.py with its globals set for this string (its own load() is for M1)"""
    import core_fair1 as F
    import generic_count_rank as gr
    from generic_count_lib import Model, reduce
    from generic_count_sets import Count
    F.SCR, F.WORK, F.OUT, F.STORE = WORK / name, WORK / name, WORK / f"{name}.store.json", {}
    F.SCR.mkdir(exist_ok=True)
    if not (F.SCR / "L.pkl").exists():
        (F.SCR / "L.pkl").symlink_to(WORK / f"{NAME[name]}.pkl")
    F.ct = Count(Model(str(F.SCR / "L.pkl")))
    F.m, F.gr, F.reduce = F.ct.m, gr, reduce
    F.nm = [F.m.c.name[j] for j in F.ct.neu]
    F.at = {n: i for i, n in enumerate(F.nm)}
    F.T = {k: [j for j, z in enumerate(F.m.type) if z == k] for k in set(F.m.type)}
    F.B = {k: v for k, v in F.B.items() if all(t in F.T for t in v)}
    return F


def orders(name, sets, K="6", secs="40"):
    """number of values every pair and every light mass costs on the stored sets (cheapest matchings, Higgs pair chosen as in core_fair1.Orders)"""
    F = fair(name)
    F.SEVEN = [k for k in F.SEVEN if k in F.B]
    plain = F.bits
    for c, on, _ in get(sets):
        pos = {k: i for i, k in enumerate(on)}
        F.bits = lambda r, pos=pos: plain({pos[i] for i in r})        # its own 128 places are too few for the 139 neutral fields of M62
        o, reach = F.listing(on, int(K), list(F.B), float(secs))
        p = {}
        for k in "QdeL8W":
            if k not in o:
                continue
            U, V = (F.T[t] for t in F.B[k])
            M = np.full((len(U), len(V)), 1e4)
            for f, r in o[k]:
                i = U.index(f[0]), V.index(f[1])
                M[i] = min(M[i], len(r))
            w = []
            for q in range(len(U) + 1):
                X = np.full((len(U) + len(V) - q,) * 2, 1e4)
                X[:len(U), :len(V)], X[:len(U), len(V):], X[len(U):, :len(V)] = M, 0, 0
                w.append(X[F.lsa(X)].sum())
            p[k] = [int(b - a) if b - a < 5e3 else None for a, b in itertools.pairwise(w)]
        print(name, "parity", c, len(on), "on, complete to", reach, "| pairs (L with the Higgs block untuned)", p, "| light", F.Orders(o)(on), flush=True)


def small(p, y, w):
    """least-squares start for F and D from random numbers of the size that D = 0 asks"""
    n = p.t.n
    return least_squares(lambda v: p.every(v)[0], y, lambda v: p.every(v)[1], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=w, bounds=(np.r_[np.full(n, -8), np.full(n, -60)], np.r_[np.full(n, np.log(.7)), np.full(n, 60)]))


def hunt(name, char, K, N, secs, seed, *low):
    """one parity: sets of structure one after another (random weights on the fields decide the next one, sets already seen are banned), each asked for a zero of D and F (exact, four fields)"""
    mv, d, t0 = vacuum(name), get(f"{name}.terms.pkl"), time.time()
    s, rng, good, tab = Set(name, int(char), int(N), int(K), {z[0]: int(z[1:]) for z in low}, d=d), np.random.default_rng(int(seed)), [], Counter()
    F, names = fair(name), d["names"]
    near, turn, place = get(os.environ["NEAR"]) if "NEAR" in os.environ else [], 0, None
    s.full = np.linalg.matrix_rank(F.ct.dq) + sum(not any(q["sm"]) and not q["y"] for q in F.m.roots)      # real count: hidden charges and roots
    while time.time() - t0 < float(secs):
        s.cost[:s.n] = rng.uniform(0, .3, s.n).tolist()
        s.cost += [0.] * (len(s.lb) - len(s.cost))
        if near:                                               # stay within DIST changes of a set of the file NEAR, one after another
            if turn:
                s.rows.pop(place)
            on0, turn = set(near[turn % len(near)][1]), turn + 1
            place = len(s.rows)
            s.rows.append(({i: -1. if s.even[i] in on0 else 1. for i in range(s.n)}, -np.inf, float(os.environ.get("DIST", "6")) - len(on0)))
        r = s.solve(float(os.environ.get("MILP", "5")))
        if r is None:
            tab[s.status] += 1
            if tab[s.status] > 1 + len(near) or ("infeasible" in s.status and not near):
                break
            continue
        on, _ = r
        s.ban(on)
        for _ in range(3):
            now, y, why = list(on), None, ""
            while True:                                   # values that run to zero are switched off, the rest solved again
                p = mv.Zero(str(WORK / f"{NAME[name]}.pkl"), [d["names"][i] for i in now], 4)
                n = p.t.n
                o = small(p, np.r_[np.log(rng.uniform(.03, .3, n)), rng.uniform(-3, 3, n)] if y is None else y, 200)
                x = np.exp(o.x[:n])
                if 2 * o.cost < 1e-20 and x.min() > 5e-3:
                    break
                g = x > 5e-3
                if g.all() or g.sum() < 14:
                    why = "no zero"
                    if len(now) == len(on) and (q := clash(p, n)):       # learn: these equations with exactly these products never vanish together
                        have, out, why = set(), set(), "F equations that contradict one another"
                        for a in q:
                            f = names.index(p.t.c.name[p.rows[a]])
                            z = {v for v in s.e[f] if v <= set(on)}
                            have, out = have | z, out | (s.e[f] - z)
                        s.rows.append(({s.y(v): 1. for v in have} | {s.y(v): -1. for v in out - have}, -np.inf, len(have) - 1.))
                    break
                now, y = [i for i, k in zip(now, g, strict=True) if k], np.r_[o.x[:n][g], o.x[n:][g]]
            if why:
                tab[why] += 1
                if "contradict" in why:
                    break
                continue
            b = F.m.lattice(F.ct.neu[now])
            lost, left = F.ct.massless(b)[0], p.flat(o.x)
            c = [q for q in F.look(b)["higgs"] if F.good(q)]
            word = f"{len(on)} -> {n} on" if n < len(on) else "all on"
            if sum(lost.values()) or not c or left[3] < s.full:
                tab["zero, but " + ("a pair stays massless" if sum(lost.values()) else "a light mass is missing" if not c else "a hidden force is left")] += 1
                continue
            tab["zero, every mass allowed"] += 1
            if not any(set(now) == set(q[1]) for q in good):
                good.append((int(char), now, o.x))
                print("  zero:", word, "| equations", p.ne, f"| values {x.min():.3f} to {x.max():.3f} | free real directions", left[0], "| generators broken", left[3], flush=True)
    print(name, "parity", char, "low", low, dict(tab), round(time.time() - t0), "s")
    f = f"{name}.hunt.{char}.{'.'.join(low)}.pkl"
    keep(f, (get(f) if (WORK / f).exists() else []) + good)


class At:
    """matrices at a zero: exact coefficients to four fields, one drawn number per hidden invariant beyond (law of m1_m4_physics); every product to K values"""
    def __init__(s, F, name, names, y, K, secs=25):
        mv = vacuum(name)
        F.mv = mv
        s.F, s.names, s.name = F, names, name
        s.on = [F.at[n] for n in names]
        s.o, s.reach = F.listing(s.on, int(K), list(F.B), secs)
        s.p = mv.Zero(str(WORK / f"{NAME[name]}.pkl"), names, 4)
        b = F.m.lattice(F.ct.neu[s.on])
        s.red = lambda v: F.reduce(b, v)
        s.w, s.c = s.red(F.m.t), {j: s.red(F.m.x[j]) for j in range(len(F.m.x))}
        s.mate = {}                                                # the rule of antisymmetric(), for mass terms and Yukawas
        for k, z in s.o.items():
            have = {(f, tuple(sorted(F.nm[i] for i in r))): (f, r) for f, r in z}
            for (f, n), t in have.items():
                q = partner(name, n)
                if q and not q[1] and (f, q[0]) in have and len(n) + len(f) > 5:
                    s.mate[k, t] = have[f, q[0]][1]
        s.move(y)

    def move(s, y):
        n = len(s.on)
        s.y, s.v = y, np.exp(y[:n] + 1j * y[n:])
        s.x = dict(zip(s.on, s.v, strict=True))

    def draw(s, seed, tune=None):
        """TUNE = None: the nearest Higgs block with zero determinant; "h l": that entry takes the value that makes the determinant zero"""
        import m1_m4_physics as ph
        F, m, T, C = s.F, s.F.m, s.F.T, {}
        q = s.q = ph.Physics(None, None, None, seed, True, s.p)
        for k, z in s.o.items():
            sh = [T[t] for t in F.B[k]]
            M = np.zeros([len(v) for v in sh], complex)
            for f, r in z:
                r2 = s.mate.get((k, (f, r)))
                c = q.coef([*f, *(F.ct.neu[i] for i in (r2 or r))], len(f)) * np.prod([s.x[i] for i in r]) * (-1 if r2 else 1)
                M[tuple(v.index(j) for v, j in zip(sh, f, strict=True))] += c
                if k == "ye" and f[0] != f[2]:
                    M[tuple(v.index(j) for v, j in zip(sh, f[::-1], strict=True))] -= c
            C[k] = M
        s.C = C
        c0 = m.c.d["chars"][s.char]
        hu, fi = c0["phases"]["Hu"], c0["field"]
        U, D = [i for i, j in enumerate(T["H"]) if fi[j] == hu], [i for i, j in enumerate(T["L"]) if fi[j] == hu]
        X = C["L"][np.ix_(U, D)].copy()
        s.tuned = None
        if tune is not None:
            a, b = tune
            Z = X.copy()
            Z[a, b] = 0
            minor = np.linalg.det(np.delete(np.delete(X, a, 0), b, 1)) * (-1)**(a + b)
            X[a, b] = -np.linalg.det(Z) / minor
            s.tuned = abs(X[a, b] - C["L"][U[a], D[b]]) * s.F.MS
        u, S, w = np.linalg.svd(X)
        s.hu, s.hd = np.zeros(len(T["H"]), complex), np.zeros(len(T["L"]), complex)
        s.hu[U], s.hd[D] = u[:, -1].conj(), w[-1].conj()
        s.UD = U, D
        il, ih = [i for i in range(len(T["L"])) if i not in D], [i for i in range(len(T["H"])) if i not in U]
        nul = lambda M: np.linalg.svd(M)[2][len(M):].conj().T
        sv = lambda M: np.linalg.svd(M, compute_uv=False)
        ML, LL = C["L"][np.ix_(ih, il)], np.zeros((len(T["L"]), 3), complex)
        LL[il] = nul(ML) if len(ih) else np.eye(len(il))
        s.l = l = {"Q": nul(C["Q"]), "d": nul(C["d"]), "e": nul(C["e"]), "L": LL}
        yu = l["Q"].T @ np.einsum("quh,h->qu", C["yu"], s.hu)
        yd = l["Q"].T @ np.einsum("qdl,l->qd", C["yd"], s.hd) @ l["d"]
        ye = LL.T @ np.einsum("lek,k->le", C["ye"], s.hd) @ l["e"]
        ckm = abs(np.linalg.svd(yu)[0].conj().T @ np.linalg.svd(yd)[0])
        r = {"tuned": [s.tuned / s.F.MS if tune is not None else S[-1]], "Q": sv(C["Q"]), "d": sv(C["d"]), "e": sv(C["e"]), "L": np.r_[S[:-1], sv(ML)]}
        for k in "8W":
            if k in C:
                r[k] = [2 * abs(C[k][0, 0])]
        return {**{k: (np.array(v) * s.F.MS).tolist() for k, v in r.items()}, "up": sv(yu).tolist(), "down": sv(yd).tolist(), "leptons": sv(ye).tolist(), "mixing": [ckm[0, 1], ckm[1, 2], ckm[0, 2]]}


def fit(r, ms=1e8, f=3., grid=None):
    """(miss of 1/alpha, 1/alpha at the string over 2) with the masses of the point, each free by a factor f  (core_forces1.best)"""
    import core_forces1 as cf
    p = [(k, q) for k in "QdeL8W" if k in r for q in r[k]]
    z = cf.best(p, ms, 3e3, np.arange(4, 16, 1.) if grid is None else grid, up=f, down=f)
    return round(z[0], 2), float(z[2])


def points(name, file, K="7", draws="3", most="4"):
    """masses, couplings and forces at the zeros of a file (zeros or hunt)"""
    F, z = fair(name), get(file)
    names = [d for d in get(f"{name}.terms.pkl")["names"]]
    todo = [([names[i] for i in on], c, y) for c, on, y in z] if isinstance(z, list) else [(z[0], z[1], y) for y in z[2]]
    old = s = None
    for k, (nm, c, y) in enumerate(todo[:int(most)]):
        s = At(F, name, nm, y, K) if nm != old else s
        old, s.char = nm, c
        s.move(y)
        R_ = [s.draw(100 + i) for i in range(int(draws))]
        n = len(nm)
        print(f"zero {k}: {n} on, values {np.exp(y[:n]).min():.3f} to {np.exp(y[:n]).max():.3f}, list to {s.reach}")
        for q in ("tuned", "Q", "d", "e", "L", "8", "W", "up", "down", "leptons", "mixing"):
            if q in R_[0]:
                print("  ", q, [F.rng2([r[q][i] for r in R_]) for i in range(len(R_[0][q]))])
        print("   forces, miss at factor 1, 3 (m_S 1e8):", [(fit(r, f=1.), fit(r)) for r in R_], flush=True)


def control(K="7"):
    """the same programs at the stored 37-value point of M1 (core_fair1.json): core-fair1 found a miss of 2.0 to 2.3 at factor 3"""
    import json

    import core_fair1 as F0
    z = json.loads((Path(__file__).resolve().parents[1] / "data" / "core_fair1.json").read_text())["A"]
    F = fair("M1")
    c = F.m.c.d["chars"]
    even = [i for i, q in enumerate(c) if q.get("order", 3) == 2 and all(q["field"][F.ct.neu[F.at[n]]] == 0 for n in z["names"])]
    print("parities of the file that leave the 37 values even", even, "of", len(c))
    import m1_m4_vacuum as mv
    mv.DATA = Path(F0.__file__).resolve().parents[1] / "data"
    mv.DATA = next(q for q in (mv.DATA, Path("/home/ubuntu/work/4d-shared/agents/opus-5.5-high/data")) if (q / "structure_551d_degree5.json").exists())
    global vacuum
    vacuum = lambda name: mv
    y = np.array(z["log values"], float)
    s = At(F, "M1", z["names"], y.T.ravel(), K)
    y = np.log(np.exp(y[:, 0] + 1j * y[:, 1]) * [s.p.ex.s[F.ct.neu[i]] for i in s.on])      # signs between the two tables
    s.move(np.r_[y.real, y.imag])
    e = s.p.every(s.y)[0]
    print("largest |F| over the sum of its terms", f"{abs(e[:2 * s.p.ne]).max():.0e}", "30 |D|", f"{abs(e[2 * s.p.ne:]).max():.0e}")
    s.char = even[0]
    for i in range(4):
        r = s.draw(100 + i)
        print("  miss at factor 3 for m_S 1e7, 1e8, 1e9:", [fit(r, ms)[0] for ms in (1e7, 1e8, 1e9)], flush=True)


def higher(name, file, top="7", start="0", secs="50", seed="1"):
    """the zeros of a file with the products of five to TOP fields inside (one drawn number per hidden invariant): equations, those with one product, and whether a zero survives with the same fields on"""
    mv, names, t0 = vacuum(name), get(f"{name}.terms.pkl")["names"], time.time()
    z = get(file)
    z = z if isinstance(z, list) else [(z[1], [names.index(n) for n in z[0]], y) for y in z[2][:1]]
    out, D = [], Dead(name)
    for k, (c, on, y) in enumerate(z):
        if k < int(start) or time.time() - t0 > float(secs):
            continue
        nm, word = [names[i] for i in on], []
        D.q = getattr(D, "q", None) if hasattr(D, "q") else Lister(NAME[name]).c.q
        for N in range(4, int(top) + 1):
            p = mv.Zero(str(WORK / f"{NAME[name]}.pkl"), nm, N, int(seed), zero=lambda f: len(f) > 4 and D([D.q[j].tolist() for j in f]))
            if os.environ.get("ANTI"):
                antisymmetric(name, p)
            one = [p.t.c.name[p.rows[i]] for i, q in Counter(p.r.tolist()).items() if q == 1]
            onf = sum(j in p.t.on for j in p.rows if j is not None)
            o = small(p, y, 300)
            x, e = np.exp(o.x[:p.t.n]), 2 * o.cost
            ok = e < 1e-20 and x.min() > 1e-3
            word.append(f"{N}: {p.ne} eq ({onf} of fields on), one product {one or 0}, " + (f"zero, values {x.min():.3f} to {x.max():.3f}" if ok else f"none from here ({e:.0e}, least value {x.min():.0e})"))
            if not ok:
                break
            y = o.x
        out.append((c, on, y, N if ok else N - 1))
        print(k, len(on), "on |", " | ".join(word), f"| {time.time() - t0:.0f} s", flush=True)
    D.r.save()
    keep(f"{file[:-4]}.high.pkl", out)


def clash(p, n, N=4):
    """smallest group of F equations (exact, four fields) that no values solve, whatever D says; None if F alone can vanish.  Returned as [(field, products)]"""
    rng = np.random.default_rng(4)

    def bad(q):
        i = [*q, *[a + p.ne for a in q]]
        for _ in range(3):
            y = np.r_[rng.normal(-2, .7, n), rng.uniform(-3, 3, n)]
            o = least_squares(lambda v: p.every(v)[0][i], y, lambda v: p.every(v)[1][i], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=150, bounds=(np.r_[np.full(n, -12), np.full(n, -99)], np.r_[np.full(n, 3), np.full(n, 99)]))
            if 2 * o.cost < 1e-16:
                return False
        return True
    q = list(range(p.ne))
    if not bad(q):
        return None
    for a in list(q):
        if len(q) > 1 and bad([b for b in q if b != a]):
            q.remove(a)
    return q


class Dead:
    """products whose coefficient is exactly zero by the repository rule (generic_count_zeros.Rule, R7972); not decided = not zero here"""
    def __init__(s, name, limit=2.):
        from generic_count_zeros import Rule
        s.r = Rule(str(WORK / f"{name}.f.pkl"), str(WORK / f"{name}.zc.json"))
        f0 = s.r.symmetric
        s.r.symmetric = lambda ids, _=0: f0(ids, limit)
        s.seen, s.most = {}, 6

    def __call__(s, q):
        k = tuple(sorted(tuple(int(x) for x in v) for v in q))
        if k not in s.seen:
            s.seen[k] = len(k) <= s.most and s.r(list(k)) == "zero"
        return s.seen[k]


def dead(name, secs="50"):
    """the rule on every neutral product of five fields -> KEY.dead.pkl, resumable"""
    t0, d, l, z = time.time(), get(f"{name}.terms.pkl"), Lister(NAME[name]), Dead(name)
    q5, out = [t for t in d["W"] if len(t) == 5], []
    for i, t in enumerate(q5):
        if time.time() - t0 > float(secs):
            print("clock at", i, "of", len(q5), "- run again")
            break
        if z([l.c.q[l.neu[k]].tolist() for k in t]):
            out.append(t)
    z.r.save()
    keep(f"{name}.dead.pkl", set(out))
    print(name, "five fields", len(q5), "exactly zero", len(out), round(time.time() - t0), "s")


def five(name, samples, *words):
    """exact coefficient of products of five neutral fields, written "a.b_c.d_...": closed form without twisted fields, Monte Carlo with two seeds and two (real_w_five.py) -> KEY.five.pkl {field numbers: (mu, error)}"""
    import higher_couplings_five as hf
    import higher_couplings_mc as mc
    import mpmath as mp
    import real_w
    mp.mp.dps, t0 = 30, time.time()
    mv, c = vacuum(name), Lister(NAME[name]).c
    ex, (amp, _, new, _), f = mv.Exact(c, NAME[name]), real_w.load(WORK / f"{name}.f.pkl"), f"{name}.five.pkl"
    out = get(f) if (WORK / f).exists() else {}
    for w in words:
        j = [c.name.index(x) for x in w.split("_")]
        q = tuple(sorted(new[ex.no[i]] for i in j))
        n = sum(amp.al.tw[i] for i in q)
        if n == 0 and len(q) == 5:
            h = hf.Five(amp)
            v = [complex((h.amplitude(o)[0] + h.amplitude(o, eps=-1e-6)[0]) / 2 / (2 * mp.pi)**2) for o in (q, (q[2], q[4], q[1], q[0], q[3]))]
            v = [(z, abs(v[0] - v[1])) for z in v]
        elif n in (0, 2):
            v = []
            for s in (0, 1):
                o, m = mc.best(amp, q, seed=s)
                if m is None:
                    v.append((0j, 0.))
                elif m >= .05:
                    x, e, _, _ = mc.amplitude(amp, o, int(samples), seed=s + 1)
                    v.append((complex(x), float(e)))
        else:
            v = []
        if not v:
            print(w, "twisted fields", n, "no method")
            continue
        z = np.mean([x for x, _ in v])
        out[tuple(sorted(ex.no[i] for i in j))] = z.real, max(max(e for _, e in v), max(abs(x - z) for x, _ in v))
        print(w, "twisted fields", n, "mu, one by one", [f"{x.real:+.4f}{x.imag:+.4f}i +- {e:.4f}" for x, e in v], round(time.time() - t0, 1), "s", flush=True)
        keep(f, out)


def trim(name, file, depth="2", secs="50"):
    """sets of a file with up to DEPTH fields switched off: no equation with one product to six fields, every mass by classes, a zero to four fields, and what is left at six"""
    mv, F, d, t0 = vacuum(name), fair(name), get(f"{name}.terms.pkl"), time.time()
    names, z, D = d["names"], get(file), Dead(name)
    D.most, Q = 5, F.m.c.q
    z = z if isinstance(z, list) else [(z[1], [names.index(n) for n in z[0]], z[2][0])]
    gone = get(f"{name}.dead.pkl")
    e = {}
    for t in d["W"]:
        if t not in gone:
            for f in set(t):
                r = list(t)
                r.remove(f)
                e.setdefault(f, set()).add(tuple(r))
    full = np.linalg.matrix_rank(F.ct.dq) + sum(not any(q["sm"]) and not q["y"] for q in F.m.roots)
    seen, tab, good = set(), Counter(), []
    for k in range(int(depth) + 1):
        for c, on, y in z:
            for off in itertools.combinations(on, k):
                now = tuple(i for i in on if i not in off)
                if now in seen or time.time() - t0 > float(secs):
                    continue
                seen.add(now)
                s = set(now)
                if any(sum(s.issuperset(r) for r in v) == 1 for v in e.values()):
                    tab["one product"] += 1
                    continue
                if F.ct.cone(now) is None:
                    tab["no D = 0"] += 1
                    continue
                b = F.m.lattice(F.ct.neu[list(now)])
                if sum(F.ct.massless(b)[0].values()) or not any(F.good(q) for q in F.look(b)["higgs"]):
                    tab["a mass is lost"] += 1
                    continue
                g = [i for i, q in enumerate(on) if q in s]
                n, w = len(g), [names[i] for i in now]
                p = mv.Zero(str(WORK / f"{NAME[name]}.pkl"), w, 4)
                o = small(p, np.r_[y[g], y[[len(on) + i for i in g]]], 200)
                if 2 * o.cost > 1e-20 or np.exp(o.x[:n]).min() < 5e-3 or p.flat(o.x)[3] < full:
                    tab["no zero with our 12 forces"] += 1
                    continue
                p = mv.Zero(str(WORK / f"{NAME[name]}.pkl"), w, 6, zero=lambda f: len(f) == 5 and D([Q[j].tolist() for j in f]))
                h = small(p, o.x, 200)
                ok = 2 * h.cost < 1e-20
                tab["zero to four" + (" and to six fields" if ok else " only")] += 1
                good.append((c, list(now), h.x if ok else o.x, 6 if ok else 4))
                print("  off", [names[i] for i in off], n, "on | six fields:", f"zero, values {np.exp(h.x[:n]).min():.3f} to {np.exp(h.x[:n]).max():.3f}" if ok else f"none ({2 * h.cost:.0e})", flush=True)
    print(name, dict(tab), "looked at", len(seen), round(time.time() - t0), "s")
    keep(f"{file[:-4]}.trim.pkl", good)


def swap(name, a, b, *words):
    """is there a symmetry of the exact table (three and four fields, charged ones included) that takes the neutral field a to b?  Colour refinement gives the permutation, linear algebra over two elements the signs;
    then the sign that this symmetry gives to longer products "x_y_z": +1 or -1 if the exact terms fix it, None if they do not"""
    import json
    mv, c = vacuum(name), Lister(NAME[name]).c
    ex, q = mv.Exact(c, NAME[name]), json.loads((WORK / f"{name}.quartic.json").read_text())
    n = len(json.loads((WORK / f"a2cubed_{NAME[name]}_fields.json").read_text())["fields"])
    T = {tuple(sorted(t)): z for t, z in q["C3"] + q["lambda"] if abs(z) > 1e-6}
    at = defaultdict(list)
    for t, z in T.items():
        for i in t:
            at[i].append((t, round(abs(z), 5)))
    size = lambda col: len(set(col))

    def refine(x, y):
        while True:                                          # both together, the same number of rounds
            u, v = step(x), step(y)
            if size(u) == size(x) and size(v) == size(y):
                return u, v
            x, y = u, v

    def step(col):
        return [hash((col[i], tuple(sorted((z, len(t), t.count(i), tuple(sorted(col[j] for j in t))) for t, z in at[i])))) for i in range(n)]
    x, y = [0] * n, [0] * n
    x[ex.no[c.name.index(a)]], y[ex.no[c.name.index(b)]] = 1, 1
    x, y = refine(x, y)
    tries = 0
    while size(x) < n and tries < n:
        if Counter(x) != Counter(y):
            print(name, a, "->", b, "no symmetry of the table")
            return None
        k = next(k for k, v in sorted(Counter(x).items(), key=lambda z: z[1]) if v > 1)
        i = x.index(k)
        for j in [j for j in range(n) if y[j] == k]:         # first image that keeps the colours equal
            x2, y2 = list(x), list(y)
            x2[i], y2[j] = 1, 1
            x2, y2 = refine(x2, y2)
            if Counter(x2) == Counter(y2):
                x, y = x2, y2
                break
        else:
            print(name, a, "->", b, "no symmetry found")
            return None
        tries += 1
    P = [y.index(k) for k in x]
    im = lambda t: tuple(sorted(P[i] for i in t))
    bad = sum(abs(abs(T.get(im(t), 0)) - abs(z)) > 1e-5 for t, z in T.items())
    full, piv, ok = (1 << n) - 1, {}, True

    def down(v):
        while v & full:
            h = (v & full).bit_length() - 1
            if h not in piv:
                return v
            v ^= piv[h]
        return v
    for t, z in T.items():
        v = down(sum(1 << i for i in set(t) if t.count(i) % 2) | (int(T.get(im(t), 0) * z < 0) << n))
        if v & full:
            piv[(v & full).bit_length() - 1] = v
        elif v:
            ok = False
    back = {m: c.name[j] for j, m in enumerate(ex.no)}
    print(name, a, "->", b, "| fields moved", sum(P[i] != i for i in range(n)), "| terms without an image of equal size", bad, "of", len(T), "| signs can be chosen", ok, "| neutral pairs", [f"{back[i]}->{back[P[i]]}" for i in range(n) if P[i] != i and i in back and c.type[c.name.index(back[i])] == "1"])
    for w in words:
        k = [ex.no[c.name.index(u)] for u in w.split("_")]
        v = down(sum(1 << i for i in set(k) if k.count(i) % 2))
        print("  ", w, "->", "_".join(back.get(P[i], "?") for i in k), "sign", None if v & full else -1 if v else 1)
    return P


PAIRS = {"M62": (("102.0", "104.0"), ("108.0", "109.0"), ("116.0", "117.0"))}          # charges +1, -1 along one hidden direction, everything else equal


def partner(name, t):
    """(the same product with the opposite members of the two pairs it contains, is t the first of the two) or None"""
    side = {n: (k, i) for k, v in enumerate(PAIRS.get(name, ())) for i, n in enumerate(v)}
    h = [n for n in t if n in side]
    if len(h) != 2 or side[h[0]][0] == side[h[1]][0] or side[h[0]][1] == side[h[1]][1]:
        return None
    flip = {n: PAIRS[name][side[n][0]][1 - side[n][1]] for n in h}
    return tuple(sorted(flip.get(n, n) for n in t)), min(side[n] for n in h)[1] == 0


def antisymmetric(name, p):
    """ASSUMED beyond five fields: product and partner have opposite coefficients.  True in the seven exact cases with three, four and five fields; changes only drawn numbers"""
    nm, at, n = [p.t.c.name[j] for j in p.t.on], {}, 0
    word = []
    for i in range(len(p.val)):
        f = p.t.c.name[p.f[i]] if p.f[i] is not None else None
        t = tuple(sorted([f, *(nm[a] for a, e in enumerate(p.e[i]) for _ in range(int(e)))]))
        word.append((f, t))
        at.setdefault(t, p.val[i] / t.count(f))
    for i, (f, t) in enumerate(word):
        if len(t) > 5 and (q := partner(name, t)) and not q[1] and q[0] in at:
            p.val[i], n = -at[q[0]] * t.count(f), n + 1
    return n


def rest(name, file, k="0", K="4", draws="3", P="3"):
    """neutrinos (mass products to K values) and proton (products of three charged fields to P values) at one zero: programs of core_fair1.neutrinos and core_fair1.proton for this string"""
    import mpmath as mp
    from a2cubed_5_proton import LIMIT
    F, z = fair(name), load_zero(name, file, int(k))
    s, m, T, t0 = At(F, name, z[0], z[2], 7), F.m, F.T, time.time()
    s.char, neu = z[1], list(F.ct.neu)
    fi = m.c.d["chars"][s.char]["field"]
    N = [j for j in neu if fi[j]]
    x = np.zeros(len(neu), complex)
    x[s.on] = s.v
    G = [v[[neu.index(j) for j in N]] for e in s.p.whole for v in (e @ x, e.T @ x)]
    G = [v for v in G if abs(v).max() > 1e-12]
    e = np.linalg.matrix_rank(np.array(G)) if G else 0
    V = np.linalg.svd(np.array(G).conj())[2][e:].conj().T if e else np.eye(len(N))
    mp.mp.dps = 60
    for seed in range(100, 100 + int(draws)):
        r = s.draw(seed)
        A, O = F.block(s, (N, N), int(K), True)
        O = np.where((O := np.minimum(O, O.T)) < 99, O, 1e4)
        i, j = F.lsa(O)
        M = 2 * V.T @ (A + A.T) @ V
        y = np.einsum("lhn,h,la->an", F.block(s, (T["L"], T["H"], N), 3)[0], s.hu, s.l["L"]) @ V
        X = np.block([[np.zeros((3, 3)), y * 174 / F.MS], [y.T * 174 / F.MS, M]])
        E = sorted(float(q) * F.MS for q in mp.svd_c(mp.matrix(X.tolist()), compute_uv=False)) if seed == 100 else [0] * 5
        print("odd neutral fields", len(N), "eaten", e, "| without a mass product to", K, "values:", int((O[i, j] > 99).sum()), "| lightest five, GeV", [f"{q:.1e}" for q in E[:5]], round(time.time() - t0), "s", flush=True)
        l, inv, B3 = s.l, np.linalg.pinv(s.C["d"], rcond=1e-14), lambda *b: F.block(s, [T[q] for q in b[:-1]], b[-1])[0]
        ue, ud = np.einsum("abh,bj->ajh", B3("u", "e", "db", int(P)), l["e"]), np.einsum("abh,bj->ajh", B3("u", "d", "d", int(P)), l["d"])
        qq, ql = np.einsum("abh,ai,bj->ijh", B3("Q", "Q", "db", int(P)), l["Q"], l["Q"]), np.einsum("abh,ai,bj->ijh", B3("Q", "L", "d", int(P)), l["Q"], l["L"])
        R_ = np.einsum("ijh,hg,klg->ijkl", ue, inv.T, ud) + np.einsum("abcd,ck,dl->albk", B3("u", "u", "d", "e", 2), l["d"], l["e"])
        R_ = (R_ - R_.transpose(2, 1, 0, 3)) / 2
        w = np.einsum("ijh,hg,klg->ijkl", qq, inv.T, ql)
        a = abs(R_).max(), abs(w).max()
        print("   uude, QQQL largest coefficient x 1.36e18 GeV", [f"{q:.1e}" for q in a], f"| least m_S with gauginos at 3 TeV {(max(a) * 3e3 / F.MS / LIMIT / 16 / np.pi**2)**.5:.1e} GeV", "| forces at factor 3", fit(r), round(time.time() - t0), "s", flush=True)


def load_zero(name, file, k=0):
    """(names, parity, y) from any of the files with zeros"""
    z, nm = get(file), get(f"{name}.terms.pkl")["names"]
    return ([nm[i] for i in z[k][1]], z[k][0], z[k][2]) if isinstance(z, list) else (z[0], z[1], z[2][k])


def scatter(name, file, K="7", draws="2", secs="50", start="0"):
    """forces at every zero of a file, nothing chosen: miss at factor 3 for m_S 1e7, 1e8, 1e9; second / first up quark; is the direct top the heavy one"""
    F, z, t0, out = fair(name), get(file), time.time(), []
    n0 = len(z) if isinstance(z, list) else len(z[2])
    old = s = None
    for k in range(int(start), n0):
        if time.time() - t0 > float(secs):
            print("clock at", k, "of", n0)
            break
        nm, c, y = load_zero(name, file, k)
        s = At(F, name, nm, y, K, 12) if nm != old else s
        old, s.char = nm, c
        s.move(y)
        for i in range(int(draws)):
            r = s.draw(100 + i)
            f = [fit(r, ms)[0] for ms in (1e7, 1e8, 1e9)]
            out.append((k, f, r["up"], r["down"], r["leptons"]))
            print(k, len(nm), "on, miss at factor 3", f, f"| up {r['up'][0]:.2f}, second / first {r['up'][1] / r['up'][0]:.3f} | down {r['down'][0]:.2f} | tuned {r['tuned'][0]:.0e} | Q " + " ".join(f"{q:.0e}" for q in r["Q"]), flush=True)
    keep(f"{file[:-4]}.scatter.{start}.pkl", out)


def sharp(name, file, out=""):
    """every zero of a file with the exact products of three, four and five fields (nothing drawn), refined to 70 digits; exact rank of the hidden charges that are broken"""
    import sympy
    mv, D, res = vacuum(name), Dead(name), []
    D.q = Lister(NAME[name]).c.q
    for k in range(len(get(file)[2])):
        nm, c, y = load_zero(name, file, k)
        p = mv.Zero(str(WORK / f"{NAME[name]}.pkl"), nm, 5, zero=lambda f: len(f) > 4 and D([D.q[j].tolist() for j in f]))
        V, z = p.sharp(y)
        f = np.array(z, float)
        x, g = np.exp(f[:p.t.n]), p.ct.m.gauge[p.ct.neu]
        a, b = (sympy.Matrix(np.rint(q).astype(int).tolist()).rank() for q in (g[p.on], g))
        print(k, len(nm), "on | equations", p.ne, "terms", dict(p.stat), f"| V {mv.mp.nstr(V, 3) if hasattr(mv, 'mp') else V} | values {x.min():.3f} to {x.max():.3f} | moved {abs(f - y).max():.0e} | flat", p.flat(f)[:4], "| exact rank of charges on, of all", a, b, flush=True)
        res.append((nm, c, str(V), [str(q) for q in z]))
    if out:
        keep(out, res)


def even_lister(l, c):
    """the same lister with only the neutral fields even under parity c, and their places in the full list"""
    from copy import copy
    k = np.array([k for k, j in enumerate(l.neu) if l.c.d["chars"][c]["field"][j] == 0])
    e = copy(l)
    e.neu, e.h, e.tab = l.neu[k], l.h[k], {}
    return e, k


def forces_left(name, most="8"):
    """for every matter parity with D = 0: exact rank of the hidden charges of the even neutral fields (less than of all = one more massless force whatever is on); fewest values that give mass to every pair (all even fields on), to MOST"""
    import sympy
    from generic_count_lib import Model
    l = Lister(NAME[name])
    m = Model(str(WORK / f"{NAME[name]}.pkl"))
    g, ch, seen = np.rint(m.gauge).astype(int), l.c.d["chars"], {}
    every = sympy.Matrix(g[l.neu].tolist()).rank()
    for c, z in enumerate(ch):
        if z["symmetry"] != "matter parity" or not l.c.d["classes"][z["class"]]["flat"]:
            continue
        e, _ = even_lister(l, c)
        r = sympy.Matrix(g[e.neu].tolist()).rank()
        word = ""
        if r < every:                                # the charge that no even field carries, 1 on the odd neutral ones
            R = np.linalg.svd(g[l.neu].astype(float))[2][:every]
            q = g @ R.T @ np.linalg.svd(g[e.neu].astype(float) @ R.T)[2][-1]
            odd = [j for j in l.neu if z["field"][j]]
            q /= np.median(abs(q[odd]))
            word = "charge left: even neutral 0, odd neutral " + str(sorted({round(float(abs(q[j])), 6) for j in odd})) + f", Q {abs(q[l.T['Q'][0]]):.2f}"
        elif r not in seen:
            for b in "QdeL8W":
                if b not in B or not all(t in l.T for t in B[b]):
                    continue
                U, V = (l.T[t] for t in B[b])
                M = np.array([[next((k for k in range(1, int(most) + 1) if z["field"][u] == z["field"][v] and (b not in "8W" or u == v) and e.rows([u, v], k)), 99) for v in V] for u in U])
                i, j = linear_sum_assignment(M)
                word += f" {b} {sorted(int(q) for q in M[i, j])}"
        print(name, "parity", c, len(e.neu), "even | rank", r, "of", every, "|", word, flush=True)


def wide(name, c, most, octet="8", secs="60", blocks="QdeL8W", N="4"):
    """structure with the restrictions of the search taken out (both components of a hidden doublet may be on, values 0.01 to 1.4) and products to MOST values (octet and weak triplet to OCTET, Q to 3, e to 7: it needs six); 'infeasible' then rests on D = 0 of the charges, no equation with one product to N fields (products listed in KEY.zero4.pkl left out: allowed ones with zero coefficient; none in M62 and M63), and the masses"""
    l, d, c = Lister(NAME[name]), get(f"{name}.terms.pkl"), int(c)
    e, at = even_lister(l, c)
    ph, D, old = l.c.d["chars"][c]["field"], dict(d), dict(B)
    top = {"Q": 3, "e": 7, "8": int(octet), "W": int(octet)}
    D["blocks"], none = dict(d["blocks"]), get(f"{name}.zero4.pkl") if (WORK / f"{name}.zero4.pkl").exists() else ()
    D["W"] = [t for t in d["W"] if t not in none]
    for b in blocks:
        D["blocks"][b] = [((u, v), tuple(int(at[q]) for q in r)) for u in l.T[B[b][0]] for v in l.T[B[b][1]] if ph[u] == ph[v] and (b not in "8W" or u == v) for k in range(1, top.get(b, int(most)) + 1) for r in e.rows([u, v], k)]
    for b in old:
        if b[0] != "y" and b not in blocks:
            B.pop(b)
    s = Set(name, c, int(N), 9, {}, top=1000., least=.05, l=l, d=D)
    s.rows = [r for r in s.rows if not (r[2] == 1. and r[1] == -np.inf and len(r[0]) <= 3 and all(k < s.n and v == 1. for k, v in r[0].items()))]
    r = s.solve(float(secs))
    print(name, "parity", c, "blocks", blocks, "products", {b: len(D["blocks"][b]) for b in blocks}, "|", s.status, " ".join(d["names"][k] for k in r[0]) if r else "", flush=True)
    B.update(old)


if __name__ == "__main__":
    {"list": lister}.get(sys.argv[1], globals().get(sys.argv[1]))(*sys.argv[2:])
