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
WORK = own scratch folder with KEY.pkl made by allorders_labels.py (run it in a full checkout: it reads data/wide2_c.json)
Run: PYTHONPATH=../../../src:. WORK=... python core_m62.py <command>
"""
import itertools
import os
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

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
    for k in (3, 4, 5):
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
    F = 0: no equation with exactly one product, to N fields, and at most (fields on - 14) equations; masses: a perfect matching of every block with products to K values;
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
        for t in s.d["W"]:
            if len(t) > s.N:
                continue
            for f in set(t):
                r = list(t)
                r.remove(f)
                if all(k in at for k in r):
                    e.setdefault(f, set()).add(frozenset(r))
        act = {i: -1. for i in range(n)}
        for v in e.values():
            y = [s.y(p) for p in v]
            a0 = s.var(0, 1, 0, .1)                  # equation present; no more of them than fields on - 14 hidden charges
            act[a0] = 1.
            s.rows += [({a0: 1., a: -1.}, 0., np.inf) for a in y]
            for a in y:
                s.rows.append(({a: -1.} | {b: 1. for b in y if b != a}, 0., np.inf))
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
    F, d = fair(name), get(f"{name}.terms.pkl")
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
    base, F = list(s.cost), fair(name)
    s.full = np.linalg.matrix_rank(F.ct.dq) + sum(not any(q["sm"]) and not q["y"] for q in F.m.roots)      # real count: hidden charges and roots
    while time.time() - t0 < float(secs):
        s.cost[:s.n] = rng.uniform(0, .3, s.n).tolist()
        s.cost += base[len(s.cost):]
        r = s.solve(5)
        if r is None:
            tab[s.status] += 1
            if tab[s.status] > 2:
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
                if 2 * o.cost < 1e-20 and x.min() > 2e-3:
                    break
                g = x > 2e-3
                if g.all() or g.sum() < 14:
                    why = "no zero"
                    break
                now, y = [i for i, k in zip(now, g, strict=True) if k], np.r_[o.x[:n][g], o.x[n:][g]]
            if why:
                tab[why] += 1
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
                c = q.coef([*f, *(F.ct.neu[i] for i in r)], len(f)) * np.prod([s.x[i] for i in r])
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
    old = None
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


if __name__ == "__main__":
    {"list": lister}.get(sys.argv[1], globals().get(sys.argv[1]))(*sys.argv[2:])
