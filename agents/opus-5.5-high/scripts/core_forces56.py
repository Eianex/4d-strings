# ruff: noqa: B007, B023, C901, E501, E701, E702, E731, E741, E402, B905
r"""CORE-forces56: can M56 (and M60) join our three forces with its OWN masses?  (report core-forces56.md, R12580 to R12599)

Rule of the test: a pair mass may be UP = 3 times above and DOWN = 10 times below what the values on give it with coefficient 1 (zero rules of core_check70.py), never free.
hand            the one-loop sum: 5/3 / alpha_colour - 1 / alpha_Y does not contain the coupling of the string; weight of every kind of pair
fixed 28|50|46  the 28 values of core-point56, all 50 fields on, or all but 46: least miss over the sizes of the values (D = 0 only), many starts
masks           every mass term of the coloured and the single pairs with up to 8 values, as sets of fields (needed by search)
search x w ms err limit tmax   integer programme over the 50 even neutral fields: D = 0, no lone F term to four fields, only our forces, every coloured and single pair massive with at most 8 values, own masses with floor, miss <= err, 1/alpha in x +- w
                `none` = the solver closed the case (floating point, not a formal proof)
check f ms      a set found by search, with its true masses to 12 values and sizes chosen again
m60             masses of all extra pairs of M60 at Azc (first: core_third.py build)
forces60        miss of M60 with them; the same with the singles set aside (any shift of 1 / alpha_Y allowed)
Run: PYTHONPATH=../../../src:. CORE_DATA=<stored data> CORE_TMP=<scratch> python core_forces56.py <command>
"""

import itertools
import json
import os
import pickle
import sys
import time
from collections import defaultdict
from pathlib import Path

import core_check70 as K
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp
from scipy.sparse import coo_matrix

TMP = Path(os.environ.get("CORE_TMP", "/tmp"))
C = [
    4,
    25,
    27,
    46,
    74,
    75,
    93,
    103,
    105,
    106,
    110,
    112,
    120,
    121,
    128,
    129,
    161,
    164,
    165,
    166,
    167,
    186,
    190,
    191,
    194,
    195,
    197,
    202,
    203,
    208,
    216,
    217,
    248,
    257,
    260,
    261,
    262,
    263,
    264,
    266,
    267,
    268,
    283,
    287,
    288,
    289,
    294,
    297,
    301,
    309,
]  # even neutral fields without SO(8) charge (core_m56.py, class of 192 parities)
N = [i for i in range(len(K.P)) if not K.Q[i].any()]
MONO = K.Mono(C, 4)
W = {"doublet of half charges": 0.5}  # its matrix is antisymmetric: every pair is counted twice
PAIR = K.PAIR


def need(ms, x):
    top = 5.27e17 * (4 * np.pi / x) ** 0.5
    return K.A0 - (K.SM * np.log(ms / K.MZ) + K.LOW * np.log(ms / 3e3) + K.SUSY * np.log(top / ms)) / 2 / np.pi


def hand():
    u = np.log(10) / 2 / np.pi
    print("weight of a pair in 5/3 / a3 - 1 / aY:", {k: round(5 / 3 * v[2] - v[0], 3) for k, v in PAIR.items()}, "| in 1 / a3 - 1 / a2:", {k: v[2] - v[1] for k, v in PAIR.items()})
    for ms, x in itertools.product((1e7, 1e8, 1e9, 1e11), (14, 20, 26)):
        r = need(ms, x)
        i = 5 / 3 * r[2] - r[0]
        print(f"m_S {ms:.0e}, 1/alpha {x}: needed, in powers of ten of mass: {i / u:.1f} (with a miss of 0.5: {(i - 4 / 3) / u:.1f}); in 1/a3 - 1/a2: {(r[2] - r[1]) / u:.1f}")
    top, s = 5.27e17 * (4 * np.pi / 24.5) ** 0.5, defaultdict(float)
    for k, m in K.pair_list(0):
        s[k] += max(0, np.log10(top / m))
    t = sum((5 / 3 * PAIR[k][2] - PAIR[k][0]) * v for k, v in s.items())
    r = need(1e8, 24.5)
    print("28-value point, powers of ten below the string scale:", {k: round(v, 1) for k, v in s.items()}, f"| sum with the weights {t:.1f}, so the miss is at least {(5 / 3 * r[2] - r[0] - t * u) * 3 / 8:.2f}")


def supports(t, lo, hi):
    out = []
    for n in range(lo, hi + 1):
        for m in K.allowed(t, MONO(t, n))[0]:
            s = frozenset(m)
            if not any(k <= s for k, _ in out):
                out.append((s, m))
    return out


class Prog:
    def __init__(s, ms=1e8, x0=18.0, tops=None, up=3.0, down=10.0, floor=0.01, xmax=6.0, fdeg=3, goal="I", window=1.0, off=(), floors=("d", "triplet of half charge", "doublet of half charges"), lead=True):
        tops = tops or {"d": 7, "triplet of half charge": 7, "Higgs or L": 4, "single of charge 1/2": 4, "doublet of half charges": 4}
        s.rows, s.lo, s.hi, s.lb, s.ub, s.it, s.y = [], [], [], [], [], [], {}
        n = len(C)
        s.at = {f: i for i, f in enumerate(C)}
        s.n = n
        for _ in C:
            s.var(0, 1, 1)
        for _ in C:
            s.var(0, xmax)
        U = np.linalg.svd(np.c_[(K.P[C] / 36).T, K.P.sum(0) / 432], full_matrices=False)
        U = U[0][:, U[1] > 1e-8].T
        for a, b in zip(U @ (K.P[C] / 36).T, -U @ K.P.sum(0) / 432):
            s.add({n + i: v for i, v in enumerate(a) if abs(v) > 1e-10}, b, b)
        for i in range(n):
            s.add({n + i: 1, i: -xmax}, -np.inf, 0)
            s.add({n + i: 1, i: -floor}, 0, np.inf)
            if C[i] in off:
                s.ub[i] = 0
        s.F = {}
        for k in N:
            ms_ = [m for q in range(2, fdeg + 1) for m in K.allowed((k,), MONO((k,), q))[0]]
            ms_ = sorted({tuple(sorted(m)) for m in ms_})
            if not ms_:
                continue
            s.F[k] = ms_
            for m in ms_:
                d = {}
                for a in ms_:
                    if a != m:
                        v = s.mono(a)
                        d[v] = d.get(v, 0) + 1
                v = s.mono(m)
                d[v] = d.get(v, 0) - 1
                s.add(d, 0, np.inf)
        s.L = [s.var(np.log(floor), np.log(xmax)) for _ in C]
        pts = [floor, 0.05, 0.25, 1.2, xmax]
        for i in range(n):
            for p in (0.0272, 0.05, 0.12, 0.25, 0.5, 0.8, 1.2, 2, 3.2, 4.5, 6.0):
                s.add({s.L[i]: 1, n + i: -1 / p}, -np.inf, np.log(p) - 1)
            z = [s.var(0, 1, 1) for _ in pts[1:]]
            s.add(dict.fromkeys(z, 1), 1, 1)
            for b, p, q in zip(z, pts, pts[1:]):
                a = np.log(q / p) / (q - p)
                big = max(0, np.log(p / floor) + a * (xmax - p)) + 1
                s.add({s.L[i]: 1, n + i: -a, b: -big}, np.log(p) - a * p - big, np.inf)
                if q < xmax:
                    s.add({n + i: 1, b: xmax - q}, -np.inf, xmax)
                if p > floor:
                    s.add({n + i: 1, b: -p}, 0, np.inf)
        f, u = K.sizes(x0)
        s.x0 = x0
        top = 5.27e17 * (4 * np.pi / x0) ** 0.5
        s.H = hi = np.log(top / ms) / 2 / np.pi
        c = lambda k: (np.log(top / u) - k * np.log(f)) / 2 / np.pi
        lu, ld = np.log(up) / 2 / np.pi, np.log(down) / 2 / np.pi
        s.T = {}
        s.slot = []
        for nm, (A, B) in K.kinds().items():
            if len(A) > len(B):
                A, B = B, A
            tk = [s.var(0, hi) for _ in A]
            col = {b: {} for b in B}
            w = W.get(nm, 1.0)
            tot = s.var(0, hi * len(A))
            s.add({**dict.fromkeys(tk, -w), tot: 1}, 0, 0)
            s.T[nm] = tot
            fl = nm in floors
            if fl:
                pa = {a: s.var(-9 * hi, 9 * hi) for a in A}
                pb = {b: s.var(-9 * hi, 0.0 if len(B) > len(A) else 9 * hi) for b in B}
            light = []
            loose = max(0, c(tops[nm] + 1) - (tops[nm] + 1) * np.log(xmax) / 4 / np.pi - lu)
            for a, t in zip(A, tk):
                o = s.var(0, 1, 1)
                row = {o: 1}
                agg = {t: 1, o: -loose}
                if nm == "Higgs or L":
                    g = s.var(0, 1, 1)
                    row[g] = 1
                    light.append(g)
                for b in B:
                    if fl:
                        s.add({pa[a]: 1, pb[b]: 1}, -np.inf, hi)
                    for sup, m in supports((a, b), 0, tops[nm]):
                        v = s.var(0, 1, 1)
                        row[v] = 1
                        col[b][v] = 1
                        y = None
                        if sup:
                            y = s.mono(m)
                            s.add({v: 1, y: -1}, -np.inf, 0)
                        k = len(m)
                        lo = c(k) - lu
                        best = max(0, lo - k * np.log(xmax) / 4 / np.pi)
                        big = lo + k * np.log(1 / floor) / 4 / np.pi
                        agg[v] = -best
                        d = {t: 1, v: -big}
                        for i in m:
                            d[s.L[s.at[i]]] = d.get(s.L[s.at[i]], 0) + 1 / 4 / np.pi
                        s.add(d, lo - big, np.inf)
                        if fl:
                            d = {pa[a]: 1, pb[b]: 1}
                            if y is not None:
                                d[y] = 30.0
                            for i in m:
                                d[s.L[s.at[i]]] = d.get(s.L[s.at[i]], 0) + 1 / 4 / np.pi
                            s.add(d, -np.inf, c(k) + (30.0 if y is not None else 0))
                        s.slot.append((nm, a, b, m, v))
                s.add(row, 1, 1)
                s.add(agg, 0, np.inf)
            for d in col.values():
                if d:
                    s.add(d, -np.inf, 1)
            if light:
                s.add(dict.fromkeys(light, 1), 0, 1)
            if fl:
                s.add({tot: 1, **dict.fromkeys(pa.values(), -w), **dict.fromkeys(pb.values(), -w)}, -np.inf, w * len(A) * ld)
        s.x = s.var(x0 - window, x0 + window)
        s.e = s.var(0, 60)
        r0 = K.A0 - (K.SM * np.log(ms / K.MZ) + K.LOW * np.log(ms / 3e3) + K.SUSY * np.log(top / ms)) / 2 / np.pi
        for q, ky in enumerate((5 / 3, 1, 1)):
            d = {s.T[nm]: K.PAIR[nm][q] for nm in s.T if K.PAIR[nm][q]}
            s.add({**d, s.x: ky, s.e: -1}, -np.inf, r0[q])
            s.add({**d, s.x: ky, s.e: 1}, r0[q], np.inf)
        s.need = 5 / 3 * r0[2] - r0[0]
        s.I = {s.T[nm]: 5 / 3 * v[2] - v[0] for nm, v in K.PAIR.items()}

    def var(s, a, b, w=0):
        s.lb.append(a)
        s.ub.append(b)
        s.it.append(w)
        return len(s.lb) - 1

    def add(s, d, a, b):
        s.rows.append(d)
        s.lo.append(a)
        s.hi.append(b)

    def mono(s, m):
        m = tuple(sorted(set(m)))
        if len(m) == 1:
            return s.at[m[0]]
        if m not in s.y:
            v = s.y[m] = s.var(0, 1)
            for f in m:
                s.add({v: 1, s.at[f]: -1}, -np.inf, 0)
            s.add({v: -1, **{s.at[f]: 1 for f in m}}, -np.inf, len(m) - 1)
        return s.y[m]

    def solve(s, cost, limit, gap=0.02):
        t = [(a, k, v) for a, d in enumerate(s.rows) for k, v in d.items()]
        A = coo_matrix(([q[2] for q in t], ([q[0] for q in t], [q[1] for q in t])), shape=(len(s.rows), len(s.lb))).tocsr()
        c = np.zeros(len(s.lb))
        for k, v in cost.items():
            c[k] = v
        z = milp(c, constraints=LinearConstraint(A, s.lo, s.hi), integrality=np.array(s.it), bounds=Bounds(s.lb, s.ub), options={"time_limit": limit, "mip_rel_gap": gap})
        X = None if z.x is None else {f: float(z.x[s.n + i]) for i, f in enumerate(C) if z.x[i] > 0.5}
        return z, X


KINDS8 = ("triplet of half charge", "d", "single of charge 1/2")


def masks(top="8"):
    out, bit, t = {}, {f: 1 << i for i, f in enumerate(C)}, time.time()
    for nm in KINDS8:
        A, B = K.kinds()[nm]
        A, B = (B, A) if len(A) > len(B) else (A, B)
        T = {}
        for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
            s, keep = set(), []
            for n in range(1, int(top) + 1):
                for m in MONO((a, b), n).tolist():
                    q = 0
                    for f in m:
                        q |= bit[f]
                    if q not in s and K.why((a, b, *m)) is None:
                        s.add(q)
            for q in sorted(s, key=int.bit_count):
                if not any(k & q == k for k in keep):
                    keep.append(q)
            if keep:
                T[i, j] = np.array(keep, dtype=np.uint64)
        out[nm] = len(A), len(B), T
        print(nm, "sets of values that give a mass:", sum(map(len, T.values())), round(time.time() - t), "s", flush=True)
    pickle.dump(out, open(TMP / "masks56.pkl", "wb"))


def missing(mk, on):
    """number of pairs of this kind without a term when the fields `on` (bits) are on"""
    a, b, T = mk
    m, off = np.zeros((a, b), int), np.uint64(~on & (1 << 64) - 1)
    for k, v in T.items():
        m[k] = not (v & off).all()
    return a - int(m[linear_sum_assignment(-m)].sum())


def enlarge(mk, on, rng):
    """a largest set around `on` that still leaves a pair without a term: every good set has a field outside it"""
    for i in rng.permutation(len(C)):
        if not on >> int(i) & 1 and missing(mk, on | 1 << int(i)):
            on |= 1 << int(i)
    return [f for i, f in enumerate(C) if not on >> i & 1]


def search(x0, w="1.5", ms="1e8", err="0.5", limit="60", tmax="100", fdeg="3", up="3", down="10", floors="1"):
    from core_forces import charges
    from core_m56 import string

    M, t0, mk = string(51)[0], time.time(), pickle.load(open(TMP / "masks56.pkl", "rb"))
    tops = {"d": 8, "triplet of half charge": 8, "Higgs or L": 4, "single of charge 1/2": 5, "doublet of half charges": 5}
    p = Prog(x0=float(x0), window=float(w), tops=tops, ms=float(ms), fdeg=int(fdeg), up=float(up), down=float(down), **({} if floors == "1" else {"floors": ()}))
    p.ub[p.e], f, bit = float(err), TMP / "cuts56.json", {q: 1 << i for i, q in enumerate(C)}
    if not f.exists():  # start: 60 of them for every kind
        r = np.random.default_rng(0)
        f.write_text(json.dumps([list(q) for q in sorted({tuple(enlarge(mk[nm], 0, r)) for nm in KINDS8 for _ in range(60)})]))
    cuts, rng = json.loads(f.read_text()), np.random.default_rng(len(f.read_text()))
    for c in cuts:
        p.add({p.at[i]: 1 for i in c}, 1, np.inf)
    ans, X = None, None
    while ans is None:
        z, X = p.solve({p.e: 0.0}, float(limit))
        if not X:
            ans = {2: "none", 1: "open"}.get(z.status, z.status)
            break
        on, new, k = sum(bit[q] for q in X), [], charges(M, np.array(sorted(X)))
        if len(k):
            v = rng.normal(size=len(k)) @ k
            new.append([i for i in C if abs(M.P[i] @ v) > 1e-6])
        for nm in KINDS8:
            if missing(mk[nm], on):
                new += [enlarge(mk[nm], on, rng) for _ in range(4)]
        print("   values", len(X), "miss", round(z.x[p.e], 2), "new conditions", len(new), round(time.time() - t0), "s", flush=True)
        for c in new:
            p.add({p.at[i]: 1 for i in c}, 1, np.inf)
        cuts += new
        f.write_text(json.dumps(cuts))
        ans = "set" if not new else "open" if time.time() - t0 > float(tmax) else None
    o = {"1/alpha": [float(x0) - float(w), float(x0) + float(w)], "m_S": ms, "miss allowed": err, "F terms to": int(fdeg) + 1, "up": up, "down": down, "floors": floors, "answer": ans, "conditions": len(cuts), "s": round(time.time() - t0), "X": X if ans == "set" else None}
    with open(TMP / "search56.jsonl", "a") as g:
        g.write(json.dumps(o) + "\n")
    print("RESULT", o, flush=True)


class Set:
    """all mass terms (zero rules applied) of the fields on; masses log-linear in l = log X"""

    def __init__(self, on, top=9):
        self.on = on = sorted(on)
        at = {f: i for i, f in enumerate(on)}
        M = K.Mono(on, (top + 1) // 2)
        self.k = {}
        for nm, (A, B) in K.kinds().items():
            if len(A) > len(B):
                A, B = B, A
            T = {}
            for i, a in enumerate(A):
                for j, b in enumerate(B):
                    v = []
                    for n in range(0, top + 1):
                        for mm in K.allowed((a, b), M((a, b), n))[0]:
                            s = set(mm)
                            if any(k <= s and c <= n for k, c in ((set(q), len(q)) for q in v)) and all(mm.count(f) >= 1 for f in mm) and any(all(mm.count(f) >= q.count(f) for f in q) for q in v):
                                continue
                            v.append(mm)
                    if v:
                        E = np.zeros((len(v), len(on)))
                        for r, mm in enumerate(v):
                            for f in mm:
                                E[r, at[f]] += 1
                        T[i, j] = E
            self.k[nm] = (len(A), len(B), T)
        QD, AN = K.P / 36, K.P.sum(0) / 432
        U = np.linalg.svd(np.c_[QD[on].T, AN], full_matrices=False)
        U = U[0][:, U[1] > 1e-8].T
        self.D, self.d = U @ QD[on].T, -U @ AN

    def best(self, nm, l, x, ms):
        """heaviest assignment: (constant, gradient in l, number of pairs without a term) of the sum of log(top/m)/2pi"""
        a, b, T = self.k[nm]
        f, u = K.sizes(x)
        top = 5.27e17 * (4 * np.pi / x) ** 0.5
        hi = np.log(top / ms) / 2 / np.pi
        C = np.full((a, b), hi)
        pick = {}
        for (i, j), E in T.items():
            c = (np.log(top / u) - E.sum(1) * np.log(f) - E @ l / 2) / 2 / np.pi
            q = int(c.argmin())
            if c[q] < hi:
                C[i, j] = c[q]
                pick[i, j] = q
        drop = nm == "Higgs or L"
        i, j = linear_sum_assignment(C)
        z = sorted(zip(C[i, j], i, j))
        if drop:
            z = z[:-1]
        k0, g, no, ms_ = 0.0, np.zeros(len(l)), 0, []
        w = W.get(nm, 1.0)
        for c, p, q in z:
            ms_.append(top * np.exp(-2 * np.pi * c))
            if (p, q) in pick:
                e = T[p, q][pick[p, q]]
                k0 += w * (np.log(top / u) - e.sum() * np.log(f)) / 2 / np.pi
                g -= w * e / 4 / np.pi
            else:
                k0 += w * hi
                no += 1
        return k0, g, no, len(z) * w, ms_

    def solve(self, x, ms, l0=None, up=3.0, down=10.0, steps=40, rel=None, lo=0.01, xm=6.0, say=False, seed=0):
        """least miss over the sizes: sequential linear programmes"""
        n = len(self.on)
        top = 5.27e17 * (4 * np.pi / x) ** 0.5
        r = K.A0 - x * np.array([5 / 3, 1, 1]) - (K.SM * np.log(ms / K.MZ) + K.LOW * np.log(ms / 3e3) + K.SUSY * np.log(top / ms)) / 2 / np.pi
        rng = np.random.default_rng(seed)
        l = np.clip(np.log(np.full(n, 0.7)) + rng.normal(size=n) * 1.0 if l0 is None else l0, np.log(lo), np.log(xm))
        tr = 1.5
        cuts = defaultdict(list)
        names = list(self.k)

        def true(l):
            R = {nm: self.best(nm, l, x, ms) for nm in names}
            lohi = []
            for nm in names:
                k0, g, no, w, _ = R[nm]
                v = k0 + g @ l
                lohi.append((max(0, v - w * np.log(up) / 2 / np.pi), v + w * np.log(down) / 2 / np.pi))
            S = np.array([PAIR[nm] for nm in names])
            z = linprog(np.r_[np.zeros(len(names)), 1], A_ub=np.c_[np.vstack([S.T, -S.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*lohi, (0, None)])
            return z.fun, R

        def dviol(l):
            return np.abs(self.D @ np.exp(l) - self.d).max()

        cur = None
        for it in range(steps):
            f, R = true(l)
            v = dviol(l) + (0 if rel is None or not len(rel[0]) else np.abs(rel[0] @ l - rel[1]).max())
            score = f + 30 * v
            if cur is None or score < cur[0] - 1e-6:
                cur = (score, l.copy(), R, f, v)
                tr = min(tr * 1.5, 2)
            else:
                tr *= 0.5
                if tr < 1e-3:
                    break
                l, R = cur[1], cur[2]
            for nm in names:
                cuts[nm].append(R[nm][:2])
            m = len(names)
            X = np.exp(l)
            # variables: dl(n), T(m), e, slack s
            nv = n + m + 2
            Au, bu = [], []
            S = np.array([PAIR[nm] for nm in names])
            for q in range(3):
                for sg in (1, -1):
                    c = np.zeros(nv)
                    c[n : n + m] = sg * S[:, q]
                    c[n + m] = -1
                    Au.append(c)
                    bu.append(sg * r[q])
            for p, nm in enumerate(names):
                k0, g, no, w, _ = R[nm]
                c = np.zeros(nv)
                c[:n] = g
                c[n + p] = -1
                Au.append(c)
                bu.append(-(k0 + g @ l) + w * np.log(up) / 2 / np.pi)
                for k1, g1 in cuts[nm]:
                    c = np.zeros(nv)
                    c[:n] = -g1
                    c[n + p] = 1
                    Au.append(c)
                    bu.append(k1 + g1 @ l + w * np.log(down) / 2 / np.pi)
            res = self.D @ X - self.d
            J = self.D * X
            for a, b in zip(J, res):
                for sg in (1, -1):
                    c = np.zeros(nv)
                    c[:n] = sg * a
                    c[-1] = -1
                    Au.append(c)
                    bu.append(-sg * b)
            Ae = be = None
            if rel is not None and len(rel[0]):
                Ae = np.c_[rel[0], np.zeros((len(rel[0]), m + 2))]
                be = rel[1] - rel[0] @ l
                if np.abs(be).max() > 1e-9:  # allow gradual
                    pass
            if rel is not None and len(rel) > 2 and len(rel[2]):
                for a, b in zip(rel[2], rel[3]):
                    c = np.zeros(nv)
                    c[:n] = a
                    Au.append(c)
                    bu.append(b - a @ l)
            bd = [(max(-tr, np.log(lo) - t), min(tr, np.log(xm) - t)) for t in l] + [(0, None)] * m + [(0, None)] * 2
            q = linprog(np.r_[np.zeros(n + m), 1, 100.0], A_ub=np.array(Au), b_ub=np.array(bu), A_eq=Ae, b_eq=be, bounds=bd)
            if q.x is None:
                tr = min(tr * 2, 3)
                l = l + 0
            else:
                l = l + q.x[:n]
            if q.x is None and it > 5:
                break
            if say:
                print(it, round(f, 3), f"{v:.1e}", round(tr, 3))
        return cur


def start(S, sd, lo, xm):
    r, n, v = np.random.default_rng(sd), len(S.on), []
    for _ in range(4):
        q = linprog(r.normal(size=n), A_eq=S.D, b_eq=S.d, bounds=(lo, xm))
        if q.x is None:
            return None
        v.append(q.x)
    return np.log(np.clip(r.dirichlet(np.ones(4)) @ np.array(v), lo, xm))


def report(S, ms, seconds, lo=0.01, xm=6.0, xs=(18.0, 21.0, 23.0, 24.0, 25.0, 26.0, 28.0), l0=None):
    out, t, sd = [], time.time(), 0
    while time.time() - t < seconds:
        x, l = xs[sd % len(xs)], l0 if l0 is not None and sd < len(xs) else start(S, sd, lo, xm)
        sd += 1
        if l is not None:
            c = S.solve(x, ms, l, lo=lo, xm=xm, steps=60)
            if c[4] < 1e-2:
                out.append((round(float(c[3]), 2), x, c))
    print("  ", sd, "starts, least miss by 1/alpha", {x: min((q[0] for q in out if q[1] == x), default=None) for x in xs}, flush=True)
    return min(out, key=lambda q: q[0]) if out else None


def fixed(part="28", ms="1e8", seconds="45"):
    xs, ms, t = (23.0, 24.0, 25.0, 26.0), float(ms), float(seconds)
    if part == "28":
        print("m_S", ms, "| the 28 values, terms to 9")
        report(Set(K.ON, 9), ms, t, xm=6.5, xs=xs, l0=np.log(np.abs(K.V) ** 2))
    elif part == "50":
        print("m_S", ms, "| all 50 fields, sizes down to 1e-5, terms to 6")
        report(Set(C, 6), ms, t, lo=1e-5, xs=xs)
    else:
        print("m_S", ms, "| 49 fields, 46 off, sizes down to 1e-5, terms to 7")
        report(Set([f for f in C if f != 46], 7), ms, t, lo=1e-5, xs=xs)


def draws(ms="1e8", seconds="60", seed="0"):
    """smallest sets of values, switched off one by one in random order: every coloured and single pair keeps a mass (8 values) and D = 0 stays possible; least miss over the sizes with own masses. F = 0 is not asked"""
    mk, rng, t0 = pickle.load(open(TMP / "masks56.pkl", "rb")), np.random.default_rng(int(seed)), time.time()
    Q, a = K.P[C] / 36, K.P.sum(0) / 432
    out = []
    while time.time() - t0 < float(seconds):
        on = (1 << len(C)) - 1
        for i in ([C.index(46)] if len(out) % 2 else []) + rng.permutation(len(C)).tolist():
            b = on & ~(1 << int(i))
            if b == on or any(missing(mk[nm], b) for nm in KINDS8):
                continue
            j = [k for k in range(len(C)) if b >> k & 1]
            if linprog(np.zeros(len(j)), A_eq=Q[j].T, b_eq=-a, bounds=(0.01, 6)).status == 0:
                on = b
        S = Set([C[k] for k in range(len(C)) if on >> k & 1], 8)
        r = [S.solve(x, float(ms), start(S, 1, 0.01, 6.0), steps=60) + (x,) for x in (23.0, 25.0)]
        r = [q for q in r if q[4] < 1e-2]
        if r:
            q = min(r, key=lambda q: q[3])
            out.append((round(float(q[3]), 2), q[5], len(S.on), 46 in S.on))
    print("m_S", ms, "sets", len(out), "| (least miss, 1/alpha, values, is 46 on):", sorted(out)[:6], "| with 46 off:", min((q for q in out if not q[3]), default=None), flush=True)


def check(file, ms):
    X = {int(a): b for a, b in json.loads(Path(file).read_text()).items()}
    S = Set(sorted(X), 12)
    l0 = np.log([X[f] for f in S.on])
    for nm in S.k:
        _, _, no, _, m = S.best(nm, l0, 20.0, float(ms))
        print(nm, "pairs", len(m), "without a term to 12 values", no, [f"{q:.0e}" for q in sorted(m)])
    report(S, float(ms), 30, l0=l0)


def m60():
    import core_third as T

    t0 = time.time()
    N = T.Neutral()
    name = {v: k for k, v in T.NAMES.items()}
    d = json.load(open(os.environ["CORE_DATA"] + "/core_charm60.json"))["points"]["Azc"]["values [multiplet, component, copy, value]"]
    X = {(N.find(name[a], c), k): v for a, c, k, v in d}
    ok, b, left = T.baryon(N, [k for k, v in X.items() if abs(v) > 0.01])
    P = N.s["P"]
    bar = np.round(P @ b, 3) + 0.0
    W = T.Weigh(N, X, 18)
    E = [(j, k) for q, j in N.w if q in (16, 21) for k in range(3)]
    print("ready", ok, left, round(time.time() - t0), flush=True)
    size = lambda z: -np.log(T.scale(z, 16.0) / 1e18)
    out = {}
    zero = lambda *t: abs(sum(bar[i] for i, _ in t)) < 0.01
    for nm, y, _, A, B in T.kinds(N.s, N.r, np.zeros(len(P), int)):
        U, V = ([(i, k) for i in f for k in range(3)] for f in (A, B))
        D = [[None if p == q or not zero(p, q) else W(p, q) for q in V] for p in U]
        c = np.array([[60.0 if z is None else size(z) for z in r] for r in D])
        e = None
        i, j = linear_sum_assignment(c)
        if (c[i, j] > 59).any():
            e = [[None if D[a][b_] is not None or p == q else max((z for h in E if zero(p, q, h) and (z := W(p, q, h))), key=lambda z: T.scale(z, 16.0), default=None) for b_, q in enumerate(V)] for a, p in enumerate(U)]
            c = np.array([[size(D[a][q]) if D[a][q] else 60.0 if e[a][q] is None else size(e[a][q]) + 16 for q in range(len(V))] for a in range(len(U))])
            i, j = linear_sum_assignment(c)
        out[nm, y] = [("value", *D[a][q]) if D[a][q] else ("E", *e[a][q]) if e and e[a][q] else None for a, q in zip(i, j)]
        print(nm, y, sorted([v if v is None else (v[0], v[1], float(f"{T.scale(v[1:], 16.0):.1e}")) for v in out[nm, y]], key=str), round(time.time() - t0), "s", flush=True)
        pickle.dump(out, open(TMP / "m60_pairs.pkl", "wb"))


S60 = {("(3,1)", 1.0): (1 / 6, 0, 1), ("(3,1)", -2.0): (2 / 3, 0, 1), ("(1,2)", 0.0): (0, 0.5, 0), ("(1,2)", 3.0): (1, 1, 0), ("(1,1)", 3.0): (0.5, 0, 0), ("(1,1)", 6.0): (2, 0, 0)}
sc = lambda n, p, x: 1.94e17 * (4 * np.pi / x) ** 0.5 / 0.317 * (0.317 * (4 * np.pi / x) ** 0.5) ** n * p


def miss60(out, ms, x, up, down, free=False, Ef=1.0, uddE=(11, 1143.7)):
    from a2cubed_5_proton import LIMIT

    g = (4 * np.pi / x) ** 0.5
    top = 5.27e17 * g
    Emax = min(1.0, LIMIT * ms**2 / (g * 1.0 * g * (0.317 * g) ** uddE[0] * uddE[1] * 0.317 * g)) * Ef
    v, s = [], []
    for k, l in out.items():
        l = [sc(z[1] + (z[0] == "E"), z[2] * (Emax if z[0] == "E" else 1), x) for z in l]
        if k == ("(1,2)", 3.0):
            l.remove(min(l))
        v += l
        s += [S60[k]] * len(l)
    if free:
        v.append(1e-9)
        s.append((0, 0, 0))
    v, s = np.array(v), np.array(s)
    lo = np.log(top / np.clip(v * up, ms, top)) / 2 / np.pi
    hi = np.log(top / np.clip(v / down, ms, top)) / 2 / np.pi
    if free:
        s[-1] = (1, 0, 0)
        lo[-1] = 0
        hi[-1] = 99
    r = K.A0 - x * np.array([5 / 3, 1, 1]) - (K.SM * np.log(ms / K.MZ) + K.LOW * np.log(ms / 3e3) + K.SUSY * np.log(top / ms)) / 2 / np.pi
    z = linprog(np.r_[np.zeros(len(v)), 1], A_ub=np.c_[np.vstack([s.T, -s.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi), (0, None)])
    return z.fun, Emax, (r - (s * lo[:, None]).sum(0)).round(2), (v < ms).sum()


def forces60():
    out = pickle.load(open(TMP / "m60_pairs.pkl", "rb"))
    no = {k: v for k, v in out.items() if k[0] != "(1,1)"}
    for ms in (1e8, 1e9, 1e10, 1e11, 1e12):
        r = {}
        for t, u, d, fr in (("own", 1, 1, 0), ("3 above, 10 below", 3, 10, 0), ("the same, singles set aside", 3, 10, 1), ("free down to m_S", 3, 1e30, 0)):
            b = min((miss60(no if fr else out, ms, x, u, d, bool(fr))[0], x) for x in np.arange(4, 32, 0.5))
            r[t] = round(float(b[0]), 2), float(b[1])
        print(f"M60 at Azc, m_S {ms:.0e}: (miss, 1/alpha)", r, flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
