# ruff: noqa: E501, E741
r"""M43 = V (18,0,52,34,51,2) on N(D4^6) minus A2: sizes of the values with the proton AND the forces as the aim  (task m43-proton, step 1)

Sizes: a coupling with values i, j, ... is g prod 0.317 g X_i^(1/2); a mass g |v_1| prod_(i > 1) 0.317 g X_i^(1/2), |v| = 1.94e17 g X^(1/2) GeV (g = 0.72, coefficients 1; guarded_build_sizes.py had the factor 0.317 g for the first value too: 4.4 times too small, colour-24 section 6).
1e-8 <= X <= 6 or exactly off, D = 0 kept linear in X; up to TOP values.  A pair without a term up to TOP values gets the largest mass its charges allow (real exponents, one linear programme), never a free one.
Aim: least e10 + weight x (violations), e10 = error of the forces with every mass free by FREE.  Conditions, all with every mixing between families set to 1:
  mass of the parity-even d pair >= FLOOR (environment M43_FLOOR; 1e-3; M43_GAUGINO and M43_HIGGSINO in GeV, 0 = at m_S; M43_CHARM=1 asks a b = 1 too);   (largest Q Q ~d)(largest Q L d)/M_d and (largest u e ~d)(largest u d d)/M_d <= bound(m_S);   direct Q Q Q L and u u d e <= bound(m_S)
(three equal Q, or two equal u, vanish by the antisymmetry in colour and are left out of the direct terms).  Chain of linear programmes; the least found, not a proved least one.  F = 0 is not solved here.
Run: python FILE OUT.json WINDOW.json log10_m_S FREE SEEDS [OFF: fields i,j,.. | -] [NEED: i,j;k,l | -] [TOP] [START.json index]
"""
import itertools
import json
import os
import sys
import time

import guarded_build_sizes as sizes
import numpy as np
from a2cubed_5_proton import LIMIT
from asym_planes2_forces import shifts
from b_plus_l_search import load
from guarded_build_sets import G0, Fields, kinds, recentre
from guarded_build_sizes import C0, LO, Masses, error, flat
from guarded_build_window import Case
from m32_forces import bare as bare0
from m32_forces import top
from m33_orders import Terms
from scipy.optimize import linprog
from sixth_susy_engine import cubics
from sixth_susy_parity import Even, parities

CHARM, FLOOR, KEYS = os.environ.get("M43_CHARM", "") == "1", float(os.environ.get("M43_FLOOR", 1e-3)), ("QQ~d", "QLd", "ue~d", "udd", "QQQL", "uude")


GAUGINO, HIGGSINO = (float(os.environ.get(k, 0)) for k in ("M43_GAUGINO", "M43_HIGGSINO"))   # masses in GeV; 0: at m_S


def bare(x, ms):
    """m32_forces.bare with the gauginos and the higgsinos below m_S (one loop)."""
    d = np.zeros(3)
    for m, b in ((GAUGINO, (0, 4 / 3, 2)), (HIGGSINO, (2 / 3, 2 / 3, 0))):
        d += np.array(b) * np.log(ms / m) if 0 < m < ms else 0.
    return bare0(x, ms) - d / 2 / np.pi


LOW = {}                                                                # {field: least X}, empty for M43 (used by m46_tests.py)


def low(on):
    return np.array([LOW.get(f, LO) for f in on])


sizes.bare = bare                                                       # used by error()


def bounds(ms):
    """Largest (exchange product / M_d, direct product) for 2.4e34 years with one loop g^2 / 16 pi^2 x m_gaugino / m_S^2 (guarded_build_proton.py has the gauginos at m_S)."""
    a = LIMIT * ms * (ms / GAUGINO if 0 < GAUGINO < ms else 1.) * 16 * np.pi**2 / G0**2
    return a * 1.94e17, a * 5.27e17 / G0


class String:
    def __init__(self, path, row=22, k=0):
        self.r = next(o for o in json.load(open(path)) if o["row"] == row)
        self.p = self.r["passes"][k]
        M = self.M = load(self.r)
        self.odd = (parities(M)[1] @ np.array(self.p["z"]) % 2).astype(bool)
        self.cub = {tuple(sorted(int(i) for i in t)) for t in cubics(M.ch)}
        self.s = Case(self.r, M, self.odd, Even(M, self.odd, []).prepare(), self.cub)
        self.kill, self.light, self.kY = list(self.p["off for the top"]), self.p["light H_u"], self.r["kY"]
        self.full = self.rank(self.s.on)

    def rank(self, on):
        M = self.M
        return int(np.linalg.matrix_rank(np.vstack([M.P[on], M.c, M.w, M.Y[None]]), tol=1e-6))

    def f(self, k, q):
        return [int(i) for i in self.M.at[k] if self.odd[i] == q]

    def lone(self, on):
        """Cubic F terms with a single monomial."""
        s, D = set(on), {}
        for t in self.s.W:
            for k in set(t):
                r = list(t)
                r.remove(k)
                if set(r) <= s:
                    D.setdefault(k, set()).add(tuple(r))
        return {k: list(v) for k, v in D.items() if len(v) == 1}


class Bound(Masses):
    """Masses with the right factor for the first value and the bound by charges where there is no term up to TOP values."""

    def __init__(self, S, on, top_):
        super().__init__(S.M, S.odd, on, S.light, top_)
        M, P = S.M, S.M.P
        U = np.linalg.svd(P, full_matrices=False)
        self.B = U[2][U[1] > 1e-6]
        self.A, self.lists, self.near, self.calls = self.B @ P[on].T, {}, {}, 0
        for *k, A, B in kinds(M, S.odd):
            k = tuple(k)
            A = [a for a in A if a != S.light]
            E = next((t[5] for t in self.k if t[:3] == k), {})
            c = {tuple(np.round(P[a] + P[b], 6)): self.B @ (P[a] + P[b]) for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)) if (i, j) not in E}
            self.lists[k] = [c[t] for t in sorted(c)]

    def charge(self, k, l):
        """(largest log mass over the entries without a term, exponents); all entries every 25 calls, the best four of that time in between."""
        c, best, v = self.lists[k], (None, None), []
        full = self.calls % 25 == 0 or k not in self.near
        for i in range(len(c)) if full else self.near[k]:
            z = linprog(-l, A_eq=self.A, b_eq=-c[i], bounds=(0, None))
            if z.status == 0:
                v.append((-float(z.fun), i))
                if best[0] is None or -z.fun > best[0]:
                    best = (-float(z.fun), z.x)
        if full:
            self.near[k] = [i for _, i in sorted(v)[-4:]]
        return best

    def at(self, X):
        l, out = C0 + .5 * np.log(X), []
        self.calls += 1
        for s in super().at(X):
            m, n = (s[3], s[4]) if s[3] is not None else self.charge(s[:3], l)
            out.append((*s[:3], None if m is None else m - C0, n))
        return out


class Couplings:
    """Exponents of all monomials of each dangerous coupling."""

    def __init__(self, S, on, top_):
        self.on, at = on, {f: n for n, f in enumerate(on)}
        T, f = Terms(Fields(S.M, S.odd), on, top_), S.f
        q, l, u, d, e, D, Db = f("Q+", 1), f("L-", 1), f("u", 1), f("d", 1), f("e", 1), f("d", 0), f("~d", 0)
        assert len(D) == len(Db) == 1
        two = itertools.combinations_with_replacement
        F = {"QQ~d": [(*t, *Db) for t in two(q, 2)], "QLd": [(*t, *D) for t in itertools.product(q, l)], "ue~d": [(*t, *Db) for t in itertools.product(u, e)], "udd": [(*t, *D) for t in itertools.product(u, d)],
             "QQQL": [(*t, k) for t in two(q, 3) if len(set(t)) > 1 for k in l], "uude": [(*t, i, j) for t in itertools.combinations(u, 2) for i in d for j in e]}
        self.N, self.who = {}, {}
        for k, v in F.items():
            rows = {}
            for t in v:
                for ms in T.coupled(t, 0, True).values():
                    for m in ms:
                        c = [0] * len(on)
                        for i in m:
                            c[at[i]] += 1
                        rows.setdefault(tuple(c), t)
            self.N[k], self.who[k] = np.array(list(rows), float).reshape(-1, len(on)), list(rows.values())

        self.ab = []                                                    # a = Q163 u129 H_u, b = Q164 u130 H_u over the cubic coupling: all terms added with coefficient 1
        for F in ((163, 129, S.light - 1), (164, 130, S.light - 1)):
            m = [t for v in T.coupled(F).values() for t in v]
            self.ab.append(np.array([[t.count(f) for f in on] for t in m], float).reshape(-1, len(on)))

    def at(self, X):
        l = C0 + .5 * np.log(X)
        return {k: float((N @ l).max()) if len(N) else -60. for k, N in self.N.items()} | {"ln a b": self.log_ab(l)[0]}

    def log_ab(self, l):
        """(ln(a b), its derivative by ln X)."""
        v, g = 0., np.zeros(len(l))
        for N in self.ab:
            e = np.exp(N @ l)
            if not len(e) or e.sum() < 1e-20:
                return -60., g
            v, g = v + np.log(e.sum()), g + .5 * (e @ N) / e.sum()
        return float(v), g


def deven(sp):
    return next(s for s in sp if s[:3] == ("(3,1)", -2., False))


def proton(c, sp, ms):
    """Violations (logs, 0: fine) of floor, exchange QQQL, exchange uude, direct."""
    b, m = np.log(bounds(ms)), deven(sp)[3]
    m = -30. if m is None else m
    return [max(0., t) for t in (np.log(FLOOR) - m, c["QQ~d"] + c["QLd"] - m - b[0], c["ue~d"] + c["udd"] - m - b[0], max(c["QQQL"], c["uude"]) - b[1], abs(c["ln a b"]) if CHARM else 0.)]


def step(M, C, on, X, sp, c0, kY, ms, x, free, top_, rad, weight):
    """guarded_build_sizes.step with the proton rows; variables: relative changes (n), masses (K), error, a_k (largest coupling of each kind, 6), 4 slacks."""
    n, K, B = len(on), len(sp), flat(M, on)
    N = n + K + 1 + 6 + 5
    t, M0, l = np.log(top(x)), np.log(1.94e17 * 4 * np.pi / x), C0 + .5 * np.log(X)
    U = np.array([np.array(shifts(f"{s[0]} {s[1]:g}")) * 2 for s in sp])
    cap, A, h = (t - np.log(ms)) / 2 / np.pi, [], []
    r = bare(x, ms) - x * np.array([kY, 1, 1])

    def row(rhs, d=None, **k):
        v = np.zeros(N)
        if d is not None:
            v[:n] = d
        for i, z in k.items():
            v[int(i[1:])] = z
        A.append(v)
        h.append(rhs)
    for sg in (1, -1):
        for a in range(3):
            v = np.zeros(N)
            v[n:n + K], v[n + K] = sg * U[:, a], -1
            A.append(v)
            h.append(sg * r[a])
    hi = np.full(K, cap)
    for k, s in enumerate(sp):
        m = M0 + (s[3] if s[3] is not None else (top_ + 1) * C0)
        g = .5 * s[4] / 2 / np.pi if s[4] is not None else np.zeros(n)
        row(-min((t - m - np.log(free)) / 2 / np.pi, cap), -g, **{f"v{n + k}": -1})
        if s[3] is not None:
            u = (t - m + np.log(free)) / 2 / np.pi
            if u <= 0:
                hi[k] = 0
            else:
                row(u, g, **{f"v{n + k}": 1})
    a0, s0, b, d = n + K + 1, n + K + 7, np.log(bounds(ms)), deven(sp)
    for j, k in enumerate(KEYS):
        e = C.N[k] @ l if len(C.N[k]) else np.zeros(0)
        for i in np.flatnonzero(e > max(c0[k] - 12, -40)):
            row(-e[i], .5 * C.N[k][i], **{f"v{a0 + j}": -1})
    m, g = (d[3], .5 * d[4]) if d[3] is not None else (-30., np.zeros(n))
    row(m - np.log(FLOOR), -g, **{f"v{s0}": -1})
    row(m + b[0], -g, **{f"v{a0}": 1, f"v{a0 + 1}": 1, f"v{s0 + 1}": -1})
    row(m + b[0], -g, **{f"v{a0 + 2}": 1, f"v{a0 + 3}": 1, f"v{s0 + 2}": -1})
    row(b[1], None, **{f"v{a0 + 4}": 1, f"v{s0 + 3}": -1})
    row(b[1], None, **{f"v{a0 + 5}": 1, f"v{s0 + 3}": -1})
    if CHARM:                                                           # a b = 1: the second heavy up quark becomes light
        v, g = C.log_ab(l)
        row(v, -g, **{f"v{s0 + 4}": -1})
        row(-v, g, **{f"v{s0 + 4}": -1})
    P = M.P[on]
    z = linprog(np.r_[np.zeros(n + K), 1, np.zeros(6), np.full(5, weight)], A_ub=np.array(A), b_ub=h, A_eq=np.c_[B @ (P.T * X), np.zeros((len(B), N - n))], b_eq=-B @ (P.T @ X + M.P.sum(0) / 12),
                bounds=[*[(max(-rad, w / q - 1), min(rad, 6 / q - 1)) for q, w in zip(X, low(on), strict=True)], *[(0, q) for q in hi], (0, None), *[(None, None)] * 6, *[(0, None)] * 5])
    return (float(z.fun), X * (1 + z.x[:n])) if z.status == 0 else (9e9, X)


def ascend(M, on, K, C, kY, ms, free, steps=200, weight=.5, X=None):
    X = np.clip(np.array([recentre(M, on)[f] for f in on]) if X is None else X, low(on), 6)

    def value(X, x0=None):
        sp, c = K.at(X), C.at(X)
        e, x, _ = error(sp, kY, ms, free, K.top, x0)
        v = proton(c, sp, ms)
        return e + weight * sum(v), e, x, X, sp, c, v
    best, rad = value(X), .6
    for _ in range(steps):
        if best[0] < 1e-3 or rad < .02:
            break
        t = [(*step(M, C, on, best[3], best[4], best[5], kY, ms, y, free, K.top, rad, weight), y) for y in (best[2] - 1, best[2], best[2] + 1)]
        ok = False
        for _, Y, y in sorted(t, key=lambda q: q[0]):
            o = value(np.clip(Y, low(on), 6), y)
            if o[0] < best[0] - 1e-4:
                best, ok = o, True
                break
        rad = min(.9, rad * 1.3) if ok else rad / 2
    return best


def record(S, on, best, ms, top_):
    e, x, X, sp, c, v = best[1:]
    m = deven(sp)
    big_ = X > 1e-6
    return {"on": len(on), "values above 1e-6, free scales": [int(big_.sum()), int(big_.sum()) - int(np.linalg.matrix_rank(S.M.P[np.array(on)[big_]], tol=1e-6))], "log10 m_S": round(float(np.log10(ms)), 2), "gaugino, higgsino": [GAUGINO, HIGGSINO], "floor of M_d": FLOOR, "error (free 1, 3, 10)": [[round(t, 3) for t in min(error(sp, S.kY, ms, f, top_)[:2], error(sp, S.kY, ms, f, top_, x)[:2])] for f in (1., 3., 10.)],
            "violations, factors (M_d floor, exchange QQQL, exchange uude, direct)": [float(f"{np.exp(t):.3g}") for t in v], "largest couplings": {k: float(f"{np.exp(t):.2g}") for k, t in c.items() if k in KEYS}, "a b": float(f"{np.exp(c['ln a b']):.3g}"),
            "M_d even": float(f"{np.exp(m[3]):.2g}") if m[3] is not None else None, "X": {int(f): float(f"{q:.4g}") for f, q in zip(on, X, strict=True)},
            "masses": {f"{nm} {y:g} {'odd' if q else 'even'}": [float(f"{np.exp(t[3]):.1e}") if t[3] is not None else None for t in sp if t[:3] == (nm, y, q)] for nm, y, q in dict.fromkeys(t[:3] for t in sp)}}


if __name__ == "__main__":
    a, t0, res = sys.argv, time.time(), []
    S = String(a[2])
    ms, free, off = 10**float(a[3]), float(a[4]), [] if len(a) < 7 or a[6] == "-" else [int(i) for i in a[6].split(",")]
    need = [] if len(a) < 8 or a[7] == "-" else [[int(i) for i in q.split(",")] for q in a[7].split(";")]
    top_, seen = int(a[8]) if len(a) > 8 else 5, set()
    print("bounds", bounds(ms), "forced off", off, "at least one of", need, flush=True)
    for seed in range(int(a[5])):
        c = -np.ones(len(S.s.on)) if not seed else -np.random.default_rng(seed).uniform(0, 1, len(S.s.on))
        on, why = S.s.solve(off=S.kill + off, limit=30, cost=c, need=need)
        if on is None or tuple(on) in seen:
            print(seed, "no new set", why, flush=True)
            continue
        seen.add(tuple(on))
        K, C = Bound(S, on, top_), Couplings(S, on, top_)
        b = ascend(S.M, on, K, C, S.kY, ms, free)
        o = {"seed": seed, "aim free": free, "off": off, "U(1) left": S.full - S.rank(on), "top share": K.share(b[3])[0]} | record(S, on, b, ms, top_)
        res.append(o)
        print(seed, "on", o["on"], "U(1)", o["U(1) left"], "share", round(o["top share"], 3), o["error (free 1, 3, 10)"], "viol", o["violations, factors (M_d floor, exchange QQQL, exchange uude, direct)"], "M_d", o["M_d even"], o["largest couplings"], {k: v for k, v in o["masses"].items() if not k.startswith("(1,1) 3")}, round(time.time() - t0), flush=True)
        json.dump(res, open(a[1], "w"), separators=(",", ":"))
