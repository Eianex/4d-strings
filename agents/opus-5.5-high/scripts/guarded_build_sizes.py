# ruff: noqa: E501, E741
r"""Best sizes of the values for the forces: masses by the largest term, D = 0 kept, sizes chosen by a chain of linear programmes  (task guarded-build, step 3)

For each parity of guarded_build_window.py: large sets of values (D = 0, no cubic F term alone, no U(1) left, top kept); then the sizes X are moved to lower the error of the forces at the asked m_S:
log masses are linear in log X, D = 0 is linear in X: a chain of linear programmes with a bounded relative step lowers the error directly; the largest terms are chosen again at every step.
Sizes and forces as in guarded_build_sets.py; X between 1e-8 and 6 (small ones are chosen hierarchies).  Result: the least error found, not a proof of the least one.  F = 0 is not solved.
Run: python FILE OUT.json WINDOW.json ROW [log10 m_S] [sets per parity] [largest number of values in a term] [passes i,j | - DENSE.json LIMIT]
"""
import json
import sys
import time

import numpy as np
from asym_planes2_forces import shifts
from b_plus_l_search import load
from guarded_build_sets import G0, Fields, kinds, recentre
from guarded_build_window import Case
from m32_forces import bare, top
from m33_orders import Terms
from scipy.optimize import linear_sum_assignment, linprog
from sixth_susy_engine import cubics
from sixth_susy_parity import Even, parities

C0, LO = np.log(.317 * G0), 1e-8
UNIT = 1.94e17                                                       # GeV / g^2.  It gives the first value of a mass term one factor 0.317 g too many: see first_value.py (R10641)


class Masses:
    """Exponents of every allowed mass term, by kind of pair."""

    def __init__(self, M, odd, on, light, top_):
        self.on, self.top = on, top_
        at = {f: n for n, f in enumerate(on)}
        T = Terms(Fields(M, odd), on, top_)
        self.k = []
        for nm, y, q, A, B in kinds(M, odd):
            if (nm, y, q) == ("(1,2)", 3., False):
                self.full, self.row = self.terms(T, at, A, B), A.index(light)
                A = [a for a in A if a != light]
                if not A:
                    continue
            E = self.terms(T, at, A, B)[2]
            self.k.append((nm, y, q, len(A), len(B), E))

    @staticmethod
    def terms(T, at, A, B):
        E = {}
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                ms = [m for v in T.coupled((a, b)).values() for m in v]
                if ms:
                    N = np.zeros((len(ms), len(at)))
                    for r, m in enumerate(ms):
                        for f in m:
                            N[r, at[f]] += 1
                    E[i, j] = np.unique(N, axis=0)
        return len(A), len(B), E

    def share(self, X):
        """Size of the top doublet inside the light H_u (1: all of it), from the largest products with one row and one column left out; and log of the largest mass term of the top doublet itself."""
        a, b, E = self.full
        l, C = C0 + .5 * np.log(X), np.full((a, b), -60.)
        for ij, N in E.items():
            C[ij] = (N @ l).max()

        def rest(i):
            return max((lambda R: R[linear_sum_assignment(-R)].sum())(np.delete(np.delete(C, i, 0), j, 1)) for j in range(b)) if min(a, b) > 1 else 0.
        v = [rest(i) for i in range(a)]
        return float(np.exp(v[self.row] - max(v))), float(C[self.row].max())

    def at(self, X):
        """[(kind, log mass in units of 1.94e17 g^2 GeV, exponents)]: the best assignment, one entry a pair; no term: None."""
        l, out = C0 + .5 * np.log(X), []
        for nm, y, q, a, b, E in self.k:
            C, W = np.full((a, b), -200.), {}
            for ij, N in E.items():
                v = N @ l
                n = int(v.argmax())
                C[ij], W[ij] = v[n], N[n]
            i, j = linear_sum_assignment(-C)
            o = sorted(((nm, y, q, C[p] if p in W else None, W.get(p)) for p in zip(i, j, strict=True)), key=lambda t: -999 if t[3] is None else -t[3])
            out += o[::2] if y == 0 else o
        return out


def error(sp, kY, ms, free=1., top_=5, x0=None):
    """(error, 1/alpha, weight of every mass)."""
    best = (9e9, 0, None)
    U = np.array([np.array(shifts(f"{s[0]} {s[1]:g}")) * 2 for s in sp])
    for x in np.arange(3, 36, 1.) if x0 is None else np.arange(x0 - 2, x0 + 2.1, .5):
        t, M0 = top(x), UNIT * 4 * np.pi / x
        m = np.array([M0 * (np.exp(s[3]) if s[3] is not None else np.exp((top_ + 1) * C0)) for s in sp])
        f = lambda z: np.maximum(0., np.log(t / np.clip(z, ms, t)) / 2 / np.pi)   # noqa: E731, B023
        lo, hi = f(m * free), f(np.array([z if q[3] is not None else ms for z, q in zip(m / free, sp, strict=True)]))   # no term up to top_: free below
        r = bare(x, ms) - x * np.array([kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(m)), 1], A_ub=np.c_[np.vstack([U.T, -U.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi, strict=True), (0, None)])
        if z.fun < best[0]:
            best = (float(z.fun), float(x), z.lower.marginals[:-1] + z.upper.marginals[:-1])
    return best


def step(M, on, X, sp, kY, ms, x, free, top_, rad):
    """One linear programme: sizes X (1 + d), |d| <= rad, D = 0 kept, log masses linear in d; the masses then anywhere within the factor free.  Returns (predicted error, new X)."""
    n, K, B = len(on), len(sp), flat(M, on)
    t, M0 = np.log(top(x)), np.log(UNIT * 4 * np.pi / x)
    U = np.array([np.array(shifts(f"{s[0]} {s[1]:g}")) * 2 for s in sp])
    cap, A, h = (t - np.log(ms)) / 2 / np.pi, [], []
    r = bare(x, ms) - x * np.array([kY, 1, 1])
    for sg in (1, -1):
        for a in range(3):
            A.append(np.r_[np.zeros(n), sg * U[:, a], -1])
            h.append(sg * r[a])
    hi = np.full(K, cap)
    for k, s in enumerate(sp):
        m = M0 + (s[3] if s[3] is not None else (top_ + 1) * C0)
        g = .5 * s[4] / 2 / np.pi if s[4] is not None else np.zeros(n)   # d log m / 2 pi per relative change of X
        e = np.zeros(K + 1)
        e[k] = 1
        A.append(np.r_[-g, -e])                                        # v >= (t - m - log free) / 2 pi - g.d
        h.append(-min((t - m - np.log(free)) / 2 / np.pi, cap))
        if s[3] is not None:
            u = (t - m + np.log(free)) / 2 / np.pi
            if u <= 0:
                hi[k] = 0
            else:
                A.append(np.r_[g, e])
                h.append(u)
    z = linprog(np.r_[np.full(n, 0.), np.zeros(K), 1], A_ub=np.array(A), b_ub=h, A_eq=np.c_[B @ (M.P[on].T * X), np.zeros((len(B), K + 1))], b_eq=-B @ (M.P[on].T @ X + M.P.sum(0) / 12), bounds=[*[(max(-rad, LO / q - 1), min(rad, 6 / q - 1)) for q in X], *[(0, q) for q in hi], (0, None)])
    return (float(z.fun), X * (1 + z.x[:n])) if z.status == 0 else (9e9, X)


def flat(M, on):
    w = np.linalg.svd(np.vstack([M.P[on], M.P.sum(0)]), full_matrices=False)
    return w[2][w[1] > 1e-6]


def ascend(M, on, K, kY, ms, steps=60, free=3.):
    X = np.clip(np.array([recentre(M, on)[f] for f in on]), LO, 6)
    sp = K.at(X)
    e, x, _ = error(sp, kY, ms, free, K.top)
    best, rad = (e, x, X, sp), .6
    for _ in range(steps):
        if best[0] < 1e-3 or rad < .02:
            break
        c = [(*step(M, on, best[2], best[3], kY, ms, y, free, K.top, rad), y) for y in (best[1] - 1, best[1], best[1] + 1)]
        ok = False
        for _, Y, y in sorted(c, key=lambda q: q[0]):
            Y = np.clip(Y, LO, 6)
            sp = K.at(Y)
            e, x, _ = error(sp, kY, ms, free, K.top, y)
            if e < best[0] - 1e-4:
                best, ok = (e, x, Y, sp), True
                break
        rad = min(.9, rad * 1.3) if ok else rad / 2
    return best


def study(r, p, lms, number=3, top_=5, seed0=0):
    M = load(r)
    _, F, _ = parities(M)
    odd = (F @ np.array(p["z"]) % 2).astype(bool)
    v = Even(M, odd, []).prepare()
    s = Case(r, M, odd, v, {tuple(sorted(int(i) for i in t)) for t in cubics(M.ch)})
    full = np.linalg.matrix_rank(np.vstack([M.P[s.on], M.c, M.w, M.Y[None]]), tol=1e-6)
    seen, ms = set(), 10**lms
    for seed in range(seed0, seed0 + number):
        c = -np.ones(len(s.on)) if not seed else -np.random.default_rng(seed).uniform(.0, 1., len(s.on))
        on, _ = s.solve(off=p["off for the top"], limit=30, cost=c)
        if on is None or tuple(on) in seen or np.linalg.matrix_rank(np.vstack([M.P[on], M.c, M.w, M.Y[None]]), tol=1e-6) < full or recentre(M, on) is None:
            continue
        seen.add(tuple(on))
        K = Masses(M, odd, on, p["light H_u"], top_)
        b = ascend(M, on, K, r["kY"], ms)
        yield {"seed": seed, "on": len(on), "top share, largest term of the top doublet": [float(f"{t:.2g}") for t in K.share(b[2])], "log10 m_S": lms, "error (free 1, 3, 10)": [[round(t, 3) for t in error(b[3], r["kY"], ms, f, top_)[:2]] for f in (1., 3., 10.)],
               "X": {int(f): round(float(x), 3) for f, x in zip(on, b[2], strict=True)}, "masses, unit 1.94e17 g^2": {f"{nm} {y:g} {'odd' if q else 'even'}": [float(f"{np.exp(t[3]):.1e}") if t[3] is not None else None for t in b[3] if t[:3] == (nm, y, q)] for nm, y, q in {t[:3] for t in b[3]}}}


if __name__ == "__main__":
    a, t0, res = sys.argv, time.time(), []
    r = next(o for o in json.load(open(a[2])) if o["row"] == int(a[3]))
    lms, number, top_ = float(a[4]) if len(a) > 4 else 9., int(a[5]) if len(a) > 5 else 3, int(a[6]) if len(a) > 6 else 5
    todo = range(len(r["passes"])) if len(a) < 8 else map(int, a[7].split(","))
    if len(a) > 8:                                                     # DENSE.json LIMIT: only the parities whose large sets pass guarded_build_dense.py up to that log10 m_S
        good = {o["pass"] for o in json.load(open(a[8])) if (o["largest log10 m_S"] or 0) >= float(a[9])}
        todo = sorted(good)
        print(r["row"], "parities to try", todo, flush=True)
    for j in todo:
        p = r["passes"][j]
        for o in study(r, p, lms, number, top_):
            res.append({"row": r["row"], "V": r["V"], "pass": j, "z": p["z"], "light H_u": p["light H_u"]} | o)
            print(r["row"], j, o["seed"], "on", o["on"], "share", o["top share, largest term of the top doublet"], o["error (free 1, 3, 10)"], {k: [f"{z:.0e}" if z else None for z in v] for k, v in sorted(o["masses, unit 1.94e17 g^2"].items())}, round(time.time() - t0), flush=True)
            json.dump(res, open(a[1], "w"), separators=(",", ":"))
