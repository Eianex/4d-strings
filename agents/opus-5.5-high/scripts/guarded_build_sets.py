# ruff: noqa: E501, E741
r"""Actual sets of values: masses of every extra pair by the order of its term, and the forces with those masses  (task guarded-build, step 3)

The question of m33_sets.py / m33_masses.py for any string of guarded_build_lists.py and the parities that guarded_build_window.py passes.
Set: D = 0, no cubic F term alone, no U(1) left, the values that would make the top doublet heavy off; costs drawn with fixed seeds, the last set with as many values on as possible.  Sizes recentred (largest least X with D = 0, X <= 6).
Size of a term: g x product of 0.317 g sqrt(X_i) x 1.94e17 g GeV (m33_masses.py), largest term of each entry, up to TOP values; masses: differences of the best k-assignments.  Pairs without a term up to TOP values: free below 0.2^(TOP + 1).
Forces: one loop, no thresholds; every mass may move by a factor 10 (and 3) up or down; one light Higgs pair.  Necessary: the F terms are not solved.
Run: python FILE OUT.json WINDOW.json ROW [seeds] [largest number of values in a term]
"""
import json
import sys
import time

import numpy as np
from asym_planes2_forces import shifts
from b_plus_l_search import left, load
from guarded_build_window import Case, mirror
from m32_forces import bare, top
from m33_masses import masses
from m33_orders import Terms
from scipy.optimize import linprog
from sixth_susy_engine import cubics
from sixth_susy_parity import Even, parities, species

G0, MSS = (4 * np.pi / 24)**.5, (1e9, 1e10, 10**10.5, 1e11, 5e11)


class Fields:
    """What m33_orders.Terms needs of its Setting, in the numbering of the stored engine."""

    def __init__(self, M, odd):
        self.M, self.odd, self.w = M, odd, M.P.shape[1]
        S = np.vstack([M.c, M.w])
        f = lambda v: np.round(72 * np.asarray(v)).astype(int)           # noqa: E731
        self.X = np.c_[f(M.P), f(np.c_[M.k, M.h])]
        self.Xs = np.c_[f(M.P @ (np.eye(self.w) - np.linalg.pinv(S) @ S)), f(np.c_[M.k, M.h])]


def recentre(M, on):
    P, A, n = M.P[on], M.P.sum(0), len(on)
    w = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
    B = w[2][w[1] > 1e-6]
    r = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[(P @ B.T).T, np.zeros(len(B))], b_eq=-B @ A / 12, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, 6)] * n + [(0, None)])
    return dict(zip(on, map(float, r.x[:n]), strict=True)) if r.status == 0 else None


def kinds(M, odd):
    """(name, 6Y, parity, rows, columns) of every kind of pair; the massless (1,2)_0 counted once."""
    P = M.P
    todo = [(nm, float(y), I, mirror(M, nm, y, J)) for nm, y, I, J in species(M)]
    D = np.flatnonzero((np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.abs(P @ M.w[0]) > .5))
    if len(D):
        todo.append(("(1,2)", 0., D[np.round(P[D] @ M.w[0]) == 1], D[np.round(P[D] @ M.w[0]) == -1]))
    for nm, y, I, J in todo:
        for q in (True, False):
            A, B = [int(i) for i in I if odd[i] == q], [int(j) for j in J if odd[j] == q]
            if A and B:
                yield nm, y, q, A, B


def spectrum(M, odd, X, light, top_):
    """[(name, 6Y, parity, masses in units of 1.94e17 g^2 GeV)], mass of the lightest Higgs pair, share of the top doublet in it."""
    S = Fields(M, odd)
    T, size = Terms(S, sorted(X), top_), {f: .317 * G0 * X[f]**.5 for f in X}

    def cost(a, b):
        v = [np.prod([size[f] for f in m]) for ms in T.coupled((a, b)).values() for m in ms]
        return float(-np.log(max(v))) if v else 500.
    out, mu, mix = [], None, None
    for nm, y, q, A, B in kinds(M, odd):
        c = np.array([[cost(a, b) for b in B] for a in A])
        m = [float(np.exp(-x)) if x < 100 else None for x in masses(c)]
        if (nm, y, q) == ("(1,2)", 3., False):
            k = min(len(A), len(B))
            mu, m = m[-1], m[:-1] if k == len(m) else m
            i = A.index(light)
            r = np.delete(np.minimum(c, 200.), i, 0)
            from scipy.optimize import linear_sum_assignment as L
            f = min(r_[L(r_)].sum() for j in range(len(B)) for r_ in [np.delete(r, j, 1)]) if k > 1 else 0.
            e = min(r_[L(r_)].sum() for a in range(len(A)) for j in range(len(B)) for r_ in [np.delete(np.delete(np.minimum(c, 200.), a, 0), j, 1)]) if k > 1 else 0.
            mix = float(np.exp(-(f - e)))                               # 1: the light doublet is the top one; small: another one is lighter
        if (nm, y) == ("(1,2)", 0.):
            m = m[::2]
        out.append((nm, y, bool(q), m))
    return out, mu, mix, T


def miss(sp, kY, ms, free=10., top_=6, err_only=True):
    best = (9e9, 0)
    for x in np.arange(2, 40, .5):
        g2, t = 4 * np.pi / x, top(x)
        G, b = [], []
        for nm, y, _, m in sp:
            u = np.array(shifts(f"{nm} {y:g}")) * 2
            f = lambda z: max(0., np.log(t / min(max(z, ms), t)) / 2 / np.pi)   # noqa: E731, B023
            for z in m:
                M0 = 1.94e17 * g2 * (z or .2**(top_ + 1))
                G.append(u)
                b.append((f(M0 * free), f(M0 / free) if z else f(ms)))
        G, r = np.array(G), bare(x, ms) - x * np.array([kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(b)), 1], A_ub=np.c_[np.vstack([G.T, -G.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
        best = min(best, (round(float(z.fun), 2), float(x)))
    return best


def sets(r, p, seeds=6, top_=6):
    M = load(r)
    _, F, _ = parities(M)
    odd = (F @ np.array(p["z"]) % 2).astype(bool)
    v = Even(M, odd, []).prepare()
    s = Case(r, M, odd, v, {tuple(sorted(int(i) for i in t)) for t in cubics(M.ch)})
    seen = set()
    for seed in range(seeds):
        c = np.random.default_rng(seed).uniform(-.5, 1., len(s.on)) if seed < seeds - 1 else -np.ones(len(s.on))
        on, why = s.solve(off=p["off for the top"], limit=40, cost=c)
        if on is None or tuple(on) in seen:
            continue
        seen.add(tuple(on))
        w = Even(M, odd, [])
        rank = np.linalg.matrix_rank(np.vstack([M.P[on], M.c, M.w, M.Y[None]]), tol=1e-6)
        full = np.linalg.matrix_rank(np.vstack([M.P[s.on], M.c, M.w, M.Y[None]]), tol=1e-6)
        X = recentre(M, on)
        if X is None:
            continue
        n = min(top_, 4) if len(on) > 45 else top_
        sp, mu, mix, T = spectrum(M, odd, X, p["light H_u"], n)
        e = {f"{m:.1e}": [miss(sp, r["kY"], m, f, n) for f in (10., 3.)] for m in MSS}
        yield {"seed": seed, "on": len(on), "U(1) left": int(full - rank), "top_": n, "X": {int(k): round(x, 2) for k, x in X.items()}, "least and largest X": [round(min(X.values()), 3), round(max(X.values()), 2)], "mu": mu, "top share": mix, "masses": sp, "miss (free 10, 3)": e}, (M, odd, T, X, w)
    assert left(v) == 0


if __name__ == "__main__":
    W, i, t0, res = json.load(open(sys.argv[2])), int(sys.argv[3]), time.time(), []
    r = next(o for o in W if o["row"] == i)
    a = [int(x) for x in sys.argv[4:]]
    for j, p in enumerate(r["passes"]):
        for o, _ in sets(r, p, *a):
            res.append({"pass": j} | o)
            print("parity", j, "seed", o["seed"], "on", o["on"], "U(1)", o["U(1) left"], "X", o["least and largest X"], "mu", o["mu"], "share", o["top share"], {k: v for k, v in o["miss (free 10, 3)"].items()}, round(time.time() - t0), flush=True)
            for nm, y, q, m in o["masses"]:
                print("    ", nm, y, "odd" if q else "even", [f"{z:.0e}" if z else None for z in m][:20], flush=True)
            json.dump(res, open(sys.argv[1], "w"), separators=(",", ":"))
