# ruff: noqa: E501, E741
r"""D = 0, class test and D = 0 with the exact symmetry for one model given by its spectrum (task order6).

judge(w, info, S, j, classes): classes = list of half turn classes to try (W has class 2).  Returns a dict:
 'group' larger group left by all the neutral states ('fi' False if the anomalous term is not reached), 'top' cubic top allowed by charges and sectors,
 'cls' number of gauge elements (mod 4) that pass the class test per half turn, 'last' where the others stop,
 'exact' for the passing ones: every pattern of class 0 singlets, with (fi reached, rank left, extra charged roots).
"""

from collections import Counter

import numpy as np
import order6_class as cl
from order6_full import embed, flat, gauge_roots, hyper, table
from scipy.optimize import linprog

A1, A2, B, _ = embed()
T = np.array([np.r_[x, np.zeros(8)] for x in (A1, A2, B)])
rank = np.linalg.matrix_rank


def extra(roots, Y):
    """Unbroken roots that join colour or weak to something else, or carry hypercharge."""
    return [r for r in roots if rank(np.r_[T[:2], [r]]) > 2 and rank(np.r_[T[2:], [r]]) > 1 and (np.abs(T @ r).max() > .1 or abs(r @ Y) > .01)]


def support(p, t):
    """Largest set of states with D = 0 (t: anomalous direction or None): sum n_i p_i + c t = 0, n, c >= 0."""
    M = p.T if t is None else np.c_[p.T, t]
    k = M.shape[1]
    r = linprog(np.r_[np.zeros(k), -np.ones(k)], A_eq=np.c_[M, 0 * M], b_eq=np.zeros(len(M)), A_ub=np.c_[-np.eye(k), np.eye(k)], b_ub=np.zeros(k), bounds=[(0, 1000)] * k + [(0, 1)] * k, method="highs")
    on = r.x[k:] > .5
    return on[:len(p)], t is None or bool(on[-1])


def exact_vacua(sol, w, info, S, Y, cap=100_000):
    G, Ks = sol["G"], sol["Ks"]
    while G.shape[1] < Ks.shape[1]:
        if 4 * len(G) > cap:
            return "too many"
        G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
    v = np.array([s[0] for s in sol["sing"]]) / 12
    k = np.array([s[1] for s in sol["sing"]])
    pat = np.unique((k + G @ Ks.T) % 4 == 0, axis=0)
    t = (w * (info[:, 2] * info[:, 6])[:, None]).sum(0) / 6
    t = t if np.abs(t).max() > 1e-6 else None
    R = gauge_roots(S)
    out = Counter()
    for on in pat:
        if not on.any():
            out["none"] += 1
            continue
        u = np.unique(np.rint(12 * v[on]), axis=0) / 12
        s, fi = support(u, t)
        un = R[(np.abs(R @ u[s].T) < 1e-6).all(1)] if s.any() else R
        out[fi, 16 - (int(rank(u[s])) if s.any() else 0), len(extra(un, Y))] += 1
    return out


def top_allowed(w, info, j, selection):
    """Q u Hu with total charge zero in three sectors allowed by selection(sector rows)."""
    Y = np.r_[hyper(j), np.zeros(8)]
    from order6_full import netto
    s = 1 if netto(table(w, info, hyper(j)))[1, 0, 1, 1] > 0 else -1
    d = np.rint(w @ T.T / 6).astype(int)
    y = np.rint(w @ Y).astype(int) * s
    left = info[:, 2] > 0
    if s < 0:
        d = np.c_[d[:, 1], d[:, 0], d[:, 2]]
    q = np.nonzero(left & (d == [1, 0, 1]).all(1) & (y == 1))[0]
    u = np.nonzero(left & (y == -4) & (np.abs(d[:, 2]) == 0) & (d[:, :2].any(1)))[0]
    h = np.nonzero(left & (y == 3) & (np.abs(d[:, 2]) == 1) & (d[:, :2] == 0).all(1))[0]
    hw = {}
    for i in h:
        hw.setdefault(tuple(np.rint(2 * w[i]).astype(int)), []).append(i)
    found = Counter()
    for i in q:
        for k in u:
            for m in hw.get(tuple(np.rint(-2 * (w[i] + w[k])).astype(int)), []):
                if selection(info[[i, k, m]]):
                    found[tuple(sorted(info[[i, k, m], 0].tolist()))] += 1
    return found


def judge(w, info, S, j, classes, selection):
    Y = np.r_[hyper(j), np.zeros(8)]
    _, fi, un, rk = flat(w, info, S, hyper(j))
    r = {"fi": bool(fi), "extra": len(extra(un, Y)), "rank": int(rk), "top": dict(top_allowed(w, info, j, selection)), "cls": [], "last": [], "exact": []}
    for c in classes:
        rows, sing, base = cl.prepare(w, info, c, S, j)
        try:
            sol, st = cl.solve(rows, sing, base)
        except RuntimeError as e:
            r["cls"].append(-1)
            r["last"].append(str(e)[:60])
            continue
        n = len(sol["G"]) if sol else 0
        r["cls"].append(n)
        r["last"].append(st[-1][0] if st else None)
        if n:
            r["exact"].append(exact_vacua(sol, w, info, S, Y))
    return r
