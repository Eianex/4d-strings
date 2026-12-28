# ruff: noqa: E501, E741
r"""Pointed vacua, products of ANY degree (task relations-9): exact necessary condition, one integer programme per character.

Fields S on in the limit without neutral products: charge y with y.c >= 1 on S (Gordan), and D = 0: -T in the cone of S.
Each heavy pair, class by class, needs a product of S: its charge h_ij in the cone of S (real multipliers u >= 0; a semigroup is inside its cone, so "none" is a statement for every degree).
The y of one S also bounds u:  sum_k u_k (y.c_k) = y.h.   F equations are not asked here: "none" holds with or without them.
"""

import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix


def cone(q, blocks=None, seconds=60, U=40.0, extra=None, pointed=True):
    """(status, S).  BLOCKS: list of places in q.blocks (all by default); U: largest multiplier."""
    n, r = q.C.shape
    bl = [q.blocks[b] for b in (range(len(q.blocks)) if blocks is None else blocks)]
    L, H, I, R, C, V, lo, hi = [], [], [], [], [], [], [], []

    def var(a, b, i):
        L.append(a)
        H.append(b)
        I.append(i)
        return len(L) - 1

    def add(d, a, b):
        for k, v in d.items():
            if v:
                R.append(len(lo))
                C.append(k)
                V.append(float(v))
        lo.append(a)
        hi.append(b)
    s = [var(0, 1, 1) for _ in range(n)]
    if pointed:
        y = [var(-20, 20, 0) for _ in range(r)]
        for k in range(n):
            big = 1 + 20 * np.abs(q.C[k]).sum()
            big = min(big, 80.0)
            add({y[i]: q.C[k, i] for i in range(r)} | {s[k]: -big}, 1 - big, np.inf)
    x = [var(0, 40, 0) for _ in range(n)]
    for k in range(n):
        add({x[k]: 1, s[k]: -40.0}, -np.inf, 0)
    for i in range(r):
        add({x[k]: q.C[k, i] for k in range(n)}, -q.T[i] / 12, -q.T[i] / 12)
    for _, _, A, B, need in bl:
        a = {}
        for i in A:
            for j in B:
                h = -q.f[i] - q.f[j]
                a[i, j] = var(0, 1, 1)
                u = [var(0, U, 0) for _ in range(n)]
                for k in range(n):
                    add({u[k]: 1, s[k]: -U}, -np.inf, 0)
                    add({u[k]: 1, a[i, j]: -U}, -np.inf, 0)
                for z in range(r):
                    add({u[k]: q.C[k, z] for k in range(n)} | {a[i, j]: -h[z]}, 0, 0)
        for i in A:
            add({a[i, j]: 1 for j in B}, -np.inf, 1)
        for j in B:
            add({a[i, j]: 1 for i in A}, -np.inf, 1)
        add(dict.fromkeys(a.values(), 1), need, np.inf)
    c = np.zeros(len(L))
    c[: n] = 1e-3
    z = milp(c, constraints=LinearConstraint(csr_matrix((V, (R, C)), shape=(len(lo), len(L))), lo, hi), integrality=np.array(I), bounds=Bounds(L, H), options={"time_limit": seconds, "mip_rel_gap": 0.99})
    if z.x is None:
        return ("none" if z.status == 2 else "undecided"), None
    return "found", [k for k in range(n) if z.x[k] > 0.5]





def cheap(C, h, w):
    """(cost, multipliers) of the cheapest way to write h with the fields C, u >= 0; None if h is outside the whole cone."""
    from scipy.optimize import linprog
    z = linprog(w, A_eq=C.T, b_eq=h, bounds=[(0, None)] * len(C), method="highs-ds")
    return None if z.status else (z.fun, z.x)


def descend(q, blocks=None, tries=20, seconds=60, seed=0, steps=25):
    """Look for a pointed S by turns: y fixed, each pair takes the products that use the fewest fields with y.c <= 0; products fixed, y is moved by a linear programme.  (status, S, y, least number of fields on the wrong side)."""
    from scipy.optimize import linear_sum_assignment, linprog
    C, rng, t0 = q.C.astype(float), np.random.default_rng(seed), time.time()
    n, r = C.shape
    bl = [q.blocks[b] for b in (range(len(q.blocks)) if blocks is None else blocks)]
    best = (n, None, None)
    for _ in range(tries):
        y = rng.normal(size=r)
        old = None
        for _ in range(steps):
            if time.time() - t0 > seconds:
                return "undecided", *best[1:], best[0]
            v = C @ y
            w = np.where(v > 1e-7, 1e-3, 1.0) * (1 + 0.3 * rng.random(n))
            z = cheap(C, -q.T / 12, w)
            if z is None:
                return "none", None, None, n
            use = z[1].copy()
            for _, _, A, B, need in bl:
                cost, us = np.full((len(A), len(B)), 1e7), {}
                for a, i in enumerate(A):
                    for b, j in enumerate(B):
                        z = cheap(C, -q.f[i] - q.f[j], w)
                        if z is not None:
                            cost[a, b], us[a, b] = z
                m = max(len(A), len(B))
                p = np.zeros((len(A) + len(B) - need, len(A) + len(B) - need)) if need < min(len(A), len(B)) else None
                if p is None:
                    I, J = linear_sum_assignment(cost)
                else:
                    p[: len(A), : len(B)] = cost
                    p[len(A) :, len(B) :] = 1e7
                    I, J = linear_sum_assignment(p)
                got = [(a, b) for a, b in zip(I, J, strict=True) if a < len(A) and b < len(B)]
                if any(k not in us for k in got) or len(got) < need:
                    return "none", None, None, m
                for k in got:
                    use = use + us[k]
            on = use > 1e-9
            bad = int((on & (C @ y <= 1e-7)).sum())
            if bad < best[0]:
                best = bad, [k for k in range(n) if C[k] @ y > 1e-7], y
            if not bad:
                return "found", *best[1:], 0
            # y: least total of max(0, 1 - y.c_k) over the fields used, weighted
            W = np.where(on, np.minimum(use, 5) + 0.2, 0)
            k = np.flatnonzero(on)
            z = linprog(np.r_[np.zeros(r), W[k]], A_ub=np.c_[-C[k], -np.eye(len(k))], b_ub=-np.ones(len(k)), bounds=[(-50, 50)] * r + [(0, None)] * len(k), method="highs")
            y = z.x[:r]
            if old == (z.fun, bad):
                break
            old = z.fun, bad
    return "undecided", *best[1:], best[0]


__all__ = ["cheap", "cone", "descend", "time"]
