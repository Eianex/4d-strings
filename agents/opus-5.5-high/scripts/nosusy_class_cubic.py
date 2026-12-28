# ruff: noqa: E501, E741
r"""Right charges of all massless scalars when h turns two right planes by a half, and the cubic couplings they allow  (task nosusy-class).

The cyclic turn g = theta h on the right lattice E6 is an inner automorphism: it equals a shift s, found from the dimensions of its eigenspaces on the 78 currents.  Massless scalars of the sector g^a: k = (r + a phi; P + a s), r in Z^3 with odd sum,
P in E6*, k^2 = 1.  Three of them can couple at tree level only if k1 + k2 + k3 = - f with f = (+-e_j; root) invariant under g (the supercurrent).  A superset, and too wide to decide: it also
allows cubics for the lift that keeps supersymmetry (last control), where there are none.
Controls: (-1)^F as h (no odd scalar), and the turn (1/4, 1/4, 1/2) with (-1)^F on D6, where nosusy-quarter found cubic couplings.
Run: python FILE
"""
import itertools
from collections import Counter

import numpy as np


def root_system(t):
    if t == "D6":
        e = np.eye(6)
        R = np.array([x * e[i] + y * e[j] for i in range(6) for j in range(i) for x in (1, -1) for y in (1, -1)])
        S = np.array([*(e[i] - e[i + 1] for i in range(5)), e[4] + e[5]])
        cl = [np.zeros(6), e[0], np.full(6, .5), np.array([.5] * 5 + [-.5])]
    else:
        e8 = [x * np.eye(8)[i] + y * np.eye(8)[j] for i in range(8) for j in range(i) for x in (1, -1) for y in (1, -1)] + [np.array(z) / 2 for z in itertools.product((1, -1), repeat=8) if np.prod(z) == 1]
        e8 = np.array(e8)
        a = np.array([[1., -1, 0, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0, 0, 0]])
        R = e8[np.abs(e8 @ a.T).max(1) < 1e-9]
        f = R @ np.random.default_rng(1).normal(size=8)
        pos = R[f > 0]
        S = np.array([p for p in pos if not any(np.abs(p - q - z).max() < 1e-9 for q in pos for z in pos)])
        w = np.linalg.pinv(S).T
        cl = [np.zeros(8), *[x for x in w if abs(x @ x - 4 / 3) < 1e-9]]
    return R, S, cl


def shift(R, S, order, dims):
    """Kac labels whose grading of the currents has the given dimensions."""
    w = np.linalg.pinv(S).T
    co = np.round(R @ w.T).astype(int)
    m = co[co.sum(1).argmax()]
    out = []
    for a in itertools.product(*[range(order // k + 1) for k in m]):
        if np.dot(a, m) > order:
            continue
        g = co @ a % order
        n = np.bincount(g, minlength=order)
        n[0] += len(S)
        if tuple(n) == tuple(dims):
            out.append(np.array(a) @ w / order)
    return out


def short(R, cl, x, top):
    """Vectors of all classes + x with norm <= top."""
    out = []
    for c in cl:
        y = (c + x)[None]
        while True:                                                      # go to the shortest one
            z = y[0] + R
            i = (z**2).sum(1).argmin()
            if z[i] @ z[i] > y[0] @ y[0] - 1e-9:
                break
            y = z[i][None]
        have = {tuple(np.round(y[0], 6))}
        todo = [y[0]]
        while todo:
            z = todo.pop() + R
            for v in z[(z**2).sum(1) <= top + 1.0001]:
                k = tuple(np.round(v, 6))
                if k not in have:
                    have.add(k)
                    todo.append(v)
        out += [v for v in map(np.array, have) if v @ v <= top + 1e-5]
    return np.array(out).reshape(-1, R.shape[1])


def study(t, phi, dims, minus=False):
    """phi: angles of g with their lift; minus: a further h = (-1)^F.  Returns counts of scalars by sector and the possible cubics."""
    R, S, cl = root_system(t)
    n = len(dims)
    ss = shift(R, S, n, dims)
    s = ss[0]
    k, sec = [], []
    for a in range(n):
        P = short(R, cl, a * s, 1.)
        for b in range(2 if minus else 1):
            for r in itertools.product(range(-6, 7), repeat=3):
                if (sum(r) + b) % 2 == 0:
                    continue
                q = np.array(r) + a * np.array(phi)
                x = q @ q
                if x > 1 + 1e-9:
                    continue
                for p in P[np.abs((P**2).sum(1) + x - 1) < 1e-5]:
                    k.append(np.r_[q, p])
                    sec.append((a, b))
    k = np.array(k)
    f = []
    for j in range(3):
        for z in (1, -1):
            g = R @ s + z * phi[j]
            for b in R[np.abs(g - np.round(g)) < 1e-6]:
                f.append(np.r_[z * np.eye(3)[j], b])
    f = np.array(f)
    # every scalar must be local with the supercurrent: k.f integer
    ok = np.array([np.abs(x @ f.T - np.round(x @ f.T)).max() < 1e-5 for x in k])
    k, sec = k[ok], [z for z, o in zip(sec, ok, strict=True) if o]
    at = {tuple(np.round(x, 4) + 0.): i for i, x in enumerate(k)}
    cub = Counter()
    for i, x in enumerate(k):
        y = -(x + k)[:, None] - f[None]
        for j, l in np.argwhere(np.abs((y**2).sum(2) - 1) < 1e-5):
            m = at.get(tuple(np.round(y[j, l], 4) + 0.))
            if m is not None and i <= j <= m:
                cub[tuple(sorted((sec[i], sec[j], sec[m])))] += 1
    return {"shifts": len(ss), "s^2": round(float(s @ s), 4), "scalars": dict(sorted(Counter(sec).items())), "cubics": dict(cub)}


if __name__ == "__main__":
    third, half2 = (1 / 3, 1 / 3, -2 / 3), (5 / 6, 5 / 6, -2 / 3)
    print("theta, h = (-1)^F, E6:", study("E6", third, (24, 27, 27), True), flush=True)
    print("(1/4, 1/4, 1/2), h = (-1)^F, D6:", study("D6", (1 / 4, 1 / 4, -1 / 2), (16, 16, 18, 16), True), flush=True)
    print("theta h with h = half turn of two planes, E6:", study("E6", half2, (12, 14, 13, 12, 13, 14)), flush=True)
    print("the same with the lift that keeps supersymmetry:", study("E6", (5 / 6, -1 / 6, -2 / 3), (12, 14, 13, 12, 13, 14)), flush=True)
