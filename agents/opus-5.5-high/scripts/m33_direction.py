# ruff: noqa: E501, E741
"""Sets of fields of M33 with D = 0 (stored parity, SU(2)^4 not kept) whose light Higgs pair can contain the top doublets 184 / 185 and the doublet 75 of bottom and tau  (task m33-base)

One integer programme: X_i >= X0 when field i is on, sum X p = - A / 12, no two fields of one multiplet, every F zero term by term up to `top` fields, and the listed mass terms absent.  F = 0 beyond that is NOT solved.
Orders: least number of values; sizes: cost of a value = -log(0.317 g sqrt(X)), g^2 = 4 pi / 24, unknown coefficients taken as those of four fields.
Run: python m33_direction.py OUT.json [SETS]      (needs /tmp/m33-base cache of m33_engine.load)
"""
import itertools
import json
import sys

import numpy as np
from m33_orders import Setting, Terms
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp
from scipy.sparse import coo_matrix

G = (4 * np.pi / 24)**.5
X0 = .05


def programme(S, E, never, W, seed, xmax=20., limit=60, need=()):
    s, n = S.s, len(E)
    at = {f: i for i, f in enumerate(E)}
    A = s.P.sum(0)
    w = np.linalg.svd(np.vstack([s.P[E], A]), full_matrices=False)
    B = w[2][w[1] > 1e-6]
    rows, lo, hi = [], [], []

    def add(d, a, b):
        rows.append(d)
        lo.append(a)
        hi.append(b)
    q, b = s.P[E] @ B.T, -B @ A / 12
    for j in range(len(b)):
        add({n + i: q[i, j] for i in range(n)}, b[j], b[j])
    for i in range(n):
        add({n + i: 1, i: -xmax}, -np.inf, 0)
        add({n + i: 1, i: -X0}, 0, np.inf)
    for m in never:
        m = set(m)
        if m <= set(E):
            add({at[f]: 1 for f in m}, -np.inf, len(m) - 1)
    for m in W:                                                        # W and every dW vanish term by term: at least two factors off
        d = {}
        for f in m:
            d[at[f]] = d.get(at[f], 0) + 1
        add(d, -np.inf, len(m) - 2)
    for i, j in itertools.combinations(E, 2):
        if np.abs(s.q[i] - s.q[j]).max() < 1e-6 and np.abs(s.H[i] - s.H[j]).max() < 1e-6 and (np.abs(s.gauge - (s.P[i] - s.P[j])).max(1) < 1e-6).any():
            add({at[i]: 1, at[j]: 1}, -np.inf, 1)
    for g in need:
        add({at[f]: 1 for f in g if f in at}, 1, np.inf)
    r = [(a, k, v) for a, d in enumerate(rows) for k, v in d.items()]
    M = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(rows), 2 * n)).tocsr()
    c = np.r_[np.random.default_rng(seed).normal(size=n), np.full(n, .05)]
    z = milp(c, constraints=LinearConstraint(M, lo, hi), integrality=np.r_[np.ones(n), np.zeros(n)], bounds=Bounds(np.zeros(2 * n), np.r_[np.ones(n), np.full(n, xmax)]), options={"time_limit": limit, "mip_rel_gap": .05})
    if z.x is None:
        return z.status, None
    return z.status, {E[i]: float(z.x[n + i]) for i in range(n) if z.x[i] > .5}


def best(T, F, cost, singlet=False):
    """(cost, order, monomial) of the largest term in front of F."""
    o = [(sum(cost[f] for f in m), n, m) for n, ms in T.coupled(F, 0, singlet).items() for m in ms]
    return min(o, default=(99., 99, ()))


def light(C):
    """Cost with which every row and column enters the light pair, and the cost of its own mass (rows >= columns, one light)."""
    def det(T):
        a, b = linear_sum_assignment(T)
        return float(T[a, b].sum())
    A = np.array([[det(np.delete(np.delete(C, i, 0), j, 1)) for j in range(C.shape[1])] for i in range(C.shape[0])])
    return A.min(1) - A.min(), A.min(0) - A.min(), det(C) - A.min()


def study(S, X, top=8):
    s, on = S.s, sorted(X)
    cost = {f: float(-np.log(.317 * G * np.sqrt(X[f]))) for f in on}
    T = Terms(S, on, top)
    f1, f0 = (lambda k: S.fields(k, 1)), (lambda k: S.fields(k, 0))
    mat = lambda A, B: np.array([[best(T, (a, b), cost)[0] for b in B] for a in A])                  # noqa: E731
    hid = [x for x in S.hid.values() if np.abs(s.P[on] @ x.T).max() < 1e-6]
    out = {"X": X, "rank": int(np.linalg.matrix_rank(s.P[on], tol=1e-6)), "U(1) left": 22 - int(np.linalg.matrix_rank(np.vstack([s.P[on], s.colour, s.weak, s.Y[None], *hid]), tol=1e-6)), "hidden factors whole": len(hid)}
    Hu, Hd = f0("Hu"), f0("Hd")
    M = mat(Hu, Hd)
    hu, hd, mu = light(M)
    fac = lambda c: float(np.exp(-c)) if c < 90 else 0.                # noqa: E731
    out["H_u light"], out["H_d light"], out["mu / (g M)"] = {h: fac(c) for h, c in zip(Hu, hu, strict=True)}, {h: fac(c) for h, c in zip(Hd, hd, strict=True)}, fac(mu)
    for nm, a, b, H, w in (("up", "Q", "u", Hu, hu), ("down", "Qd", "d", Hd, hd), ("lepton", "L", "e", Hd, hd)):
        out[nm] = [[float(f"{max(fac(best(T, (x, y, h), cost)[0] + c) for h, c in zip(H, w, strict=True)):.2g}") for y in f1(b)] for x in f1(a)]
    out["d pairs"] = [[fac(best(T, (x, y), cost)[0]) for y in f0("~d")] for x in f0("d")]
    out["3(1/6) pairs"] = [[fac(best(T, (x, y), cost)[0]) for y in (316, 317)] for x in (304, 305)]
    out["QLd"] = {str(f): fac(best(T, f, cost, True)[0]) for f in itertools.product(f1("Q"), f1("L"), f0("d")) if best(T, f, cost, True)[1] < 6}
    out["L H_u(odd)"] = [fac(best(T, (327, x), cost)[0]) for x in f1("Hd")]
    return out


if __name__ == "__main__":
    S = Setting("M33")
    E0 = [i for i in S.neutral(keep={"none": np.zeros((1, S.w))}) if i != 59]
    T = Terms(S, E0, 5)
    W = [m for ms in T.coupled((), lo=3).values() for m in ms]
    never = []
    for F in ((184, 75), (185, 75), (184, 236), (184, 237), (185, 236), (185, 237), (184, 280), (185, 280), (187, 75), (329, 75)):
        never += [m for ms in T.coupled(F).values() for m in ms]
    print("terms of W up to five fields", len(W), "mass terms of the top doublets and of 75 up to five values", len(never), flush=True)
    res = []
    for seed in range(int(sys.argv[2]) if len(sys.argv) > 2 else 6):
        st, X = programme(S, E0, never, W, seed)
        print("seed", seed, "status", st, X and len(X), flush=True)
        if X:
            r = study(S, X)
            res.append(r)
            for k, v in r.items():
                print("   ", k, v, flush=True)
            json.dump(res, open(sys.argv[1], "w"), default=float)
