# ruff: noqa: E501, E741
"""build-lepton: the lepton force of the string (29, 90, 254, 0, 445) kept and broken low  (report build-lepton.md)

loose PATH : how many values of charge 1 or -1 the mass of every pair of charge 1/2 asks, with both signs and with one sign of L only
count PATH MOST : with how many neutral fields every extra pair gets its mass
size : miss of the three forces when every pair weighs M x^n
keep PATH SECS NAME : pairs that one or two forces left whole keep light, and the miss then
"""
import collections
import sys
import warnings

import build_m74 as A
import numpy as np
from relations16_forced import Torus
from scipy.optimize import linear_sum_assignment
from sixth_susy_vacuum import key

C = collections.Counter
warnings.filterwarnings("ignore")


def charge(M, X, good):
    """(rule, L of every field, SO(8) roots): L = 1 on the doublets L, -1 on e, 0 on the quarks"""
    a, P = M.at, M.P
    x = next(t[0] for t in A.different(M, X, good) if t[2])
    v = A.Zero(M, x).prepare()
    so8 = [s for n, s in M.al if n == "D4"]
    S = np.vstack([M.c, M.w, M.Y[None], v.p[v.i], *so8])
    full = np.linalg.svd(np.vstack([M.g, P]), full_matrices=False)[2][:22]
    t = np.linalg.svd(S @ full.T)[2][-1] @ full
    t = t - (P[a["Q+"][0]] @ t) / (P[a["Q+"][0]] @ M.Y) * M.Y
    t = -t / (P[a["e"][0]] @ t)
    return x, v, np.round(2 * P @ t) / 2 + 0., so8


class Cost:
    """least number of breakers in a product of neutral fields with charge -q; all fields of L = 0 are free"""

    def __init__(self, M, L, N):
        kinds = {key(M.P[i]): i for i in N}
        self.i = np.array(list(kinds.values()))
        self.T, self.c, self.memo = Torus(M.P[self.i], M.P.sum(0)), np.abs(L[self.i]), {}

    def __call__(self, q):
        k = key(q)
        if k not in self.memo:
            r = self.T.least(self.c, -q)
            self.memo[k] = np.inf if r is None else r
        return self.memo[k]


def table(cost, P, I, J):
    return np.array([[cost(P[i] + P[j]) for j in J] for i in I])


def least(W, own=False):
    """least total number of breakers that gives every pair a mass, and pairs left without; own: a kind with itself (each pair counted twice)"""
    B = np.where(np.isfinite(W), W, 1e4)
    if own:
        np.fill_diagonal(B, 1e4)
    i, j = linear_sum_assignment(B)
    w = B[i, j]
    f = .5 if own else 1.
    return round(float(w[w < 1e4].sum() * f), 2), float((w >= 1e4).sum() * f)


def loose(path):
    M, X, good = A.rules(path)
    x, v0, L, so8 = charge(M, X, good)
    P, N, y = M.P, M.at["N"], np.round(6 * M.P @ M.Y, 2) + 0.
    c, w = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
    col = (c == 0).all(1)
    D, Db = np.flatnonzero(col & (w == 1) & (y == 0)), np.flatnonzero(col & (w == -1) & (y == 0))
    U, V = np.flatnonzero(col & (w == 0) & (y == 3)), np.flatnonzero(col & (w == 0) & (y == -3))
    print("doublets", len(D), "singlets", len(U), len(V), "kinds of breakers: L = 1", len({key(P[i]) for i in N[L[N] == 1]}), "L = -1", len({key(P[i]) for i in N[L[N] == -1]}))
    base = np.concatenate([N[L[N] == 0]])
    for nm, B in (("all neutral fields", N), ("only L = -1 (right-handed sneutrinos)", np.concatenate([base, N[L[N] == -1]])), ("only L = 1", np.concatenate([base, N[L[N] == 1]]))):
        k = Cost(M, L, B)
        W, Z = table(k, P, D, Db), table(k, P, U, V)
        print(nm, "| doublets: total of breakers, pairs without mass", least(W), "| singlets", least(Z))
        print("     single entries: values needed by L of the two, doublets", dict(sorted(C((float(min(L[i], L[j])), float(max(L[i], L[j])), float(np.round(W[a, b], 2))) for a, i in enumerate(D) for b, j in enumerate(Db)).items())))


def order(M, N, most):
    """least number of neutral fields of N with charge and whole H momentum opposite to a given one (a lower bound of the true order), up to most"""
    S = np.vstack([M.c, M.w])
    out = np.eye(M.P.shape[1]) - np.linalg.pinv(S) @ S
    k = lambda p, h: np.round(np.c_[p, h % 1 % (1 - 1e-6)] * 360).astype(np.int32)        # noqa: E731
    pack = lambda A: np.ascontiguousarray(A).view(np.dtype((np.void, A.dtype.itemsize * A.shape[1]))).ravel()      # noqa: E731
    P1, H1 = M.P[N] @ out, M.h[N]
    _, f = np.unique(pack(k(P1, H1)), return_index=True)
    P1, H1 = P1[f], H1[f]
    lev = [(np.zeros((1, P1.shape[1])), np.zeros((1, H1.shape[1])))]
    for _ in range((most + 1) // 2):
        p, h = lev[-1]
        p, h = (p[:, None] + P1).reshape(-1, P1.shape[1]), ((h[:, None] + H1) % 1).reshape(-1, H1.shape[1])
        _, f = np.unique(pack(k(p, h)), return_index=True)
        lev.append((p[f], h[f]))
    sets = [np.sort(pack(k(p, h))) for p, h in lev]
    memo = {}

    def least_order(i, j):
        q, h = (M.P[i] + M.P[j]) @ out, (M.h[i] + M.h[j]) % 1
        t = k(q[None], h[None]).tobytes()
        if t not in memo:
            memo[t] = np.inf
            for n in range(most + 1):
                a, b = (n + 1) // 2, n // 2
                if np.isin(pack(k(-q - lev[b][0], -h - lev[b][1])), sets[a]).any():
                    memo[t] = n
                    break
        return memo[t]
    return least_order


KINDS = {"(3,1) 6Y=-2 (d)": ((1, 0), 0, -2), "(3,1) 6Y=1": ((1, 0), 0, 1), "(1,2) 6Y=0": ((0, 0), 1, 0), "(1,2) 6Y=3 (H, L)": ((0, 0), 1, 3), "(1,1) 6Y=3": ((0, 0), 0, 3)}


def count(path, most="4"):
    """for every kind of extra pair: with how many neutral fields each gets its mass, the least total; with the lepton force whole (fields of L = 0) and with everything"""
    M, X, good = A.rules(path)
    x, v0, L, so8 = charge(M, X, good)
    P, N, y = M.P, M.at["N"], np.round(6 * M.P @ M.Y, 2) + 0.
    c, w = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
    for nm, F in (("lepton force whole", N[L[N] == 0]), ("all neutral fields", N)):
        o = order(M, F, int(most))
        for kind, (cc, ww, yy) in KINDS.items():
            I = np.flatnonzero((c == cc).all(1) & (w == ww) & (abs(y - yy) < .02))
            J = np.flatnonzero((c == (-cc[0], 0)).all(1) & (w == -ww) & (abs(y + yy) < .02))
            W = np.array([[o(i, j) for j in J] for i in I])
            own = kind == "(1,2) 6Y=0"
            B = np.where(np.isfinite(W), W, 100.)
            if own:
                np.fill_diagonal(B, 100.)
            a, b = linear_sum_assignment(B)
            print(nm, "|", kind, "copies", len(I), "mirrors", len(J), "L", dict(sorted(C(L[I].tolist()).items())), dict(sorted(C(L[J].tolist()).items())), "| fields per pair (100: more than asked)" + (" each pair twice" if own else ""), dict(sorted(C(B[a, b].tolist()).items())), "| entries", dict(sorted(C(B.ravel().tolist()).items())), flush=True)


# extra pairs: (b3, b2, bY) and {fields: pairs}; the loose ones apart (v on M^2: at the superpartner scale)
SHIFT = {"d": (1, 0, 2 * 3 * (2 / 6)**2), "t": (1, 0, 2 * 3 * (1 / 6)**2), "w": (0, 1, 0), "h": (0, 1, 2 * 2 * (3 / 6)**2), "s": (0, 0, 2 * (3 / 6)**2)}
WHOLE = {"d": {2: 2}, "t": {1: 1, 2: 6, 3: 1}, "w": {2: 2, 3: 2, 9: 1}, "h": {1: 4, 2: 2}, "s": {0: 2, 1: 10, 2: 17, 3: 13, 9: 2}}
ALL = {"d": {2: 2}, "t": {1: 1, 2: 7}, "w": {2: 3, 3: 2}, "h": {1: 4, 2: 2}, "s": {0: 1, 1: 21, 2: 22}}


def size():
    """miss of the three forces with the brake when every pair weighs M x^n, n its number of fields; then with a free factor for every pair"""
    from scipy.optimize import linprog
    top, kY = 17.7, 13 / 6
    l10, k = np.log(10) / 2 / np.pi, np.array([1, 1, kY])
    a0 = np.array([1 / .1180, 127.95 * .23122, 127.95 * (1 - .23122)])

    def run(T, x, m, fac, two=None):
        L = np.log10
        a = a0 + l10 * (np.array([7, 19 / 6, -41 / 6]) * (L(m) - L(91.19)) + np.array([3, -1, -11]) * (top - L(m)))
        lo, hi = .5, 200.
        for _ in range(60):
            y = (lo + hi) / 2
            lo, hi = (y, hi) if 1.1e18 * y**.5 * np.exp(-2 * np.pi * y / 6) > m and y > 6 / 12.6 else (lo, y)
        B, bd = [], []
        for q, d in T.items():
            for n, c in d.items():
                B.append(np.array(SHIFT[q]) / k * l10 * c)
                z = (two if two and q in "tw" else x)
                h = np.clip(-n * L(z), 0, top - L(m))
                bd.append((max(h - L(fac), 0), min(h + L(fac), top - L(m))))
        B, n = np.array(B).T, len(bd)
        if fac == 1:
            z = a / k - B @ np.array([b[0] for b in bd])
            return abs(z - y).max(), y, z
        r = linprog(np.r_[np.zeros(n), 1], A_ub=np.block([[B, -np.ones((3, 1))], [-B, -np.ones((3, 1))]]), b_ub=np.r_[a / k - y, y - a / k], bounds=bd + [(0, None)], method="highs")
        return r.x[-1], y, (a / k - B @ r.x[:-1])
    X, G = 10**np.arange(-4, -.02, .1), 10**np.arange(8., 12.05, .2)
    for nm, T in (("lepton force whole", WHOLE), ("all neutral fields", ALL)):
        for fac in (1., 3., 10.):
            b = min(((*run(T, x, m, fac), x, m) for x in X for m in G), key=lambda t: t[0])
            f = min(((*run(T, x, 10**10.6, fac), x) for x in X), key=lambda t: t[0])
            print(nm, "| free factor", fac, "| least miss", round(b[0], 2), "x", round(b[3], 4), "m", f"{b[4]:.1e}", "1/alpha brake, colour, weak, Y", round(b[1], 1), b[2].round(1).tolist(), "| at 4e10: miss", round(f[0], 2), "x", round(f[3], 4), f[2].round(1).tolist())
        b = min(((*run(T, x, m, 1., z), x, z, m) for x in X for z in X for m in G[::2]), key=lambda t: t[0])
        print(nm, "| two sizes: triplets 1/6 and doublets 0 with their own:", round(b[0], 2), "x", round(b[3], 4), "theirs", round(b[4], 4), "m", f"{b[5]:.1e}")


def keep(path, secs="90", which=""):
    """a second (or another) force left whole by the fields that are on: random flats of neutral charges, improved one field at a time; pairs it keeps from weighing, and the miss when these weigh m = 1e9 ... 1e11 and all the others M"""
    import time
    M, X, good = A.rules(path)
    x, v0, L, so8 = charge(M, X, good)
    P, N, y = M.P, M.at["N"], np.round(6 * M.P @ M.Y, 2) + 0.
    c, w = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
    ours = np.vstack([M.c, M.w, M.Y[None], *so8])
    span = np.linalg.svd(np.vstack([M.g, P]), full_matrices=False)[2][:22]
    O = np.linalg.svd(ours @ span.T)[2][np.linalg.matrix_rank(ours, tol=1e-6):] @ span      # directions besides ours
    R = P @ O.T
    J = {"d": KINDS["(3,1) 6Y=-2 (d)"], "t": KINDS["(3,1) 6Y=1"], "w": KINDS["(1,2) 6Y=0"], "h": KINDS["(1,2) 6Y=3 (H, L)"], "s": KINDS["(1,1) 6Y=3"]}
    F = {q: (np.flatnonzero((c == cc).all(1) & (w == ww) & (abs(y - yy) < .02)), np.flatnonzero((c == (-cc[0], 0)).all(1) & (w == -ww) & (abs(y + yy) < .02))) for q, (cc, ww, yy) in J.items()}
    full = {"d": 2, "t": 8, "w": 5, "h": 6, "s": 44}
    l10, k = np.log(10) / 2 / np.pi, np.array([1, 1, 13 / 6])
    a0 = np.array([1 / .1180, 127.95 * .23122, 127.95 * (1 - .23122)])
    S = np.array([SHIFT[q] for q in full]) / k * l10
    ms = np.arange(9., 11.6, .25)
    ys = []
    for m in ms:
        lo, hi = .5, 200.
        for _ in range(60):
            z = (lo + hi) / 2
            lo, hi = (z, hi) if 1.1e18 * z**.5 * np.exp(-2 * np.pi * z / 6) > 10**m and z > 6 / 12.6 else (lo, z)
        ys.append(lo)
    rng = np.random.default_rng(5)

    def independent(order, rk):
        B, used = np.zeros((0, len(O))), []
        for i in order:
            r = R[i] - (R[i] @ B.T) @ B
            n = np.linalg.norm(r)
            if n > 1e-6:
                B, used = np.vstack([B, r / n]), [*used, int(i)]
                if len(B) == rk:
                    break
        return B, used

    def score(B, rk):
        Z = np.linalg.svd(B)[2][rk:]                                     # what stays whole
        q = np.round(R @ (Z.T @ Z), 3) + 0.
        un = []
        for kk, (I, Jj) in F.items():
            a, b = C(map(tuple, q[I].tolist())), C(map(tuple, (-q[Jj] + 0.).tolist()))
            if kk == "w":
                b = C(map(tuple, (-q[I] + 0.).tolist()))
            hit = sum(min(n, b[z]) for z, n in a.items())
            un.append(full[kk] - (hit / 2 if kk == "w" else hit))        # H, L: one more pair is the light Higgs
        un = np.maximum(np.array(un), 0)
        miss = [abs((a0 + l10 * (np.array([7, 19 / 6, -41 / 6]) * (m - np.log10(91.19)) + np.array([3, -1, -11]) * (17.7 - m))) / k - (un * (17.7 - m)) @ S - yb).max() for m, yb in zip(ms, ys, strict=True)]
        j = int(np.argmin(miss))
        return float(miss[j]), tuple(un.tolist()), float(10**ms[j]), np.abs(R[N] @ Z.T).max(1) < 1e-5

    cases = (("one force, any", N, 1), ("two forces, any", N, 2), ("lepton force and one more", N[L[N] == 0], 2), ("lepton force and two more", N[L[N] == 0], 3))
    for nm, pool, more in [z for z in cases if which in z[0]]:
        K, rk = np.array(list({key(P[i]): i for i in pool}.values())), len(O) - more
        t0, best, n = time.time(), {}, 0
        while time.time() - t0 < float(secs):
            B, used = independent(rng.permutation(K), rk)
            now, dry = score(B, rk), 0
            while dry < 60 and time.time() - t0 < float(secs):              # change one field at a time
                n += 1
                B, u = independent([*np.delete(used, rng.integers(rk)), *rng.permutation(K)], rk)
                new = score(B, rk)
                if new[0] <= now[0]:
                    dry = dry if new[0] == now[0] else 0
                    now, used = new, u
                dry += 1
            on = N[now[3]]
            T = Torus(P[on], P.sum(0))
            allon = all(T.least(np.zeros(len(on)), -P[i]) is not None for i in {key(P[j]): j for j in on}.values())
            best[now[1]] = round(now[0], 2), f"{now[2]:.1e}", dict(sorted(C(L[on].tolist()).items())), "all on in D = 0", allon
        print(nm, "| steps", n, "starts", len(best), flush=True)
        for u, v in sorted(best.items(), key=lambda b: b[1][0])[:5]:
            print("    kept light (d, t, w, h, s)", u, "miss", v[0], "m", v[1], "L of the fields on", v[2], v[3], v[4])


if __name__ == "__main__":
    dict(loose=loose, count=count, size=size, keep=keep)[sys.argv[1]](*sys.argv[2:])
