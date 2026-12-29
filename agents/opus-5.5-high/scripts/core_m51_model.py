# ruff: noqa: E501, E741
r"""CORE-23, points 2 and 3: M51 (row 271) with exact three- and four-field terms and the fine rule for more fields  (R11140-R11159).

The right side of M51 is that of M30, so the exact four-field engine of M30 (m30_quartic, m30_fine) applies after writing the right momenta in its coordinates.  Everything (cubic signs, gauge generators, four-field numbers) in ONE cocycle; test: E_root W = 0 for the three- and the four-field part.
W = g W3 + g^2 sqrt(alpha') / (2 pi) W4 + ...        python core_m51_model.py CACHE.pkl      (builds and stores the lists; about two minutes)
"""
import itertools
import json
import pickle
import sys
from collections import Counter
from types import SimpleNamespace

import m30_engine as eng
import numpy as np
from core_level2_best import reading
from core_level2_orders import load
from core_level2_scan import components
from core_level2_signs import Signed
from m30_fine import FineQ
from scipy.optimize import Bounds, LinearConstraint, milp
from sixth_shifts_right import FINE, PLANE, R
from sixth_susy_engine import ST, cubics
from sixth_susy_orders import ints

U_KEPT = (229, 52)                                                      # core-level2: the two values that must vanish to keep the u of the heavy up


def right_map():
    """8 x 6 matrix from the E6 coordinates of ST to those of m30_engine; it takes the shift rho / 6 to rho / 6."""
    R = ST.Lx.R
    S = R[np.abs(R @ ST.x - 1 / 6) < 1e-6]
    A, B = np.round(S @ S.T).astype(int), np.round(eng.S6 @ eng.S6.T).astype(int)
    p = next(p for p in itertools.permutations(range(6)) if (A[np.ix_(p, p)] == B).all())
    return np.linalg.pinv(S[list(p)]) @ eng.S6


class Model:
    def __init__(self):
        d = json.load(open("../data/core_families_h.json"))[271]
        S, ch, M = load(d)
        self.M, self.Z = M, Signed(S, M, cubics(ch))
        self.ch = ch
        self.A, self.B, self.W, self.g, self.lab = reading(S, M)
        self.c = components(self.lab, self.g)
        self.zero = [i for i, z in enumerate(self.lab) if z == (0, 0, 0, 0)]
        s = SimpleNamespace(P=M.P, q=M.k @ right_map(), H=M.h, gauge=S.roots(), k=M.a)
        assert np.abs((s.q**2).sum(1) - (M.k**2).sum(1)).max() < 1e-9
        FineQ.M, FineQ.perm = M, np.arange(len(M.P))
        self.S, self.Q = S, FineQ(s)
        self.recocycle()
        self.X = ints(M.X)
        key = {}
        for i in range(len(M.P)):
            key.setdefault(tuple(self.X[i, :24].tolist()) + (int(M.a[i]),), []).append(i)
        self.copy = {i: tuple(v) for v in key.values() for i in v}                            # copies: same left charge and sector
        self.pair = np.array([len(self.copy[i]) == 2 for i in range(len(M.P))])
        assert max(map(len, self.copy.values())) == 2

    def recocycle(self):
        """Signs of the cubic terms and of the gauge generators in the cocycle of the four-field engine.  A fermion is the supercharge times the scalar (picture -1), so every fermion vertex carries the sign eps(supercharge, scalar)."""
        q, Z = self.Q, self.Z
        n = len(self.M.P)
        cb, cp, cm = q.co(q.b1), q.co(q.fp), q.co(q.fm)
        sp, sm = cp[0] - cb[0], cm[0] - cb[0]
        assert (cp - cb == sp).all() and (cm - cb == sm).all()
        self.ep, self.em = np.array([q.eps(sp, x) for x in cb]), np.array([q.eps(sm, x) for x in cb])
        cub = lambda i, j, k: self.ep[i] * self.em[j] * q.eps(cp[i], cm[j]) * q.eps(cp[i] + cm[j], cb[k])   # noqa: E731
        Z.sign = np.array([cub(i, j, k) for i, j, k in Z.cu])
        self.cubic_order = all(cub(*p) == s for t, s in zip(Z.cu.tolist(), Z.sign, strict=True) for p in itertools.permutations(t))
        at = {tuple(x): i for i, x in enumerate(cb)}
        Z.move = [np.array([(i, at[y], q.eps(a, cb[i])) for i in range(n) if (y := tuple(cb[i] + a)) in at], int).reshape(-1, 3) for a in q.cG]
        self.cubic_gauge = Z.check()

    def allowed(self, t):
        """Fine rule: left charge, right momentum with the roots of each plane, H-momentum."""
        v = self.X[list(t)].sum(0)
        return not v[:24].any() and FINE.ok(v[24:32], v[32:])

    def products(self, N, n, extra=()):
        """All products of n fields of N which, times the fields `extra`, pass the fine rule."""
        N = list(N)
        X, r = self.X[N], np.random.default_rng(0).integers(1, 2**40, size=24)
        e = self.X[list(extra)].sum(0) if len(extra) else np.zeros(35, int)
        A, B = (np.array(list(itertools.combinations_with_replacement(range(len(N)), m)), int).reshape(-1 if m else 1, m) for m in (n // 2, n - n // 2))
        SA, SB = X[A].sum(1) + e, X[B].sum(1)
        ha, hb = SA[:, :24] @ r, -(SB[:, :24] @ r)
        o = np.argsort(hb)
        lo, hi = np.searchsorted(hb[o], ha, "left"), np.searchsorted(hb[o], ha, "right")
        out = []
        for i in np.flatnonzero(hi > lo):
            for j in o[lo[i]:hi[i]]:
                if len(A[i]) and A[i][-1] > B[j][0]:
                    continue
                v = SA[i] + SB[j]
                if not v[:24].any() and FINE.ok(v[24:32], v[32:]):
                    out.append(tuple(N[x] for x in (*A[i], *B[j])))
        return out

    def by_copies(self, t):
        """False if the pair rule of core-pairs forbids the term: an odd number of paired fields, or two that are the same field."""
        p = [i for i in t if self.pair[i]]
        return len(p) % 2 == 0 and not (len(p) == 2 and p[0] == p[1])

    def lam(self, t):
        v, p = self.Q.lam(*t)
        return v * self.ep[t[0]] * self.em[t[1]], p

    def four(self, t):
        """Coefficient of the product t of four fields in W4 (all orderings counted), or None at a massless exchange."""
        v, p = self.lam(t)
        if p:
            return None
        n = Counter(t).values()
        return v / np.prod([float(np.prod(range(1, x + 1))) for x in n])


def gauge_test(m, W4, N):
    """Largest violation of E_root W4 = 0 for the roots that keep the Standard Model charges, and the number of identities."""
    at = {tuple(sorted(t)): v for t, v in W4.items()}
    bad = n = 0
    for mv in m.Z.move:
        back = {j: (i, s) for i, j, s in mv.tolist()}
        if not any(i in N and j in N for i, j, _ in mv.tolist()):
            continue
        tot = {}
        for t, v in at.items():
            for x, k in Counter(t).items():
                if x in back:
                    i, s = back[x]
                    y = list(t)
                    y.remove(x)
                    y = tuple(sorted([*y, i]))
                    tot[y] = tot.get(y, 0) + k * s * v
        # E_root W as a polynomial: d W / d z_x  E z
        n += len(tot)
        bad = max([bad, *(abs(v) for v in tot.values())])
    return bad, n


def invariants(m, terms, N):
    """Gauge invariant combinations of the given products of neutral fields: solutions of E_root W = 0 for every root that joins two neutral fields.  Returns (terms, rows = independent solutions, reduced so that each has its own leading term)."""
    N, T = set(N), [tuple(sorted(t)) for t in terms]
    rows = []
    for mv in m.Z.move:
        back = {j: (i, s) for i, j, s in mv.tolist() if i in N and j in N}
        tot = {}
        for n, t in enumerate(T) if back else ():
            for x in set(t) & set(back):
                y = list(t)
                y.remove(x)
                k = tot.setdefault(tuple(sorted([*y, back[x][0]])), {})
                k[n] = k.get(n, 0) + back[x][1] * t.count(x)
        rows += list(tot.values())
    M = np.zeros((len(rows), len(T)))
    for i, r in enumerate(rows):
        for n, v in r.items():
            M[i, n] = v
    _, s, vh = np.linalg.svd(M) if len(M) else (0, np.zeros(0), np.eye(len(T)))
    K = vh[int((s > 1e-9).sum()):]
    r = 0
    for c in range(len(T)):                                            # reduced echelon form
        if r == len(K):
            break
        i = r + int(np.argmax(np.abs(K[r:, c])))
        if abs(K[i, c]) < 1e-9:
            continue
        K[[r, i]] = K[[i, r]]
        K[r] /= K[r, c]
        for j in range(len(K)):
            if j != r:
                K[j] -= K[j, c] * K[r]
        r += 1
    return T, np.where(np.abs(K) < 1e-9, 0, K)


def least(m, groups, on, top=12, limit=60, ban=(), low=0):
    """Least number of values `on` in front of one field of each group (fine rule, necessary): (number, values used, status).  ban: products of `on` to leave out."""
    M, F = m.M, np.concatenate([np.asarray(g, int) for g in groups] or [np.zeros(0, int)])
    n, k = len(F), len(on)
    r = np.concatenate([R[p] for p in PLANE])
    U = np.linalg.svd(M.P, full_matrices=False)
    U = U[2][U[1] > 1e-6]
    rows = [np.c_[U @ M.P[F].T, U @ M.P[on].T, np.zeros((len(U), 17))], np.c_[M.k[F].T, M.k[on].T, r.T]]
    rhs, o = [np.zeros(len(U)), np.zeros(8)], 0
    for a, p in enumerate(PLANE):
        v = np.zeros(17)
        v[o:o + len(p)] = -1
        o += len(p)
        rows.append(np.r_[M.h[F, a], M.h[on, a], v][None])
        rhs.append(np.ones(1))
    o = 0
    for g in groups:
        v = np.zeros(n + k + 17)
        v[o:o + len(g)] = 1
        o += len(g)
        rows.append(v[None])
        rhs.append(np.ones(1))
    A, b = np.vstack(rows), np.concatenate(rhs)
    c = np.r_[np.zeros(n), np.ones(k), np.zeros(17)]
    lc = [LinearConstraint(A, b - 1e-5, b + 1e-5), LinearConstraint(c[None], low, top)]
    z = milp(c, constraints=lc, integrality=np.ones(len(c)), bounds=Bounds(0, np.r_[np.ones(n), np.full(k + 17, top)]), options={"time_limit": limit})
    if z.x is None:
        return None, None, "none" if z.status == 2 else "time"
    x = np.round(z.x).astype(int)
    return int(x[n:n + k].sum()), ([int(f) for f, y in zip(F, x[:n], strict=True) if y], [on[i] for i in range(k) for _ in range(x[n + i])]), "ok" if z.status == 0 else "bound only"


if __name__ == "__main__":
    m = Model()
    N = m.zero
    print("fields", len(m.M.P), "zero weight", len(N), "paired", int(m.pair[N].sum()), "| cubic gauge test", m.cubic_gauge, "same sign in every order", m.cubic_order, "| commuting triple", m.Q.dz_error, flush=True)
    W3 = {tuple(t): s for t, s in zip(m.Z.cu.tolist(), m.Z.sign.tolist(), strict=True)}
    print("cubic terms", len(W3), "outside the fine rule", sum(not m.allowed(t) for t in W3), "outside the pair rule", sum(not m.by_copies(t) for t in W3))
    lists = {n: m.products(N, n) for n in (3, 4, 5)}
    print("products of neutral fields inside the fine rule", {n: len(l) for n, l in lists.items()}, "and inside the pair rule", {n: sum(map(m.by_copies, l)) for n, l in lists.items()}, flush=True)
    W4, pole = {}, []
    for t in lists[4]:
        v = m.four(t)
        if v is None:
            pole.append(t)
        else:
            W4[t] = v
    print("four fields: exact not zero", sum(abs(v) > 1e-9 for v in W4.values()), "zero", sum(abs(v) < 1e-9 for v in W4.values()), "massless exchange", len(pole), "| non-zero against the pair rule", sum(abs(v) > 1e-9 and not m.by_copies(t) for t, v in W4.items()), "| sizes", Counter(round(abs(v), 3) for v in W4.values()).most_common(8))
    print("order of the fields: largest change", max((abs(m.lam(p)[0] - m.lam(t)[0]) for t in list(W4)[::max(1, len(W4) // 15)] for p in itertools.permutations(t)), default=None))
    print("E_root W4 = 0:", gauge_test(m, W4, set(N)), "sectors", Counter(tuple(sorted(int(m.M.a[i]) for i in t)) for t in W4))
    pickle.dump({"W3": {t: W3[t] for t in W3 if set(t) <= set(N)}, "W4": W4, "pole": pole, "W5": lists[5]}, open(sys.argv[1], "wb"))
