# ruff: noqa: B023, E402, E501, E701, E702, E731, E741
"""build-copy23: tree-level quartic potential of the scalars of (8,5,4) + W (-1)^F, twisted ones and those of hand 0 included, from the four-scalar amplitude at zero momentum.

The turn of D4 + A2 is a shift of the right lattice, so a scalar is e^(ip.X) on the left and e^(iR.Y) (picture -1), sum_P c_P e^(iP.Y) (picture 0) on the right.
hand NUM    : hidden hand of every scalar of hand 0, all pairs checked (writes hand_NUM.npy, read by build_copy23.py redo NUM CLOCK h and rules NUM ORDER); on28 NUM ... : can the 28 be on
control NUM : supercurrent in the shifted frame, norm 1 and mean vector 0 of every picture-0 vector
flat NUM    : V = sum L_ij |f_i|^2 |f_j|^2: L_ij of pairs of fields of hand 6 (must be the D term) and of hand 0
"""
import collections
import itertools
import os
import sys

import build_copy23 as Y
import build_one4 as O
import mpmath as mp
import numpy as np

C, TT = collections.Counter, O.TT
mp.mp.dps = 40


def frame():
    """right roots (7 coordinates), shift x, turn v, simple roots of the labels"""
    r4, r2 = np.array(TT.comp("D4")[0], float), np.array(TT.comp("A2")[0], float); R = np.zeros((len(r4) + len(r2), 7)); R[:len(r4), :4], R[len(r4):, 4:] = r4, r2
    x = np.r_[TT.comp("D4")[1].sum(0) / 6, TT.comp("A2")[1].sum(0) / 3]; S = np.zeros((6, 7)); S[:4, :4], S[4:, 4:] = TT.SIMPLE["D4"], TT.SIMPLE["A2"]
    return R, x, np.asarray(TT.S_, float), S


def current():
    """|c|^2 of every root in the piece that goes with one unit of each plane: centraliser of the regular element of grade one (Coxeter element of D4 and of A2)"""
    R, x, v, S = frame(); n = len(R); si = np.array([r for r in R if r @ x > 1e-6]); si = np.array([r for r in si if not any(np.abs(r - a - b).max() < 1e-6 for a in si for b in si)]); co = np.round(R @ np.linalg.pinv(si)).astype(int); A = np.round(si @ si.T).astype(int); eps = np.tril(A, -1) + np.eye(6, dtype=int); sg = lambda a, b: (-1)**int(co[a] @ eps @ co[b]); key = {tuple(c): i for i, c in enumerate(co)}
    B = np.linalg.svd(R)[2][:6]; h = R @ B.T; f = np.zeros((n + 6,) * 3)
    for a in range(n):
        for k in range(6): f[n + k, a, a] = h[a, k]; f[a, n + k, a] = -h[a, k]
        for b in range(n):
            s = tuple(co[a] + co[b])
            if s in key: f[a, b, key[s]] = sg(a, b)
            elif not any(s): f[a, b, n:] = h[a] * sg(a, b)
    neg = np.array([key[tuple(-c)] for c in co]); et = np.array([sg(a, neg[a]) for a in range(n)])

    def dag(X): Z = np.zeros_like(X); Z[neg] = X[:n].conj() * et; Z[n:] = X[n:].conj(); return Z
    br = lambda X, Z: np.einsum("abc,a,b->c", f, X, Z); J = np.random.default_rng(1).normal(size=(3, n + 6)); assert np.abs(br(br(J[0], J[1]), J[2]) + br(br(J[1], J[2]), J[0]) + br(br(J[2], J[0]), J[1])).max() < 1e-9
    gr = np.round(6 * (R @ x)).astype(int); four = np.arange(n) < len(TT.comp("D4")[0]); one = np.where(four, gr % 6 == 1, gr % 6 == 2); rng = np.random.default_rng(7); X = np.zeros(n + 6, complex); X[:n][one] = rng.normal(size=one.sum()) + 1j * rng.normal(size=one.sum())
    for _ in range(40000):
        G = br(X, dag(X))
        if np.abs(G).max() < 1e-13: break
        X = X - .02 * br(G, X)
    ad = lambda Z: np.einsum("abc,a->cb", f, Z); N = np.vstack([ad(X), ad(dag(X))]); _, sv, vt = np.linalg.svd(N); H = vt[(sv > 1e-7).sum():].conj(); out = {}
    gram = lambda a, b: (a.conj() * b).sum()
    for pl in (1, 2, 3):
        g = round(6 * v[pl]) % 6; ok = np.r_[(gr % 6 == g) & (four if pl != 2 else ~four), np.zeros(6, bool)]; U, s_, _ = np.linalg.svd((H * ok).T, full_matrices=False); B_ = U[:, s_ > 1e-6]
        if pl != 3: assert B_.shape[1] == 1, (pl, B_.shape); c = B_[:, 0]
        else:                                                                 # half turn: two real directions e1, e2 -> (e1 + i e2) / sqrt 2
            assert B_.shape[1] == 2; W = np.column_stack([B_, dag(B_[:, 0]), dag(B_[:, 1])]); re = [W[:, 0] + W[:, 2], 1j * (W[:, 0] - W[:, 2]), W[:, 1] + W[:, 3], 1j * (W[:, 1] - W[:, 3])]; e = []
            for y in re:
                for q in e: y = y - gram(q, y).real * q
                if np.linalg.norm(y) > 1e-6: e.append(y / np.linalg.norm(y))
            assert len(e) == 2; c = (e[0] + 1j * e[1]) / np.sqrt(2)
        out[pl, 1], out[pl, -1] = c[:n], dag(c)[:n]
    return R, x, v, S, out, len(H)


class Right:
    def __init__(self, q):
        self.R, self.x, self.v, self.S, self.cur, self.dim = current(); lab = q.p.br; self.vec = np.c_[lab[:, :6] / 6 @ np.linalg.pinv(self.S).T, np.zeros(len(lab)), lab[:, 6:] / 6]; self.memo = {}       # R = (k in 7 coordinates, 0, plane units); signs as p.b

    def picture(self, i):
        """[(P, weight)] of the picture-0 vector of scalar i"""
        w = self.vec[i]; key = tuple(np.round(w, 5))
        if key not in self.memo:
            out = {}
            for (pl, sig), c in self.cur.items():
                for a in np.flatnonzero(np.abs(c) > 1e-9):
                    for g in (-sig,):
                        z = self.R[a] @ self.x + g * self.v[pl]; y = w.copy(); y[:7] += self.R[a]; y[7 + pl] += g
                        if abs(z - round(z)) < 1e-6 and abs(y @ y - 2) < 1e-6: k = tuple(np.round(y, 5)); out[k] = out.get(k, 0) + abs(c[a])**2
            self.memo[key] = np.array(list(out)), np.array(list(out.values()))
        return self.memo[key]


def control(num="23"):
    q = Y.Point(num, False); r = Right(q); print("centraliser", r.dim, "| turn", r.v, "| norms of R", C(np.round((r.vec**2).sum(1), 5).tolist()))
    seen = {}
    for i in range(len(r.vec)):
        P, w = r.picture(i); m = np.abs(w @ P).max() if len(w) else 9; k = (int(q.bsec[i, 2]), float(q.hb[i])); seen.setdefault(k, C())[len(w), round(float(w.sum()), 5), round(float(m), 6)] += 1
    for k, c in sorted(seen.items()): print("sector of s, hand", k, "| (terms, norm, mean vector)", dict(c))


def integral(a, b, s, t):
    """int d^2z / pi  |z|^2s |1 - z|^2t  z^-2 (1 - z)^-a  zbar^-2 (1 - zbar)^-b"""
    return mp.gamma(s - 1) * mp.gamma(1 + t - a) * mp.gamma(1 - s - t + b) * mp.rgamma(2 - s) * mp.rgamma(b - t) * mp.rgamma(s + t - a)


def _count(b, w):
    out = {}
    for x, y in zip(np.round(b, 5).tolist(), w.tolist(), strict=True): out[x] = out.get(x, 0) + y
    return out


def quart(a, R, W, s, t=None, k=1):
    """amplitude at s, t = u = -s/2 (gauge exchange in the s channel drops out)"""
    s = mp.mpf(s); t = -s / 2 if t is None else mp.mpf(t); f = lambda x: mp.mpf(round(x * 12)) / 12
    return float(sum(f(w) * integral(f(a), f(b), s, t) for b, w in W) - k * s * integral(f(a), f(R), s, t))


def flat(num="23", many="8"):
    q = Y.Point(num, False); r = Right(q); p = q.p.b; i0 = np.flatnonzero((q.p.lb == 0).all(1) & ~q.q8b.any(1) & (np.abs(p @ q.D4.T).max(1) < 1e-6))
    for name, A, B in (("6-6", 6, 6), ("0-0", 0, 0), ("0-6", 0, 6)):
        IA, IB = i0[q.hb[i0] == A], i0[q.hb[i0] == B]; done = {}
        for i, j in itertools.product(IA, IB):
            a = float(p[i] @ p[j]); Rr = round(float(r.vec[i] @ r.vec[j]), 4); P, w = r.picture(j); key = round(a, 4), Rr, tuple(sorted((k, round(v, 5)) for k, v in _count(r.vec[i] @ P.T, w).items()))
            done.setdefault(key, []).append((int(i), int(j)))
        print("##", name, "| classes", len(done))
        for (a, Rr, W), l in sorted(done.items())[:int(many) * 4]: print("   p.p", a, "R.R", Rr, "| (R.P, weight)", W, "| pairs", len(l), l[0], "| s, t -> 0:", [quart(a, Rr, W, s) for s in (1e-6, 1e-9)])


def hands(num="23", check=1):
    """hidden hand h of every scalar: contact term = -(p_i.p_j) h_i h_j / 2 (h = 1 for hand 6).  Seen against the scalars of hand 6; then every pair is checked"""
    q = Y.Point(num, False); r = Right(q); p, hb = q.p.b, q.hb; n = len(p); h = np.where(hb > 0, 1, np.where(hb < 0, -1, 0)); G, RR = p @ p.T, r.vec @ r.vec.T; memo = {}; bad = C()

    def sign(i, j):
        """h_i h_j, or 0 if this pair does not tell (p.p = 0 or massless exchange in another channel)"""
        a, R = G[i, j], RR[i, j]
        if abs(a) < 1e-6 or abs(R - round(R)) < 1e-6: return 0
        P, w = r.picture(j); W = tuple(sorted((k, round(v, 5)) for k, v in _count(r.vec[i] @ P.T, w).items())); k = round(a, 4), round(R, 4), W
        if k not in memo: c = quart(a, R, W, 1e-9); memo[k] = round(-2 * c / a, 4)
        return memo[k]
    six = np.flatnonzero(hb > 0)
    for i in np.flatnonzero(hb == 0):
        v = {s for j in six for s in [sign(i, j)] if s}
        if len(v) == 1: h[i] = int(next(iter(v)))
        else: bad["no single hand", len(v)] += 1
    if check:
        for i, j in itertools.product(range(n), range(n)):
            s = sign(i, j)
            if s and h[i] and h[j]: bad["pairs agree" if s == h[i] * h[j] else "pairs DISAGREE"] += 1
    return q, r, h, bad, memo


def hand(num="23"):
    q, r, h, bad, memo = hands(num); print("copy", num, "| hidden hands of the scalars of hand 0", C(h[q.hb == 0].tolist()), "| check of all pairs", dict(bad), "| values of -2 c / p.p", sorted(set(memo.values())), "| the 28", [(int(i), "28" if q.q8b[i, 1] else "28 opposite", int(h[i])) for i in q.S])
    ok = (q.p.lb == 0).all(1) & ~q.q8b.any(1) & (np.abs(q.p.b @ q.D4.T).max(1) < 1e-6); np.save(f"{os.environ.get('OUT4', '.')}/hand_{num}.npy", h); print("   neutral scalars of hand 0 with hidden hand 1, -1:", int((ok & (q.hb == 0) & (h == 1)).sum()), int((ok & (q.hb == 0) & (h == -1)).sum()), "| left vector of each with its opposite", int(sum(any(np.abs(q.p.b[i] + q.p.b[j]).max() < 1e-6 and np.abs(r.vec[i] + r.vec[j]).max() < 1e-6 and h[i] == -h[j] for j in np.flatnonzero(q.hb == 0)) for i in np.flatnonzero(ok & (q.hb == 0)))))


def on28(*nums):
    """can the 28 be on at all with D = 0 (diagonal), whatever else is on?  First with the scalars neutral for ours, SU(8) and SO(8); then with every scalar that is neutral for ours.  If not, the direction y that forbids it: p.y >= 0 for all and > 0 for the 28"""
    from scipy.optimize import linprog
    for num in nums:
        q = Y.Point(num, False); h = np.load(f"{os.environ.get('OUT4', '.')}/hand_{num}.npy"); p = q.p.b; ours = (q.p.lb == 0).all(1); PH = np.eye(33) - q.PH
        for name, ok in (("neutral for all", ours & ~q.q8b.any(1) & (np.abs(p @ q.D4.T).max(1) < 1e-6)), ("neutral for ours", ours & ~q.q8b.any(1)), ("neutral for ours, eights and 28 averaged over SU(8)", ours)):
            V = p[ok & (h == 1)] @ PH; s = next(i for i in q.S if h[i] == 1); c = p[s] @ PH; r = linprog(np.zeros(len(V)), A_eq=V.T, b_eq=-c, bounds=[(0, None)] * len(V), method="highs"); print("copy", num, name, len(V), "| the 28 can be on:", r.status == 0)
        y = linprog(-(c + V.sum(0) * 1e-3), A_ub=-V, b_ub=np.zeros(len(V)), bounds=[(-1, 1)] * 33, method="highs").x; print("   direction y: p.y of the 28", round(float(c @ y), 3), "| least of the others", round(float((V @ y).min()), 6), "| overlap with the anomalous direction", round(float(y @ q.p.f.sum(0) / np.linalg.norm(y) / np.linalg.norm(q.p.f.sum(0))), 3))


if __name__ == "__main__": {"on28": on28, "hand": hand, "control": control, "flat": flat}[sys.argv[1]](*sys.argv[2:])
