# ruff: noqa: E501, E731, E741, N803, N806
"""build-mass61: one-loop masses at the corner t = 4 of the exact modulus (report build-mass61.md)

128 sectors with the plane turned: functions of the origin, where the turn is a shift, times |F_j|^(-3 delta), F_j = two-point function of the weight of SU(3) between an image and its j-th turn
16 sectors of t^3: sum over the tilted lattice; right movers: SO(8) (frame where t^3 is a shift) x plane 3
check NAME IDS ANG      : pieces against the program of the origin, and invariance of every two-point function at the corner
mass NAME IDS ANG WHAT GRID : masses; WHAT = modulus, beta, new, or ids of scalars of boxes 0, 6 without charge in the plane, comma separated; GRID = n1 n2 nx ny NX NY tail
"""
import collections
import contextlib
import io
import itertools
import os
import sys
import time

import build_corner as K
import build_exact73 as E
import build_exactmin as X
import build_onetest12 as T12
import build_stopfall as F
import numpy as np

L20, PI, W3, DC = E.L20, np.pi, K.W3, K.DC
C = collections.Counter
OM = np.exp(2j * PI / 3)
whole = lambda x: np.abs(x - np.round(x)) < 1e-5
cx = lambda a: a[..., 0] + 1j * a[..., 1]


# ---------------------------------------------------------------- SU(3), turn = shift by rho / 3
def su3(tau, z, ps, a, k, conj=False):
    """theta functions of the three classes of A2, shift a rho / 3, phase k rho / 3, one insertion for each p of ps"""
    if conj:                                                               # right movers: complex conjugate of the same function
        return np.conj(su3(tau, z, ps, a, k))
    rho = (X.A1 + X.A2) / 3
    out = np.zeros((len(ps), 3, len(tau)), complex)
    for c in range(3):
        l = X.cu(c) + a * rho
        l = l[(l**2).sum(1) < 22]
        b = np.exp(1j * PI * np.multiply.outer(tau, (l**2).sum(1)) + 2j * PI * k * (l @ rho) - 1j * PI * a * k * (rho @ rho))
        for i, p in enumerate(ps):
            out[i, c] = (b * np.exp(2j * PI * np.multiply.outer(z, l @ p))).sum(1)
    return out


def turned(tau, z):
    """{(a, k) mod 3: (|F_j|, F_j^3, left propagator, right propagator), j = 0, 1, 2}, prime forms taken out"""
    rho = (X.A1 + X.A2) / 3
    ws = X.cu(1)[(X.cu(1)**2).sum(1) < .7]
    al = np.array([X.A1, X.A2, -X.A1 - X.A2])                               # all of them: turn 1/3
    m = np.round(3 * ws @ rho).astype(int) % 3
    assert sorted(m) == [0, 1, 2]
    out = {}
    for a, k in itertools.product(range(3), range(3)):
        if (a, k) == (0, 0):
            continue
        N = su3(tau, z, [*ws, *al, *-al, np.zeros(2)], a, k)
        Z, n2 = N[-1], (abs(N[-1])**2).sum(0)
        Fj = np.array([sum(OM**(-j * m[i]) * N[i] for i in range(3)) / 3 for j in range(3)])
        ab = np.sqrt((abs(Fj)**2).sum(1) / n2)
        cu = (Fj**3).sum(1) / (Z**3).sum(0)
        pr = [(N[q:q + 3].sum(0) / 3 * Z.conj()).sum(0) / n2 for q in (3, 6)]
        out[a, k] = ab, cu, pr[0], pr[1]
    return out


# ---------------------------------------------------------------- SO(8) inside E6 in the frame where t^3 is a shift
_d4 = {}


def d4():
    """{s: shift of t^3, cur: {(plane, sign): (roots, |c|^2)}}"""
    if _d4:
        return _d4
    R = T12.right()
    r6, n = R["r6"], len(R["r6"])
    S = np.linalg.inv(R["inv"].T)
    co = np.round(r6 @ np.linalg.inv(S)).astype(int)
    eps = np.tril(np.round(S @ S.T).astype(int), -1) + np.eye(6, dtype=int)
    key = {tuple(c): i for i, c in enumerate(co)}
    f = np.zeros((n + 6, n + 6, n + 6))                                     # [a, b] = f[a, b, c] c
    dag = np.zeros((n + 6, n + 6))
    for a in range(n):
        for h in range(6):
            f[n + h, a, a], f[a, n + h, a] = r6[a, h], -r6[a, h]
        for b in range(n):
            t, e = tuple(co[a] + co[b]), (-1)**int(co[a] @ eps @ co[b])
            if t in key:
                f[a, b, key[t]] = e
            elif not any(t):
                f[a, b, n:] = r6[a] * e
                dag[a, b] = e
    dag[n:, n:] = np.eye(6)
    ad = lambda v: np.einsum("abc,a->cb", f.astype(complex), v)
    vec = {q: np.r_[c, np.zeros(6)] for q, c in R["cur"].items()}
    A = np.vstack([ad(vec[3, 1]), ad(vec[3, -1])])
    _, sv, vt = np.linalg.svd(A)
    B = vt[(sv > 1e-8).sum():]                                              # SO(8) + the plane
    pl = np.array([vec[3, 1], vec[3, -1]])
    B = B - (B @ np.linalg.pinv(pl)) @ pl
    u, sv, vt = np.linalg.svd(B)
    B = vt[:(sv > 1e-8).sum()]
    assert len(B) == 28
    gr = np.r_[R["gr"], np.zeros(6)]
    one = np.diag((gr % 12 == 0).astype(float))                             # fixed by t itself: a plane, regular in SO(8); so t turns the Cartan chosen here
    u, sv, vt = np.linalg.svd(B @ one)
    Bt = vt[:(sv > 1 - 1e-8).sum()]
    assert len(Bt) == 2
    rg = np.random.default_rng(4)

    def split(y):
        y = y + y.conj() @ dag                                              # hermitian
        M = B @ ad(y) @ B.T
        assert np.abs(M - M.conj().T).max() < 1e-9
        return np.linalg.eigh(M)
    w, U = split(rg.normal(size=2) @ Bt)
    H = U[:, abs(w) < 1e-8].T @ B
    assert len(H) == 4
    hh = np.vstack([H + H.conj() @ dag, 1j * (H - H.conj() @ dag)])         # hermitian basis of the Cartan
    G = np.real(hh @ hh.conj().T)
    ew, ev = np.linalg.eigh(G)
    h4 = (ev[:, ew > 1e-8] / np.sqrt(ew[ew > 1e-8])).T @ hh
    assert len(h4) == 4
    w, U = split(rg.normal(size=4) @ h4)
    v = U[:, abs(w) > 1e-8].T @ B                                           # one-dimensional root spaces
    assert len(v) == 24
    roots = np.array([[np.real(e.conj() @ (np.einsum("abc,a->cb", f.astype(complex), h) @ e)) for h in h4] for e in v])
    assert np.abs((roots**2).sum(1) - 2).max() < 1e-7
    # orthonormal frame +-e_i +-e_j
    G = np.round(roots @ roots.T).astype(int)
    found = False
    sh = np.array([np.real(v[i].conj() @ np.diag(gr % 4 / 4) @ v[i]) for i in range(24)])   # turn of each root under t^3
    from itertools import permutations
    hgt = np.random.default_rng(5).normal(size=4)
    P = roots[roots @ hgt > 0]
    simp = np.array([p for p in P if not any(np.abs(P - (p - q)).max(1).min() < 1e-6 for q in P)])
    mid = next(i for i in range(4) if (np.round(simp @ simp[i]) == -1).sum() == 3)
    out_ = [i for i in range(4) if i != mid]
    D = np.array([z for z in itertools.product(range(-3, 4), repeat=4) if sum(z) % 2 == 0], float)
    W = np.array([np.array(p)[:, None] == np.arange(4) for p in permutations(range(4))], float)
    sig = [np.diag(s) for s in itertools.product((1, -1), repeat=4) if np.prod(s) == 1]
    WW = np.array([a @ b for a in W for b in sig])
    for o in permutations(out_):
        std = np.array([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]], float)
        src = simp[[o[0], mid, o[1], o[2]]]
        T = np.linalg.solve(src, std)                                       # roots @ T = standard
        rs = roots @ T
        sv_ = np.array([sh[np.abs(rs - q).max(1).argmin()] for q in std])
        s0 = np.linalg.solve(std, sv_)
        for d in range(4):                                                  # s0 is fixed up to weights; the gluing wants s0 in W(SH4) + roots
            for q in WW @ K.SH4:
                x = s0 + DC[d] - q
                if whole(x).all() and round(x.sum()) % 2 == 0:
                    found, s = True, s0 + DC[d]
                    break
            if found:
                break
        if found:
            break
    assert found
    x = D + s
    s = x[(x**2).sum(1).argmin()]
    cur = {}
    for (p_, g), c in vec.items():
        if p_ != 3:
            cc = (v.conj() @ c)
            assert abs((abs(cc)**2).sum() - 1) < 1e-8
            k = abs(cc) > 1e-9
            cur[p_, g] = np.round(rs[k]), abs(cc[k])**2
            assert whole(rs[k] @ s - g * T12.TURN[p_] / 4).all()
    _d4.update(s=s, cur=cur, f=f, eps=eps, S=S, vec=vec)
    return _d4


def so8class(th, d, shift, be, p):
    """class d of D4, moved by shift"""
    out = 0
    hf = 0 if d < 2 else .5
    sg = {0: 1, 1: -1, 2: 1, 3: -1}[d]
    for ep in (0, 1):
        t = 1.
        for i in range(4):
            t = t * th(shift[i] + hf, be[i] + ep / 2, p[i]) * np.exp(-1j * PI * ep * shift[i])
        out = out + t / 2 * sg**ep
    return out


# ---------------------------------------------------------------- a string at a point
class Point:
    def __init__(self, name, ids, ang="0", eta=K.CORNER):
        with contextlib.redirect_stdout(io.StringIO()):
            self.s, self.Q, _ = F.load(name)
        s = self.s
        T12.string = lambda *_: s
        self.S = E.Loop(s)
        self.al = self.Q.p[[int(i) for i in ids.split(",")]]
        self.be = (self.al[0] - self.al[1]) / 3
        self.eta, self.ang = eta, np.radians(float(ang))
        self.R = T12.right()
        r6 = self.R["r6"]
        _, _, e6, c6, _ = L20.T10.lat()
        self.wt = [np.zeros((1, 6)), e6[c6 == 1], e6[c6 == 2]]
        self.r6 = r6
        self.pl = lambda u: u @ np.linalg.solve(np.array([X.A1, X.A2]), self.al[[1, 0]])  # plane coordinates to charges: class j has be . u = 2 j / 3

    def grid(self, tau, z):
        self.memo = {}
        self.tau, self.z = tau, z
        self.lt, self.rt = L20.Theta(tau, z), L20.Theta(-tau.conj(), -z.conj())
        self.turn = turned(tau, z)
        self.thj = [sum(np.exp(1j * PI * tau * q) for q in (X.cu(j)**2).sum(1) if q < 20) for j in range(3)]
        self.E = L20.theta1(z + 1e-30, tau)
        w = np.exp(2j * PI * z)
        with np.errstate(all="ignore"):
            pe = L20.pe(z, tau) + PI / tau.imag
            self.prop = np.where(abs(z) > 1e-12, self.E**2 * pe, 1.)
        del w

    def near(self, g, a, n, extra=1e-6):
        """vectors of norm n of class g of E6 moved by a x"""
        v = self.wt[g][0] + a * self.R["x"]
        while True:
            y = v + self.r6
            i = (y**2).sum(1).argmin()
            if (y[i]**2).sum() > (v**2).sum() - 1e-9:
                break
            v = y[i]
        key, new = {tuple(np.round(72 * v).astype(int)): v}, [v]
        while new:
            nx = []
            for v in new:
                for y in v + self.r6:
                    k = tuple(np.round(72 * y).astype(int))
                    if y @ y < n + 1.01 and k not in key:
                        key[k] = y
                        nx.append(y)
            new = nx
        return np.array([v for v in key.values() if abs(v @ v - n) < 1e-5])

    def pic12(self, P, r):
        """planes 1, 2 of the supercurrent on exp i (P, r): [(P', r', weight)]"""
        out = []
        for (p, g), c in self.R["cur"].items():
            if p == 3:
                continue
            e = np.zeros(4)
            for h in (1, -1):
                e[p] = h
                if not whole(self.r6[abs(c) > 1e-9][0] @ self.R["x"] + h * T12.TURN[p] / 12):
                    continue
                for i in np.flatnonzero(abs(c) > 1e-9):
                    x = self.r6[i] @ P + e @ r
                    assert x > -1.5
                    if abs(x + 1) < 1e-6:
                        out.append((P + self.r6[i], r + e, c[i]**2))
        return out

    def pic4(self, p4, r):
        """the same in the frame where t^3 is a shift"""
        out = []
        for (p, g), (b, c) in d4()["cur"].items():
            for h in (1, -1):
                if not whole(g * T12.TURN[p] / 12 + h * T12.TURN[p] / 12):
                    continue
                e = np.zeros(4)
                e[p] = h
                for q, w in zip(b, c, strict=True):
                    x = q @ p4 + e @ r
                    if abs(x + 1) < 1e-6:
                        out.append((p4 + q, r + e, w))
        return out

    # ---- turned sectors
    def rot_left(self, p):
        self.lt.memo.clear()
        A = self.S.lefts(self.lt, p @ self.S.FL)
        return {q: v for q, v in A.items() if q[0] % 3 or q[1] % 3}

    def rot_right(self, Ps):
        S = self.S
        out = {}
        for a, aa, k in S.pairs():
            if a % 3 == 0 and k % 3 == 0:
                continue
            for g in range(3):
                out[a, k, g] = sum(w * S.e6(self.rt, g, aa * S.X, -k * S.X, P @ S.FR) * S.so8(self.rt, aa * S.v, -k * S.v, r) for P, r, w in Ps)
        return out

    def phase(self, p, P, r, aa):
        s, x = self.s, self.R["x"]
        return p @ s.v - x @ P - W3 @ r + aa * (x @ x + W3 @ W3 - s.V2) / 2

    # ---- sectors of t^3
    def sixteen(self, p, u0, right, planes=1, eta=None, v0=0.):
        """left insertion p (without the plane) and u0 (complex, in the plane after the boost); right = list of (p4, r, weight); planes = function of (l, r) of the vectors of the plane, or 1"""
        S, s, tau, z = self.S, self.s, self.tau, self.z
        sh = d4()["s"]
        D = self.tilted(u0, planes, self.eta if eta is None else eta, v0)
        o, out = S.FL, 0
        pp, V, be = p @ o, S.V, self.be @ o
        self.lt.memo.clear()
        for a in range(0, 12, 3):
            aa = a if a <= 6 else a - 12
            for k in range(0, 12, 3):
                w = np.exp(2j * PI * k * aa * (W3 @ W3 - s.V2) / 2) * np.exp(2j * PI * k * aa / 9 * (sh @ sh) / 2) / 12
                R = [sum(c * so8class(self.rt, d, aa / 3 * sh, -k / 3 * sh, q) * S.so8(self.rt, aa * S.v, -k * S.v, r) for q, r, c in right) for d in range(4)]
                e = []
                for l in range(3):
                    b = k * V + l * be
                    t = S.e8(self.lt, aa * V[:8], b[:8], pp[:8]) * S.e8(self.lt, aa * V[8:16], b[8:16], pp[8:16])
                    e.append([t * S.e6(self.lt, g, aa * V[16:], b[16:], pp[16:]) for g in range(3)])
                for g, j in itertools.product(range(3), range(3)):
                    L = sum(e[l][g] * np.exp(-2j * PI * l * j * 2 / 3) for l in range(3)) / 3 / self.thj[j]
                    out = out + w * L * sum(R[d] * D[j, g, d] for d in range(4))
        return out

    def tilted(self, u0, planes, eta, v0=0., cut=17.):
        key = round(complex(u0).real, 6), round(complex(u0).imag, 6), planes, eta, complex(v0), id(self.z)
        self.memo = getattr(self, "memo", {})
        if key in self.memo:
            return self.memo[key]
        c, h, ph = np.cosh(eta), np.sinh(eta), np.exp(1j * self.ang)
        m, out = cut * np.exp(2 * eta), {}
        tau, z = self.tau, self.z
        for j, g, d in itertools.product(range(3), range(3), range(4)):
            u, v = cx(X.cu(j)), cx(X.cv(g, d))
            u, v = u[abs(u)**2 < m][:, None], v[abs(v)**2 < m][None]
            l, r = c * u + h * ph * v, c * v + h * ph.conjugate() * u
            k = abs(l)**2 + abs(r)**2 < cut
            l, r = l[k], r[k]
            t = 0
            for o in range(0, len(l), 200):
                x, y = l[o:o + 200], r[o:o + 200]
                b = np.exp(1j * PI * (np.multiply.outer(tau, abs(x)**2) - np.multiply.outer(tau.conj(), abs(y)**2)) + 2j * PI * np.multiply.outer(z, (x * np.conj(u0)).real) - 2j * PI * np.multiply.outer(z.conj(), (y * np.conj(v0)).real))
                if planes != 1:
                    b = b * (self.prop.conj()[:, None] - 2 * PI**2 * np.multiply.outer(self.E.conj()**2, abs(y)**2))
                if planes == 3:
                    b = b * (self.prop[:, None] - 2 * PI**2 * np.multiply.outer(self.E**2, abs(x)**2))
                t = t + b.sum(1)
            out[j, g, d] = t
        self.memo[key] = out
        return out

    # ---- fields
    def plain(self, i):
        """scalar of box 0 or 6 without charge in the plane: (zero picture, picture -1) as (same image, other images)"""
        Q, v = self.Q, self.Q.vec(i)
        assert np.abs(Q.p[i] @ self.al.T).max() < 1e-6 and Q.sec[i][0] % 3 == 0
        aa = int(Q.sec[i][0])
        aa = aa if aa <= 6 else aa - 12
        P, r = v[:6], v[6:]
        # vec is a vector of E6 already
        third = abs(abs(r[3]) - 1) < 1e-6
        zero = [(P + self.r6[q], np.zeros(4), c[q]**2) for (pl, g), c in self.R["cur"].items() if pl == 3 and whole(self.r6[abs(c) > 1e-9][0] @ self.R["x"] - r[3] * 4 / 12) for q in np.flatnonzero(abs(c) > 1e-9)] if third else self.pic12(P, r)
        A = self.rot_left(Q.p[i])
        out = []
        for Ps in (zero, [(P, r, 1.)]):
            n = sum(w for *_, w in Ps)
            assert abs(n - 1) < 1e-6, n
            B = self.rot_right(Ps)
            out.append(sum(A[q] * B[q] for q in A))
        if third:
            new = [self.sixteen(Q.p[i], 0., [(np.zeros(4), np.zeros(4), 1.)], 2), self.sixteen(Q.p[i], 0., [(np.zeros(4), r, 1.)])]
        else:
            tab = []
            for d, p4 in self.fours(aa, r):
                ph = 3 * self.s.v @ Q.p[i] - 3 * W3 @ r - p4 @ d4()["s"] + 3 * aa * (W3 @ W3 - self.s.V2) / 2 + aa / 3 * (d4()["s"] @ d4()["s"]) / 2
                if whole(ph) and d == 0:
                    tab.append(p4)
            if len(tab) > 1:                                                # told apart by t itself: compared with the program of the origin, sectors of t^3, two points
                new, keep = [], (self.tau, self.z, self.lt, self.rt, self.turn, self.thj, self.E, self.prop, self.memo)
                self.grid(np.array([.13 + 1.02j, -.2 + 1.1j]), np.array([.21 + .17j, .4 + .3j]))
                X_ = [self.sixteen(Q.p[i], 0., self.pic4(p4, r), eta=0.) for p4 in tab]
                L_, S = self.S.lefts(self.lt, Q.p[i] @ self.S.FL), self.S
                ref = sum(L_[a_, k, g] * sum(w * S.e6(self.rt, g, b_ * S.X, -k * S.X, x @ S.FR) * S.so8(self.rt, b_ * S.v, -k * S.v, y) for x, y, w in zero) for a_, b_, k in S.pairs() if a_ % 3 == 0 and k % 3 == 0 for g in range(3))
                er = [np.abs(x / ref - 1).max() for x in X_]
                self.say = "choice " + str(np.round(er, 8))
                assert min(er) < 1e-6, er
                tab = [tab[int(np.argmin(er))]]
                self.tau, self.z, self.lt, self.rt, self.turn, self.thj, self.E, self.prop, self.memo = keep
            new = []
            for what in (0, 1):
                l = [x for p4 in tab for x in (self.pic4(p4, r) if what == 0 else [(p4, r, 1.)])]
                n = sum(w for *_, w in l)
                assert abs(n - len(tab)) < 1e-6
                new.append(self.sixteen(Q.p[i], 0., [(a, b, c / n) for a, b, c in l]))
        return [(out[w] + new[w], 0 * out[w]) for w in (0, 1)]

    def fours(self, aa, r):
        n = 1 - r @ r
        D = np.array([z for z in itertools.product(range(-3, 4), repeat=4) if sum(z) % 2 == 0], float)
        out = []
        for d in range(4):
            x = D + DC[d] + aa // 3 * d4()["s"]
            out += [(d, q) for q in x[abs((x**2).sum(1) - n) < 1e-5]]
        return out

    def found(self):
        """scalars of the corner with momentum in the plane: [(box, R, r, g, j, d, u0 after the boost, p4)], d = 1"""
        s, out = self.s, []
        c, h, ph = np.cosh(self.eta), np.sinh(self.eta), np.exp(1j * self.ang)
        sh = d4()["s"]
        for a in (0, 6):
            for g, j, R, m in K.rest(s, self.al, a):
                for d in range(4):
                    u, v = cx(X.cu(j)), cx(X.cv(g, d))
                    u, v = u[abs(u)**2 < 9][:, None], v[abs(v)**2 < 9][None]
                    i, _ = np.nonzero((abs(c * v + h * ph.conjugate() * u) < 1e-5) & (abs(abs(u)**2 - abs(v)**2 + m - 2) < 2e-3))
                    for q in i:
                        N = np.array(list(itertools.product(range(-2, 3), repeat=4)), float) - np.round(a * W3)
                        rr = N[N.sum(1) % 2 == 1] + a * W3
                        for r in rr[((rr**2).sum(1) < 1.001) & (abs(rr[:, 0]) < .1)]:
                            for e, p4 in self.fours(a, r):
                                f = 3 * s.v @ (R + j * self.be) - 3 * W3 @ r - p4 @ sh + 3 * a * (W3 @ W3 - s.V2) / 2 + a / 3 * (sh @ sh) / 2
                                if e == d and whole(f):
                                    out.append((a, R, r, g, j, d, u[q, 0], p4))
        return out

    def images(self, A, Bs, nu, delta, cube=None):
        """put the three images together: A[m], B[m'] tables of the turned sectors, nu[m, m'] = turn of the product in thirds; delta = what u^2 and v^2 lose; returns (j = 0, j = 1 + 2)"""
        T = {}
        for m, mm in itertools.product(range(3), range(3)):
            for q in A[m]:
                k = q[0] % 3, q[1] % 3
                if k not in T:
                    T[k] = np.zeros((3, len(self.tau)), complex)
                T[k][nu[m, mm]] += A[m][q] * Bs[mm][q] / 9
        out = [0, 0]
        for k, t in T.items():
            ab, cu, _, pr = self.turn[k]
            pr = self.pr_right(k) if cube else None
            for j in range(3):
                c = sum(OM**(-j * n) * t[n] for n in range(3)) * ab[j]**(-3 * delta)
                if cube:
                    c = c * cu[j]
                    if cube == 2:
                        c = c * pr * OM**(-j * self.sign)
                out[j > 0] = out[j > 0] + c
        return out

    sign, hand = 0, 1
    loss = 1.                                                              # part of u^2 - u'^2 = 1/3 lost at the point

    def pr_right(self, k):
        return np.conj(self.turn[k][2 if self.chir > 0 else 3])

    def six(self, f):
        """new scalar of box 6: the three images as states of the origin"""
        a, R, r, g, j, d, u0, p4 = f
        u = X.cu(j)
        u = u[(u**2).sum(1) < .7]
        assert len(u) == 3 and abs(R @ R - 5 / 3) < 2e-3
        p = [R + self.pl(x) for x in u]
        P6 = self.near(g, a, 5 / 6)
        assert len(P6) == 6, len(P6)
        P6 = [P for P in P6 if whole(3 * self.phase(p[0], P, r, a))]
        assert len(P6) == 3, len(P6)
        nu = {(m, n): int(round(3 * self.phase(p[m], P6[n], r, a))) % 3 for m in range(3) for n in range(3)}
        assert sorted(nu[0, n] for n in range(3)) == [0, 1, 2]
        A = [self.rot_left(x) for x in p]
        out = []
        for what in (0, 1):
            l = [self.pic12(P, r) if what == 0 else [(P, r, 1.)] for P in P6]
            n = [sum(w for *_, w in x) for x in l]
            assert np.abs(np.array(n) - 1).max() < 1e-6, n
            B = [self.rot_right(x) for x in l]
            out.append(self.images(A, B, nu, self.loss / 3))
            right = self.pic4(p4, r) if what == 0 else [(p4, r, 1.)]
            assert abs(sum(w for *_, w in right) - 1) < 1e-6
            v0 = -np.exp(-1j * self.ang) * u0 / np.sqrt(2)
            e = np.exp(1j * self.ang)
            b, bv = np.cosh(self.eta) * u0 + np.sinh(self.eta) * e * v0, np.cosh(self.eta) * v0 + np.sinh(self.eta) * e.conjugate() * u0
            if os.environ.get("SW") and what == 0:
                print("charges after the boost", abs(b)**2, abs(bv)**2, "p4", p4, "class", d, "u0, v0", u0, v0)
            out[-1][0] = out[-1][0] + self.sixteen(R, b, right, v0=bv)
        return out

    def v0(self, u):
        return -np.tanh(self.eta) * np.exp(-1j * self.ang) * u

    def beta(self, f):
        a, R, r, g, j, d, u0, p4 = f
        assert a == 0 and abs(R @ R - 2 / 3) < 2e-3 and abs(abs(r[3]) - 1) < 1e-6 and g
        u = X.cu(j)
        u = u[(u**2).sum(1) < .7]
        p = [R + self.pl(x) for x in u]
        st = self.singlets(g)                                                # [(turn, weights |n_P|^2, P)]
        nu = {(m, n): int(round(3 * (p[m] @ self.s.v - st[n][0] - W3 @ r))) % 3 for m in range(3) for n in range(3)}
        for m in range(3):
            assert whole(3 * (p[m] @ self.s.v - st[0][0] - W3 @ r))
        A = [self.rot_left(x) for x in p]
        self.chir = r[3] * self.hand
        out = []
        b = np.cosh(self.eta) * u0 + np.sinh(self.eta) * np.exp(1j * self.ang) * self.v0(u0)
        for what in (0, 1):
            rr = np.zeros(4) if what == 0 else r
            B = [self.rot_right([(P, rr, w) for P, w in zip(x[2], x[1], strict=True) if w > 1e-9]) for x in st]
            out.append(self.images(A, B, nu, 4 / 3, 2 if what == 0 else 1))
            out[-1][0] = out[-1][0] + self.sixteen(R, b, [(np.zeros(4), rr, 1.)], 2 if what == 0 else 1)
        return out

    def singlets(self, g):
        """the three states of the 27 (class g) without charge under SO(8), by their turn"""
        o = d4()
        P = self.near(g, 0, 4 / 3)
        assert len(P) == 27
        q = np.round((P - P[0]) @ np.linalg.inv(o["S"])).astype(int)
        al = np.round(self.r6 @ np.linalg.inv(o["S"])).astype(int)
        at = {tuple(x): i for i, x in enumerate(q)}
        M = np.zeros((27, 27))
        c = self.R["cur"][3, 1]
        for i in np.flatnonzero(abs(c) > 1e-9):
            for n in range(27):
                k = at.get(tuple(q[n] + al[i]))
                if k is not None:
                    M[k, n] = c[i] * (-1)**int(al[i] @ o["eps"] @ q[n])
        w, U = np.linalg.eigh(M @ M.T)
        assert np.abs(M @ M.T - M.T @ M).max() < 1e-9
        U = U[:, abs(w - 2 / 3) < 1e-6]
        assert U.shape[1] == 3, w
        tn = P @ self.R["x"]
        pr = U @ U.T
        out = []
        cl = np.round(12 * tn).astype(int) % 12
        for x in sorted(set(cl)):
            k = cl == x
            e, v = np.linalg.eigh(pr[np.ix_(k, k)])
            for i in np.flatnonzero(e > .5):
                out.append((tn[k][0], v[:, i]**2, P[k]))
        assert len(out) == 3
        return out

    def modulus(self):
        """the modulus itself: d X (left plane) x d X (plane 3)"""
        o, z0, e3 = np.zeros(33), np.zeros(4), np.array([0, 0, 0, 1.])
        A = self.rot_left(o)
        out = []
        for what in (0, 1):
            B = self.rot_right([(np.zeros(6), z0 if what == 0 else e3, 1.)])
            t = [0, 0]
            for q in A:
                k = q[0] % 3, q[1] % 3
                w = self.turn[k][2 if self.chir > 0 else 3]
                t[0] = t[0] + A[q] * B[q] * w * (self.pr_right(k) if what == 0 else 1)
            t[0] = t[0] + self.sixteen(o, 0., [(z0, z0 if what == 0 else e3, 1.)], 3 if what == 0 else 4)
            out.append(t)
        return out

    chir = 1


class Cells(L20.Grid):
    """the grid of build_loop20 with eight more points for the odd power between different images"""
    def __init__(self, n1=8, n2=16, tail=3., **kw):
        super().__init__(n1, n2, tail, **kw)
        ring = np.array([r * np.exp(1j * PI * q / 4) for r in (.01, .02) for q in range(4)])
        z = self.z.reshape(-1, self.n)
        self.main = z.size
        self.nt = len(self.T)
        self.zall = np.r_[self.z, np.tile(ring, self.nt)]
        self.tall = np.r_[self.tau, np.repeat(self.T, 8)]
        self.ring = ring

    def join(self, zero, minus):
        """masses from ((j = 0, j = 1 + 2) in the zero picture, same in picture -1)"""
        (A, B), (Ak, _) = zero, minus
        cut = self.main
        B = np.zeros(len(self.zall), complex) + B
        m, c, mm, cc = self.total(A[:cut], Ak[:cut])
        # between different images
        Bn, Br = B[:cut].reshape(-1, self.n)[:, 4:], B[cut:].reshape(-1, 8)
        zz, t = self.z.reshape(-1, self.n)[:, 4:], self.T
        s2 = zz.imag / t.imag[:, None]
        s1 = zz.real - t.real[:, None] * s2
        s1 = s1 - np.round(s1)
        zc = s1 + t[:, None] * s2
        th = np.abs(L20.theta1(np.tile(self.ring, self.nt), np.repeat(t, 8))).reshape(-1, 8)**-4.
        y = Br * th * abs(self.ring)**3
        fit = np.array([np.ones(8), self.ring**2, self.ring.conj()**2, abs(self.ring)**2]).T
        k = np.linalg.lstsq(fit, y.T, rcond=None)[0]                         # 4 x taus
        sub = abs(zc)**-3. * (k[0][:, None] + k[1][:, None] * zc**2 + k[2][:, None] * zc.conj()**2 + k[3][:, None] * abs(zc)**2)
        an = (np.arange(4000) + .5) / 4000 * 2 * PI
        x = np.cos(an)[None] - t.real[:, None] * np.sin(an)[None] / t.imag[:, None]
        R = .5 / np.maximum(abs(x), abs(np.sin(an)[None] / t.imag[:, None]))
        fp = 2 * PI * (-k[0] * (1 / R).mean(1) + (R * (k[3][:, None] + k[1][:, None] * np.exp(2j * an) + k[2][:, None] * np.exp(-2j * an))).mean(1)) / t.imag
        J = t.imag * ((self.th * Bn - sub).mean(1) + fp) / PI**2 / self.eta
        return -(mm + cc + J).real / (128 * PI**4), float(np.abs(k[0]).max())


def full(P, f, tau, z):
    """the whole two-point function, both pictures, with the prime forms"""
    P.grid(tau, z)
    P.memo = {}
    zero, _ = f()
    return (zero[0] + zero[1]) * abs(P.E)**-4. / (tau.imag * L20.eta(tau)**24 * L20.eta(tau).conj()**12)


def invariant(P, f, say):
    t, z = .13 + 1.02j, .21 + .17j
    T = np.array([t, t, t, t + 1, -1 / t, t])
    Z = np.array([z, z + 1, z + t, z, z / t, -z])
    v = full(P, f, T, Z)
    v[4] /= abs(t)**4
    print("   ", say, "| f(z) =", np.round(v[0], 5), "| ratios z + 1, z + tau, tau + 1, -1 / tau, -z:", " ".join(f"{x:.5f}" for x in v[1:] / v[0]), flush=True)


def label(P, f):
    rep = K.names(P.s)[0]
    return ("box", f[0], *rep(f[1]), "r", tuple(np.round(f[2][1:], 2).tolist()))


def new(P):
    """one new scalar of each kind (one hand)"""
    out = collections.OrderedDict()
    for f in P.found():
        if f[5] < 2:
            out.setdefault((label(P, f)[1:4], round(float(f[1] @ P.s.v), 4), label(P, f)[5:]), f)
    return out


def fields(P, what):
    """[(name, function)]: modulus, beta, new:REP (new scalars of box 6; the two hands of 15-bar are the conjugates of those of 15), numbers = scalars of the origin"""
    N = list(new(P).values()) if "new" in what or "beta" in what else []
    todo, seen, hide = [], set(), None
    for w in what.split(","):
        if w == "modulus":
            todo.append((w, P.modulus))
        elif w == "beta":
            f = next(f for f in N if f[0] == 0 and abs(f[1] @ f[1] - 2 / 3) < 2e-3 and f[2][3] > .9)
            todo.append((w, lambda f=f: P.beta(f)))
        elif w.startswith("new"):
            for f in N:
                l = label(P, f)
                if hide is None:                                            # charges outside the forces of the corner
                    G = np.vstack([P.s.roots[np.abs(P.s.roots @ P.al.T).max(1) < 1e-6]] + [g[1] for g in N if g[0] == 0 and abs(g[1] @ g[1] - 2 / 3) < 2e-3 and abs(g[2][3]) > .9])
                    hide = np.eye(33) - np.linalg.pinv(G) @ G
                c = np.round(f[1] @ hide * np.sign(f[2][1] or 1), 3) + 0.
                l = *l, tuple(c[abs(c) > 0])
                if f[0] == 6 and abs(f[1] @ f[1] - 5 / 3) < 2e-3 and l[2] == w.split(":")[1] and l not in seen and (len(w.split(":")) < 3 or w.split(":")[2] == ("+" if f[2][1] > 0 else "-")):
                    seen.add(l)
                    todo.append((" ".join(map(str, l[:-1])) + f" kind {len(seen)}", lambda f=f: P.six(f)))
        else:
            i = int(w)
            todo.append((f"scalar {i} box {P.Q.sec[i][0]} rule at the origin {F.U * sum(E.parts(P.Q, i)):.4f}", lambda i=i: P.plain(i)))
    return todo


ROWS = (2., 2.25, 2.5, 2.75, 3., 3.25)


def mass(name, ids, ang, what, n1="8", n2="12", nx="5", ny="3", NX="6", NY="5", tail="3", d="6e-3"):
    """integral up to the cut-off, and the average over tau1 at the heights ROWS, from which the tail is read"""
    P, t0 = Point(name, ids, ang), time.time()
    old, Y = L20.points, float(tail)

    def pts(**kw):
        T, W = old(nx=int(nx), ny=int(ny), NX=int(NX), NY=int(NY), Y=Y)
        r = np.array([(i + .5) / 6 - .5 + 1j * y for y in ROWS for i in range(6)])
        return np.r_[T, r], np.r_[W, 0 * r.real]
    L20.points = pts
    G = Cells(int(n1), int(n2), Y)
    L20.points = old
    G.W[-12:] = 0
    e = float(d) / G.d
    z = G.z.reshape(-1, G.n)
    z[:, 1:4] *= e
    G.d, G.z = float(d), z.ravel()
    G.zall[:G.main] = G.z
    P.grid(G.tall, G.zall)
    for say, f in fields(P, what):
        f, mk = G.join(*f())
        r = f[-12 - 6 * len(ROWS):-12].reshape(-1, 6).mean(1)
        m = (f * G.W).sum()
        print(name, say, "| up to", tail, round(m, 6), "constant tail", round(m + r[ROWS.index(Y)] / Y, 6), "| heights", " ".join(f"{y}:{x:.5f}" for y, x in zip(ROWS, r, strict=True)), "| odd power", round(mk, 3), "| grid", n1, n2, nx, ny, NX, NY, d, "|", round(time.time() - t0), "s", flush=True)


def kinds(name, ids, ang="0"):
    P = Point(name, ids, ang)
    for k, n in sorted(C(label(P, f) for f in new(P).values()).items(), key=str):
        print("   ", *k, n)


def check(name, ids, ang="0", part="old,modulus,new"):
    P = Point(name, ids, ang)
    print(name, ids, "shift of t^3 in SO(8)", d4()["s"], "square", d4()["s"] @ d4()["s"], {k: len(v[0]) for k, v in d4()["cur"].items()}, flush=True)
    t, z = np.array([.13 + 1.02j, -.2 + 1.1j]), np.array([.21 + .17j, .4 + .3j])
    # the sixteen sectors at the origin against the program of the origin
    P.grid(t, z)
    Q = P.Q
    ok = [i for i in range(len(Q.p)) if Q.sec[i][0] in (0, 6) and np.abs(Q.p[i] @ P.al.T).max() < 1e-6]
    for box, pl in ((0, 1), (0, 2), (0, 3), (6, 0)):
        i = next((i for i in ok if Q.sec[i][0] == box and (pl == 0 or abs(abs(Q.vec(i)[6 + pl]) - 1) < 1e-6)), None)
        if i is None or "old" not in part:
            continue
        P.grid(t, z)
        e, P.eta, P.memo = P.eta, 0., {}
        a = P.plain(i)
        P.eta, P.memo = e, {}
        PP, w = Q.picture(i)
        b = P.S.total(t, z, Q.p[i] @ P.S.FL, [(np.r_[q[:6] @ P.S.FR, q[6:]], x) for q, x in zip(PP, w, strict=True)])
        v = Q.vec(i)
        c = P.S.total(t, z, Q.p[i] @ P.S.FL, [(np.r_[v[:6] @ P.S.FR, v[6:]], 1.)])
        print("    origin, scalar", i, "box", box, "plane", pl, "| two programs, zero picture", np.round(a[0][0] / b, 6), "picture -1", np.round(a[1][0] / c, 6), getattr(P, "say", ""), flush=True)
        invariant(P, lambda i=i: P.plain(i), f"corner, scalar {i}")
    for c in (1, -1) if "modulus" in part else ():
        P.chir = c
        invariant(P, P.modulus, f"corner, modulus (chirality {c})")
    N = new(P) if "new" in part else {}
    print("    kinds of new scalars", len(N))
    done = set()
    for f in N.values():
        k = f[0], tuple(np.round(f[2], 2)), round(f[1] @ f[1], 2)
        if k in done:
            continue
        done.add(k)
        try:
            if f[0] == 6 and abs(f[1] @ f[1] - 5 / 3) < 2e-3:
                invariant(P, lambda f=f: P.six(f), f"corner, new {label(P, f)}")
            elif f[0] == 0 and abs(f[1] @ f[1] - 2 / 3) < 2e-3 and abs(f[2][3]) > .9:
                for sg in (1, -1):
                    P.hand = sg
                    invariant(P, lambda f=f: P.beta(f), f"corner, new {label(P, f)} sign {sg}")
        except AssertionError as e:
            import traceback
            print("    fails", label(P, f), traceback.extract_tb(e.__traceback__)[-1].line, e, flush=True)


if __name__ == "__main__":
    t0 = time.time()
    {"check": check, "mass": mass, "kinds": kinds}[sys.argv[1]](*sys.argv[2:])
    print("time", round(time.time() - t0), "s")
