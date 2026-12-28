# ruff: noqa: E501, E741
r"""One-loop masses of charged scalars from the two-point function on the torus, without rotating the lattice  (task origin-23, second method for origin22_mass.py).

Every string of origin22 is a sum over one Lorentzian lattice {p = (p_L; u, r)} (22 left, 10 right directions, all bosonised).  A massless scalar is (w; k0), w^2 = 2, k0^2 = 1.
In the other picture its right factor is K = sum of e(k.X), k = k0 + f, k^2 = 2, f = the vectors of the supercurrent (+-e_b ; +-e_a +- e_a').  Then, at zero momentum,
    m^2 = -(1/2) int d^2 tau / y^3 (y/pi^2) int d^2 z  sum_k |c_k|^2 sum_p (+-) q^(p_L^2/2) conj(q)^(p_R^2/2) e(z w.p_L - conj(z) k.p_R) |theta_1'(0)/theta_1(z)|^4 / (eta^24 conj(eta)^12).
With m = w.p_L and n = k.p_R (m - n whole) the z integral gives a table J[m mod 4, n mod 4](tau) that no longer knows the string.
Left sums: p in cosets delta of L_inv; sum over delta of 1, m, m^2 are modular forms of weight 11, 12, 13 for Gamma(4) = polynomials in theta_3(2 tau), theta_2(2 tau); fixed by the vectors of norm <= TOP
and by the covariance under tau -> -1/tau of the whole set.  Units: MASS of origin22_mass.
"""
import itertools
from functools import cache
from math import comb

import numpy as np
from numpy.polynomial.legendre import leggauss
from origin22_half import dvec

PI = np.pi
MASS = 3 / (2 * PI**2)
TOL = 1e-6


# ---------------------------------------------------------------- z integral
def th1(z, t, n=9):
    k = np.arange(-n, n + 1) + .5
    return -1j * np.tensordot((-1.)**(k - .5) * np.exp(1j * PI * t * k * k), np.exp(2j * PI * np.multiply.outer(k, z)), (0, 0))


def vt(z, t):
    """theta_mu(z) = sum over m = mu + 4 Z of q^(m^2/4) e(m z), mu = 0, 1/2, .., 7/2."""
    out = []
    for i in range(8):
        m = i / 2 + 4 * np.arange(-5, 6)
        out.append(np.tensordot(np.exp(.5j * PI * t * m * m), np.exp(2j * PI * np.multiply.outer(m, z)), (0, 0)))
    return np.array(out)


def bump(x):
    """1 near x = 0, 0 from x = 1, smooth."""
    x = np.clip((x - .15) / .85, 1e-12, 1 - 1e-12)
    a, b = np.exp(-1 / x), np.exp(-1 / (1 - x))
    return b / (a + b)


def table(t, N=128, rho=.495):
    """J[mu, nu] (8 x 8; zero unless mu - nu is whole), regular part of the integral over the torus; and the coefficient of the log."""
    y = t.imag
    M = int(np.ceil(N * max(1, y) / 8)) * 8
    s, r = np.meshgrid(np.arange(N) / N, (np.arange(M) + .0) / M - .5, indexing="ij")
    z = s + r * t
    zz = np.min([np.abs(z - a - b * t) for a in (-1, 0, 1, 2) for b in (0, -1, 1)], axis=0)
    w = 1 - bump(zz / rho)
    ok = w > 0
    z, w = z[ok], w[ok] * y / (N * M)
    dt1 = 2 * PI * np.exp(1j * PI * t / 12)**3 * np.prod(1 - np.exp(2j * PI * t * np.arange(1, 40)))**3
    f = np.abs(dt1 / th1(z, t))**4 * w
    V = vt(z, t)
    J = (V * f) @ V.conj().T
    # disc
    x, g = leggauss(48)
    a = np.exp(2j * PI * (np.arange(40) + .5) / 40)
    r0 = .06                                                       # below r0 the regular part is c1 r + c2 r^3 (roundoff otherwise)
    rr = np.r_[r0 + (rho - r0) * (x + 1) / 2, r0, 1.5 * r0]
    Z = np.multiply.outer(rr, a)
    V = vt(Z.ravel(), t).reshape(8, 50, 40)
    F = np.abs(dt1 * Z / th1(Z.ravel(), t).reshape(50, 40))**4
    G = np.einsum("iab,jab,ab->ija", V, V.conj(), F, optimize=True) / 40   # angular average times r^4
    v0 = np.array([np.exp(.5j * PI * t * m * m) @ np.c_[np.ones(11), 2j * PI * m] for m in (i / 2 + 4 * np.arange(-5, 6) for i in range(8))])
    A, B = np.outer(v0[:, 0], v0[:, 0].conj()), np.outer(v0[:, 1], v0[:, 1].conj())
    c = bump(rr / rho)
    rad = (c * G - A[..., None] - B[..., None] * rr**2) / rr**3 * 2 * PI
    p, q = rad[..., 48] / r0, rad[..., 49] / (1.5 * r0)
    c2 = (q - p) / (1.25 * r0**2)
    rad = np.concatenate([rad[..., :48] * g * (rho - r0) / 2, ((p - c2 * r0**2) * r0**2 / 2 + c2 * r0**4 / 4)[..., None]], -1)
    J = J + rad.sum(-1) - PI * A / rho**2 + 2 * PI * B * np.log(rho)
    J = (J + np.roll(J, (4, 4), (0, 1))) / 2
    par = (np.add.outer(np.arange(8), np.arange(8)) % 2) == 0
    return np.where(par, J, 0)


# ---------------------------------------------------------------- left cosets
def xy(t, n=9):
    m = np.arange(-n, n + 1)
    a, b = np.exp(2j * PI * t * m * m), np.exp(2j * PI * t * (m + .5)**2)
    return np.array([a.sum(), b.sum()]), np.array([(a * 2 * m * m).sum(), (b * 2 * (m + .5)**2).sum()])   # and (1/(pi i)) d/dtau


def series(N, top):
    """c[j, n]: X^(N - j) Y^j = sum over n of c q^(n/4)."""
    x, y = np.zeros(top + 1), np.zeros(top + 1)
    for m in range(-6, 7):
        if 4 * m * m <= top:
            x[4 * m * m] += 1
        if (2 * m + 1)**2 <= top:
            y[(2 * m + 1)**2] += 1
    out = np.zeros((N + 1, top + 1))
    px = [np.eye(top + 1)[0]]
    py = [np.eye(top + 1)[0]]
    for _ in range(N):
        px.append(np.convolve(px[-1], x)[:top + 1])
        py.append(np.convolve(py[-1], y)[:top + 1])
    for j in range(N + 1):
        out[j] = np.convolve(px[N - j], py[j])[:top + 1]
    return out


def smatrix(N):
    """c -> coefficients of  sum c_j ((X+Y)/r2)^(N-j) ((X-Y)/r2)^j."""
    out = np.zeros((N + 1, N + 1))
    P = np.polynomial.polynomial
    for j in range(N + 1):
        out[:, j] = P.polymul(P.polypow([1, 1], N - j), P.polypow([1, -1], j))[:N + 1] / 2**(N / 2)
    return out


class Torus:
    def __init__(self, M, top=3.):
        self.M, L = M, M.left
        self.S = np.array([x[0] for x in M.sh])
        self.ord = M.ord
        self.lab, self.vec, self.rep = [], [], []
        gens = L.L
        gch = np.round(gens @ self.S.T * 8).astype(int) % 8
        from math import prod
        nG, same, self.ix = prod(M.ord), {}, {}
        for c in range(4):
            for a in itertools.product(*(range(o) for o in M.ord)):
                x0 = L.rep[c] + np.array(a) @ self.S
                W = L.near(x0, top)
                ch = np.round(W @ self.S.T * 8).astype(int) % 8 if len(W) else np.zeros((0, len(M.ord)), int)
                assert not len(W) or np.abs(W @ self.S.T * 8 - np.round(W @ self.S.T * 8)).max() < 1e-4
                got, new = {tuple(np.round(self.S @ x0 * 8).astype(int) % 8): x0}, [x0]
                while new:
                    x = new.pop()
                    cx = np.round(self.S @ x * 8).astype(int)
                    for g, h in zip(gens, gch, strict=True):
                        k = tuple((cx + h) % 8)
                        if k not in got:
                            got[k] = x + g
                            new.append(x + g)
                assert nG % len(got) == 0, (len(got), nG)
                for k in sorted(got):
                    x = np.linalg.solve(L.G, L.L @ (got[k] - np.array([self.rep[j] for j in same[k]])).T).T if k in same else np.zeros((0, 1)) + .5
                    i = np.flatnonzero(np.abs(x - np.round(x)).max(1) < 1e-4) if len(x) else []
                    if len(i):                                         # a shift that is trivial on the left: the coset is already there
                        self.ix[c, a, k] = same[k][i[0]]
                        continue
                    same.setdefault(k, []).append(len(self.lab))
                    self.ix[c, a, k] = len(self.lab)
                    self.lab.append((c, a, k))
                    self.rep.append(got[k])
                    self.vec.append(W[(ch == np.array(k)).all(1)] if len(W) else W)
        self.rep = np.array(self.rep)
        self.D = len(self.lab)
        E = np.exp(2j * PI * (self.rep @ self.rep.T))
        self.E = E / np.sqrt(self.D)
        assert np.abs(self.E @ self.E.conj().T - np.eye(self.D)).max() < 1e-4, "the dual cosets"
        self.n4 = np.round((self.rep**2).sum(1) * 2).astype(int) % 4            # norm = n4/2 mod 2
        self.norm = [np.round((v**2).sum(1) * 2).astype(int) if len(v) else np.zeros(0, int) for v in self.vec]
        self.cache = {}
        self.top, self.nl = int(2 * top), len(L.L)                     # 22 left directions in D = 4, 20 in D = 6

    def forms(self, val, d, tol=1e-13):
        """Polynomials (D x N+1) from the values val[delta][vector] of a harmonic polynomial of degree d:  least squares by conjugate gradients, unknowns only at j = n4 mod 4.
        Returns them with the largest misfit of the known counts and of the covariance under tau -> -1/tau."""
        N = self.nl + 2 * d
        b = np.sqrt([comb(N, j) for j in range(N + 1)])                # with these weights tau -> -1/tau is unitary
        S = smatrix(N) / b[:, None] * b[None]                          # on scaled coefficients c = b chat
        ser = series(N, self.top) * b[:, None]                         # chat -> counts
        sc = 1 / np.linalg.norm(ser, axis=0)
        ser = ser * sc
        free = (np.arange(N + 1)[None] - self.n4[:, None]) % 4 == 0
        kn = (np.arange(self.top + 1)[None] - self.n4[:, None]) % 4 == 0
        y = np.zeros((self.D, self.top + 1))
        for i, v in enumerate(val):
            if len(v):
                np.add.at(y[i], self.norm[i], v)
        y = np.where(kn, y * sc, 0)
        if np.abs(y).max() < 1e-7:
            return np.zeros((self.D, N + 1), complex), 0., 0.
        f = (-1j)**d

        def A(c):
            return np.where(kn, c @ ser, 0), c @ S.T - f * self.E @ c

        def At(p, q):
            return np.where(free, (p * kn) @ ser.T + q @ S - np.conj(f) * self.E.conj().T @ q, 0)
        c = np.zeros((self.D, N + 1), complex)
        r = At(y + 0j, np.zeros((self.D, N + 1), complex))
        p, rr = r, np.vdot(r, r).real
        r0 = rr
        for it in range(4000):
            u, v = A(p)
            al = rr / (np.vdot(u, u).real + np.vdot(v, v).real)
            c = c + al * p
            if it % 50 == 49:
                u, v = A(c)
                r = At(y - u, -v)
                new = np.vdot(r, r).real
                p = r
                rr = new
                if new < tol**2 * r0:
                    break
                continue
            r = r - al * At(u, v)
            new = np.vdot(r, r).real
            p, rr = r + new / rr * p, new
            if new < (tol / 3)**2 * r0:
                break
        u, v = A(c)
        self.steps = it
        return c * b, np.abs((u - y) / sc).max(), np.abs(v).max() / np.abs(c).max()

    def left(self, w, odd=True):
        one = [np.ones(len(v)) for v in self.vec]
        m = [v @ w if len(v) else np.zeros(0) for v in self.vec]
        P = [x * x / 2 - n / (2 * self.nl) for x, n in zip(m, self.norm, strict=True)]     # m^2/2 - p^2/22, p^2 = norm/2
        if not hasattr(self, "F0"):
            self.F0 = self.forms(one, 0)
        F, D, H = self.F0, self.forms(m, 1) if odd else (np.zeros((self.D, self.nl + 3)), 0., 0.), self.forms(P, 2)
        self.w = w
        # delta + w
        sh = self.find(self.rep + w)
        mu0 = np.round(2 * self.rep @ w).astype(int) % 2
        return F, D, H, sh, mu0

    def find(self, X):
        """Labels of the cosets of left vectors (rows)."""
        M = self.M
        k = np.round(X @ self.S.T * 8).astype(int) % 8
        out = np.full(len(X), -1)
        inv = np.linalg.solve(M.left.G, M.left.L)
        for c in range(4):
            for a in itertools.product(*(range(o) for o in M.ord)):
                z = (X - M.left.rep[c] - np.array(a) @ self.S) @ inv.T
                for i in np.flatnonzero(np.abs(z - np.round(z)).max(1) < 1e-4):
                    out[i] = self.ix[c, a, tuple(k[i])]
        assert (out >= 0).all(), "coset"
        return out

    # ------------------------------------------------------------ right side
    def right(self, k):
        """Histogram of the right vectors: rows (delta of the left, n mod 4 in halves, (p_R^2 - n^2/2) * 8, number with sign)."""
        M = self.M
        key0 = tuple(np.round(4 * k).astype(int))
        if key0 in self.cache:
            return self.cache[key0]
        tab, n = right_table(tuple(M.ord), tuple(tuple(np.r_[x[1], x[2]].tolist()) for x in M.sh), key0), len(M.ord)
        a, lab = tab[:, 1:1 + n], tab[:, 1 + n:1 + 2 * n]
        q = 4 * (a @ M.g)                                              # p_L.S_i = right label + (g a)_i / 2, in eighths
        assert np.abs(q - np.round(q)).max() < 1e-4
        lab = (lab + np.round(q).astype(int)) % 8
        look = np.full((4, *M.ord, *([8] * n)), -1)
        for (c, x, y), i in self.ix.items():
            look[(c, *x, *y)] = i
        d = look[(tab[:, 0], *a.T, *lab.T)]
        assert (d >= 0).all() or len(self.ix) < 4 * int(np.prod(M.ord))**2, "no partner"   # projected out only by a shift trivial on the left
        out = np.c_[d, tab[:, 1 + 2 * n:]][d >= 0]
        if len(self.ix) > self.D:                                      # cosets counted once: bosons and fermions may cancel
            z, ix = np.unique(out[:, :3], axis=0, return_inverse=True)
            v = np.bincount(ix.ravel(), out[:, 3]).round().astype(int)
            out = np.c_[z, v][v != 0]
        self.cache[key0] = out
        return out

    def first(self, b, top=10.):
        """(sum of (+-) b.p_R by left coset and p_R^2, list of p_R^2): first moment of the right vectors."""
        M, out = self.M, np.zeros((self.D, int(8 * top) + 1))
        for a in itertools.product(*(range(o) for o in M.ord)):
            s = [sum(x * y[i] for x, y in zip(a, M.sh, strict=True)) for i in (1, 2)]
            sh = (M.g @ np.array(a)) / 2
            for c in range(4):
                U = dvec(M.n, c, s[0], top)
                for cl, sg in ((1, 1), (2, -1)):
                    R = dvec(4, cl, s[1], top)
                    nn = np.add.outer((U * U).sum(1), (R * R).sum(1))
                    i, j = np.nonzero(nn <= top + TOL)
                    ch = np.array([np.round(8 * (U[i] @ x[1] + R[j] @ x[2] + sh[q])).astype(int) % 8 for q, x in enumerate(M.sh)]).T
                    code = ch @ 8**np.arange(ch.shape[1])
                    for z in np.unique(code):
                        k = code == z
                        d = self.ix.get((c, a, tuple(int(x) for x in ch[k][0])))
                        if d is not None:
                            np.add.at(out[d], np.round(8 * nn[i, j][k]).astype(int), sg * (U[i][k] @ b[:M.n] + R[j][k] @ b[M.n:]))
        return out, np.arange(out.shape[1]) / 8


@cache
def right_table(ords, shifts, key, top=10.):
    """Rows (class, sector a.., charges with the shifts in eighths.., n mod 4 in halves, 8 (p_R^2 - n^2/2), bosons - fermions) of the right vectors: the same for every string of a family."""
    k, X, nu, out = np.array(key) / 4, np.array(shifts), len(key) - 4, []
    for a in itertools.product(*(range(o) for o in ords)):
        s = np.array(a) @ X
        for c in range(4):
            acc, U = {}, dvec(nu, c, s[:nu], top)
            for cl, sg in ((1, 1), (2, -1)):
                R = dvec(4, cl, s[nu:], top)
                if not len(R) or not len(U):
                    continue
                nn = np.add.outer((U * U).sum(1), (R * R).sum(1))
                n = np.add.outer(U @ k[:nu], R @ k[nu:])
                ok = (nn <= top + TOL) & (n > -2 + TOL) & (n < 2 + TOL)   # one vector for every orthogonal part; the others are in theta_mu
                n, nn, lab = n[ok], nn[ok], 0
                assert np.abs(2 * n - np.round(2 * n)).max(initial=0) < 1e-6
                for x in X:
                    q = 8 * np.add.outer(U @ x[:nu], R @ x[nu:])[ok]
                    assert np.abs(q - np.round(q)).max(initial=0) < 1e-4
                    lab = lab * 8 + np.round(q).astype(int) % 8
                cnt = np.bincount((lab * 8 + np.round(2 * n).astype(int) % 8) * 200 + np.round(8 * (nn - n * n / 2)).astype(int))
                for z in np.flatnonzero(cnt):
                    acc[int(z)] = acc.get(int(z), 0) + sg * int(cnt[z])
            for z, v in acc.items():
                if v:
                    l, x = divmod(z, 200)
                    l, kk = divmod(l, 8)
                    out.append([c, *a, *[(l // 8**i) % 8 for i in range(len(X) - 1, -1, -1)], kk, x, v])
    return np.array(out)


def eta(t):
    return np.exp(1j * PI * t / 12) * np.prod(1 - np.exp(2j * PI * t * np.arange(1, 60)))


def scalar_masses(M, I, T=None, verbose=False, one=False, mean=False):
    """Rows (a, k0, number of real scalars, [m^2 for each k], tail misfit, count misfit, covariance), one per different scalar of M.  one: only one k0 of each scalar (all equal at the point D6)."""
    T = T or Torus(M)
    P, rows = pairs(M), {}
    for a, w, k0 in scalar_list(M):
        if k0[np.flatnonzero(np.abs(k0) > TOL)[0]] < 0:              # (-w; -k0) is the antiparticle
            continue
        if one and (a, tuple(np.round(w, 5))) in rows.setdefault("seen", set()):
            continue
        rows.setdefault("seen", set()).add((a, tuple(np.round(w, 5))))
        y = []
        for v, n in zip(T.vec, T.norm, strict=True):
            m = v @ w if len(v) else np.zeros(0)
            y += [x for z in range(T.top + 1) for x in ((m * m)[n == z].sum(), abs(m[n == z].sum()))]
        key = a, () if one else tuple(k0), hash(tuple(np.round(y, 2)))
        if key in rows:
            rows[key][2] += 2
            continue
        ks = pieces(k0, P)[:1 if one else None]
        assert len(ks), k0
        rows[key] = [a, k0.tolist(), 2, *I.mass(T, w, ks, mean)]
        if verbose:
            print("   ", a, k0, np.round(rows[key][3], 3), "tail", np.round(rows[key][4], 1), rows[key][5:], flush=True)
    rows.pop("seen", None)
    return list(rows.values()), T


def physical(k0, ks, G):
    """Masses^2 of the real scalars made of (w; k0) and (w; -k0): the current K weighs its pieces k equally, so the diagonal is the mean of G;
    the pair mixes through sum_k (+-) G_k, sign = product of the two other charges of f (relative phase of the two supercurrent terms chi_1 y_1 w_1 + chi_2 y_2 w_2)."""
    G = np.array(G)
    m = G.mean()
    if sum(abs(x) > TOL for x in k0) > 1:                             # spinor-like k0: k0 and -k0 share no k
        return [m, m]
    s = np.array([np.prod([x for x in np.asarray(k) - k0 if abs(x) > TOL]) for k in ks])
    d = abs((s * G).mean())
    return [m - d, m + d]


def pieces(k0, PAIRS):
    """The vectors k = k0 + f (norm 2) of the other picture; equal weights."""
    out, n = [], 2 * len(PAIRS)
    for b, (i, j) in enumerate(PAIRS):
        for s in itertools.product((1, -1), repeat=3):
            f = np.zeros(n + 4)
            f[i], f[j], f[n + 4 - len(PAIRS) + b] = s
            if abs(f @ k0 + 1) < TOL:
                out.append(k0 + f)
    return out


def snap(L, x, n):
    """The stored shifts have 9 digits: back to the exact vector of L / n."""
    c = np.linalg.solve(L.G, L.L @ x) * n
    assert np.abs(c - np.round(c)).max() < 1e-4
    return np.round(c) @ L.L / n


def exact(r):
    """String of origin22_half.json with its shift restored: with the 9 stored digits origin22_mass loses up to 60 units in a mass."""
    from origin21_quarter import niemeier
    from origin22_half import Left, half4
    L = Left(niemeier(r["lattice"])[0], np.array(r["frame"]))
    return half4(L, snap(L, np.array(r["v"]), 4))


def pairs(M):
    if M.n == 4:                                                       # D = 6
        return [(0, 2), (1, 3)]
    return [(0, 3), (1, 4), (2, 5)] if abs(M.sh[0][1][0] - .5) < TOL else [(0, 1), (2, 3), (4, 5)]


def scalar_list(M):
    """Massless charged scalars: arrays (a, w, k0)."""
    out = []
    for a, s in M.light().items():
        for w, u, r, b, el, er, _ in s:
            if b and abs(er) < TOL and el > -.5 and np.abs(r[:4 - M.n // 2]).max() < .5:
                out.append((a, w, np.r_[u, r]))
    return out


# ---------------------------------------------------------------- tau integral
TOPY = 3.6


def nodes(na=16, nl=14, nu=14):
    """[(tau, weight in the integral of f/y^3 over the whole domain, fit index or -1)];  f(-conj tau) = conj f."""
    g, w = leggauss(na)
    out = []
    for u, wu in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - u * u)
        for x, wb in zip(g, w, strict=True):
            y = lo + (1 - lo) * (x + 1) / 2
            out.append((complex(u, y), 2 * wu * wb * (1 - lo) / 2 / y**3, -1))
    us = (np.arange(nu) + .5) / (2 * nu)
    g, w = leggauss(nl)
    for a, b in ((1, 1.7), (1.7, TOPY)):
        for x, wb in zip(g, w, strict=True):
            y = a + (b - a) * (x + 1) / 2
            out += [(complex(u, y), wb * (b - a) / 2 / y**3 / nu, -1) for u in us]
    for i, y in enumerate(np.linspace(2.1, TOPY, 10)):
        out += [(complex(u, y), 0., i) for u in us]
    return out


class Integrator:
    def __init__(self, path="/tmp/origin-23/tables.npz"):
        from pathlib import Path
        self.n = nodes()
        self.t = np.array([x[0] for x in self.n])
        self.w, self.i = np.array([x[1] for x in self.n]), np.array([x[2] for x in self.n])
        if Path(path).exists():
            self.J = np.load(path)["J"]
        else:
            self.J = np.array([table(t) for t in self.t])
            np.savez(path, J=self.J)
        assert len(self.J) == len(self.t)
        self.v0 = np.array([[np.exp(.5j * PI * t * (q / 2 + 4 * np.arange(-5, 6))**2).sum() for q in range(8)] for t in self.t])

    def total(self, f, power=3):
        """(integral of f / y^power, power = 1 + D/2, coefficient A of the massless tail f -> A y, misfit of the tail, coefficient A2 of y^2).  f real parts at the nodes.
        A2 is a massless pole: the scalar has a cubic coupling at tree level with two other massless states; it is fitted only for power = 4 (D = 6), where the integral still converges."""
        v = f @ (self.w * self.t.imag**(3 - power))
        ys = np.linspace(2.1, TOPY, 10)
        line = np.array([f[self.i == k].mean() for k in range(10)])
        n = 1 if power == 3 else 2
        fun = [lambda y: y, lambda y: y * y][:n] + [lambda y, k=k, p=p: y**(1 + p) * np.exp(-PI * k * (y - 2.1)) for k in (1, 2, 3) for p in (0, 1)]
        C = np.array([z(ys) for z in fun]).T
        c = np.linalg.lstsq(C / ys[:, None], line / ys, rcond=None)[0]
        x, g = leggauss(40)
        z = TOPY + 3 * (x + 1)
        tail = sum(c[q] * TOPY**(q + 2 - power) / (power - 2 - q) for q in range(n)) + sum(3 * (g * h(z) / z**power).sum() * q for h, q in zip(fun[n:], c[n:], strict=True))
        return v + tail, c[0], np.abs(C @ c - line).max(), c[1] if n == 2 else 0.

    def prepare(self):
        """Quantities that depend on tau only."""
        t = self.t
        p = [xy(x) for x in t]
        X, Y, dX, dY = (np.array([x[a][b] for x in p]) for a in (0, 1) for b in (0, 1))
        self.mon = {N: np.array([X**(N - j) * Y**j for j in range(N + 1)]) for N in (20, 22, 24, 26)}
        self.dmon = {N: np.array([X**(N - j) * Y**j * ((N - j) * dX / X + j * dY / Y) for j in range(N + 1)]) for N in (20, 22)}
        self.pre = t.imag / PI**2 / np.array([eta(x)**24 * np.conj(eta(x))**12 for x in t])
        self.pinv = []
        for h in (0, 1):
            A = []
            for sft in (0, 4):
                m = (np.arange(h, 8, 2)[:, None] + sft) / 2 + 4 * np.arange(-5, 6)[None]
                e = np.exp(.5j * PI * t[:, None, None] * m * m)
                A += [(e * m**q).sum(2) for q in range(3)]
            self.pinv.append(np.linalg.pinv(np.array(A).transpose(1, 0, 2)))              # nodes, mu, equation

    def left(self, T, data):
        """phi . J: nodes x delta x nu."""
        if not hasattr(self, "mon"):
            self.prepare()
        (F, _, _), (Dd, _, _), (H, _, _), sh, mu0 = data
        N = T.nl
        f, d1 = F @ self.mon[N], Dd @ self.mon[N + 2]
        m2 = 2 * (H @ self.mon[N + 4]) + F @ self.dmon[N] * 2 / N
        out = np.zeros((len(self.t), T.D, 8), complex)
        for h in (0, 1):
            i = np.flatnonzero(mu0 == h)
            if not len(i):
                continue
            y = np.array([z[k] for k in (i, sh[i]) for z in (f, d1, m2)])          # equation, delta, node
            out[:, i, h::2] = np.einsum("nme,edn->ndm", self.pinv[h], y, optimize=True)
        return np.matmul(out, self.J)

    def value(self, T, aJ, H):
        """Integrand (real part, at the nodes) for the right histogram H."""
        if not len(H):                                                 # bosons and fermions cancel in every coset: a supersymmetric string
            return np.zeros(len(self.t))
        lev, ix = np.unique(H[:, 2], return_inverse=True)
        R = np.zeros((T.D * 8, len(lev)))
        np.add.at(R, ((H[:, 0] * 8 + H[:, 1]).astype(int), ix), H[:, 3])
        rho = R @ np.exp(1j * PI * np.outer(lev / 8, self.t))
        return ((aJ.reshape(len(self.t), -1) * rho.T.conj()).sum(1) * self.pre).real

    def mass(self, T, w, ks, mean=False):
        """mean: only the average over ks; if the set is closed under k -> -k the first moments of the left vectors drop out.   m^2 (units MASS) of the scalar with left vector w for each right vector k, massless tails A, misfit of the tails, misfit of the counts, of the covariance."""
        closed = all(any(np.abs(x + y).max() < TOL for y in ks) for x in ks)
        data = T.left(w, odd=not (mean and closed))
        a = self.left(T, data)
        if mean:
            H = np.concatenate([T.right(k) for k in ks]).astype(float)
            H[:, 3] /= len(ks)
            r = [self.total(self.value(T, a, H), 3 if T.M.n == 6 else 4)]
            return [-.5 * x[0] * MASS for x in r], [x[1] for x in r], max(x[2] for x in r), max(x[1] for x in data[:3]), max(x[2] for x in data[:3]), [x[3] for x in r]
        r = [self.total(self.value(T, a, T.right(k)), 3 if T.M.n == 6 else 4) for k in ks]
        return [-.5 * x[0] * MASS for x in r], [x[1] for x in r], max(x[2] for x in r), max(x[1] for x in data[:3]), max(x[2] for x in data[:3]), [x[3] for x in r]

    def energy(self, T):
        """V in M_s^4 (as origin22_mass.vacuum) from the same lattice sums."""
        F = T.forms([np.ones(len(v)) for v in T.vec], 0)[0]
        H = T.right(np.zeros(10))
        R = np.zeros((T.D, int(H[:, 2].max()) + 1))
        np.add.at(R, (H[:, 0].astype(int), H[:, 2].astype(int)), H[:, 3])
        f = []
        for t in self.t:
            (X, Y), _ = xy(t)
            a = F @ np.array([X**(22 - j) * Y**j for j in range(23)])
            b = R @ np.exp(1j * PI * t * np.arange(R.shape[1]) / 8)
            f.append(((a * b.conj()).sum() / (eta(t)**24 * np.conj(eta(t))**12)).real)
        f = np.array(f)
        v = f @ self.w
        n0 = f[self.i == 9].mean()
        return -.5 * (v + n0 / (2 * TOPY**2)) / (2 * PI)**4, n0
