# ruff: noqa: E501, E731, E741
r"""D = 8: divide SU(3)^9 or SU(9)^2 x U(1)^2 by a half turn of the only right plane, compensated on the left (task origin-13, part 1).

The right plane in the frame of three letters: T_F = sum_i cos(sqrt3 H_i), psi = e^{i(H1+H2+H3)/sqrt3}.  Exchanging H1 and H2 keeps T_F and sends psi -> -psi, dX -> -dX:
the exchange of two letters IS the half turn of the plane.  On space-time fermions its square is (-1)^F, so the operation has order 4 at least.
Lattice of states: P = (p_L (18) ; q/sqrt3 (3) ; r (3)), physical set Gamma0 + e_v, Gamma0 odd unimodular of signature (18, 6).  Bosons r integer, fermions r half integer.
sigma: P -> nu P (nu = swap of the first two letters x isometry m of the left, m^2 = 1), phase e(v.P), v_R = (sqrt3/4, sqrt3/4, 0; 0), v_L free on the left torus fixed by m.
Sectors (derived from (sigma,1) by T^-k and S):  even k = 2j: P in phys + j S2, S2 = 2v + beta, beta.x = ((1+nu)x)^2/4 mod 1 on Gamma0, r-part of beta zero;
  sigma^2 acts as e(S2.P - j S2^2/2), sigma on fixed P as e(v.P - j v^2 - j (nL - nR)/8);  odd k: P in proj(phys) + k v + (k-1)/2 beta, ground energies nL/16, nR/16,
  sigma^2 acts as e(S2.P - k (S2.v - v^2 - (nL - nR)/8)), sigma^k as e(level): together they give sigma.
Run: see origin13_test.py
"""
import itertools
from collections import Counter

import numpy as np
from origin9_gamma import generate, lll

W = np.array([[2**0.5, 0], [-(2**-0.5), 1.5**0.5]])  # simple roots of A2
OM = np.array([(2 * W[0] + W[1]) / 3, (W[0] + 2 * W[1]) / 3])
REPS = np.array([[0, 0], OM[0], -OM[0]])  # classes 0, 1, 2
S3 = 3**0.5
SIG = np.r_[np.ones(18), -np.ones(6)]
EV = np.r_[np.zeros(21), 1, 0, 0]


def golay():
    """Extended ternary Golay code, 729 words."""
    G = np.array([[1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1], [0, 1, 0, 0, 0, 0, 1, 0, 1, 2, 2, 1], [0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 2, 2], [0, 0, 0, 1, 0, 0, 1, 2, 1, 0, 1, 2], [0, 0, 0, 0, 1, 0, 1, 2, 2, 1, 0, 1], [0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 1, 0]])
    w = np.array(list(itertools.product(range(3), repeat=6))) @ G % 3
    assert Counter((w > 0).sum(1)) == {0: 1, 6: 264, 9: 440, 12: 24}
    return G, w


def niemeier(name):
    """Basis (24 x 24) of N with the three A2 in the first six coordinates."""
    if name == "A2^12":
        G, _ = golay()
        rows = [np.r_[np.zeros(2 * i), W[a], np.zeros(22 - 2 * i)] for i in range(12) for a in range(2)]
        rows += [REPS[g].ravel() for g in G]
        return lll(generate(np.array(rows)))
    # A8^3, glue [(114)]; A8 in an orthonormal frame: A2 + A2 + A2 + two U(1)
    e = np.eye(9)
    f = []
    A = np.array([[1, -1, 0], [-1, -1, 2]]) / np.array([[2**0.5], [6**0.5]])
    for k in range(3):
        for a in A:
            f.append(np.r_[np.zeros(3 * k), a, np.zeros(6 - 3 * k)])
    f.append(np.r_[np.ones(3), -np.ones(3), np.zeros(3)] / 6**0.5)
    f.append(np.r_[np.ones(6), -2 * np.ones(3)] / 18**0.5)
    f = np.array(f)
    roots = [f @ (e[i] - e[i + 1]) for i in range(8)]
    g = [f @ (np.r_[np.ones(j), np.zeros(9 - j)] - j / 9) for j in range(9)]
    place = lambda x, k: np.r_[np.zeros(8 * k), x, np.zeros(16 - 8 * k)]
    rows = [place(r, k) for r in roots for k in range(3)]
    rows += [place(g[a], 0) + place(g[b], 1) + place(g[c], 2) for a, b, c in ((1, 1, 4), (1, 4, 1), (4, 1, 1))]
    return lll(generate(np.array(rows)))


def classes(x):
    """A2 classes of the first six coordinates (0, 1, 2 = -1)."""
    out = np.zeros((len(x), 3), int)
    for i in range(3):
        y = x[:, 2 * i:2 * i + 2]
        out[:, i] = np.round(3 * (y @ OM[0] - 0)).astype(int) % 3  # w.OM = 2/3 w mod 1 -> 3*: 2w
    return (2 * out) % 3


def gamma0(N):
    """Basis of Gamma0 = phys - e_v from N, and checks."""
    w = classes(N)
    rows = []
    for x, c in zip(N, w, strict=True):
        q = np.where(c == 2, -1, c).astype(float)
        r = np.array([q.sum() % 2, 0, 0])
        rows.append(np.r_[x[6:], q / S3, r])
    for a in itertools.combinations(range(3), 2):
        for s in (1, -1):
            z = np.zeros(24)
            z[18 + a[0]], z[18 + a[1]] = 3 / S3, s * 3 / S3
            rows.append(z)
            z = np.zeros(24)
            z[21 + a[0]], z[21 + a[1]] = 1, s
            rows.append(z)
    z = np.zeros(24)
    z[18], z[21] = 3 / S3, 1
    rows.append(z)
    # fermion of the untwisted class 0: q = 3/2 each; space-time spinor + vector
    rows.append(np.r_[np.zeros(18), np.ones(3) * 1.5 / S3, np.array([0.5, 0.5, 0.5]) + np.array([1, 0, 0])])
    b = lll(generate(np.array(rows)))
    g = (b * SIG) @ b.T
    assert np.abs(g - np.round(g)).max() < 1e-6 and abs(abs(np.linalg.det(g)) - 1) < 1e-4, "Gamma0 unimodular"
    o = 2 * (b * SIG) @ EV
    assert not (np.round(np.diag(g) - o) % 2).any(), "2 e_v characteristic"
    return b


def coset(b, s, bl, br, nl=18):
    """All x in lattice b + s with left norm <= bl and right norm <= br (Fincke-Pohst on the majorant, breadth first)."""
    bb = b
    qv, R = np.linalg.qr(bb.T)
    t = np.linalg.lstsq(bb.T, s, rcond=None)[0]
    assert np.abs(t @ bb - s).max() < 1e-6
    n, cap = len(bb), bl + br + 1e-7
    X = np.zeros((1, n))
    acc = np.zeros(1)
    for i in range(n - 1, -1, -1):
        c = X[:, i + 1:] @ R[i, i + 1:]
        d = np.abs(R[i, i])
        rad = np.sqrt(np.maximum(cap - acc, 0)) / d
        cen = -c / R[i, i] - t[i]
        lo, hi = np.ceil(cen - rad - 1e-9).astype(int), np.floor(cen + rad + 1e-9).astype(int)
        k = np.maximum(hi - lo + 1, 0)
        idx = np.repeat(np.arange(len(X)), k)
        off = np.arange(len(idx)) - np.repeat(np.cumsum(k) - k, k)
        X = X[idx]
        X[:, i] = lo[idx] + off + t[i]
        y = X[:, i:] @ R[i, i:]
        acc = acc[idx] + y * y
        ok = acc <= cap
        X, acc = X[ok], acc[ok]
        if len(X) > 6_000_000:
            raise MemoryError
    v = X @ bb
    return v[((v[:, :nl] ** 2).sum(1) <= bl + 1e-6) & ((v[:, nl:] ** 2).sum(1) <= br + 1e-6)]


class Eight:
    def __init__(self, name, m=None):
        """m: isometry of the 18 left coordinates (matrix), with m^2 = 1, such that swap x m keeps Gamma0."""
        self.b = gamma0(niemeier(name))
        self.binv = np.linalg.inv(self.b)
        self.set_m(np.eye(18) if m is None else m)

    def inside(self, x):
        c = np.atleast_2d(x) @ self.binv
        return np.abs(c - np.round(c)).max(1) < 1e-5

    def set_m(self, m):
        nu = np.zeros((24, 24))
        nu[:18, :18] = m
        nu[18, 19] = nu[19, 18] = nu[20, 20] = nu[21, 21] = nu[22, 22] = nu[23, 23] = 1
        assert self.inside(self.b @ nu).all() and np.abs(nu @ nu - np.eye(24)).max() < 1e-9
        self.nu, self.fix = nu, (np.eye(24) + nu) / 2
        self.nL = round((18 - np.trace(m)) / 2)
        self.proj = lll(generate(self.b @ self.fix))
        # beta: functional on the projection that forgets r
        f = self.fix.copy()
        f[21:, :] = 0
        f[:, 21:] = 0
        rows = self.b @ f
        val = (((self.b @ (np.eye(24) + nu)) ** 2 * SIG).sum(1) / 4) % 1
        q = lll(generate(rows))
        # rows = M q, M integer
        M = np.round(np.linalg.lstsq(q.T, rows.T, rcond=None)[0].T).astype(int)
        t = self._solve(M, val)
        dual = np.linalg.pinv(q * SIG).T
        self.beta = t @ dual
        chk = (self.b * SIG) @ self.beta - val
        assert np.abs(chk - np.round(chk)).max() < 1e-6, "beta"
        self.anom = ((self.beta**2 * SIG).sum() / 2 + (self.nL - 1) / 4) % 1
        ker = np.linalg.svd(np.eye(18) - m)[2][np.linalg.matrix_rank(np.eye(18) - m, tol=1e-8):]
        self.tor = ker  # orthonormal frame of the fixed left torus

    @staticmethod
    def _solve(M, val):
        """t with M t = val mod 1, val in Z/2: linear algebra mod 2."""
        A, y = M % 2, np.round(2 * val).astype(int) % 2
        A = np.c_[A, y]
        r, piv = 0, []
        for c in range(M.shape[1]):
            p = next((i for i in range(r, len(A)) if A[i, c]), None)
            if p is None:
                continue
            A[[r, p]] = A[[p, r]]
            for i in range(len(A)):
                if i != r and A[i, c]:
                    A[i] ^= A[r]
            piv.append(c)
            r += 1
        assert not A[r:, -1].any(), "no beta"
        t = np.zeros(M.shape[1])
        for i, c in enumerate(piv):
            t[c] = A[i, -1] / 2
        return t

    def shift(self, vL):
        v = np.r_[vL, S3 / 4, S3 / 4, 0, 0, 0, 0]
        assert np.abs(v @ self.nu - v).max() < 1e-9
        return v

    def order(self, v, top=48):
        """Least even n with n/2 S2 in Gamma0 and level matching of the sigma sector in Z/n; None if not found."""
        S = 2 * v + self.beta
        E = (v * SIG) @ v / 2 + (self.nL - 1) / 16
        for n in range(4, top + 1, 2):
            if self.inside(n / 2 * S)[0]:
                x = self.b @ self.fix
                lev = n * (((x + EV + v) ** 2 * SIG).sum(1) / 2 + (self.nL - 1) / 16 - 0.5)
                z = n * (((EV + v) ** 2 * SIG).sum() / 2 + (self.nL - 1) / 16 - 0.5)
                return n if np.abs(lev - np.round(lev)).max() < 1e-5 and abs(z - round(z)) < 1e-5 else (n, "level", E % 1)
        return None

    def odd(self, v, k, bl, br, all_levels=False):
        s = EV + k * v + (k - 1) // 2 * self.beta
        P = coset(self.proj, s @ self.fix, bl, br)
        if all_levels:
            return P
        S = 2 * v + self.beta
        ph = ((P * SIG) @ S - k * ((S * SIG) @ v - (v * SIG) @ v - (self.nL - 1) / 8)) % 1
        return P[np.minimum(ph, 1 - ph) < 1e-5]

    def tach_odd(self, v, k=1):
        """Tachyons of the sector sigma^k, k odd (level matched): list of (2 level of the right side, number of momenta)."""
        cR = 2 * (0.5 - 1 / 16)
        P = self.odd(v, k, 2 * (1 - self.nL / 16), cR - 1e-6)
        if not len(P):
            return []
        L = (P[:, :18] ** 2).sum(1) / 2 + self.nL / 16 - 1
        R = (P[:, 18:] ** 2).sum(1) / 2 + 1 / 16 - 0.5
        d = 2 * (R - L)  # left half-modes fill the gap (only if nL > 0); the r integer states are the bosons
        ok = (d > -1e-6) & (np.abs(d - np.round(d)) < 1e-5) & (R < -1e-6) & ((self.nL > 0) | (np.abs(d % 2) < 1e-5))
        return sorted(Counter(np.round(R[ok], 4)).items())

    def even(self, v, j, bl, br):
        S = 2 * v + self.beta
        P = coset(self.b, EV + j * S, bl, br)
        if not len(P):
            return P, None, None
        ph = ((P * SIG) @ S - j * (S * SIG) @ S / 2) % 1
        P = P[np.minimum(ph, 1 - ph) < 1e-5]
        fx = np.abs(P @ self.nu - P).max(1) < 1e-6
        chi = ((P * SIG) @ v - j * (v * SIG) @ v - j * (self.nL - 1) / 8) % 1
        a = np.minimum(chi, 1 - chi)
        if fx.any():
            assert np.all((a[fx] < 1e-5) | (np.abs(a[fx] - 0.5) < 1e-5)), "sigma is not +-1 on fixed momenta"
        return P, fx, a < 1e-5

    def tach_even(self, v, j):
        """(momenta left after the projection) of tachyons of the sector sigma^(2j)."""
        P, fx, one = self.even(v, j, 2, 1 - 1e-6)
        if not len(P):
            return []
        L, R = (P[:, :18] ** 2).sum(1) / 2 - 1, (P[:, 18:] ** 2).sum(1) / 2 - 0.5
        lev = np.abs(L - R) < 1e-5
        osc = (np.abs(L + 1) < 1e-5) & (R > -1e-5)
        assert not osc.any()
        out = Counter()
        for r, f, o in zip(R[lev], fx[lev], one[lev], strict=True):
            out[round(r, 4)] += (1 if o else 0) if f else 0.5
        return sorted((a, b) for a, b in out.items() if b)

    def affine(self, n):
        """(g0, basis): v = (g0 + span(basis) - n/2 beta)/n are all the shifts with n/2 S2 in Gamma0 and the right part v_R; the basis is the left lattice fixed by m."""
        from origin6_lattice import from_pari, pari, to_pari

        Z = np.c_[self.b @ (np.eye(24) - self.nu), self.b[:, 18:]]
        want = np.r_[np.zeros(24), n * np.array([S3 / 4, S3 / 4, 0, 0, 0, 0]) + n / 2 * self.beta[18:]]
        Z = np.vstack([Z, -want])
        k = np.array(from_pari(pari.matkerint(to_pari(np.round((Z @ Z.T) * 5040).astype(int)))).T, dtype=int)
        U, H, piv = echelon(k[:, -1:])
        k = np.round(U @ k).astype(int)
        if not piv or abs(k[0, -1]) != 1:
            return None, lll(generate((k if not piv else k[1:])[:, :-1].astype(float) @ self.b))
        return (k[0, -1] * k[0, :-1]).astype(float) @ self.b, lll(k[1:, :-1].astype(float) @ self.b)


def echelon(Y):
    """Unimodular U with U Y in row echelon form."""
    n, m = Y.shape
    Y, U = [[int(x) for x in r] for r in Y], [[int(i == j) for j in range(n)] for i in range(n)]
    r, piv = 0, []
    for c in range(m):
        while True:
            nz = [i for i in range(r, n) if Y[i][c]]
            if len(nz) <= 1:
                break
            k = min(nz, key=lambda i: abs(Y[i][c]))
            for i in nz:
                if i != k:
                    f = Y[i][c] // Y[k][c]
                    Y[i] = [x - f * y for x, y in zip(Y[i], Y[k], strict=True)]
                    U[i] = [x - f * y for x, y in zip(U[i], U[k], strict=True)]
        if nz:
            k = nz[0]
            Y[r], Y[k], U[r], U[k] = Y[k], Y[r], U[k], U[r]
            piv.append(c)
            r += 1
    return np.array(U, dtype=float), Y, piv


def models():
    """The three cases: (name, Niemeier lattice, isometry m of the 18 left coordinates)."""
    cols = (1, 0, 2, 9, 10, 5, 6, 7, 11, 3, 4, 8)  # one of the six involutions of the Golay code that swap letters a, b and fix c with + signs
    M = np.zeros((24, 24))
    for i, c in enumerate(cols):
        M[2 * i:2 * i + 2, 2 * c:2 * c + 2] = np.eye(2)
    yield "SU(3)^9", "A2^12", M[6:, 6:]
    m = np.eye(18)
    m[0, 0] = -1  # the U(1) between the first two A2 of the A8 is reflected
    yield "SU(9)^2 x U(1)^2", "A8^3", m
    m = m.copy()
    m[2:, 2:] = 0
    m[2:10, 10:] = m[10:, 2:10] = np.eye(8)  # and the two SU(9) are exchanged
    yield "SU(9)^2 x U(1)^2, SU(9) swapped", "A8^3", m


def fermions(e, v, n):
    """Massless fermions of the string divided by sigma: (charges on the torus fixed by m, hand, multiplicity, sector)."""
    out = []
    for j in range(n // 2):
        P, fx, one = e.even(v, j, 2, 1)
        for p, f, o in zip(P, fx, one, strict=True) if len(P) else ():
            if round(2 * p[21]) % 2 and abs(p[18:] @ p[18:] - 1) < 1e-5 and p[:18] @ p[:18] > 1e-5:
                assert abs(p[:18] @ p[:18] - 2) < 1e-5
                out.append((p[:18] @ e.tor.T, np.sign(p[21] * p[22] * p[23]), (1 if o else 0) if f else 0.5, 2 * j))
    N = lll(generate(e.b @ (np.eye(24) - e.nu) / 2))
    D = np.sqrt(2 ** (e.nL + 1) * abs(np.linalg.det((N * SIG) @ N.T)))
    assert abs(D - round(D)) < 1e-6
    for k in range(1, n, 2):
        for p in e.odd(v, k, 2 * (1 - e.nL / 16), 2 - 2 / 16):
            d = -(p[:18] @ p[:18] + e.nL / 8 - 2)
            if round(2 * p[21]) % 2 and abs(p[18:] @ p[18:] / 2 - 7 / 16) < 1e-5 and abs(d - round(d)) < 1e-5:
                out.append((p[:18] @ e.tor.T, np.sign(p[21] * p[22] * p[23]), {0: 1, 1: e.nL}[round(d)] * D, k))
    return out


def charge_sums(F, z):
    """t_n = sum of hand x charge^n, n = 0..7, along the direction z."""
    c, w = np.array([f[0] for f in F]) @ z, np.array([f[1] * f[2] for f in F])
    return [float((w * c**k).sum()) for k in range(8)]
