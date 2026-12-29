# ruff: noqa: E501, E741
r"""One-loop masses of all scalars, twisted ones included, for strings on E8 + E8 + E6 with a right turn written as a shift and a separate h  (task nosusy-sixth, step 2).

Two-point function on the torus as in origin23_torus.py / nosusy_quarter_torus.py, but the lattice sums are products of one-dimensional theta functions (no table of light vectors, no fit of modular forms):
    m^2 = -(1/2) int d^2 tau / y^3 (y / pi^2) int d^2 z T(z) |theta_1'(0) / theta_1(z)|^4 / (eta^24 conj(eta)^12),
    T(z) = 1/|G| sum over blocks (a, b; al, be) and classes of  L(z) conj(R(z)),    L = sum q^(p^2/2) e(p.(C + z w)),   R the same with (k, r) and K = K0 + f.
Translations of z by 1 and tau permute the blocks.  On the n-torus (n w and n K in the root lattices) every block is periodic, and its characters under the translations live in a space of dimension two:
    ghat = c_0 v_0 + c_1 v_1,   v_e = sum over m = chi_1 + e + 2 l of e(-chi_2 l) q^(m^2/4) e(m z),
so two values of z per character are enough and the z integral is a table J[e, e'](tau, chi).   Units MASS = g^2 M_s^2 / (96 pi^2).
Off-diagonal elements between right states with the same left weight: amplitudes of nosusy_sixth_right.Current.
"""
import itertools

import numpy as np
from nosusy_sixth_right import Current
from numpy.polynomial.legendre import leggauss
from scipy.special import exp1
from turn_theorem_spectrum import LX, TOL

PI = np.pi
MASS = 3 / (2 * PI**2)


def e(x):
    return np.exp(2j * PI * x)


def eta(t):
    return np.exp(1j * PI * t / 12) * np.prod(1 - np.exp(2j * PI * t * np.arange(1, 60)))


def dt1(t):
    return 2 * PI * eta(t)**3


def th1(z, t, n=9):
    k = np.arange(-n, n + 1) + .5
    return -1j * np.tensordot((-1.)**(k - .5) * np.exp(1j * PI * t * k * k), np.exp(2j * PI * np.multiply.outer(k, z)), (0, 0))


N0 = np.arange(-9, 10)


def line(t, s, C, w, z, g=1.):
    """sum over n in Z + d of q^(g (n + s)^2 / 2) e((n + s)(C + z w)) e(ep n / 2): array [d, ep, .., coordinate, z].   s, C: (.., coordinates), w: (coordinates), z: points; the sum is centred at the largest term."""
    out = []
    zw = np.multiply.outer(w, z)
    for d in (0, .5):
        n = N0.reshape(-1, *[1] * (s.ndim + 1)) + d - np.round(s[..., None] + zw.imag / (g * t.imag))
        x = n + s[..., None]
        v = np.exp(1j * PI * t * g * x * x + 2j * PI * x * (C[..., None] + zw))
        out.append([v.sum(0), (v * (np.exp(1j * PI * n) if d else 1 - 2 * (np.round(n) % 2))).sum(0)])
    return np.array(out)


def split(v):
    return v[..., :5], (v[..., 5:6] + v[..., 6:7] - v[..., 7:]) / 3


def e6(t, s, C, w, z):
    """Classes 0, 1, 2 of E6*: (x1..x5; u (1, 1, -1)), norm x^2 + 3 u^2; [class, .., z]."""
    (s5, su), (C5, Cu), (w5, wu) = split(s), split(C), split(w)
    A = line(t, s5, C5, w5, z).prod(-2)
    return np.array([(A * line(t, su + 2 * c / 3, 3 * Cu, 3 * wu, z, 3.)[..., 0, :]).sum((0, 1)) / 2 for c in range(3)])


def e8(t, s, C, w, z):
    return line(t, s, C, w, z).prod(-2).sum((0, 1)) / 2


def d4(t, s, C, w, z):
    """[V, -S]."""
    A = line(t, s, C, w, z).prod(-2)
    return np.array([(A[0, 0] - A[0, 1]) / 2, -A[1].sum(0) / 2])


def bump(x):
    x = np.clip((x - .15) / .85, 1e-12, 1 - 1e-12)
    a, b = np.exp(-1 / x), np.exp(-1 / (1 - x))
    return b / (a + b)


LS = np.arange(-4, 5)
NW = np.array([(a, b) for a in range(-9, 10) for b in range(-4, 5)])


class ZTable:
    """J[chi] (2 x 2) = finite part of int d^2 z v_e conj(v_e') |theta_1'(0) / theta_1(z)|^4, in closed form.

    A = v theta_1'^2 / theta_1^2 has the multipliers e(chi_1), e(chi_2) and A = v(0) / z^2 + v'(0) / z + ..  Let S = theta_1'(0) theta_1(z + c) e(chi_1 z) / (theta_1(z) theta_1(c)), c = chi_1 tau - chi_2: the only
    function with those multipliers and the pole 1 / z, S = 1/z + s_0 + ..;  so A = -v(0) S' + v'(0) S.  By Stokes, finite parts:  <S' S'> = 0, <S' S> = -pi s_0, and
    <S S> = (pi^2 / y) sum e^(-T |k|^2) / |k|^2 + pi (ln T - gamma) + pi sum' e(chi.w) E_1(|w|^2 / T),  k = (pi / y)(chi_2 + n - (chi_1 + m) tau)   (T free: a test).
    chi = 0:  A = -v(0) dZ + K, Z the periodic zeta function, <dZ dZ> = -pi^2 / y,  K = v(0) pi / y + v''(0) / 2.
    The convention (powers 1 / eps^2 and ln eps dropped) is that of origin23_torus.table; the numerical integral is in `slow`."""

    def __init__(self, t, scale=1.):
        self.t, self.y = t, t.imag
        self.T = scale * self.y / PI

    def basis(self, chi, z):
        m = (chi[0] + np.arange(2))[:, None] + 2 * LS
        a = np.exp(-2j * PI * chi[1] * LS + .5j * PI * self.t * m * m)
        return np.einsum("em,emz->ez", a, np.exp(2j * PI * np.multiply.outer(m, z))), np.array([a.sum(1), (2j * PI * m * a).sum(1), (-4 * PI**2 * m * m * a).sum(1)]).T

    def __call__(self, chi):
        """chi: (.., 2) with entries in [0, 1); returns J, B of shape (.., 2, 2)."""
        c = chi.reshape(-1, 2)
        _, i0, ix = np.unique(np.round(c, 7), axis=0, return_index=True, return_inverse=True)
        J, B = self.many(c[i0])                                                # full precision: the rounded value (used before nosusy-flipped) leaves an error that grows like e^(2 pi y)
        return J[ix.ravel()].reshape(*chi.shape[:-1], 2, 2), B[ix.ravel()].reshape(*chi.shape[:-1], 2, 2)

    def many(self, x):
        t, y, T = self.t, self.y, self.T
        m = (x[:, :1] + np.arange(2))[..., None] + 2 * LS
        a = np.exp(-2j * PI * x[:, 1, None, None] * LS + .5j * PI * t * m * m)
        v0, v1, v2 = a.sum(2), (2j * PI * m * a).sum(2), (-4 * PI**2 * m * m * a).sum(2)

        def out(u, v):
            return u[:, :, None] * v[:, None].conj()
        zero = np.abs(x - np.round(x)).max(1) < 1e-6
        assert np.abs(v1[zero]).max(initial=0) < 1e-9
        c = np.where(zero, .3, x[:, 0] * t - x[:, 1])
        k = np.arange(-9, 10) + .5
        q = (-1.)**(k - .5) * np.exp(1j * PI * t * k * k + 2j * PI * np.multiply.outer(c, k))
        s0 = (2j * PI * k * q).sum(1) / q.sum(1) + 2j * PI * x[:, 0]
        k2 = (PI / y)**2 * np.abs(x[:, 1:] + NW[:, 0] - (x[:, :1] + NW[:, 1]) * t)**2
        k2 = np.where(zero[:, None], 1., k2)
        n = NW[(NW != 0).any(1)]
        w2 = np.abs(n[:, 0] + n[:, 1] * t)**2
        ss = PI**2 / y * (np.exp(-T * k2) / k2).sum(1) + PI * (np.log(T) - np.euler_gamma) + PI * (np.cos(2 * PI * (x @ n.T)) * exp1(w2 / T)).sum(1)
        A, B = out(v0, v1) * s0[:, None, None], out(v1, v1)
        J = PI * (A + A.conj().transpose(0, 2, 1)) + B * ss[:, None, None]
        K = v0 * PI / y + v2 / 2
        return np.where(zero[:, None, None], y * out(K, K) - PI**2 / y * out(v0, v0), J), B

    def slow(self, chi, N=96, rho=.495):
        """The same by quadrature."""
        t, y = self.t, self.y
        M = int(np.ceil(N * max(1, y) / 8)) * 8
        s, r = np.meshgrid(np.arange(N) / N, np.arange(M) / M - .5, indexing="ij")
        z = s + r * t
        zz = np.min([np.abs(z - a - b * t) for a in (-1, 0, 1, 2) for b in (0, -1, 1)], axis=0)
        w = 1 - bump(zz / rho)
        ok = w > 0
        z = z[ok]
        V, v0 = self.basis(chi, z)
        J = (V * np.abs(dt1(t) / th1(z, t))**4 * w[ok] * y / (N * M)) @ V.conj().T
        x, g = leggauss(48)
        r0 = .06
        rr = np.r_[r0 + (rho - r0) * (x + 1) / 2, r0, 1.5 * r0]
        Z = np.multiply.outer(rr, np.exp(2j * PI * (np.arange(40) + .5) / 40))
        F = np.abs(dt1(t) * Z.ravel() / th1(Z.ravel(), t)).reshape(Z.shape)**4
        V = self.basis(chi, Z.ravel())[0].reshape(2, *Z.shape)
        G = np.einsum("iab,jab,ab->ija", V, V.conj(), F) / 40
        A, B = np.outer(v0[:, 0], v0[:, 0].conj()), np.outer(v0[:, 1], v0[:, 1].conj())
        rad = (bump(rr / rho) * G - A[..., None] - B[..., None] * rr**2) / rr**3 * 2 * PI
        p, q = rad[..., -2] / r0, rad[..., -1] / (1.5 * r0)
        c2 = (q - p) / (1.25 * r0**2)
        return J + (rad[..., :-2] * g).sum(-1) * (rho - r0) / 2 + (p - c2 * r0**2) * r0**2 / 2 + c2 * r0**4 / 4 - PI * A / rho**2 + 2 * PI * B * np.log(rho)


TOPY = 3.2                                                             # above 3.8 the cancellation of the left pole leaves no digits


def nodes(na=8, nl=8, nu=8):
    """As nosusy_quarter_torus.nodes, fewer points."""
    g, w = leggauss(na)
    out = []
    for u, wu in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - u * u)
        for x, wb in zip(g, w, strict=True):
            y = lo + (1 - lo) * (x + 1) / 2
            out.append((complex(u, y), 2 * wu * wb * (1 - lo) / 2 / y**3, -1))
    us = (np.arange(nu) + .5) / (2 * nu)
    g, w = leggauss(nl)
    for a, b in ((1, 1.6), (1.6, TOPY)):
        for x, wb in zip(g, w, strict=True):
            y = a + (b - a) * (x + 1) / 2
            out += [(complex(u, y), wb * (b - a) / 2 / y**3 / nu, -1) for u in us]
    for i, y in enumerate(np.linspace(1.9, 3.4, 8)):
        out += [(complex(u, y), 0., i) for u in us]
    return out


class Torus:
    """M: a string with the attributes of turn_theorem_quarter.Quarter (v, u, x, S0, F, V, U, VV, UU, VU, order), point E6."""

    def __init__(self, M, node=None):
        self.M, self.N = M, M.order
        self.nodes = nodes(*(node or ()))
        self.t = np.array([x[0] for x in self.nodes])
        self.w = np.array([x[1] for x in self.nodes])
        self.i = np.array([x[2] for x in self.nodes])
        self.Z = [ZTable(t) for t in self.t]
        self.pre = np.array([t.imag / PI**2 / (eta(t)**24 * np.conj(eta(t))**12) for t in self.t])

    def block(self, g, w, K, t, zL, zR):
        """L[class, block, z] and R[K][(class, V/S), block, z] with the phase in L.  g: blocks (a, b, al, be)."""
        M = self.M
        a, b, al, be = (np.asarray(x, float)[:, None] for x in np.array(g).T)
        s, C = [a * M.v[i] + b * M.u[i] for i in range(3)], [al * M.v[i] + be * M.u[i] for i in range(3)]
        L = e6(t, s[2], C[2], w[16:], zL) * e8(t, s[0], C[0], w[:8], zL) * e8(t, s[1], C[1], w[8:16], zL)
        L = L * e(-(al * (a * M.VV + b * M.VU) + be * (a * M.VU + b * M.UU)) / 2)
        R, D = [], {}
        for k in K:
            A = e6(t, a * M.x, al * M.x, k[:8], zR)
            r = tuple(np.round(k[8:], 6))
            if r not in D:
                D[r] = d4(t, a * M.S0 + b * M.F, al * M.S0 + be * M.F, k[8:], zR)
            R.append(A[:, None] * D[r][None])
        return L, np.array(R)

    def zero(self, t):
        """Z(tau) eta^24 conj(eta)^12."""
        g = list(itertools.product(range(self.N), range(2), range(self.N), range(2)))
        L, R = self.block(g, np.zeros(24), [np.zeros(12)], t, np.zeros(1), np.zeros(1))
        return (L[:, None] * R[0].conj()).sum() / (2 * self.N)

    def order(self, w, K):
        for n in range(1, 13):
            x = n * w[16:] @ LX["E6"].W.T, np.concatenate([n * w[:8], n * w[8:16]]).reshape(2, 8) @ self.e8w().T
            ok = all(np.abs(y - np.round(y)).max() < 1e-5 for y in x) and np.abs(n * w[16:] @ LX["E6"].S.T @ np.linalg.inv(LX["E6"].S @ LX["E6"].S.T) - np.round(n * w[16:] @ LX["E6"].W.T)).max() < 1e-5
            for k in K:
                y, r = n * k[:8] @ LX["E6"].W.T, n * k[8:]
                ok &= np.abs(y - np.round(y)).max() < 1e-5 and np.abs(r - np.round(r)).max() < 1e-5 and round(r.sum()) % 2 == 0
            if ok:
                return n
        raise ValueError("order")

    @staticmethod
    def e8w():
        from turn_theorem_spectrum import L8
        return L8.W

    def table(self, w, aw, K):
        """[value of the integral over z] by (node, K), and the coefficient of the 1/|z|^2 term."""
        n = self.order(w, K)
        N, M = self.N, self.M
        g = np.gcd(aw, N) if aw else N
        assert n % (N // g) == 0
        reps = list(itertools.product(range(g), range(2), range(g), range(2)))
        weight = (N / g)**2 / (2 * N) / n**4
        js = np.array(list(itertools.product(range(n), range(-((n - 1) // 2), n - (n - 1) // 2))))
        z0 = np.array([.171 + .06j, .671 + .06j])
        out, sub = np.zeros((len(self.t), len(K)), complex), np.zeros((len(self.t), len(K)), complex)
        ks = np.array(list(itertools.product(range(n), repeat=2)))
        g4 = np.array(reps, float)
        cs = np.arange(3)[:, None, None] * np.r_[np.zeros(21), np.array([1, 1, -1]) * 2 / 3]
        p = g4[:, :1] * np.concatenate(M.v) + g4[:, 1:2] * np.concatenate(M.u) + cs
        C = g4[:, 2:3] * np.concatenate(M.v) + g4[:, 3:] * np.concatenate(M.u)
        phi = np.stack([n * (p @ w), np.broadcast_to(-n * (C @ w), (3, len(reps)))], -1) / n                             # characters of the n-translations over n
        ph0 = np.exp(-2j * PI * np.einsum("jd,cbd->cbj", js, phi))
        ph1 = np.exp(-2j * PI * (ks @ js.T) / n)
        chi = phi[:, :, None] + ks / n
        chi = chi - np.floor(chi + 1e-7)
        for it, t in enumerate(self.t):
            pts = (z0[:, None] + js[:, 0] + js[:, 1] * t).ravel()
            fac = np.exp(2j * PI * (t * np.tile(js[:, 1]**2, 2) + 2 * np.repeat(z0, len(js)) * np.tile(js[:, 1], 2)))    # q^(j^2) e(2 j z)
            L, R = self.block(reps, w, K, t, pts, pts)
            L, R = (L * fac).reshape(3, len(reps), 2, -1), (R * fac).reshape(len(K), 3, 2, len(reps), 2, -1)
            Lh = np.einsum("cbzj,xj,cbj->cbzx", L, ph1, ph0)
            Rh = np.einsum("kcvbzj,xj,cbj->kcvbzx", R, ph1, ph0)
            J, B = self.Z[it](chi)                                                                                      # [c, b, x, e, e']
            m = (chi[..., :1] + np.arange(2))[..., None] + 2 * LS
            V = np.einsum("cbxel,cbxelz->cbxze", np.exp(-2j * PI * chi[..., 1, None, None] * LS + .5j * PI * t * m * m), np.exp(2j * PI * np.multiply.outer(m, z0)))
            V = np.linalg.inv(V)
            cl = np.einsum("cbxez,cbzx->cbxe", V, Lh)
            cr = np.einsum("cbxez,kcvbzx->kcvbxe", V, Rh).conj()
            out[it] = weight * np.einsum("cbxe,cbxef,kcvbxf->k", cl, J, cr, optimize=True)
            sub[it] = weight * np.einsum("cbxe,cbxef,kcvbxf->k", cl, B, cr, optimize=True)
        return out * self.pre[:, None], sub * self.pre[:, None]

    def total(self, f):
        """The y dependence at large y is exact: the leg integral over Im z gives y, or y and y^2 with exp(-4 pi h y), h = massive level.  (integral with the tail, coefficient of the massless tail f ~ A y, misfit)."""
        v = f @ self.w
        n = self.i.max() + 1
        ys = np.linspace(1.9, 3.4, n)
        ln = np.array([f[self.i == k].mean() for k in range(n)])
        fun = [lambda y: y] + [lambda y, k=k, p=p: y**(1 + p) * np.exp(-2 * PI * k * (y - 1.9) / 3) for k in (1, 2) for p in (0, 1)]                   # massive levels k / 6
        C = np.array([z(ys) for z in fun]).T
        c = np.linalg.lstsq(C / ys[:, None], ln / ys, rcond=None)[0]
        x, g = leggauss(40)
        z = TOPY + 4 * (x + 1)
        tail = c[0] / TOPY + sum(4 * (g * h(z) / z**3).sum() * q for h, q in zip(fun[1:], c[1:], strict=True))
        return v + tail, c[0], np.abs(C @ c - ln).max()

    def mass(self, w, aw, K0, cur):
        """Hermitian mass matrix among the right states K0 with the same left weight w: (matrix, worst misfit, worst imaginary or 1/|z|^2 coefficient)."""
        P = [cur.raise_(k) for k in K0]
        K, at = [], []
        for q in P:
            r = []
            for k, a in q:
                i = next((i for i, x in enumerate(K) if np.abs(x - k).max() < 1e-5), None)
                if i is None:
                    i = len(K)
                    K.append(k)
                r.append((i, a))
            at.append(r)
        first, ix = {}, []                                                 # equal right sums: K in the same orbit of the Weyl group that keeps x (seen on the 27 weights of one class, so that the outer automorphism does not enter)
        W27 = np.array([y for y in LX["E6"].near(LX["E6"].classes[1], 1.4)])
        gr = np.round(W27 @ self.M.x % 1, 4) % 1
        for k in K:
            h = tuple(sorted(zip(gr.tolist(), np.round(W27 @ k[:8], 3).tolist(), strict=True))), tuple(sorted(zip(np.round(self.M.S0[1:], 3).tolist(), np.round(k[9:], 3).tolist(), strict=True)))
            ix.append(first.setdefault(h, len(ix)))
        ux = sorted(set(ix))
        self.different = len(ux)
        f, sub = (z[:, [ux.index(i) for i in ix]] for z in self.table(w, aw, [K[i] for i in ux]))
        val = [self.total(f[:, i].real) for i in range(len(K))]
        X = np.zeros((len(K0), len(K)), complex)
        for i, r in enumerate(at):
            for j, a in r:
                X[i, j] += a
        d = -.5 * MASS * np.array([v[0] for v in val])
        lg = np.array([(sub[:, i].real * self.w).sum() for i in range(len(K))])
        return (X * d) @ X.conj().T, max(v[2] for v in val), np.abs((X * lg) @ X.conj().T).max(), d


def third(v, u):
    """String with the order-3 turn (1/3, 1/3, 1/3) and a separate h, as control: attributes of Quarter."""
    from nosusy_sixth_right import grading
    from turn_theorem_sixh import P6, Six

    class Third(Six):
        S0 = np.array([0, 1 / 3, 1 / 3, -2 / 3])
        right_cache, order = {}, 3

        def __init__(self, v, u):
            self.name, self.p, self.x, self.v, self.u = "E6", P6, grading(3, (24, 27, 27))[0], v, u
            self.V, self.U = np.concatenate(v), np.concatenate(u)
            self.VV, self.UU, self.VU = self.V @ self.V - self.x @ self.x - self.S0 @ self.S0, self.U @ self.U - 1, self.V @ self.U
    return Third(v, u)


def scalars(M):
    """{(sector a, b, rounded left weight): (w, [K0])}."""
    out = {}
    for a in range(M.order):
        for b in range(2):
            for p, k, r, bos, en in M.states(a, b):
                if bos and abs(r[0]) < .4 and p.any() and abs(en) < TOL:
                    out.setdefault((a, b, *np.round(p, 4)), (p, []))[1].append(np.r_[k, r])
    return out


__all__ = ["Current", "Torus", "scalars", "third"]
