# ruff: noqa: E501, E741
r"""Exact one-loop energy along a flat direction made of untwisted scalars, for the strings of nosusy_e6_engine  (task nosusy-fall).

Three untwisted scalars with charges a1 + a2 + a3 = 0 (roots, products -1) and the same right plane e: the vev is a current of the left SU(3) of these roots, so the turn becomes a rotation by 120 degrees of
their plane and the vev becomes a boost between that plane (complex number z_L) and the line e of the right C^3.  Only the sectors without the turn see it:
    I(t) = I(0) + (P(t) - P(0)) / 3,    P = energy integral of the torus string (the parent) divided by h alone,    V = -(M_s^4 / (2 (2 pi)^4)) I.
P: sum over the lattice Gamma = {(p_L, p_R)} of signature (22, 6) and its translate by delta.  Left plane and right six directions are enumerated, the other 20 directions stay in theta functions.
"""
import itertools
from functools import lru_cache

import e6_vacuum_energy as ve
import nosusy_z3_masses as nm
import numpy as np
from nosusy_e6_engine import GLUE, RG, Left, comp, klass, lattice, simple_of, vec
from nosusy_z3_model import AL, AR, WL, WR
from scipy.special import expn

PI = np.pi
L6 = Left("E6E6E6A2A2")


def adapt(t, a1, a2):
    """Isometry of the component t that sends a1, a2 to the simple roots of its first plane and keeps lattice and class."""
    if t == "A2":
        S, T = np.stack([a1, a2, np.ones(3)]), np.stack([*AL, np.ones(3)])
        O = np.linalg.solve(S, T)
        if klass(t, WL @ O) == 1:
            return O
        # -1 exchanges the classes: use the other orientation of the plane
        return np.linalg.solve(np.stack([a2, a1, np.ones(3)]), T)
    r = comp(t)[0]
    c = simple_of(r[(np.abs(r @ a1) < 1e-6) & (np.abs(r @ a2) < 1e-6)])
    assert len(c) == 4
    i = next(k for k in range(1, 4) if abs(c[0] @ c[k] + 1) < 1e-6)
    A, B = [c[0], c[i]], [c[k] for k in range(1, 4) if k != i]
    J = [np.repeat(np.eye(3)[k], 3) for k in range(3)]
    e = [np.pad(AL, ((0, 0), (3 * k, 6 - 3 * k))) for k in range(3)]
    T = np.vstack([*e, J])
    have = {tuple(np.round(x, 5) + 0.) for x in r}
    one = lattice(t, 1)
    one = one[(one * one).sum(1) < 1.4][0]
    for x, y in ((A, B), (B, A)):
        for u, v, w in itertools.product((0, 1), repeat=3):
            S = np.vstack([[a1, a2][::1 - 2 * w], x[::1 - 2 * u], y[::1 - 2 * v], J])
            O = np.linalg.solve(S, T)
            if {tuple(z) for z in np.round(r @ O, 5) + 0.} == have and klass(t, one @ O) == 1:
                return O
    raise ValueError("no isometry")


def basis(b):
    q = np.linalg.qr(b.T)[0].T
    return q * np.sign(np.array([q[0] @ b[0], q[1] @ b[1]]))[:, None]


UL, UR = basis(AL), basis(AR)


def turn_sense(b, u):
    """+1 if the cyclic permutation of the three letters is +120 degrees in the basis u."""
    x = b[0]
    a, c = u @ x, u @ np.roll(x, 1)
    return np.sign(a[0] * c[1] - a[1] * c[0])


def plane_points(b, w, c, cap):
    m = int(1.2 * np.sqrt(cap)) + 2
    n = np.stack(np.meshgrid(*[np.arange(-m, m + 1)] * 2, indexing="ij"), -1).reshape(-1, 2)
    x = n @ b + c * w
    return x[(x * x).sum(1) <= cap + 1e-9]


class Fall:
    """V: five Kac labels; tri: the three charges (33 numbers) of the direction."""

    def __init__(self, V, tri, L=L6):
        self.L = L
        tri = np.array(tri, float)
        assert np.abs(tri.sum(0)).max() < 1e-5
        self.c = next(i for i in range(len(L.types)) if np.abs(tri[:, L.off[i]:L.off[i + 1]]).max() > .1)
        o = slice(L.off[self.c], L.off[self.c + 1])
        assert np.abs(np.delete(tri, np.r_[o], 1)).max() < 1e-5
        self.o, self.O = o, adapt(L.types[self.c], tri[0, o], tri[1, o])
        self.x = vec(L, V)
        self.x[o] = self.x[o] @ self.O
        self.d = 9. * self.x                                            # = 3 V modulo L
        p = self.d[o][:3]
        n = np.linalg.lstsq(AL.T, p, rcond=None)[0]
        assert np.abs(n - np.round(n)).max() < 1e-5, n
        self.d[o.start:o.start + 3] = 0.                                # a root of the first plane
        # v in the plane: the turn there is a shift with products 1/3 with the three charges
        self.g = np.array([self.d @ self.d - RG[1, 1], 0.])[0]
        assert abs(self.g - round(self.g)) < 1e-5
        self.memo = {}

    def left(self, tau, a, b):
        """G[x][j]: theta functions of the other 20 left directions over eta^24, class x of the first plane, right class j."""
        L, C = self.L, np.zeros((3, 3), complex)
        zero, sh, ph, T = np.zeros((1, 3), complex), a * self.d, b * self.d, []
        for i in range(len(L.types)):
            o, n = L.off[i], L.dim[i] // 3
            T.append([[y[0] for y in nm.plane(AL, WL, zero, tau, sh[o + 3 * k:o + 3 * k + 3], ph[o + 3 * k:o + 3 * k + 3])] if i != self.c or k else None for k in range(n)])
        for w, j in L.star:
            y = 1
            for i, g in enumerate(w):
                if i != self.c:
                    t = T[i]
                    y = y * (t[0][g] if len(t) == 1 else sum(t[0][k] * t[1][(k + g) % 3] * t[2][(k + 2 * g) % 3] for k in range(3)))
            g, t = w[self.c], T[self.c]
            if len(t) == 1:
                C[g, j] += y
            else:
                for k in range(3):
                    C[k, j] += y * t[1][(k + g) % 3] * t[2][(k + 2 * g) % 3]
        return C * np.exp(-1j * PI * a * b * self.g) / complex(np.asarray(ve.eta(tau)).ravel()[0])**24

    def coef(self, tau):
        """Everything except the eight directions, both h sectors, projected on h."""
        if tau not in self.memo:
            self.memo[tau] = sum(self.left(tau, a, b) * np.conj(right(tau, a, b)) for a in range(2) for b in range(2)) / 2
        return self.memo[tau]

    def levels(self, y=.5, m=24):
        """Series: {(a, b): c[x, j, 12 A + 12]}, G = sum c q^A."""
        if not hasattr(self, "_lev"):
            self._lev = {(a, b): series(lambda t, a=a, b=b: self.left(t, a, b), y, m) for a in range(2) for b in range(2)}
        return self._lev

    def degeneracy(self, x, j, B, N):
        """Bosons - fermions of right level B (0 = -1/2, 1 = 0, ...) for a vector of class (x, j) with invariant norm N = n_L - n_R (array); one row for each h sector."""
        A = np.round(12 * ((B - 1) / 2 - N / 2) + 12).astype(int)
        out = []
        for a in range(2):
            t = 0
            for b in range(2):
                c, r = self.levels()[a, b][x, j], right_levels()[a, b]
                t = t + np.where((A >= 0) & (A < 72), c[np.clip(A, 0, 71)], 0) * np.conj(r[6 * B + 6]) / 2
            out.append(t.real)
        return np.array(out)

    def states(self, E, w, cap=3.6):
        """(mass n_R + 2 B, bosons - fermions, h sector) of the light states: alpha' m^2 = 2 (n_R' + 2 B)."""
        M, Dg, S = [], [], []
        for (x, j), (nl, nr) in boosted(E, w).items():
            for B in range(6):
                m = nr + B - 1
                k = m < cap
                if k.any():
                    d = self.degeneracy(x, j, B, (nl - nr)[k])
                    for a in range(2):
                        q = np.abs(d[a]) > 1e-3
                        M.append(m[k][q])
                        Dg.append(d[a][q])
                        S.append(np.full(int(q.sum()), a))
        return np.concatenate(M), np.concatenate(Dg), np.concatenate(S)

    def energy(self, E, w, n1=8, n2=10, parts=False, top=1.4):
        """P(w) = int_F d^2tau / tau_2^3 Z of the parent.  Above tau_2 = top the sum over states is exact."""
        low = 0
        for x, wx in zip(*ve.gauss(n1, -.5, .5), strict=True):
            for y, wy in zip(*ve.gauss(n2, np.sqrt(1 - x * x), top), strict=True):
                low += wx * wy / y**3 * self.value(E, w, complex(x, y)).real
        m, d, a = self.states(E, w)
        if (m[a == 1] < -1e-9).any():
            return np.nan
        high = d @ e3(2 * PI * top * np.clip(m, 0, None)) / top**2
        return (low, high) if parts else low + high

    def slope(self, E, n1=8, n2=8, top=1.4):
        """(P, gradient of P by the boost, a vector of C^3) at the point where the vectors E are given."""
        low, g = 0, np.zeros(3, complex)
        cur = {k: 2 * zl[:, None].conj() * zr for k, (zl, zr) in E.items()}   # d n_R = Re(w* . cur)
        nrm = boosted(E, np.zeros(3))
        for x, wx in zip(*ve.gauss(n1, -.5, .5), strict=True):
            for y, wy in zip(*ve.gauss(n2, np.sqrt(1 - x * x), top), strict=True):
                tau, C = complex(x, y), self.coef(complex(x, y))
                for k, (nl, nr) in nrm.items():
                    v = (C[k] * np.exp(1j * PI * (tau * nl - np.conj(tau) * nr))).real * wx * wy / y**3
                    low += v.sum()
                    g -= 2 * PI * y * (v @ cur[k])
        for (x, j), (nl, nr) in nrm.items():
            for B in range(6):
                m = nr + B - 1
                k = m < 3.6
                d = self.degeneracy(x, j, B, (nl - nr)[k]).sum(0)
                q = np.abs(d) > 1e-3
                m, d = np.maximum(m[k][q], 0), d[q]
                low += d @ e3(2 * PI * top * m) / top**2
                g -= 2 * PI * ((d * expn(2, 2 * PI * top * np.maximum(m, 1e-12)) / top) @ cur[x, j][k][q])
        return low, g

    def second(self, E, n1=8, n2=8, top=1.4):
        """Second derivative of P along the first right plane at the start (mean over the phase of the boost)."""
        out = 0
        A = {k: (2 * np.abs(zl)**2 * np.abs(zr[:, 0])**2, 2 * (np.abs(zl)**2 + np.abs(zr[:, 0])**2)) for k, (zl, zr) in E.items()}   # mean of (n')^2, n''
        nrm = boosted(E, np.zeros(3))
        for x, wx in zip(*ve.gauss(n1, -.5, .5), strict=True):
            for y, wy in zip(*ve.gauss(n2, np.sqrt(1 - x * x), top), strict=True):
                tau, C, s = complex(x, y), self.coef(complex(x, y)), 2 * PI * y
                for k, (nl, nr) in nrm.items():
                    v = (C[k] * np.exp(1j * PI * (tau * nl - np.conj(tau) * nr))).real
                    out += wx * wy / y**3 * (v @ (s * s * A[k][0] - s * A[k][1]))
        for (x, j), (nl, nr) in nrm.items():
            for B in range(6):
                m = nr + B - 1
                k = m < 3.6
                d = self.degeneracy(x, j, B, (nl - nr)[k]).sum(0)
                q = np.abs(d) > 1e-3
                m, d, a, b = np.maximum(m[k][q], 1e-12), d[q], A[x, j][0][k][q], A[x, j][1][k][q]
                out += d @ ((2 * PI)**2 * np.where(a > 1e-9, expn(1, 2 * PI * top * m), 0) * a - 2 * PI * expn(2, 2 * PI * top * m) / top * b)
        return out

    def value(self, E, w, tau):
        C, n = self.coef(tau), boosted(E, w)
        out = 0
        for k, (nl, nr) in n.items():
            q = nl + nr < 24 / tau.imag / PI + 4
            out += C[k] * np.exp(1j * PI * (tau * nl[q] - np.conj(tau) * nr[q])).sum()
        return out


    def lowest(self, E, w):
        """Lowest level n_R - 1 of the scalars of the h sector (tachyon if negative)."""
        out = 9.
        for (x, j), (nl, nr) in boosted(E, w).items():
            k = nr < 3
            if k.any():
                out = min(out, nr[k][np.abs(self.degeneracy(x, j, 0, (nl - nr)[k])[1]) > 1e-3].min(initial=9.))
        return out - 1


def e3(x):
    """int_1^inf dt exp(-x t) / t^3."""
    return np.where(x > 1e-12, expn(3, np.maximum(x, 1e-12)), .5)


def right(tau, a, b):
    """Right fermions of the h sector (a, b) over eta^12 (function of tau, to be conjugated)."""
    f = 0
    for half, sign, w in ((0, 1, .5), (0, -1, -.5), (.5, 1, -.5), (.5, -1, -.5)):
        f = f + w * np.prod([nm.th(half, sign, np.zeros(1, complex), tau, a * (k == 0), b * (k == 0)) for k in range(4)], axis=0)
    return f[0] / complex(np.asarray(ve.eta(tau)).ravel()[0])**12


def series(f, y=.5, m=24):
    """Coefficients c[..., 12 A + 12] of f = sum c q^A for A = -1, -11/12, ... , 5 - 1/12."""
    n = 12 * m
    v = np.array([f(complex(12 * k / n, y)) for k in range(n)])
    k = np.arange(72) - 12
    c = np.tensordot(np.exp(-2j * PI * np.outer(k, np.arange(n)) / n), v, 1) / n
    c = c * np.exp(2 * PI * y * k / 12).reshape(-1, *[1] * (v.ndim - 1))
    return np.moveaxis(c, 0, -1)


@lru_cache(None)
def right_levels():
    return {(a, b): series(lambda t, a=a, b=b: right(t, a, b)) for a in range(2) for b in range(2)}


def planar():
    """Points of the left plane and of a right plane as complex numbers, on which the turn is the same phase."""
    sl, sr = turn_sense(AL, UL), turn_sense(AR, UR)

    def cx(x, u, s):
        y = x @ u.T
        return y[:, 0] + 1j * s * y[:, 1]

    def points(cap):
        return [cx(plane_points(AL, WL, x, cap), UL, sl) for x in range(3)], [cx(plane_points(AR, WR, x, cap), UR, sr) for x in range(3)]
    return points


def join(first, cap):
    """first[x, k] = (z_L, z_1, norm): left plane with the first right plane; the other two planes are added with total norm <= cap."""
    pl, out = planar()(cap)[1], {}
    for j in range(3):
        for x in range(3):
            A, B = [], []
            for cl, cr in GLUE["E"]:
                if cl != cr or (cr[1] - cr[0]) % 3 != j:
                    continue
                zl, z1, n0 = first[x, cr[0]]
                y = z1[:, None]
                for k in cr[1:]:
                    n = n0[:, None] + np.abs(pl[k])[None]**2
                    a, b = np.nonzero(n <= cap + 1e-9)
                    zl, y, n0 = zl[a], np.hstack([y[a], pl[k][b][:, None]]), n[a, b]
                A.append(zl)
                B.append(y)
            out[x, j] = np.concatenate(A), np.vstack(B)
    return out


def eight(cap, t=0., phase=1., reach=None):
    """Vectors of the left plane and the right six directions: {(x, j): (z_L, z_R (3))}, |z_L|^2 + |z_R|^2 <= cap after the boost t.phase of the first right plane
    (z_L, z_R are given after that boost)."""
    zl, zr = planar()(cap * np.exp(2 * t) if reach is None else reach)
    c, s, first = np.cosh(t), np.sinh(t), {}
    for x in range(3):
        for k in range(3):
            a, b = zl[x][:, None], zr[k][None]
            u, v = c * a + s * b * np.conj(phase), c * b + s * a * phase
            n = np.abs(u)**2 + np.abs(v)**2
            q = np.nonzero(n <= cap + 1e-9)
            first[x, k] = u[q], v[q], n[q]
    return join(first, cap)


def lll(B, delta=.9):
    """Reduced basis (rows) for the Euclidean norm."""
    B, k = B.copy(), 1
    while k < len(B):
        Q = np.linalg.qr(B[:k + 1].T)[1]
        for j in range(k - 1, -1, -1):
            r = np.round(Q[j, k] / Q[j, j])
            if r:
                B[k] -= r * B[j]
                Q[:, k] -= r * Q[:, j]
        if Q[k, k]**2 < (delta - (Q[k - 1, k] / Q[k - 1, k - 1])**2) * Q[k - 1, k - 1]**2 - 1e-12:
            B[[k - 1, k]] = B[[k, k - 1]]
            k = max(k - 1, 1)
        else:
            k += 1
    return B


def short(B, cap):
    """All vectors of the lattice with rows B and norm <= cap."""
    n = len(B)
    R = np.linalg.qr(B.T)[1]
    x, c, rest = np.zeros((1, 0)), np.zeros((1, n)), np.full(1, cap + 1e-9)          # c: component along each direction from the coordinates already fixed
    for i in range(n - 1, -1, -1):
        r = abs(R[i, i])
        h = np.sqrt(np.maximum(rest, 0)) / r
        mid = -c[:, i] / R[i, i]
        lo, hi = np.ceil(mid - h), np.floor(mid + h)
        m = np.maximum(hi - lo + 1, 0).astype(int)
        j = np.repeat(np.arange(len(x)), m)
        v = lo[j] + np.arange(len(j)) - np.repeat(np.cumsum(m) - m, m)
        c = c[j] + v[:, None] * R[:, i][None]
        rest = rest[j] - c[:, i]**2
        x = np.hstack([v[:, None], x[j]])
    return x @ B


class Eight:
    """The lattice A2* + E6* in the frame of a point: M (4 x 4 complex, in U(1, 3)) acts on (z_L, z_R)."""

    def __init__(self, M=None):
        self.M = np.eye(4, dtype=complex) if M is None else M
        zl, zr = planar()(9.)
        rows = [[z, 0, 0, 0] for z in zl[1][abs(abs(zl[1])**2 - 2 / 3) < 1e-6][:2]]
        a, w = zr[0][abs(abs(zr[0])**2 - 2) < 1e-6], zr[1][abs(abs(zr[1])**2 - 2 / 3) < 1e-6]
        a = [a[0], a[0] * np.exp(2j * PI / 3)]
        rows += [[0, *(z if k == i else 0 for k in range(3))] for i in range(2) for z in a]
        rows += [[0, z, z, z] for z in (w[0], w[0] * np.exp(2j * PI / 3))]
        self.rows = np.array(rows, complex)
        # E6* = words (x, x + j, x + 2 j): generated by A2^3, (1, 1, 1) and (0, 1, 2)
        extra = np.array([[0, 0, z, 2 * z] for z in (w[0], w[0] * np.exp(2j * PI / 3))])
        self.rows = basis_of(np.vstack([self.rows, extra, [[0, 0, 0, z] for z in a]]))
        self.wl, self.wr = zl[1][0], zr[1][0]
        self.al, self.ar = zl[0][abs(abs(zl[0])**2 - 2) < 1e-6][0], a[0]

    def at(self, w):
        t = np.linalg.norm(w)
        e = np.asarray(w, complex) / t if t > 0 else np.zeros(3, complex)
        B = np.eye(4, dtype=complex)
        B[0, 0] = np.cosh(t)
        B[0, 1:], B[1:, 0] = np.sinh(t) * e.conj(), np.sinh(t) * e
        B[1:, 1:] += (np.cosh(t) - 1) * np.outer(e, e.conj())
        new = object.__new__(Eight)
        new.__dict__.update(self.__dict__)
        new.M = B @ self.M
        return new

    def vectors(self, cap):
        r = self.rows @ self.M.T
        B = lll(np.hstack([r.real, r.imag]))
        x = short(B, cap)
        z = x[:, :4] + 1j * x[:, 4:]
        o = z @ np.linalg.inv(self.M).T

        def cls(u, w, a):
            return np.argmin([eis((u - c * w) / a) for c in range(3)], 0)
        xl = cls(o[:, 0], self.wl, self.al)
        c = [cls(o[:, k], self.wr, self.ar) for k in (1, 2, 3)]
        j = (c[1] - c[0]) % 3
        assert ((c[2] - c[1]) % 3 == j).all()
        return {(p, q): (z[(xl == p) & (j == q), 0], z[(xl == p) & (j == q), 1:]) for p in range(3) for q in range(3)}


def eis(q):
    """Distance vector of a complex number to the Eisenstein integers (0 if it is one)."""
    y = q.imag / np.sqrt(3) * 2
    x = q.real + y / 2
    return np.abs(x - np.round(x)) + np.abs(y - np.round(y))


def basis_of(gen):
    """Z-basis of a lattice given by complex generators (rows)."""
    import sympy as sp
    from sympy.matrices.normalforms import hermite_normal_form
    X = np.hstack([gen.real, gen.imag])
    keep = []
    for x in X:                                                        # independent rows first
        if np.linalg.matrix_rank(np.array([*keep, x]), tol=1e-6) == len(keep) + 1:
            keep.append(x)
    K = np.array(keep)
    c = X @ np.linalg.inv(K)
    assert np.abs(c * 3 - np.round(c * 3)).max() < 1e-6
    H = np.array(hermite_normal_form(sp.Matrix(np.round(c * 3).astype(int).tolist()).T).T.tolist(), float) / 3
    Y = H @ K
    return Y[:, :4] + 1j * Y[:, 4:]


def boosted(E, w):
    """Norms after the boost exp of w in C^3 (rapidity |w|, line w/|w|): {(x, j): (n_L, n_R)}."""
    t = np.linalg.norm(w)
    e = np.asarray(w, complex) / t if t > 0 else np.array([1., 0, 0], complex)
    c, s = np.cosh(t), np.sinh(t)
    out = {}
    for k, (zl, zr) in E.items():
        p = zr @ e.conj()
        nl = np.abs(c * zl + s * p)**2
        out[k] = nl, nl - np.abs(zl)**2 + (np.abs(zr)**2).sum(1)
    return out
