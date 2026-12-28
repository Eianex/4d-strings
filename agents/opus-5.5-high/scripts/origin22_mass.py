# ruff: noqa: E501, E741
r"""One-loop masses of the scalars of the h = g^2 sector of the D = 4 half-turn strings of origin22_half.py  (task origin-22).

Right side at the D6 point = 20 real fermions: psi (2, spacetime), chi_i, y_i, w_i (6 each), dX_i = y_i w_i, supercurrent chi_i y_i w_i.  g reverses chi and y.
Every scalar of the h sector is (left current J of the extended lattice, vector w with w^2 = 2) x (w_i or y_i).  In the other picture the right factor is a current K:
    type E: g = +1 on J, state w_i, K = chi_i y_i;      type O: g = -1 on J, state y_i, K = chi_i w_i.
J K is exactly marginal, so moving it is a boost of the lattice that mixes J and K, and
    m^2 ~ V'' = -(1/2) int d^2 tau / y^3 eta^-24 conj(eta)^-12 sum [16 pi^2 y^2 <l^2 r^2> - 4 pi y <l^2 + r^2>]
over the pairs of spin structures (A for the fermions of K, B for the other 8) with K and J periodic:  A = B (sectors without g) and the six pairs A != B (sectors with g).
Left side:  F (A = B = 3) = (1/4) sum over the bosonic vectors, weight 11;  K_43 = the same with the sign of g;  K_23 = sector g.  With l^2 - w^2/22 the weight is 13.  Each is a polynomial
in the theta functions fixed by the vectors of small norm.  Units M_s^4/(2 pi)^4, factor 1/2 of the projector on g included.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from origin22_half import dual_classes

PI = np.pi
MASS = 3 / (2 * PI**2)                                                 # units of origin-18 to origin-21


def thetas(t, n=30):
    """theta_2, theta_3, theta_4, eta and (1/(pi i)) d/dtau of the first three (= sum r^2 q^(r^2/2))."""
    m = np.arange(-n, n + 1)
    e3, e2 = np.exp(1j * PI * t * m**2), np.exp(1j * PI * t * (m + .5)**2)
    s = (-1.)**m
    eta = np.exp(1j * PI * t / 12) * np.prod(1 - np.exp(2j * PI * t * np.arange(1, 60)))
    return (e2.sum(), e3.sum(), (s * e3).sum()), eta, ((e2 * (m + .5)**2).sum(), (e3 * m**2).sum(), (s * e3 * m**2).sum())


def bosonic(M, top=3.):
    """(a, class, w, sign of g, parity of (y, w)) of the bosonic vectors with whole norm, sectors 1 (a = 0) and g^2 (a = 1)."""
    L, v = M.left, M.sh[0][0]
    out = []
    for a in (0, 1):
        for c in (0, 1):                                               # spinor classes: spin structures of (psi, chi) and (y, w) differ
            W = L.near(L.rep[c] + 2 * a * v, top)
            if not len(W):
                continue
            u = dual_classes(6)[c] + a * np.r_[1, 1, 1, 0, 0, 0]
            r = np.r_[1., 0, 0, 0] + a * np.r_[0., 1, 1, 1]
            ph = W @ (2 * v) - u[:3].sum() - r[1:].sum() - a * (4 * v @ v - 6) / 2
            ok = np.abs(ph - np.round(ph)) < 1e-6
            assert (ok | (np.abs(np.abs(ph - np.round(ph)) - .5) < 1e-6)).all()
            g = np.exp(2j * PI * (W @ v - a * (v @ v - 1.5)))
            assert np.abs(g[ok].imag).max(initial=0) < 1e-6
            out += [(a, c, w, round(x.real), 1 - 2 * ((a + c) % 2)) for w, x in zip(W[ok], g[ok], strict=True)]
    return out


def twisted(M, top=2.5):
    """Left vectors of the sectors g and g^3 by class."""
    L, v = M.left, M.sh[0][0]
    return [(a, c, w) for a in (1, 3) for c in range(4) for w in L.near(L.rep[c] + a * v, top) if abs((w @ w) % 1 - .5) < 1e-5]    # the rest is not level matched


def poly(k):
    """theta3^4, theta4^4 .. as series in q^(1/2), and theta2 with q^(1/8) taken out."""
    N = 8
    t3, t4, t2 = np.zeros(N), np.zeros(N), np.zeros(N)
    for n in range(-4, 5):
        if n * n < N:
            t3[n * n] += 1
            t4[n * n] += (-1)**n
        if n * (n + 1) < N:
            t2[n * (n + 1)] += .5                                      # theta2 / 2

    def p(a, j):
        r = np.zeros(N)
        r[0] = 1
        for _ in range(j):
            r = np.convolve(r, a)[:N]
        return r
    return {3: lambda j: p(t3, j), 4: lambda j: p(t4, j), 2: lambda j: p(t2, j)}[k]


def conv(*x):
    r = x[0]
    for y in x[1:]:
        r = np.convolve(r, y)[:8]
    return r


def series(vec, weight, norms):
    n = np.array([w @ w for w in vec]) if len(vec) else np.zeros(0)
    return np.array([weight[np.abs(n - x) < 1e-5].sum() for x in norms]) / 4


class Mass:
    def __init__(self, M):
        self.W, self.T = bosonic(M), twisted(M)
        self.vec, self.tv = np.array([x[2] for x in self.W]), np.array([x[2] for x in self.T])
        self.gs, self.pc = np.array([x[3] for x in self.W]), np.array([x[4] for x in self.W])
        self.tc = np.array([x[1] for x in self.T])

    def fit(self, typ, l):
        """Coefficients of F, F_P, K, K_P for a scalar of type E or O with left direction l; residual of the unused conditions."""
        q, n = self.vec, (self.vec**2).sum(1)
        P = (q @ l)**2 - n / 22
        s = self.gs if typ == "E" else self.gs * self.pc
        cl = (0, 1) if typ == "E" else (2, 3)
        tw = np.isin(self.tc, cl)
        tq = self.tv[tw]
        tP = (tq @ l)**2 - (tq**2).sum(1) / 22
        N, H = [0, 1, 2, 3], [.5, 1.5, 2.5]
        t2, t3, t4 = poly(2), poly(3), poly(4)
        res = []

        def sh(j, x):
            return np.r_[np.zeros(j), x][:8]
        X = [sh(j, conv(t2(4 * j), t4(4 * j))) for j in range(3)]      # (theta2 theta4)^(4 j) / 16^j
        A = np.array([conv(t3(22 - 8 * j), X[j]) for j in range(3)]).T[:4]
        f = series(q, np.ones(len(q)), N)
        a = np.linalg.lstsq(A, f, rcond=None)[0]
        res.append(np.abs(A @ a - f).max())
        d = t4(4) - 16 * sh(1, t2(4))
        B = np.array([conv(t3(22 - 8 * j), d, X[j]) for j in (1, 2)]).T[:4]
        g = series(q, P, N)
        b = np.linalg.lstsq(B, g, rcond=None)[0]
        res.append(np.abs(B @ b - g).max())
        out = [a, b]
        for deg, ww, tt, sg in ((5, s * 1., np.ones(len(tq)), 1), (6, s * P, tP, -1)):
            r1 = np.array([conv(t4(2 + 4 * (deg - m)), t3(4 * m)) for m in range(deg + 1)]).T[:4]
            # theta2^(2 + 4 n) theta3^(4 m), n = deg - m: starts at q^((2 + 4 n)/8), norm (1 + 2 n)/2;  theta2 = 2 q^(1/8) (..)
            r2 = np.array([sg * 2.**(2 + 4 * (deg - m)) * sh(deg - m, conv(t2(2 + 4 * (deg - m)), t3(4 * m))) for m in range(deg + 1)]).T[:3]
            y = np.r_[series(q, ww, N), series(tq, tt, H)]
            C = np.r_[r1, r2]
            k = np.linalg.lstsq(C / np.abs(C).max(0), y, rcond=None)[0] / np.abs(C).max(0)
            res.append(np.abs(C @ k - y).max())
            out.append(k)
        return out, max(res)


def integrand(t, co):
    """[sectors without g, sectors with g] of the second derivative, without y^-3 and -1/2 and with the projector 1/2."""
    a, b, k, kp = co
    y = t.imag
    th, eta, dt = thetas(t)
    t2, t3, t4 = th
    out = np.zeros(2, complex)

    def term(F, P, dF, A, B, dA):
        """A: fermions of K (one of its six theta functions carries r^2), B: the other four."""
        l2, R0, R2 = P + dF / 22, np.conj(A**6 * B**4), np.conj(A**5 * dA * B**4)
        return 16 * PI**2 * y * y * l2 * R2 - 4 * PI * y * (l2 * R0 + F * R2)
    for i, o1, o2, s, h, sg in ((1, 0, 2, 1, t4**4 - t2**4, 1), (2, 0, 1, -1, t3**4 + t2**4, -1), (0, 1, 2, -1, -(t3**4 + t4**4), -1)):
        x, X = th[i], (th[o1] * th[o2])**4 / 16 * s
        P = sg * h * sum(c * x**(22 - 8 * j) * X**j for j, c in zip((1, 2), b, strict=True))
        F = sg * sum(c * x**(22 - 8 * j) * X**j for j, c in enumerate(a))
        dF = sg * sum(c * x**(22 - 8 * j) * X**j * ((22 - 8 * j) * dt[i] / x + 4 * j * (dt[o1] / th[o1] + dt[o2] / th[o2])) for j, c in enumerate(a))
        out[0] += term(F, P, dF, x, x, dt[i])
    #  pair (A, B), sign of F, sign of P, sign of theta_A^4 and of theta_B^4
    for i, j, s, sp, sa, sb in ((2, 1, 1, 1, 1, 1), (1, 2, -1, -1, 1, 1), (0, 1, 1, -1, 1, 1), (0, 2, 1, -1, -1, 1), (1, 0, -1, 1, 1, 1), (2, 0, -1, 1, 1, -1)):
        A, B, dA, dB = th[i], th[j], dt[i], dt[j]
        e = [c * A**(2 + 4 * (5 - m)) * B**(4 * m) * sa**(5 - m) * sb**m for m, c in enumerate(k)]
        F = s * sum(e)
        dF = s * sum(x * ((2 + 4 * (5 - m)) * dA / A + 4 * m * dB / B) for m, x in enumerate(e))
        P = sp * sum(c * A**(2 + 4 * (6 - m)) * B**(4 * m) * sa**(6 - m) * sb**m for m, c in enumerate(kp))
        out[1] += term(F, P, dF, A, B, dA)
    return out / (eta**24 * np.conj(eta)**12) / 2


def check(co, t=.13 + 1.07j):
    f = lambda t: integrand(t, co) / t.imag                            # noqa: E731
    v = [f(t), f(t + 1), f(-1 / t)]
    return max(np.abs(v[i] - v[0]).max() for i in (1, 2)) / np.abs(v[0]).max()


def integral(f, power=3, top=4.):
    """int_F d^2 tau y^-power f(tau), f(-conj tau) = conj f; massless tail ~ y;  returns (value, coefficient of the tail, residual of the fit of the tail: a y^2 term would be a massless pole)."""
    g, w = leggauss(20)
    tot = 0
    for u, wu in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - u * u)
        for x, wb in zip(g, w, strict=True):
            y = lo + (1 - lo) * (x + 1) / 2
            tot = tot + 2 * wu * wb * (1 - lo) / 2 * f(complex(u, y)).real / y**power
    us = (np.arange(24) + .5) / 48
    line = lambda y: np.mean([f(complex(u, y)).real for u in us], axis=0)   # noqa: E731
    for r0, r1 in ((1, 1.7), (1.7, 2.7), (2.7, top)):
        for x, wb in zip(g[::1], w, strict=True):
            y = r0 + (r1 - r0) * (x + 1) / 2
            tot = tot + wb * (r1 - r0) / 2 * line(y) / y**power
    # level matched part above y = 2.4:  A y + sum over E = 1/4, 1/2, 3/4 of (c1 y + c2 y^2) exp(-4 pi E y);  fitted, then integrated above top
    ys = np.linspace(2.4, top, 12)
    C = np.array([np.r_[y, y * y * 1e-6, *[[y * np.exp(-PI * k * (y - 2.4)), y * y * np.exp(-PI * k * (y - 2.4))] for k in (1, 2, 3)]] for y in ys]) / ys[:, None]
    v = np.array([line(y) for y in ys]) / ys[:, None]
    k = np.linalg.lstsq(C[:, [0, 2, 3, 4, 5, 6, 7]], v, rcond=None)[0]
    A, tail = k[0], k[0] / top
    f0, w0 = leggauss(40)
    z = top + 3 * (f0 + 1)
    for i in (1, 2, 3):
        for p in (0, 1):
            tail = tail + 3 * (w0 * z**(1 + p - power) * np.exp(-PI * i * (z - 2.4))).sum() * k[2 * i - 1 + p]
    res = np.abs(C[:, [0, 2, 3, 4, 5, 6, 7]] @ k - v).max()
    return tot + tail, A, res


def poly_k(k, t, deg=5):
    """The six images of K_43 = theta4^2 sum k_m theta3^(4 m) theta4^(4 (deg - m)), each times conj(theta_A^6 theta_B^4)."""
    (t2, t3, t4), _, _ = thetas(t)
    th = (t2, t3, t4)
    out = 0
    for i, j, s, sa, sb in ((2, 1, 1, 1, 1), (1, 2, -1, 1, 1), (0, 1, 1, 1, 1), (0, 2, 1, -1, 1), (1, 0, -1, 1, 1), (2, 0, -1, 1, -1)):
        A, B = th[i], th[j]
        out += s * sum(c * A**(2 + 4 * (deg - m)) * B**(4 * m) * sa**(deg - m) * sb**m for m, c in enumerate(k)) * np.conj(A**6 * B**4)
    return out


def vacuum(M, m=None):
    """(V in M_s^4, massless N_b - N_f read from the partition function, covariance): the three splittings of the 20 fermions 12 + 8 and the four equal spin structures."""
    m = m or Mass(M)
    a, _, kE, _ = m.fit("E", m.vec[0] * 0)[0]
    kO = m.fit("O", m.vec[0] * 0)[0][2]
    L, v = M.left, M.sh[0][0]
    tw = []
    for s in (0, 1):                                                   # bosons with (y, w) in a spinor class
        for c in (2, 3):
            W = L.near(L.rep[c] + 2 * s * v, 2.5)
            u = dual_classes(6)[c] + s * np.r_[1, 1, 1, 0, 0, 0]
            r = np.r_[1., 0, 0, 0] + s * np.r_[0., 1, 1, 1]
            ph = W @ (2 * v) - u[:3].sum() - r[1:].sum() - s * (4 * v @ v - 6) / 2
            tw += list(W[np.abs(ph - np.round(ph)) < 1e-6])
    kP = fit_k(m.vec, m.pc * 1., np.array(tw))

    def Z(t):
        th, eta, _ = thetas(t)
        o = 0
        for i, o1, o2, s, sg in ((1, 0, 2, 1, 1), (2, 0, 1, -1, -1), (0, 1, 2, -1, -1)):
            X = (th[o1] * th[o2])**4 / 16 * s
            o += sg * sum(c * th[i]**(22 - 8 * j) * X**j for j, c in enumerate(a)) * np.conj(th[i]**10)
        o += sum(poly_k(k, t) for k in (kP, kE, kO))
        return o / 2 / (eta**24 * np.conj(eta)**12)
    t = .13 + 1.07j
    cov = abs(Z(t) / t.imag - Z(-1 / t) / (-1 / t).imag) + abs(Z(t) - Z(t + 1))
    g, w = leggauss(20)
    val = 0
    for u, wu in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - u * u)
        for x, wb in zip(g, w, strict=True):
            y = lo + (1 - lo) * (x + 1) / 2
            val += 2 * wu * wb * (1 - lo) / 2 * Z(complex(u, y)).real / y**3
    line = lambda y: np.mean([Z(complex(u, y)).real for u in (np.arange(24) + .5) / 48])   # noqa: E731
    top = 3.8
    for r0, r1 in ((1, 1.7), (1.7, 2.7), (2.7, top)):
        for x, wb in zip(g, w, strict=True):
            y = r0 + (r1 - r0) * (x + 1) / 2
            val += wb * (r1 - r0) / 2 * line(y) / y**3
    n0 = line(top)
    return -.5 * (val + n0 / (2 * top**2)) / (2 * PI)**4, n0, cov


def fit_k(vec, ww, tq):
    """k_m of K_43 from sum of ww over vec (norms 0 .. 3) and the vectors tq of norm 1/2, 3/2, 5/2."""
    t2, t3, t4 = poly(2), poly(3), poly(4)
    r1 = np.array([conv(t4(22 - 4 * m), t3(4 * m)) for m in range(6)]).T[:4]
    r2 = np.array([2.**(22 - 4 * m) * np.r_[np.zeros(5 - m), conv(t2(22 - 4 * m), t3(4 * m))][:8] for m in range(6)]).T[:3]
    y = np.r_[series(vec, ww, [0, 1, 2, 3]), series(tq, np.ones(len(tq)), [.5, 1.5, 2.5])]
    C = np.r_[r1, r2]
    sc = np.abs(C).max(0)
    k = np.linalg.lstsq(C / sc, y, rcond=None)[0] / sc
    assert np.abs(C @ k - y).max() < 1e-6, C @ k - y
    return k


def orbits(roots, W):
    """Multiplets of the weights W: weights connected by roots."""
    key = {tuple(np.round(w, 4) + 0.): i for i, w in enumerate(W)}
    left, out = set(range(len(W))), []
    while left:
        i = left.pop()
        c, new = [i], [i]
        while new:
            j = new.pop()
            for r in roots[np.abs(roots @ W[j] + 1) < 1e-6]:
                k = key.get(tuple(np.round(W[j] + r, 4) + 0.))
                if k in left:
                    left.discard(k)
                    c.append(k)
                    new.append(k)
        out.append(np.array(sorted(c)))
    return out


def scalars(M, m=None):
    """One row per multiplet: type, dimension, m^2 (units MASS), massless tail, residual of the tail, residual of the fits, covariance."""
    m = m or Mass(M)
    n = (m.vec**2).sum(1)
    a, c = np.array([x[0] for x in m.W]), np.array([x[1] for x in m.W])
    J, R = np.abs(n - 2) < 1e-6, np.abs(n - 2) < 1e-6
    J, R = J & (a == 1) & (c == 0), R & (a == 0) & (c == 0)
    out, seen = [], {}
    for o in orbits(m.vec[R], m.vec[J]) if J.any() else []:
        i = np.flatnonzero(J)[o[0]]
        typ = "E" if m.gs[i] == 1 else "O"
        co, res = m.fit(typ, m.vec[i] / np.sqrt(2))
        k = tuple(np.round(np.concatenate(co), 6))
        if k not in seen:
            v, A, A2 = integral(lambda t, co=co: integrand(t, co))
            seen[k] = (-.5 * v.sum() * MASS, (-.5 * v * MASS).round(3).tolist(), float(A.sum()), float(A2), res, check(co))
        out.append((typ, len(o), *seen[k]))
    return out
