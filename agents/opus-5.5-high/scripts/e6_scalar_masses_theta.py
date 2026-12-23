"""Exact one-loop masses of the scalars of the sectors theta and theta h (order-6 twist fields).

theta rotates the 8 left directions of N by -1 and the right planes 1, 2, 3 by 1/6, 1/3, 1/2. The
twist fields of a plane of twist k are handled with the cut differentials of Atick, Dixon, Griffin
and Nemeschansky (Nucl. Phys. B298 (1988) 1, SLAC-PUB-4273, eqs. 3.3-3.16) for L = 2:
    w1 = theta1(w-z)^(k-1) theta1(w)^-k theta1(w-(1-k)z),  w2 = w1 with k -> 1-k.
Chiral block of a loop momentum p: exp(i pi p^2 Pi) rho, with Pi = (b period)/(a period) of w1 and
rho = (theta1'/theta1(z))^(k(1-k))/A, A = a period of w1 = a period of w2 (`Frame`).
The vertex in the ghost picture 0 at zero momentum is sum_i sqrt(k_i) (excited twist field of plane
i): weights k = 1/6, 1/3, 1/2, sum 1 (1/2, 1/2 for theta^3).

theta has one fixed point per charge: 2^8 2^2 1 3/|I*/I| = 1. The 36 pairs (theta^a, theta^b) are
the images of the pair without theta under z -> z + m + n tau, m, n mod 6: only one block is
needed, for z on the cover. Each point of the cover is reached from a frame (c tau + d) where it
lies close to the real axis (`Frame.choose`), and Pi, A are carried back by the modular group.
`Theta` has order 6 (sectors theta) or 2 (sectors theta^3, only to compare with `Exact`).
The integral over tau was not run: `assemble` needs the tower of `e6_scalar_masses_p2` checked for
these sectors first.
"""

import itertools
import math
import pickle

import e6_scalar_masses_2532 as sm
import e6_scalar_masses_p2 as p2
import e6_vacuum_energy as ve
import e6_vacuum_moduli as vm
import numpy as np

PI = math.pi
GX, GW = np.polynomial.legendre.leggauss(16)


class Torus:
    """theta1 for one tau, also with small Im tau."""

    def __init__(self, tau):
        self.tau, y = tau, tau.imag
        m = int(math.sqrt(40 / (PI * y))) + 3
        self.n = np.arange(-m, m) + .5
        self.g = np.exp(1j * PI * tau * self.n**2 + 1j * PI * self.n)
        self.q = np.exp(2j * PI * tau * np.arange(1, int(40 / (2 * PI * y)) + 40))
        self.d0 = self.th(0j, 1)

    def th(self, z, k=0):
        """k-th derivative of theta1; the sum is centred."""
        z = np.asarray(z, complex)
        s = np.round(-z.imag / self.tau.imag)[..., None]
        n = self.n + s
        return -((2j * PI * n)**k * np.exp(1j * PI * self.tau * n * n + 2j * PI * n
                                           * (z[..., None] + .5))).sum(-1)

    def log(self, z, sg):
        """log theta1, analytic in 0 < -sg Im z < Im tau for all Re z."""
        z = np.asarray(z, complex)[..., None]
        e = np.exp(-2j * PI * sg * z)
        # sg = 1: theta1 = -i q^(1/8) exp(i pi z) (1 - exp(-2 pi i z)) prod
        out = 1j * PI * sg * z[..., 0] + np.log1p(-e)[..., 0]
        return out + (np.log1p(-self.q * e) + np.log1p(-self.q / e)).sum(-1) + self.k(sg)

    def k(self, sg):
        return (np.log(-1j * sg) + 1j * PI * self.tau / 4 + np.log1p(-self.q).sum())

    def double_pole(self, y, s):
        a, b, c = self.th(y + s), self.th(y), self.th(s)
        return -self.d0 / c * (self.th(y + s, 1) / b - a * self.th(y, 1) / b**2)


def cut(T, z, k):
    """(A, Pi, c): a period of w1, period ratio, constant of g(w, w') = g_s + c w1 w2, for one z
    with 0 < |Im z| < Im tau, reached from 0 at constant sign of Im z."""
    y = T.tau.imag
    sg = 1 if z.imag > 0 else -1
    al = abs(z.imag) / y
    h = -sg * (1 - al) / 2 * y
    gap = min(.25 * y, .5 * abs(h))
    n = int(40 / (2 * PI * gap)) + 12
    p = np.arange(n) / n + 1j * h
    g1 = np.exp((k - 1) * T.log(p - z, sg) - k * T.log(p, sg))
    A = (g1 * T.th(p - (1 - k) * z)).mean()
    w = .41 + 1j * (h - sg * gap)
    P = (k * T.double_pole(p - w, -(1 - k) * z) * T.th(w - z) * T.th(p)
         + (1 - k) * T.double_pole(p - w, k * z) * T.th(w) * T.th(p - z))
    c = -(g1 * P).mean() / (A * T.th(w - k * z))
    # b period: from the a contour to its image, first past 0 and then past z on their right
    if sg < 0:                                  # w -> -w maps this case to Im z > 0
        A2, Pi, c2 = cut(T, -z, k)
        assert abs(A2 / A - 1) < 1e-8 and abs(c2 / c - 1) < 1e-5
        return A2, Pi, c2
    return A, bperiod(T, z, k, h) / A, c


def bperiod(T, z, k, h):
    """int w1 from the a contour (height h) to its image: at the right of 0, over 1, 2, ... and
    under z - 1, z - 2, ..., at the right of z. This is the continuation from small z."""
    a, b, j = z.imag, z.real, np.arange(-6, 7)
    way = [.5 + 1j * h, .5 + .5j * a, b + .5 + .5j * a, b + .5 + 1j * (h + T.tau.imag),
           .5 + 1j * h + T.tau]
    w, dw = graded(way, np.r_[j, j + z, j + T.tau, j + z - T.tau])
    # logarithms continued along the way from the canonical ones at the start
    logs = []
    for u in (z, 0):
        f = sm.branch(np.log(np.r_[T.th(way[0] - u), T.th(w - u)]))
        logs.append(f[1:] - f[0] + T.log(way[0] - u, 1))
    return (dw * np.exp((k - 1) * logs[0] - k * logs[1]) * T.th(w - (1 - k) * z)).sum()


def graded(way, sing, ratio=1.):
    """Gauss nodes on a polygon, pieces shorter than `ratio` times the distance to `sing`."""
    ws, dw = [], []
    for p, q in itertools.pairwise(way):
        if p == q:
            continue
        todo = [(p, q)]
        while todo:
            a, b = todo.pop()
            m = (a + b) / 2
            if abs(b - a) > ratio * abs(sing - m).min():
                todo += [(m, b), (a, m)]
                assert abs(b - a) > 1e-9, "path through a singular point"
            else:
                ws.append(m + (b - a) / 2 * GX)
                dw.append((b - a) / 2 * GW)
    return np.concatenate(ws), np.concatenate(dw)


def mobius(c, d):
    """(a, b) with a d - b c = 1."""
    if c == 0:
        return d, 0
    a = next(a for a in range(abs(c) + 1) if (a * d - 1) % c == 0)
    return a, (a * d - 1) // c


class Frame:
    """Pi, A and the correlators of the excited fields at one point Z of the cover."""

    def __init__(self, tau, order):
        self.tau, self.order = tau, order
        cs = range(order // 2 + 1)
        self.cd = [(c, d) for c in cs for d in range(-order, order + 1)
                   if math.gcd(c, d) == 1 and (c or d == 1)]
        self.tori = {}

    def choose(self, Z):
        """(c, d, Z'' ) with the best contour: large (1 - |a|) Im tau'', short Z''."""
        t, n, best = self.tau, self.order, None
        for c, d in self.cd:
            y = t.imag / abs(c * t + d)**2
            for i, j in itertools.product(range(-1, 2), repeat=2):
                z = (Z + n * (i + j * t)) / (c * t + d)
                a = abs(z.imag) / y
                if a < .8:
                    s = (1 - a) * y / (1 + max(0, abs(z.real) - .5)) * min(1, a / .02 + .2)
                    if best is None or s > best[0]:
                        best = s, c, d, Z + n * (i + j * t)
        return best[1:]

    def __call__(self, Z, ks):
        """{k: (Pi, A, Q0, Q1)} and Z moved by a period of the cover."""
        c, d, Z = self.choose(Z)
        a, b = mobius(c, d)
        j = c * self.tau + d
        if (c, d) not in self.tori:
            self.tori[c, d] = Torus((a * self.tau + b) / j)
        T, z = self.tori[c, d], Z / j
        out = {}
        for k in ks:
            A, P, u = cut(T, z, k)
            D = a - c * P
            u = u + 2j * PI * c / (A * A * D)
            ph = np.exp(-2j * PI * k * c * Z * Z / j)
            n = T.th(k * z)**2 / T.d0**2 * ph
            Q0 = ph * T.th(z)**2 * T.double_pole(z, -(1 - k) * z) / T.d0**2 + u / k * n
            Q1 = -4 * PI**2 / (2 * k * A * A * D * D) * n
            out[k] = ((d * P - b) / D, A * D * j * np.exp(1j * PI * c * k * (1 - k) * Z * Z / j),
                      Q0, Q1)
        return Z, out


class Theta(p2.Exact):
    """`Exact` for the sectors theta^s h^al, s = 6/order, with the pair without theta only."""

    def setup(self, order, ids):
        st = self.states
        self.order, self.ids = order, ids
        self.q = np.round(6 * np.array([st.S[i]["q"] for i in ids]) @ self.back.T) / 6
        self.r = np.array([st.S[i]["L"][20:] / 36 for i in ids])        # planes 1, 2, 3
        self.k = {6: (1 / 6, 1 / 3, .5), 2: (.5, 0., .5)}[order]
        assert np.allclose(np.abs(self.r), self.k)
        self.L.left_memory = {k: v for k, v in self.L.left_memory.items()
                              if k[1] == len(self.every)}
        return self

    def left_sum(self, al, be, Z, tau):
        """(z, q, labels of I*/I): sum over the left lattice, any Z of the cover."""
        L, nu = self.L, be * self.L.dl
        U, V, order = wide(L, al, nu, self.q, Z, tau, self.every)
        cells = self.cells(al, 0, order)[2]
        iu, iv = cells // V.shape[2], cells % V.shape[2]
        nl = len(self.cells(al, 0, order)[1])
        return p2.contract(U, V, iu, iv, nl, self.memo, ("cells", al, 0)), order

    def block(self, Z, tau):
        """(M, z, q): the two-point function on the cover, summed over h."""
        L, e, fr = self.L, ve.eta(tau), Frame(tau, self.order)
        ks = sorted({k for k in self.k if k})
        got = [fr(complex(z), ks) for z in Z]
        Z = np.array([z for z, _ in got])
        F = {k: [np.array([g[k][i] for _, g in got]) for i in range(4)] for k in ks}
        th = sm.th1(Z, tau)
        d0 = sm.dth1(1, 0, tau)
        N = np.array([p2.thetas(self.nth, p) for p in F[.5][0]]).transpose(2, 1, 0, 3)
        planes = [planar(c, G, F[k][0] if k else np.full(len(Z), tau)) for c, G, k in (
            (self.classes1, L.P1[1], self.k[0]), (self.classes2, L.P2[1], self.k[1]))]
        A = np.prod([F[k][1] for k in self.k if k], 0)
        left, right = (d0 / th)**2 / F[.5][1]**4, (d0 / th)**2 / A
        out, W = 0, {}
        for al, be in ((0, 1), (1, 0), (1, 1)):
            T, order = self.left_sum(al, be, Z, tau)
            if al not in W:
                t, lab, _ = self.cells(al, 0, order)
                a1, b1 = (np.conj(x[t[:, 1]]).T for x in planes[0])
                a2, b2 = (np.conj(x[t[:, 2]]).T for x in planes[1])
                n0, n1 = (x[:, :, t[:, 0]] for x in N)
                W[al] = [w[:, :, lab].sum(-1) for w in (
                    n0 * a1 * a2, n0 * b1 * a2, n0 * a1 * b2, n1 * a1 * a2)]
            S = [np.einsum("zqc,mzc->mzq", T, w, optimize=True) for w in W[al]]
            for (el, er, facs), lv in self.Z[al, 0, be].items():
                nu = be * L.dl
                y = vm.num(lv.lat.basis) @ L.gf @ nu - lv.NU[0] / lv.D
                assert abs(y - np.round(y)).max() < 1e-7 and all(f[1] == "F" for f in facs)
                x = lv.C[0] * np.exp(-2j * PI * (lv.MU[0] / lv.D @ np.round(y)))
                x = x * e**el * np.conj(e)**er
                for p, k in enumerate(self.k):
                    if not k:
                        continue
                    r = np.c_[np.zeros(len(self.r)), self.r]
                    r[:, p + 1] -= np.sign(r[:, p + 1])
                    f = np.prod([sm.th(float(a), float(c), Z[:, None] * r[None, :, i], tau)
                                 for _, _, i, a, c in facs], 0)
                    out = out + x * k * np.conj(f) * (np.conj(F[k][2])[:, None] * S[0]
                                                      + np.conj(F[k][3])[:, None] * S[1 + p])
        return out * (left * np.conj(right))[:, None] / abs(e)**4 / tau.imag

    def split(self, z, tau, batch=8):
        """(pairs without an odd power of theta, the rest), for `e6_scalar_masses_p2.assemble`."""
        n, out = self.order, [0, 0]
        for a, b in itertools.product(range(n), repeat=2):
            v = z + a + b * tau
            out[(a % 2) or (b % 2)] += np.concatenate(
                [self.block(v[i:i + batch], tau) for i in range(0, len(v), batch)], 1)
        return out

    def full(self, z, tau, batch=8):
        """Sum over the cover: all the pairs of theta and h."""
        n, out = self.order, 0
        for a, b in itertools.product(range(n), repeat=2):
            v = z + a + b * tau
            out = out + np.concatenate([self.block(v[i:i + batch], tau)
                                        for i in range(0, len(v), batch)], 1)
        return out


def integral(x, tau, start=.13, rad=(.06, .08, .105, .13, .16, .2, .24), nc=8, cache=None):
    """`e6_scalar_masses_p2.integral`; f(-z) = f(z) halves the points."""
    zs, ws = p2.points(tau, start)
    s = min(.5, tau.imag / 2)                      # box |Im z| < s, then a rectangle above it
    box = np.abs(zs.imag) < s
    r, ph = np.array(rad), np.exp(2j * PI * (np.arange(nc) + .5) / nc)
    up = box & (zs.imag > 0)
    v = np.r_[zs[up], zs[~box], (r[:, None] * ph[:nc // 2]).ravel()]
    even, odd = x.split(v, tau)
    nu, nr = up.sum(), (~box).sum()

    def spread(f):
        out = np.empty((len(f), len(zs) + len(r) * nc, f.shape[2]), complex)
        out[:, np.flatnonzero(up)] = f[:, :nu]
        for i, k in enumerate(np.flatnonzero(up)):
            j = np.flatnonzero(np.abs(zs + zs[k]) < 1e-9)
            assert len(j) == 1
            out[:, j[0]] = f[:, i]
        out[:, np.flatnonzero(~box)] = f[:, nu:nu + nr]
        d = f[:, nu + nr:].reshape(len(f), len(r), nc // 2, -1)
        out[:, len(zs):] = np.concatenate([d, d], 2).reshape(len(f), len(r) * nc, -1)
        return out
    even, odd = spread(even), spread(odd)
    if cache:
        cache.write_bytes(pickle.dumps((tau, zs, ws, r, ph, start, even, odd)))
    return p2.assemble(x, tau, zs, ws, r, ph, start, even, odd)


MEMO = {}


def planar(classes, G, t, memo=MEMO):
    """(class, z): sums over a rank 2 lattice of exp(i pi t p^2) and with p^2, also for small Im t
    (down to 0.01)."""
    if G.tobytes() not in memo:
        inv, top = np.linalg.inv(G), 36 / (PI * .009)
        m = np.ceil(np.sqrt(top * np.diag(inv))).astype(int) + 1
        n = np.stack(np.meshgrid(*(np.arange(-x, x + 1) for x in m), indexing="ij"),
                     -1).reshape(-1, 2)
        memo[G.tobytes()] = [np.unique(np.round(q[q < top] * 1296).astype(int), return_counts=True)
                             for q in (np.einsum("ni,ij,nj->n", n + c, G, n + c)
                                       for c in classes)]
    assert t.imag.min() > .009
    out = []
    for q, k in memo[G.tobytes()]:
        q = q / 1296
        w = k * np.exp(1j * PI * t[:, None] * q)
        out.append((w.sum(1), w @ q))
    return tuple(np.array([x[i] for x in out]) for i in (0, 1))


def wide(L, al, nu, qs, z, tau, sel):
    """Lattice.left for z with any imaginary part: the Gaussians are centred at -a q."""
    a = z.imag / tau.imag
    classes, groups, order = memory(L, al, nu, qs, z, tau, sel)
    r, out = [], []
    span = float(np.ceil(abs(a).max() + 1e-9))
    for (b, G), u in zip(L.blocks, classes, strict=True):
        low = np.linalg.eigvalsh(G)[0]
        rad = math.sqrt(30 / (PI * tau.imag)) + span
        m = int(rad / math.sqrt(low) + 1.2)
        n = np.array(list(itertools.product(range(-m - 1, m + 1), repeat=len(G))), float)
        X = n[None] + u[:, None]
        quad = np.einsum("kni,ij,knj->kn", X, G, X)
        keep = np.flatnonzero(quad.min(0) < rad**2)
        X, quad = X[:, keep], quad[:, keep]
        qx = X @ (np.linalg.solve(L.Ib @ L.Ib.T, L.Ib @ b.T).T @ qs.T)
        w = 1j * PI * tau * quad + 2j * PI * X @ (b @ L.gf @ nu)
        r.append(np.exp(w[:, :, None, None] + 2j * PI * qx[:, :, None, :]
                        * z[None, None, :, None]).sum(1))
    for p, u, _ in groups:
        t = 1
        for j, k in enumerate(p):
            t = t * r[k][u[:, j]]
        out.append(t.transpose(1, 2, 0))
    return *out, order


def memory(L, al, nu, qs, z, tau, sel):
    if (al, len(sel)) not in L.left_memory:
        L.left(al, nu, qs[:1], z[:1], tau, sel)
    return L.left_memory[al, len(sel)]
