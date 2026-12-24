r"""Net index of the Z6-I x Z3 orbifolds on lattices with right part A2^3 (task a2cubed).

theta = (nu, shift h | 1/6, 1/6, -1/3), phi = (1, shift s | 1/3, -1/3, 0). Elements w^j phi^k n^e with
w = theta^4 (shift W = 4 h + 2 chi), n = theta^3 (nu, shift V = 3 h + chi; nu^2 = e(p.chi)), S = 4 s. All
right-moving massless fermions enter the index through constants:
  e = e' = 0:  sum_c R_c(g, k) sum_{p in L_c + a_g} e(p.a_k - a_g.a_k/2),  c in L*/L = Z3^3
  otherwise :  sum_c3 X_c3(g, k) times the sum over vectors fixed by nu (e = 0) or P_I(L*) + a_g (e = 1).
Seeds: product of 2i sin(pi angle) for g = 1; for (phi, w) the product over planes of the constants of
one A2 plane, times e(kappa/3) (discrete torsion); (phi, w n) is the same on fixed states times
-e(s.chi). That phase is not derived: of +-e(j s.chi) only this one gives real integers (all cases of
a2cubed_lattices.py). Everything else follows from S and T; the closure is asserted, and that all net
numbers are integers. a2cubed_engine.py checks it.
"""

import cmath
import itertools
from collections import defaultdict
from functools import lru_cache

import a2cubed_lattices as al
import numpy as np

EPS = 1e-6
G3 = list(itertools.product(range(3), repeat=2))
HALF = [(0, 0), (1, 0), (0, 1), (1, 1), (2, 1)]
ANG = np.array([[4, 4, -8], [-4, 4, 0], [3, 3, -6]]) / 6  # w, phi, n (lifts with sum 0)
C27 = np.array(list(itertools.product(range(3), repeat=3)))
Q3 = np.array([0, 1, 1])  # c^2 / 2 = Q3 / 3


def e(x):
    return cmath.exp(2j * np.pi * x)


RHO1 = np.array([[e(-2 * c * d / 3) / 3**0.5 for c in range(3)] for d in range(3)])
T1 = np.array([e(q / 3) for q in Q3])


def mult():
    """The multiplier of S (+-i) of one plane and of three: (S T)^3 = S^2, S^2 = -(c -> -c)."""
    out = []
    for m in (1, 3):
        rho, t = RHO1, T1
        for _ in range(m - 1):
            rho, t = np.kron(rho, RHO1), np.kron(t, T1)
        for mu in (1j, -1j):
            s = mu * rho
            a = np.linalg.matrix_power(s @ np.diag(t), 3)
            if np.abs(a - s @ s).max() < EPS:
                out.append(mu)
    assert len(out) == 2, out
    return out


MU1, MU = mult()
RHO3 = np.kron(np.kron(RHO1, RHO1), RHO1)
T3 = np.array([e(sum(Q3[c]) / 3) for c in C27])


@lru_cache(None)
def plane():
    """f[a, b]: constants of one A2 plane in the sector 2a/3 with the rotation 2b/3 inserted (angles
    are taken as multiples of 2/3, so that integers a, b matter mod 3 without signs)."""
    val, todo = {}, []

    def put(a, b, v):
        key = a % 3, b % 3
        if key in val:
            assert np.abs(val[key] - v).max() < EPS, "plane constants do not close"
        else:
            val[key] = v
            todo.append(key)

    for b in (1, 2):
        put(0, b, np.array([2j * np.sin(2 * np.pi * b / 3), 0, 0]))
    while todo:
        a, b = todo.pop()
        v = val[a, b]
        put(a, a + b, T1 * v)
        put(b, -a, MU1 * RHO1 @ v)
    assert len(val) == 8
    return val


class Index:
    def __init__(self, lat, h, s, kappa=0):
        self.lat, self.h, self.s, self.kappa = lat, np.array(h, float), np.array(s, float), kappa
        self.v2 = 6 * self.h + 3 * lat.chi  # 2 V + chi
        self.A = np.array([4 * self.h + 2 * lat.chi, 4 * self.s, 3 * self.h + lat.chi])
        self.check()
        self.g = lat.ip(self.A, self.A)
        self.K = 2 ** (lat.n / 2) / lat.detI**0.5
        self.solve(-e(float(lat.ip(self.s, lat.chi))))

    def check(self):
        """The group has order 18 and every sector is level matched."""
        lat, h, s = self.lat, self.h, self.s
        for x in (6 * h + lat.chi, 3 * s):
            t = lat.ip(x, lat.D)
            assert np.abs(t - np.round(t)).max() < 1e-5, "order"
        c = np.array(level(lat, h, s))
        assert np.abs(c - np.round(c)).max() < 1e-5, ("level matching", c)

    def solve(self, sign):
        lat, g, tab, todo = self.lat, self.g, {}, []
        n16, xi = lat.n / 16, lat.chi
        ax = lat.ip(self.A, xi)
        w3, s3, v2 = 3 * self.A[0], 3 * self.A[1], self.v2
        lift = [w3, s3, v2]
        la = lat.ip(np.array(lift), self.A)
        ll = lat.ip(np.array(lift), np.array(lift))

        def reduce(u):
            """Canonical element and the integers m with shift = canonical + m . lifts."""
            m = [u[0] // 3, u[1] // 3, 0]
            return (u[0] % 3, u[1] % 3, u[2]), np.array(m)

        def put(kind, u1, m1, u2, m2, v):
            """Coefficient of the sums with shifts a = u1.A + m1.lift, b = u2.A + m2.lift."""
            a, ma = reduce(u1)
            b, mb = reduce(u2)
            ma, mb = ma + m1, mb + m2
            ua, ub = np.array(a), np.array(b)
            # sum over p = p0 + a + x (x = ma.lift, y = mb.lift, x.y and p0.y integers):
            # p.(b + y) - (a + x).(b + y)/2 = [p.b - a.b/2] + (a.y - x.b + x.y)/2
            ph = (ua @ la.T @ mb - ma @ la @ ub + ma @ ll @ mb) / 2
            v = v * e(ph)
            key = a, b
            if key in tab:
                self.worst = max(self.worst, np.abs(tab[key] - v).max())
            else:
                tab[key] = v
                todo.append(key)

        self.worst = 0.0
        zero = np.zeros(3, int)
        for j, k in G3:
            r = np.prod([2j * np.sin(np.pi * x) for x in np.array([j, k, 0]) @ ANG])
            v = np.zeros(27, complex)
            v[0] = r
            put(0, (0, 0, 0), zero, (j, k, 0), zero, v)
            r = np.prod([2j * np.sin(np.pi * x) for x in np.array([j, k, 1]) @ ANG])
            put(1, (0, 0, 0), zero, (j, k, 1), zero, np.array([r, 0, 0]))
        a, b = np.round(1.5 * ANG[1]).astype(int), np.round(1.5 * ANG[0]).astype(int)
        for m in (1, 2):
            f = [plane()[x % 3, m * y % 3] for x, y in zip(a, b, strict=True)]
            ph = e(m * self.kappa / 3)
            put(0, (0, 1, 0), zero, (m, 0, 0), zero, np.kron(np.kron(f[0], f[1]), f[2]) * ph)
            # plane 3 of phi is untwisted: n is trivial there
            put(1, (0, 1, 0), zero, (m, 0, 1), zero, f[0][0] * f[1][0] * f[2] * ph * sign)
        while todo:
            u1, u2 = todo.pop()
            v = tab[u1, u2]
            x, y = np.array(u1), np.array(u2)
            if u1[2] == 0:
                t = T3 if u2[2] == 0 else T1
                put(0, u1, zero, tuple(x + y), zero, v * t)
                if u2[2] == 0:
                    put(0, u2, zero, tuple(-x), zero, MU * RHO3 @ v)
                else:  # -> P_I(L*) + a
                    put(1, u2, zero, tuple(-x), zero, MU * self.K * 3**0.5 * RHO1 @ v)
            else:
                if u2[2] == 0:
                    put(1, u1, zero, tuple(x + y), zero, v * e(n16))
                    # b -> a^-1: shift -(jW + kS + V) = (-j, -k, +1) . A - v2 + chi
                    w = MU / (3 * self.K) * 3**0.5 * RHO1 @ v
                    z = (-u1[0], -u1[1], 1)
                    # extra chi in the insertion on vectors p0 + b, p0 fixed: e(b.chi/2)
                    w = w * e(y @ ax / 2)
                    put(1, u2, zero, z, np.array([0, 0, -1]), w)
                else:  # nu^2 -> chi: E11 -> E10[a, a + b + chi]
                    w = v * e(n16) * np.array([e(2 * q / 3) for q in Q3])
                    w = w * e(-(x @ ax) / 2)
                    z = (u1[0] + u2[0], u1[1] + u2[1], 0)
                    put(1, u1, zero, z, np.array([0, 0, 1]), w)
        self.tab = tab
        assert len(tab) == 9 * 9 * 4 and self.worst < EPS, (len(tab), self.worst)

    def phase(self, p, a, u):
        """e(p.A_u - a.A_u/2)."""
        b = np.array(u) @ self.A
        return np.exp(2j * np.pi * (self.lat.ip(p, b) - self.lat.ip(a, b) / 2))

    def sector(self, g, eps):
        """(p projected on I, p^2 left over in oscillators, net number)."""
        lat = self.lat
        a = np.array([*g, eps]) @ self.A
        if not eps:
            p, _ = lat.dual_points(a, 2.0)
            p = p[np.abs(_ - 2) < 1e-5]
            if not len(p):
                return p, np.zeros(0)
            c = lat.cls(p - a)
            idx = c @ np.array([9, 3, 1])
            fx = np.abs(p @ lat.nu - p).max(1) < 1e-5
            tot = np.zeros(len(p), complex)
            for k in G3:
                tot += self.tab[(*g, 0), (*k, 0)][idx] * self.phase(p, a, (*k, 0)) / 18
                if fx.any():
                    tot[fx] += (
                        self.tab[(*g, 0), (*k, 1)][c[fx, 2]] * self.phase(p[fx], a, (*k, 1)) / 18
                    )
            q = p @ lat.PI
        else:
            q, tot = [], []
            for norm, m in ((2 - lat.n / 8, 1), (1 - lat.n / 8, lat.n)):
                if norm < EPS:
                    continue
                p, x = lat.proj_dual_points(a, norm)
                p = p[np.abs(x - norm) < 1e-5]
                if not len(p):
                    continue
                c = lat.cls3(p - a)
                t = np.zeros(len(p), complex)
                for k in G3:
                    t += self.tab[(*g, 1), (*k, 0)][c] * self.phase(p, a, (*k, 0)) / 9
                q.append(p)
                tot.append(m * t)
            if not q:
                return np.zeros((0, 22)), np.zeros(0)
            q, tot = np.vstack(q), np.concatenate(tot)
        assert np.abs(tot.imag).max(initial=0) < 1e-5, ("complex index", g, eps)
        t2 = tot.real * (1 if eps else 2)
        assert np.abs(t2 - np.round(t2)).max(initial=0) < 1e-5, ("index not integer", g, eps)
        return q, tot.real

    def net(self):
        """Charges (coordinates in I x Q) and net numbers, one of each pair of inverse sectors."""
        q, n = [], []
        for g in HALF:
            for x in (0, 1):
                a, b = self.sector(g, x)
                q.append(a)
                n.append(b * (0.5 if g == (0, 0) else 1))
        q, n = np.vstack(q), np.concatenate(n)
        keep = np.abs(n) > EPS
        return q[keep], n[keep]

    def roots(self):
        """Charges of the massless gauge bosons (twisted sectors have none: the right vacuum moves)."""
        lat = self.lat
        r = static_roots(lat)
        fx = np.abs(r @ lat.nu - r).max(1) < EPS
        t = np.where(fx, lat.ip(r, self.h), lat.ip(r, 2 * self.h + lat.chi))
        u = lat.ip(r, self.s)
        ok = (np.abs(t - np.round(t)) < 1e-5) & (np.abs(u - np.round(u)) < 1e-5)
        return np.unique(np.round(r[ok] @ lat.PI, 7) + 0.0, axis=0)

    def trivial(self):
        """Elements that act trivially on the left up to L*: possible extra gravitini."""
        out = []
        for g in HALF[1:]:
            a = np.array([*g, 0]) @ self.A
            t = self.lat.ip(a, self.lat.L)
            if np.abs(t - np.round(t)).max() < 1e-5:
                out.append(g)
        return out


@lru_cache(None)
def static_roots(lat):
    return al.level2(lat)[2]


def level(lat, h, s):
    """Integers when theta, phi, theta phi are level matched."""
    return (
        3 * lat.ip(h, h) + 6 * lat.n / 16,
        1.5 * lat.ip(s, s),
        6 * lat.ip(h, s),
    )


def gs(lat, q, n):
    """Green-Schwarz defect along a random direction of I x Q."""
    v = np.random.default_rng(3).normal(size=lat.r) @ lat.I
    y = lat.ip(q, v / lat.ip(v, v) ** 0.5)
    return abs(n @ y**3 - n @ y / 4) / max(1, np.abs(n).sum())


def merged(lat, q, n):
    """{integer charge (72 q . basis of I), first nonzero entry > 0: net number}; neutral left out."""
    y = np.round(72 * lat.ip(q, lat.I))
    assert np.abs(72 * lat.ip(q, lat.I) - y).max(initial=0) < 1e-2
    d = defaultdict(float)
    for x, k in zip(y.astype(int).tolist(), n, strict=True):
        z = tuple(-t for t in x)
        x = tuple(x)
        d[max(x, z)] += k if x > z else -k
    assert all(abs(k - round(k)) < 1e-5 for k in d.values())
    return {x: round(k) for x, k in d.items() if round(k) and any(x)}


def random_shifts(lat, rng, conds=(), scond=()):
    """h = (m . basis - chi)/6 and s = c . basis/3, level matched, with x.(2h) + x.chi, resp. x.h,
    integer for the pairs (x, kind) of conds, and x.s integer; uniform by rejection."""
    b, r = lat.I, lat.r
    g = lat.gI
    gx = lat.ip(b, lat.chi)
    xx = float(lat.ip(lat.chi, lat.chi))
    lin = []
    for x, kind in conds:  # "2": 2 h.x + chi.x integer; "1": h.x integer
        t = lat.ip(b, x)
        c = float(lat.ip(x, lat.chi))
        lin.append((t / 3, c - c / 3) if kind == 2 else (t / 6, -c / 6))
    sl = np.array([lat.ip(b, x) / 3 for x in scond]).reshape(-1, r)
    for _ in range(4000):
        m = rng.integers(0, 6, (4000, r))
        ok = np.ones(len(m), bool)
        for t, c in lin:
            y = m @ t + c
            ok &= np.abs(y - np.round(y)) < 1e-5
        m = m[ok]
        h2 = (np.einsum("ni,ij,nj->n", m, g, m) - 2 * m @ gx + xx) / 36
        y = 3 * h2 + 6 * lat.n / 16
        m = m[np.abs(y - np.round(y)) < 1e-5]
        if not len(m):
            continue
        h = (m[0] @ b - lat.chi) / 6
        c = rng.integers(0, 3, (20000, r))
        y = c @ sl.T
        ok = (np.abs(y - np.round(y)) < 1e-5).all(1)
        ok &= np.einsum("ni,ij,nj->n", c, g, c) % 6 == 0
        y = 2 * c @ lat.ip(b, h)
        ok &= np.abs(y - np.round(y)) < 1e-5
        ok &= c.any(1)
        c = c[ok]
        if len(c):
            return h, c[0] @ b / 3
    raise ValueError("no shift")


if __name__ == "__main__":
    import sys
    import time

    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    for key, lat in al.cases().items():
        for _ in range(int(sys.argv[2]) if len(sys.argv) > 2 else 2):
            t0 = time.time()
            h, s = random_shifts(lat, rng)
            t1 = time.time()
            res = []
            for sign in (1,):
                for kap in (0, 1, 2):
                    try:
                        m = Index(lat, h, s, kap)
                        q, n = m.net()
                        merged(lat, q, n)
                        res.append((sign, kap, len(n), float(f"{gs(lat, q, n):.1e}")))
                    except AssertionError as err:
                        res.append((sign, kap, str(err)[:40]))
            al.guard()
            print(
                round(al.memory()),
                "MB",
                key[0],
                lat.n,
                lat.detI,
                res,
                round(t1 - t0, 2),
                round(time.time() - t1, 2),
                flush=True,
            )
