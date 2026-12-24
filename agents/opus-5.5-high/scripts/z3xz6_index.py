r"""Net index of Z3 x Z6 orbifolds whose second generator rotates right-moving planes (task z3xz6).

theta = (exchange nu, shift h | right rotation (1/3, 1/3, 1/3) of E6), order 6 on the left only.
phi   = (1, shift s | right rotation (0, 1/3, -1/3) of E6), order 3; both keep the same supercharge.
2-part: nu = theta^3 with shift 3 h, at rest on the right. 3-part: G = <w = theta^4, phi>, shifts
H = 4 h and S = 4 s (the same as h, s modulo 3 h, 3 s), so that H.(3 h), S.(3 h) are even / integer.

`tables`   The right side enters the net index only through constants R_c(g, k), c in L*/L = Z3, k
inserted
           in the sector g. They are carried by  sum_c R_c(g, k) Theta_{L + c}[a_g, a_k]  and follow
           from
           R_c(1, k) = delta_c0 (sum of the three planes) and one seed R_c(phi, w) = i sqrt(3) kappa
           under
           the Weil representation of SL(2, Z); kappa^3 = 1 is the discrete torsion. The closure
           over the
           81 pairs is asserted, and that every sector has one chirality per charge vector.
`net`      sum over the sectors g of G, without and with nu:
              nu^0: orbits {p, nu p} in L* + a_g, p^2 = 2 (a fixed p needs p.(3 h) integer)
              nu^1: p in P_I(L*) + 3 h + a_g, p^2 = 1
`vectors`  all massless gauge bosons: g = 1 without and with nu, charged and neutral.
Lattice code: e6_z6i_index.py and e6_z6i_scan.py. The index is checked with Green-Schwarz on every
model (`gs`), and for s = 0-like pieces with the relation Z3 = 3 A - B of R6327 (`parent`).
"""

import cmath
import itertools
from functools import lru_cache

import e6_z6i_index as zi
import e6_z6i_scan as sc
import numpy as np

EPS = 1e-6
G = list(itertools.product(range(3), repeat=2))  # g = w^j phi^k
HALF = [(0, 0), (1, 0), (0, 1), (1, 1), (2, 1)]  # one of each pair g, g^-1
RIGHT = np.array([[1, 1, 1], [0, 1, -1]]) / 3  # angles of w and phi on the planes


def e(x):
    return cmath.exp(2j * np.pi * x)


@lru_cache(None)
def tables(hh, hs, ss, kappa):
    """n[g][c, x, y]: net number of right-moving states of the sector g, class c, that survive on a
    momentum p with p.H - a_g.H/2 = x/3, p.S - a_g.S/2 = y/3 (mod 1). hh = 3 H.H, etc."""
    gram = np.array([[hh, hs], [hs, ss]]) / 3
    rt = np.diag([1, e(2 / 3), e(2 / 3)])
    rs = np.array([[1j * e(-c * d / 3) / 3**0.5 for c in range(3)] for d in range(3)])
    assert np.abs(np.linalg.matrix_power(rs @ rt, 3) - rs @ rs).max() < EPS
    val, todo, worst = {}, [], 0.0

    def put(g, k, r):
        nonlocal worst
        g, k = np.array(g), np.array(k)
        g0, k0 = g % 3, k % 3
        w, v = g - g0, k - k0
        r = r * e((g0 @ gram @ v - w @ gram @ k0 - w @ gram @ v) / 2)
        key = tuple(g0), tuple(k0)
        if key in val:
            worst = max(worst, np.abs(val[key] - r).max())
        else:
            val[key] = r
            todo.append(key)

    for k in G:
        a = np.array(k) @ RIGHT
        put((0, 0), k, np.array([(2j * np.sin(2 * np.pi * a)).sum(), 0, 0]))
    seed = 1j * 3**0.5 * e(kappa / 3)
    put((0, 1), (1, 0), np.full(3, seed))
    put((0, 1), (2, 0), np.full(3, seed.conjugate()))
    while todo:
        g, k = todo.pop()
        r = val[g, k]
        put(g, np.add(g, k), rt @ r)
        put(k, -np.array(g), rs @ r)
    assert len(val) == 81 and worst < EPS, worst
    out = {}
    for g in G:
        n = np.zeros((3, 3, 3), complex)
        for k in G:
            t = e(np.array(g) @ gram @ k / 2)
            for x, y in G:
                n[:, x, y] += val[g, k] * e((x * k[0] + y * k[1]) / 3) * t / 9
        # here (x, y) are phases p.a - a_g.a/2 only up to a_g.a / 2: put back
        assert np.abs(n - np.round(n.real)).max() < 1e-6, (g, n)
        out[g] = np.round(n.real).astype(int)
    assert out[1, 0].max() <= 0 or out[1, 0].min() >= 0, "mixed chirality in the sector w"
    return out


def vec(x):
    return np.array(x, float).reshape(4, 6)


@lru_cache(None)
def class_vector(case):
    """A vector of I* (fixed by nu) in a non-trivial class of L*/L = K*/K: a root of the block that
    holds K, projected off K and averaged."""
    at = 2 if case == "A" else 3
    for r in np.eye(6):
        x = r @ zi.PK
        y = np.zeros((4, 6))
        y[at] = 2 * x if at == 2 else x + x @ zi.FLIP
        if round(3 * y[at] @ zi.C @ y[at]) % 3:
            return 4 * y  # integer on order-2 extra shifts too
    raise ValueError(case)


class Model:
    def __init__(self, case, h, s, kappa=0, delta=None):
        self.case, self.h, self.s = case, vec(h), vec(s)
        self.d, self.m = (None, 1) if delta is None or not np.any(delta) else (vec(delta), 2)
        self.H, self.S = 4 * self.h, 4 * self.s
        ip = [
            3 * np.einsum("bi,ij,bj->", a, zi.C, b)
            for a, b in ((self.H, self.H), (self.H, self.S), (self.S, self.S))
        ]
        self.ip = [round(x) for x in ip]
        assert np.abs(np.array(ip) - self.ip).max() < 1e-5, ("mixed level matching", ip)
        assert self.ip[0] % 2 == self.ip[2] % 2 == self.ip[1] % 2 == 0, self.ip
        self.tab = tables(*self.ip, kappa % 3)
        self.r1 = class_vector(case)

    def points(self, kind, shift):
        """(charges, fixed) of {U: L; 2: L* + shift; 1: P_I(L*) + shift; 3: P_I(L) + shift}."""
        a = {"U": 0, "1": 1, "2": 2, "3": 3}[kind]
        mod = zi.Model(self.case, shift / max(a, 1), self.d, self.m)
        out = [mod.sector(a, k) for k in range(self.m)]
        return np.vstack([x[0] for x in out]), np.concatenate([x[2] for x in out])

    def pair(self, q, a):
        """q . a for a fixed by nu: blocks 0 and 1 of a are equal."""
        return q[:, :6] @ zi.C @ a[0] + q[:, 6:12] @ zi.C @ a[2] + q[:, 12:] @ zi.C @ (a[3] @ zi.HF)

    def thirds(self, x):
        y = np.round(3 * x)
        assert np.abs(3 * x - y).max(initial=0) < 1e-4, "phase not a cube root"
        return y.astype(int) % 3

    def sector(self, g, eps):
        """(charges, net number) of the sector w^j phi^k nu^eps."""
        a = g[0] * self.H + g[1] * self.S
        sh = a + 3 * self.h * eps
        kind = ("3" if g == (0, 0) else "1") if eps else ("U" if g == (0, 0) else "2")
        q, fx = self.points(kind, sh)
        if not len(q):
            return q, np.zeros(0)
        dot = np.einsum("bi,ij,bj->", sh, zi.C, self.r1)
        c = self.thirds(self.pair(q, self.r1) - dot)
        ph = [
            self.pair(q, b)
            - np.einsum("bi,ij,bj->", a, zi.C, b)
            - 3 * eps * np.einsum("bi,ij,bj->", self.h, zi.C, b) / 2
            for b in (self.H, self.S)
        ]
        n = self.tab[g][c, self.thirds(ph[0]), self.thirds(ph[1])].astype(float)
        if not eps:
            nu = self.pair(q, 3 * self.h)
            assert np.abs(2 * nu[fx] - np.round(2 * nu[fx])).max(initial=0) < 1e-4
            n = np.where(fx, n * (np.abs(nu - np.round(nu)) < 1e-4), n / 2)
        return q, n

    def net(self):
        """Unique charges (orthonormal, one of each pair +-q) and net left-handed number."""
        out = [self.sector(g, x) for g in HALF for x in (0, 1)]
        q = np.vstack([sc.euclid(a) for a, _ in out])
        n = np.concatenate(
            [b * (0.5 if i < 2 else 1) for i, (_, b) in enumerate(out)]
        )  # U: p and -p
        return merge(q[n != 0], n[n != 0], self.case)

    def left_handed(self):
        """Charged left-handed fermions without gauginos (up to the total sign convention of `net`):
        charges and numbers; an entry of the tables < 0 is a left-handed fermion of charge -p."""
        out = []
        for g in HALF:
            for x in (0, 1):
                q, n = self.sector(g, x)
                w = np.abs(n) * (0.5 if g == (0, 0) else 1)
                out.append((sc.euclid(q) * np.sign(n)[:, None], w))
        q, n = (np.concatenate(t) for t in zip(*out, strict=True))
        return q[n > 0], n[n > 0]

    def vectors(self):
        """(charged, neutral beyond the 14 of the torus) gauge bosons; charges with multiplicity."""
        out, neutral = [], 0
        for eps in (0, 1):
            q, fx = self.points("3" if eps else "U", 3 * self.h * eps)
            if not len(q):
                continue
            off = [3 * eps * np.einsum("bi,ij,bj->", self.h, zi.C, b) / 2 for b in (self.H, self.S)]
            ok = np.all(
                [
                    np.abs((x := self.pair(q, b) - o) - np.round(x)) < 1e-4
                    for b, o in zip((self.H, self.S), off, strict=True)
                ],
                axis=0,
            )
            w = np.ones(len(q))
            if not eps:
                nu = self.pair(q, 3 * self.h)
                w = np.where(fx, np.abs(nu - np.round(nu)) < 1e-4, 0.5)
            x = sc.euclid(q[ok])
            zero = np.abs(x).max(1, initial=0) < EPS
            neutral += w[ok][zero].sum()
            out.append(x[~zero][w[ok][~zero] > 0])
        # sector nu with p = 0 and one half-integer oscillator of the eight reversed directions
        s = zi.Model(self.case, 3 * self.h / 3, self.d, self.m)
        neutral += 8 * self.zero_in(s)
        return np.unique(np.round(np.vstack(out), 7) + 0.0, axis=0), neutral

    def zero_in(self, mod):
        """Is 0 in P_I(L) + 3 h?  (then nu has neutral vectors)"""
        n = 0
        for k in range(self.m):
            n += len(zero_points(mod, k))
        return n

    def extra_susy(self):
        """Sectors g != 1 with a_g in L*: neutral left vacuum, possible extra gravitini."""
        return [
            g
            for g in HALF[1:]
            if any(
                len(
                    zero_points(
                        zi.Model(self.case, (g[0] * self.H + g[1] * self.S) / 2, self.d, self.m),
                        k,
                        2,
                    )
                )
                for k in range(self.m)
            )
        ]

    def gravitini(self, sectors):
        """Those sectors whose state p = 0 survives: then dX x (right fermion) is one more
        gravitino, N > 1, and currents x (right fermion) are chiral adjoints."""
        out = []
        for g in sectors:
            a = g[0] * self.H + g[1] * self.S
            u = [-3 * np.einsum("bi,ij,bj->", a, zi.C, b) for b in (self.r1, self.H, self.S)]
            c, x, y = (round(t) % 3 for t in u)
            if self.tab[g][c, x, y]:
                out.append(g)
        return out


def free_memory():
    """Empty the point caches of e6_z6i_index (they grow with every new shift)."""
    zi.EXCHANGE.clear()
    for x in vars(zi).values():
        if isinstance(x, zi.Coset):
            x.cache.clear()


def zero_points(mod, k, a=3):
    """Points of the coset of sector(a, k) with p = 0 (the scan code only lists norms 1 and 2)."""
    kind = {3: "3", 2: "2"}[a]
    s = a * mod.h + k * mod.d
    b2, b3 = zi.BLOCKS[mod.case]
    out = []
    for w in [(c, 0, c, c2) for c in range(3) for c2 in range(3)] if a % 2 else zi.WORDS:
        x, nx, _ = zi.exchange_pts(kind, w, s[0], 0.01)
        y, z = b2.pts(kind, w[2], s[2], 0.01), b3.pts(kind, w[3], s[3], 0.01)
        if len(x) and len(y) and len(z):
            out.append(w)
    return out[:1]


KEY = np.random.default_rng(5).integers(1, 2**40, 14)


def merge(q, n, case):
    """Net numbers by charge; equal charges are recognised by the integers 72 q.b_i (basis of I)."""
    if not len(q):
        return np.zeros((0, 18)), np.zeros(0)
    y = 72 * q @ basis(case).T
    z = np.round(y).astype(np.int64)
    assert np.abs(y - z).max() < 1e-3
    key = z @ KEY
    _, first, inv = np.unique(np.concatenate([key, -key]), return_index=True, return_inverse=True)
    w = np.zeros(len(first))
    np.add.at(w, inv.ravel(), np.concatenate([n, -n]))
    keep = w > EPS
    assert np.abs(w - np.round(w)).max() < 1e-6, "index not integer"
    return np.vstack([q, -q])[first[keep]], w[keep]


@lru_cache(None)
def basis(case):
    return sc.euclid(sc.proj(sc.space(case).b))


def gs(case, q, n):
    return sc.gs_defect(q, n, sc.space(case).b) / max(1, n.sum())
