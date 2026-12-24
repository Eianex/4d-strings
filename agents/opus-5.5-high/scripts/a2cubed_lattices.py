r"""Left lattices for a true Z6-I twist with an extra rotation (1/3, -1/3, 0): short list (task a2cubed).

Gamma(22, 6) has right part A2^3, so the left part L is even, of rank 22, with L*/L = Z3^3 and the form
of A2^3.  Rule of the list: the roots of L have rank 22 and only components A2, E6, E8. Then L is the
root lattice with a ternary glue code C (coordinates: E6 blocks, weight 4/3; A2 blocks, weight 2/3).
theta acts on the left as nu times a shift, nu a permutation of the simple roots of order 2: swaps of
equal blocks, possibly with a diagram automorphism, and diagram automorphisms of single blocks. On L*/L
it must be (-1, -1, 1) on classes r1, r2, r3 of norm 2/3 mod 2, orthogonal mod 1.

`Lat`     blocks, code, nu, optional extra order-2 shift; short vectors of L* + a and of P_I(L*) + a.
`cases`   the list.   `frames`: colour, weak of level 2 and F in I, F^2 = 4; `outside`: F/2 not a root.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE
"""

import itertools
import json
import sys
from collections import Counter
from functools import lru_cache

import numpy as np

EPS = 1e-6
A2 = np.array([[2, -1], [-1, 2]])
RANK = {"8": 8, "6": 6, "2": 2}


def cartan(kind):
    if kind == "2":
        return A2
    n = RANK[kind]
    c = 2 * np.eye(n, dtype=int)
    # Bourbaki: 1-3-4-5-6-7-8 and 2-4
    for a, b in [(0, 2), (2, 3), (1, 3)] + [(i, i + 1) for i in range(3, n - 1)]:
        c[a, b] = c[b, a] = -1
    return c


FLIP = {"2": [1, 0], "6": [5, 1, 4, 3, 2, 0]}  # diagram automorphisms
GEN = {
    "2": np.linalg.inv(A2)[0],
    "6": np.linalg.inv(cartan("6"))[0],
    "8": np.zeros(8),
}  # class 1


def memory():
    """Working set of this process in MB (Windows; 0 elsewhere)."""
    if sys.platform != "win32":
        return 0
    import ctypes
    from ctypes import wintypes as wt

    class Info(ctypes.Structure):
        _fields_ = [("cb", wt.DWORD), ("faults", wt.DWORD)] + [
            (x, ctypes.c_size_t) for x in ("peak", "now", "a", "b", "c", "d", "e", "f")
        ]

    i = Info()
    i.cb = ctypes.sizeof(i)
    k, ps = ctypes.windll.kernel32, ctypes.windll.psapi
    k.GetCurrentProcess.restype = wt.HANDLE
    ps.GetProcessMemoryInfo.argtypes = [wt.HANDLE, ctypes.POINTER(Info), wt.DWORD]
    ps.GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(i), i.cb)
    return i.now / 2**20


def guard(cap=280):
    """Stop this process rather than pass the memory cap agreed for the shared machine."""
    if memory() > cap:
        raise MemoryError(f"{memory():.0f} MB")


def short(c, offs, bound, cap=60000):
    """Vectors x = integers + off with x c x^T <= bound, one array for each off (depth first in
    vectorised layers, at most cap rows)."""
    r = np.linalg.cholesky(np.array(c, float)).T
    n = len(r)
    out = []
    for off in offs:
        x, left = np.zeros((1, n)), np.array([bound + EPS])
        for i in range(n - 1, -1, -1):
            tail = x[:, i + 1 :] @ r[i, i + 1 :] / r[i, i]
            w = np.sqrt(np.maximum(left, 0)) / r[i, i]
            lo = np.ceil(-w - tail - off[i]).astype(int)
            hi = np.floor(w - tail - off[i]).astype(int)
            m = np.maximum(hi - lo + 1, 0)
            assert m.sum() <= cap, "too many short vectors"
            k = np.repeat(np.arange(len(x)), m)
            step = np.arange(len(k)) - np.repeat(np.cumsum(m) - m, m)
            x, left, tail = x[k], left[k], tail[k]
            x[:, i] = lo[k] + step + off[i]
            left = left - (r[i, i] * (x[:, i] + tail)) ** 2
        out.append(x)
    return out


GRID = (2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0)


def grid(b):
    """Few distinct bounds, so that few lists are kept."""
    return next(x for x in GRID if x >= b - EPS)


@lru_cache(None)
def points(kind, bound):
    """All vectors of the weight lattice with norm <= bound: (simple-root coordinates, class)."""
    offs = [(cl * GEN[kind]) % 1 for cl in range(1 if kind == "8" else 3)]
    x = short(cartan(kind), offs, bound)
    return np.vstack(x), np.repeat(np.arange(len(x)), [len(y) for y in x])


@lru_cache(None)
def outer_points(kind, bound):
    """Projections of the weight lattice on the fixed space of the diagram automorphism."""
    n = RANK[kind]
    p = (np.eye(n) + np.eye(n)[FLIP[kind]]) / 2
    b = lattice_basis(np.round(6 * np.vstack([p, GEN[kind] @ p]))) / 6
    return short(b @ cartan(kind) @ b.T, [np.zeros(len(b))], bound)[0] @ b


def null3(m, n):
    """Basis of {x in F3^n: m x = 0}."""
    m = [list(np.array(r) % 3) for r in m]
    piv, r = [], 0
    for c in range(n):
        k = next((i for i in range(r, len(m)) if m[i][c]), None)
        if k is None:
            continue
        m[r], m[k] = m[k], m[r]
        inv = m[r][c]  # 1 or 2: its own inverse
        m[r] = [int(x * inv) % 3 for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                f = m[i][c]
                m[i] = [int(a - f * b) % 3 for a, b in zip(m[i], m[r], strict=True)]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        x = [0] * n
        x[f] = 1
        for i, c in enumerate(piv):
            x[c] = -m[i][f] % 3
        out.append(x)
    return np.array(out, dtype=int).reshape(-1, n), piv


def span3(g):
    g = np.array(g, int)
    return np.array(
        [np.array(c) @ g % 3 for c in itertools.product(range(3), repeat=len(g))], int
    ).reshape(-1, g.shape[1])


def lattice_basis(rows):
    """Integer basis (rows) of the lattice generated by integer rows."""
    m = [list(map(int, r)) for r in rows]
    out, c, n = [], 0, len(m[0])
    while c < n:
        while True:
            nz = [r for r in m if r[c]]
            if len(nz) <= 1:
                break
            p = min(nz, key=lambda r: abs(r[c]))
            for r in m:
                if r is not p and r[c]:
                    q = r[c] // p[c]
                    r[:] = [a - q * b for a, b in zip(r, p, strict=True)]
        nz = [r for r in m if r[c]]
        if nz:
            out.append(nz[0])
            m = [r for r in m if r is not nz[0] and any(r)]
        c += 1
    return np.array(out, dtype=np.int64)


class Lat:
    """kinds: string of '8', '6', '2'; code: rows over F3 on the '6' and '2' blocks; perm, sign: nu maps
    block i to block perm[i], glue class x to sign[i] x (the '8' blocks have sign 1)."""

    def __init__(self, kinds, code, perm, sign, delta=None):
        self.kinds, self.perm, self.sign = kinds, list(perm), list(sign)
        self.code = np.array(code, int).reshape(-1, len(kinds))
        self.off = np.cumsum([0] + [RANK[k] for k in kinds])
        self.gram = np.zeros((22, 22))
        self.nu = np.zeros((22, 22), int)  # rows = images
        for i, k in enumerate(kinds):
            a = slice(self.off[i], self.off[i + 1])
            self.gram[a, a] = cartan(k)
            fl = range(RANK[k]) if sign[i] == 1 else FLIP[k]
            for x, y in enumerate(fl):
                self.nu[self.off[i] + x, self.off[perm[i]] + y] = 1
        assert np.array_equal(self.nu @ self.nu, np.eye(22, dtype=int))
        self.PI = (self.nu + np.eye(22)) / 2
        self.chol = np.linalg.cholesky(self.gram)
        assert np.linalg.det(self.gram) / 9 ** len(self.code) - 27 < 1e-3
        form = np.diag([{"8": 0, "6": 4, "2": 2}[k] for k in kinds])  # 3 x weight
        self.dual, _ = null3(self.code @ form, len(kinds))
        z8 = [i for i, k in enumerate(kinds) if k == "8"]
        self.dual = self.dual[[not any(w[z8]) for w in self.dual]]
        self.delta = None if delta is None else np.array(delta, float)
        self.setup()

    def ip(self, x, y):
        return x @ self.gram @ np.asarray(y).T

    def euclid(self, x):
        return x @ self.chol

    def word(self, w):
        return np.concatenate([int(c) * GEN[k] for c, k in zip(w, self.kinds, strict=True)])

    # ------------------------------------------------------------------ bases
    def setup(self):
        d = 6
        rows = [d * x for x in np.eye(22)] + [d * self.word(w) for w in self.code]
        base = lattice_basis(np.round(rows)) / d
        if self.delta is not None:  # L' = {x in L + Z delta: x.delta integer}
            base = self.with_delta(base)
        self.L = base
        g = self.ip(base, base)
        assert np.abs(g - np.round(g)).max() < 1e-6 and (np.round(np.diag(g)) % 2 == 0).all()
        assert abs(np.linalg.det(g) - 27) < 1e-3, np.linalg.det(g)
        self.Ls = np.linalg.inv(g) @ base  # dual basis
        # I = L n (nu = 1): kernel of (nu - 1) on integer coordinates
        act = np.round(base @ (self.nu - np.eye(22)) @ np.linalg.inv(base)).astype(int)
        self.I = kernel(act) @ base
        self.r = len(self.I)
        self.n = 22 - self.r
        gi = self.ip(self.I, self.I)
        self.gI = np.round(gi).astype(np.int64)
        self.detI = round(np.linalg.det(gi))
        self.D = np.linalg.inv(gi) @ self.I  # basis of I* = P_I(L*)
        self.classes()
        # chi in I / 2: e(p.chi) = square of the lift with trivial action on fixed vectors
        c = self.cls(self.Ls)
        f = (np.einsum("ni,ij,nj->n", self.Ls @ self.nu, self.gram, self.Ls)) / 2
        s = np.array([0, 1, 1])[c]
        f = f + (s[:, 0] + s[:, 1] - s[:, 2]) / 3
        assert np.abs(2 * f - np.round(2 * f)).max() < 1e-6
        # f is linear on L*; it factors through P_I: solve on I* basis via lifts
        co = np.round(self.ip(self.Ls @ self.PI, self.I)).astype(int)  # coordinates of P_I(l*) on D
        sol = None
        for z in itertools.product(range(2), repeat=self.r) if self.r <= 0 else [solve2(co, f)]:
            sol = np.array(z)
        self.chi = sol @ self.I / 2  # chi . (D basis i) = sol_i / 2
        chk = self.ip(self.Ls, self.chi) - f
        assert np.abs(chk - np.round(chk)).max() < 1e-6

    def with_delta(self, base):
        dl = self.delta
        assert np.abs(dl @ self.nu - dl).max() < 1e-9
        n2 = self.ip(dl, dl)
        assert abs(n2 / 2 - round(n2 / 2)) < 1e-9
        x = np.round(2 * self.ip(base, dl)).astype(int) % 2
        assert np.abs(2 * self.ip(base, dl) - np.round(2 * self.ip(base, dl))).max() < 1e-6
        k = next(i for i in range(22) if x[i])
        sub = base.copy()
        for i in range(22):
            if i != k and x[i]:
                sub[i] = sub[i] + base[k]
        sub[k] = 2 * base[k]
        den = 12
        return lattice_basis(np.round(den * np.vstack([sub, dl]))) / den

    def classes(self):
        """r1, r2 (nu = -1) and r3 (nu = 1, chosen in I) with r_i.r_j = 2/3 delta_ij."""

        def key(v):
            return tuple(np.round(3 * self.ip(self.Ls, v)).astype(int) % 3)

        found = {(0,) * 22: np.zeros(22)}
        for x in self.Ls:  # the group L*/L, generated by the dual basis
            if key(x) not in found:
                found = {key(v + m * x): v + m * x for v in found.values() for m in range(3)}
        reps = [(v, k) for k, v in found.items() if any(k)]
        assert len(reps) == 26, len(reps)

        def q(v):
            return round(3 * self.ip(v, v)) % 6

        minus = [v for v, k in reps if key(v @ self.nu) == tuple(-x % 3 for x in k) and q(v) == 2]
        plus = [v for v, k in reps if key(v @ self.nu) == k and q(v) == 2]
        nm = sum(key(v @ self.nu) == tuple(-x % 3 for x in k) for v, k in reps)
        np_ = sum(key(v @ self.nu) == k for v, k in reps)
        if (nm, np_) != (8, 2) or not plus:
            raise ValueError("wrong action on L*/L")
        pair = [(a, b) for a in minus for b in minus if round(3 * self.ip(a, b)) % 3 == 0]
        if not pair:
            raise ValueError("wrong form on L*/L")
        r3 = plus[0]
        self.R = np.array([*pair[0], 2 * (r3 + r3 @ self.nu)])

    def cls(self, p):
        """(c1, c2, c3) of vectors of L* (p = sum c_i r_i mod L)."""
        x = 3 * self.ip(p, self.R)
        assert np.abs(x - np.round(x)).max(initial=0) < 1e-4
        return -np.round(x).astype(int) % 3

    def cls3(self, p):
        x = 3 * self.ip(p, self.R[2])
        assert np.abs(x - np.round(x)).max(initial=0) < 1e-4
        return -np.round(x).astype(int) % 3

    # ------------------------------------------------------------------ short vectors
    def merge(self, lists, checks, bound):
        """lists: per block (coords in 22, norm, class); keep sums with norm <= bound and
        checks . classes = 0 mod 3."""
        lists = sorted(lists, key=lambda t: len(t[0]))
        acc, nrm = np.zeros((1, 22)), np.zeros(1)
        syn = np.zeros((1, len(checks)), int)
        low = [t[1].min(initial=99) for t in lists]
        for i, (x, m, c) in enumerate(lists):
            rest = sum(low[i + 1 :])
            o = np.argsort(m)
            k = np.searchsorted(m[o], bound - rest + EPS - nrm, side="right")
            assert k.sum() < 4e5, "merge too large"
            a = np.repeat(np.arange(len(nrm)), k)
            b = o[np.arange(len(a)) - np.repeat(np.cumsum(k) - k, k)]
            acc, nrm = acc[a] + x[b], nrm[a] + m[b]
            syn = (syn[a] + c[b]) % 3
        ok = ~syn.any(1)
        return acc[ok], nrm[ok]

    @lru_cache(maxsize=200)  # noqa: B019
    def block(self, i, key, bound):
        """Vectors of the block i of L* + a (a = key / 10^9), norm <= bound."""
        k = self.kinds[i]
        a = np.array(key) / 1e9
        g = cartan(k)
        a = reduce_vec(k, a)
        size = float(a @ g @ a)
        x, c = points(k, grid((bound**0.5 + size**0.5) ** 2))
        y = x + a
        nrm = np.einsum("ni,ij,nj->n", y, g, y)
        ok = nrm <= bound + EPS
        return y[ok], nrm[ok], c[ok]

    def dual_points(self, a, bound=2.0):
        """(p, p^2) for p in L* + a, p^2 <= bound."""
        out = []
        for m in range(1 if self.delta is None else 2):
            b = a if not m else a + self.delta
            form = np.array([{"8": 0, "6": 4, "2": 2}[k] for k in self.kinds])
            lists = []
            for i in range(len(self.kinds)):
                s = slice(self.off[i], self.off[i + 1])
                y, nrm, c = self.block(i, tuple(np.round(b[s] * 1e9).astype(np.int64)), bound)
                z = np.zeros((len(y), 22))
                z[:, s] = y
                lists.append((z, nrm, np.outer(c, self.code[:, i] * form[i]) % 3))
            p, nrm = self.merge(lists, self.code, bound)
            if self.delta is not None:
                t = self.ip(p - a, self.delta)
                ok = np.abs(t - np.round(t)) < 1e-4
                p, nrm = p[ok], nrm[ok]
            out.append((p, nrm))
        return tuple(np.concatenate(t) for t in zip(*out, strict=True))

    def fixed_checks(self):
        """Orbits of blocks under nu, and the words of the code fixed by nu on them."""
        orb = sorted({tuple(sorted({i, self.perm[i]})) for i in range(len(self.kinds))})
        fixed = []
        for w in span3(self.code) if len(self.code) else []:
            im = np.zeros(len(w), int)
            for i, x in enumerate(w):
                im[self.perm[i]] = self.sign[i] * x % 3
            if np.array_equal(im, w) and w.any():
                fixed.append(w)
        return orb, np.array(fixed, int).reshape(-1, len(self.kinds))

    @lru_cache(None)  # noqa: B019
    def proj_points(self, orb, bound):
        """P_I of the weight lattice of an orbit of blocks: (coords in 22, class pairing data)."""
        i, k = orb[0], self.kinds[orb[0]]
        s = slice(self.off[i], self.off[i + 1])
        if len(orb) == 1 and self.sign[i] == -1:
            x = outer_points(k, bound)
            c = np.zeros(len(x), int)
        else:  # the norm of the projection of x is x^2 / 2 for a swap
            x, c = points(k, grid(2 * bound) if len(orb) == 2 and bound <= 6 else bound)
            assert len(orb) == 1 or bound <= 6, "shift not reduced"
        z = np.zeros((len(x), 22))
        z[:, s] = x
        z = z @ self.PI
        nrm = np.einsum("ni,ij,nj->n", z, self.gram, z)
        ok = nrm <= bound + EPS
        return z[ok], c[ok]

    def proj_dual_points(self, a, bound):
        """(p, p^2) for p in P_I(L*) + a, p^2 <= bound."""
        orbs, fixed = self.fixed_checks()
        form = np.array([{"8": 0, "6": 4, "2": 2}[k] for k in self.kinds])
        out = []
        for m in range(1 if self.delta is None else 2):
            b = a if not m else a + self.delta
            lists = []
            for orb in orbs:
                t = np.zeros(22)
                for i in orb:
                    t[self.off[i] : self.off[i + 1]] = b[self.off[i] : self.off[i + 1]]
                red = self.reduce_orbit(orb, t)
                size = float(self.ip(red, red))
                x, c = self.proj_points(orb, grid((bound**0.5 + size**0.5) ** 2))
                y = x + red
                nrm = np.einsum("ni,ij,nj->n", y, self.gram, y)
                ok = nrm <= bound + EPS
                w = fixed[:, orb[0]] * form[orb[0]] if len(fixed) else np.zeros(0, int)
                lists.append((y[ok], nrm[ok], np.outer(c[ok], w) % 3))
            p, nrm = self.merge(lists, fixed, bound)
            if self.delta is not None:
                t = self.ip(p - a, self.delta)
                ok = np.abs(t - np.round(t)) < 1e-4
                p, nrm = p[ok], nrm[ok]
            out.append((p, nrm))
        p, nrm = (np.concatenate(t) for t in zip(*out, strict=True))
        if self.delta is not None and len(p):  # delta can lie in I*
            _, i = np.unique(np.round(p, 6) + 0.0, axis=0, return_index=True)
            p, nrm = p[i], nrm[i]
        return p, nrm

    def reduce_orbit(self, orb, t):
        """Shift t by vectors P_I(root lattice) of the orbit to a small one (no class change)."""
        i, k = orb[0], self.kinds[orb[0]]
        s = slice(self.off[i], self.off[i + 1])
        if len(orb) == 2:  # t = (x, x) ; P_I(r, 0) = (r, r)/2
            x = reduce_vec(k, 2 * t[s]) / 2
            y = np.zeros(22)
            y[s] = 2 * x
            return y @ self.PI
        if self.sign[i] == 1:
            y = np.zeros(22)
            y[s] = reduce_vec(k, t[s])
            return y
        x = roots(k)
        r = np.zeros((len(x), 22))
        r[:, s] = x
        return greedy(t, r @ self.PI, self.gram)


def greedy(t, gens, g):
    """Shorten t with +-gens until none helps."""
    v = np.vstack([gens, -gens])
    while True:
        y = t + v
        nrm = np.einsum("ni,ij,nj->n", y, g, y)
        k = np.argmin(nrm)
        if nrm[k] > t @ g @ t - 1e-9:
            return t
        t = y[k]


@lru_cache(None)
def roots(kind):
    x, c = points(kind, 2.0)
    n = np.einsum("ni,ij,nj->n", x, cartan(kind), x)
    return x[(c == 0) & (n > 1.9)]


def reduce_vec(kind, a):
    return greedy(np.array(a, float), roots(kind), cartan(kind))


def kernel(act):
    """Basis of {x integer: x act = 0} (saturated)."""
    n = len(act)
    m = np.hstack([act, np.eye(n, dtype=int)])
    h = lattice_basis(m)
    k = act.shape[1]
    return np.array([r[k:] for r in h if not r[:k].any()], dtype=np.int64)


def solve2(co, f):
    """z in F2^r with co z = 2 f mod 2."""
    a = np.hstack([co % 2, (np.round(2 * f).astype(int) % 2)[:, None]])
    r, piv = 0, []
    for c in range(co.shape[1]):
        k = next((i for i in range(r, len(a)) if a[i, c]), None)
        if k is None:
            continue
        a[[r, k]] = a[[k, r]]
        for i in range(len(a)):
            if i != r and a[i, c]:
                a[i] ^= a[r]
        piv.append(c)
        r += 1
    assert not a[r:, -1].any(), "the square of the lift is not a shift"
    z = np.zeros(co.shape[1], int)
    z[piv] = a[: len(piv), -1]
    return z


# ---------------------------------------------------------------------- the list
TYPES = {"8": (0, 1, 2), "6": range(4), "2": range(12)}


def norms3(w, k6):
    """3/2 of the norm of the shortest vector of a glue word: 3 is a new root, 6 has norm 4."""
    w = np.asarray(w) % 3 > 0
    return 2 * w[..., :k6].sum(-1) + w[..., k6:].sum(-1)


def codes(k6, k2, dim, rng, tries=60):
    """Codes up to equivalence as far as the invariant (weights, coordinate degrees) sees; random
    completions of self-orthogonal codes without words of norm 2."""
    n = k6 + k2
    if dim == 0:
        return [np.zeros((0, n), int)]
    form = np.array([-1] * k6 + [1] * k2)
    words = np.array(list(itertools.product((0, 1, 2), repeat=n)), dtype=np.int16)
    first = words[np.arange(len(words)), (words > 0).argmax(1)]
    t = norms3(words, k6)
    words = words[(first == 1) & (t % 3 == 0) & (t > 3)]
    found = {}
    for _ in range(tries):
        g, pool = [], words
        while len(g) < dim and len(pool):
            g.append(pool[rng.integers(len(pool))])
            s = span3(g)
            pool = pool[(pool * form) @ np.array(g[-1]) % 3 == 0]
            ok = np.ones(len(pool), bool)
            for y in s:
                ok &= norms3(pool + y, k6) > 3
            pool = pool[ok]  # words of the span itself give 0
        if len(g) < dim:
            continue
        s = span3(g)
        wt = Counter((int((x[:k6] > 0).sum()), int((x[k6:] > 0).sum())) for x in s)
        deg = tuple(sorted((s[:, :k6] > 0).sum(0))), tuple(sorted((s[:, k6:] > 0).sum(0)))
        found.setdefault((tuple(sorted(wt.items())), deg), np.array(g, int))
    return list(found.values())


def involutions(kinds, code):
    """(perm, sign) of order 2 that preserve the code; sign = -1 is a diagram automorphism. Swaps may
    carry signs."""
    n = len(kinds)
    words = {tuple(x) for x in span3(code).tolist()} if len(code) else {(0,) * n}
    supp = {tuple(x > 0 for x in w) for w in words}

    def perms(left):
        if not left:
            yield {}
            return
        i, rest = left[0], left[1:]
        for p in perms(rest):
            yield {**p, i: i}
        for j in rest:
            if kinds[j] == kinds[i]:
                for p in perms([x for x in rest if x != j]):
                    yield {**p, i: j, j: i}

    for p in perms(list(range(n))):
        pi = [p[i] for i in range(n)]
        if any(tuple(w[pi[i]] > 0 for i in range(n)) not in supp for w in code):
            continue
        free = [i for i in range(n) if pi[i] >= i and kinds[i] != "8"]
        for sg in itertools.product((1, -1), repeat=len(free)):
            s = [1] * n
            for i, x in zip(free, sg, strict=True):
                s[i] = s[pi[i]] = x
            ok = True
            for w in code:
                im = [0] * n
                for i, x in enumerate(w):
                    im[pi[i]] = s[i] * int(x) % 3
                if tuple(im) not in words:
                    ok = False
                    break
            if ok:
                yield pi, s


def cases(log=False):
    """One Lat per invariant class (kinds, weights of the code, cycle type, fixed words, det I)."""
    rng = np.random.default_rng(1)
    out = {}
    for m8, k6 in sorted(
        itertools.product((0, 1, 2), range(4)), key=lambda t: 22 - 8 * t[0] - 6 * t[1]
    ):
        k2 = (22 - 8 * m8 - 6 * k6) // 2
        if k2 < 0 or (k6 + k2 - 3) % 2 or k6 + k2 < 3:
            continue
        cs = codes(k6, k2, (k6 + k2 - 3) // 2, rng)
        kinds = "8" * m8 + "6" * k6 + "2" * k2
        if log:
            print(kinds, "codes:", len(cs), flush=True)
        for ic, c in enumerate(cs):
            code = np.hstack([np.zeros((len(c), m8), int), c])
            bad = Counter()
            for pi, s in involutions(kinds, code):
                cyc = {}
                for i, k in enumerate(kinds):
                    t = "swap" if pi[i] != i else ("outer" if s[i] < 0 else "fixed")
                    cyc[k + t] = cyc.get(k + t, 0) + 1
                fx = Counter()
                for w in span3(code) if len(code) else []:
                    im = np.zeros(len(w), int)
                    for i, x in enumerate(w):
                        im[pi[i]] = s[i] * x % 3
                    if np.array_equal(im, w):
                        fx[
                            tuple(
                                sum(
                                    1
                                    for i in range(len(w))
                                    if w[i] and kinds[i] == k and (pi[i] != i) == t
                                )
                                for k in "62"
                                for t in (0, 1)
                            )
                        ] += 1
                key = kinds, ic, tuple(sorted(cyc.items())), tuple(sorted(fx.items()))
                if key in out or key in bad:
                    continue
                try:
                    out[key] = Lat(kinds, code, pi, s)
                except ValueError as err:
                    bad[key] += 1
                    del err
    return out


def level2(lat):
    """Projections of norm 1 of the roots r with r.nu(r) = 0 (level-2 currents), all projections."""
    p, n = lat.dual_points(np.zeros(22), 2.0)
    r = p[(np.abs(n - 2) < EPS) & ~lat.cls(p).any(1)]
    x = np.unique(np.round(r @ lat.PI, 6) + 0.0, axis=0)
    nx = np.einsum("ni,ij,nj->n", x, lat.gram, x)
    return x[np.abs(nx - 1) < EPS], x[nx > EPS], r


def f_vectors(lat):
    """F in I with F^2 = 4, word by word of the glue code fixed by nu."""
    orbs, fixed = lat.fixed_checks()
    words = np.vstack([np.zeros((1, len(lat.kinds)), int), fixed])
    out = []
    for m in range(1 if lat.delta is None else 2):
        b = np.zeros(22) if not m else lat.delta
        for w in words:
            lists = []
            for orb in orbs:
                i, two = orb[0], len(orb) == 2
                s = slice(lat.off[i], lat.off[i + 1])
                key = tuple(np.round(b[s] * 1e9).astype(np.int64))
                x, nrm, c = lat.block(i, key, 2.0 if two else 4.0)
                # classes are relative to L* + b, where the shift itself has class 0
                x, nrm = x[c == w[i]], nrm[c == w[i]]
                z = np.zeros((len(x), 22))
                z[:, s] = x
                if two:
                    z, nrm = 2 * z @ lat.PI, 2 * nrm
                else:
                    ok = np.abs(z @ lat.nu - z).max(1, initial=0) < EPS
                    z, nrm = z[ok], nrm[ok]
                lists.append((z, nrm, np.zeros((len(z), 0), int)))
            p, nrm = lat.merge(lists, np.zeros((0, len(lat.kinds)), int), 4.0)
            out.append(p[np.abs(nrm - 4) < EPS])
    p = np.vstack(out)
    t = lat.ip(p, lat.D)
    return p[(np.abs(t - np.round(t)) < 1e-5).all(1)]


class Frames:
    """Rows (a, b, w, F) kept as small integers."""

    def __init__(self, two, fs, idx):
        self.two, self.fs, self.idx = two, fs, idx

    def __len__(self):
        return len(self.idx)

    def __getitem__(self, k):
        a, b, w, f = self.idx[k]
        return self.two[a], self.two[b], self.two[w], self.fs[f]


def frames(lat):
    """All colour x weak x F frames of the unshifted lattice with F not twice a root projection
    (outside SU(5)): a.F = w.F = 1, b.F = 0. Also the number of F with frames inside SU(5)."""
    two, allr, _ = level2(lat)
    fs = f_vectors(lat)
    keys = {tuple(x) for x in (np.round(2 * allr, 4) + 0.0).tolist()}
    ip = np.round(2 * lat.ip(two, two)).astype(int).reshape(len(two), len(two))
    out, inside = [], 0
    for m, f in enumerate(fs):
        tf = lat.ip(two, f)
        one, zero = np.flatnonzero(np.abs(tf - 1) < 1e-5), np.flatnonzero(np.abs(tf) < 1e-5)
        if len(one) < 3:
            continue
        rows = []
        for i in one:
            bs, ws = zero[ip[i, zero] == -1], one[ip[i, one] == 0]
            if len(bs) and len(ws):
                j, k = np.nonzero(ip[np.ix_(bs, ws)] == 0)
                rows.append(np.stack([np.full(len(j), i), bs[j], ws[k], np.full(len(j), m)], 1))
        n = sum(map(len, rows))
        if n and tuple((np.round(f, 4) + 0.0).tolist()) in keys:
            inside += 1
        elif n:
            out.append(np.vstack(rows).astype(np.int16))
    idx = np.vstack(out) if out else np.zeros((0, 4), np.int16)
    return Frames(two, fs, idx), inside


def main():
    res = []
    for key, lat in cases(True).items():
        fr, ins = frames(lat)
        two, allr, _ = level2(lat)
        row = {
            "blocks": key[0],
            "code": lat.code.tolist(),
            "perm": lat.perm,
            "sign": lat.sign,
            "action": dict(key[2]),
            "n reversed": lat.n,
            "det I": lat.detI,
            "chi": bool(np.abs(lat.chi).max() > 0),
            "level-2 roots": len(two),
            "frames outside SU(5)": len(fr),
            "F inside SU(5)": int(ins),
        }
        res.append(row)
        print({k: v for k, v in row.items() if k not in ("code", "perm", "sign")}, flush=True)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w", encoding="utf8") as fo:
            json.dump(res, fo, indent=0)


if __name__ == "__main__":
    main()
