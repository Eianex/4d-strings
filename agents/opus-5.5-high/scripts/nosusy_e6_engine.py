# ruff: noqa: E501, E741
r"""Strings of the class nosusy-z3 on other left lattices: rank 22, L = complement of an A2 in a Niemeier lattice made of A2, E6, E8  (task nosusy-e6).

One vector V (6V in L, V^2 in Z/3) fixes the string: v = 4V (with the right turn of order 3), delta = 3V (with (-1)^F).  Sector (k, a): p in L^(*) + (4k + 3a) V.
Every component of L is A2, E6 or E8, written in planes of R^3 with coordinates that add up to zero; V is given by one Kac label for each component, sum m_i s_i = 6.
The right side is tabulated once from nosusy_z3_model (point E6 of the right torus).
"""
import itertools
from functools import lru_cache

import numpy as np
from nosusy_z3_model import AL, GLUE, PHI, SR, WL, Model

TETRA = [t for t in itertools.product(range(3), repeat=4) if (t[0] + t[1] + t[2]) % 3 == 0 and (t[1] + 2 * t[2] + t[3]) % 3 == 0]
assert len(TETRA) == 9 and all(sum(x > 0 for x in t) in (0, 3) for t in TETRA)
N6 = 7.2                                                               # norm needed: (sqrt 2 + covering radius)^2


def planes(c, cap):
    n = np.stack(np.meshgrid(*[np.arange(-6, 7)] * 2, indexing="ij"), -1).reshape(-1, 2)
    x = n @ AL + c * WL
    return x[(x * x).sum(1) <= cap + 1e-9]


def product(blocks, cap):
    out = np.zeros((1, 0))
    for x in blocks:
        i, j = np.nonzero((out * out).sum(1)[:, None] + (x * x).sum(1)[None] <= cap + 1e-7)
        out = np.hstack([out[i], x[j]])
    return out


# classes of the planes for every class of the component (E6: A2^3 with glue (111), class g = (0, 1, 2) g; E8: A2^4 with the tetracode)
WORDS = {"A2": lambda g: [(g,)], "E6": lambda g: [(k, (k + g) % 3, (k + 2 * g) % 3) for k in range(3)], "E8": lambda g: TETRA if g == 0 else []}


@lru_cache(None)
def lattice(t, g):
    cap = {"A2": 4.7, "E6": N6, "E8": 6.}[t]                           # covering radius^2: A2 2/3, E6 4/3, E8 1
    x = [product([planes(c, cap) for c in w], cap) for w in WORDS[t](g)]
    return np.vstack(x) if x else np.zeros((0, {"A2": 3, "E6": 9, "E8": 12}[t]))


def simple_of(roots, seed=3):
    f = roots @ np.random.default_rng(seed).normal(size=roots.shape[1])
    pos, f = roots[f > 0], f[f > 0]
    bad = (np.abs(pos @ pos.T - 1) < .01) & (f[None] < f[:, None])
    return pos[~bad.any(1)]


@lru_cache(None)
def comp(t):
    """roots, simple roots, marks, fundamental coweights, [(label, V, class of 6V)]."""
    x = lattice(t, 0)
    r = x[np.abs((x * x).sum(1) - 2) < 1e-6]
    s = simple_of(r)
    w = np.linalg.pinv(s).T
    co = np.round(np.linalg.lstsq(s.T, r.T, rcond=None)[0].T).astype(int)
    m = co[co.sum(1).argmax()]
    lab = []
    for a in itertools.product(*[range(6 // k + 1) for k in m]):
        if np.dot(a, m) <= 6:
            V = np.array(a) @ w / 6
            lab.append(((6 - int(np.dot(a, m)), *a), V, klass(t, 6 * V)))
    return r, s, m, w, lab


def klass(t, x):
    """Class of a weight vector."""
    if t == "E8":
        return 0
    for g in range(3):
        y = lattice(t, g)
        y = y[(y * y).sum(1) < 1.4]
        # x is in class g iff x - y is in the root lattice: integer products with all the coweights of class differences
        d = x - (y[0] if g else 0)
        c = np.linalg.lstsq(comp_simple(t).T, d, rcond=None)[0]
        if np.abs(c - np.round(c)).max() < 1e-6:
            return g
    raise ValueError(t)


@lru_cache(None)
def comp_simple(t):
    x = lattice(t, 0)
    return simple_of(x[np.abs((x * x).sum(1) - 2) < 1e-6])


class Left:
    """Types of the components, words of L and words of L* = L + right class j."""

    def __init__(self, name):
        if name == "E8E8E6":
            self.types = ("E8", "E8", "E6")
            self.star = [((0, 0, j), j) for j in range(3)]
        elif name == "E6E6E6A2A2":                                     # N(E6^4) minus an A2 of the last E6: (g1, g2, g3, a) tetracode, planes (a + k, 2a + k)
            self.types = ("E6", "E6", "E6", "A2", "A2")
            self.star = [((*t[:3], (t[3] + k) % 3, (2 * t[3] + k) % 3), k) for t in TETRA for k in range(3)]
        else:
            raise ValueError(name)
        self.words = {w for w, j in self.star if j == 0}
        self.dim = [comp(t)[0].shape[1] for t in self.types]
        self.off = np.cumsum([0, *self.dim])


@lru_cache(None)
def right_table():
    """{(k, a, fermion): [(class j, helicity, internal weights, phase of v, phase of delta)]} of the massless right states (norm 1)."""
    M = Model("E", np.r_[np.zeros(16), PHI, np.zeros(6)] * 0 + np.r_[1, 1, -2, np.zeros(22)] / 3, np.r_[1., np.zeros(7), 1., np.zeros(16)] * 0 + np.r_[np.zeros(8), 1., np.zeros(16)])
    out = {}
    for k in range(3):
        for a in range(2):
            for f in (False, True):
                rows = []
                for cl, cr in GLUE["E"]:
                    if cl != cr:
                        continue
                    j = (cr[1] - cr[0]) % 3                             # class of E6*: words (x, x + j, x + 2j)
                    y = M.right(np.array([k, a]), cr, 1., f)
                    y = y[np.abs((y * y).sum(1) - 1) < 1e-6]
                    for z in y:
                        rows.append((j, z[0], tuple(np.round(z[1:4], 4)), float(z[:4] @ M.r[0] + z[4:] @ M.s[0]), float(z[0])))
                out[k, a, f] = rows
    return out


RG = np.array([[PHI @ PHI + 3 * SR @ SR, 0], [0, 1.]])


@lru_cache(None)
def vectors(t, i, g, m):
    """Vectors of class g + m V_i with norm <= 2 in the component: (p, norm, p.V)."""
    V = comp(t)[4][i][1]
    s = m * V
    # bring the shift near the origin
    sm = comp(t)[1]
    s0 = s.copy()
    big = lattice(t, 0)
    big = big[(big * big).sum(1) < 4.1]
    while True:
        x = big + s0
        y = x[(x * x).sum(1).argmin()]
        if y @ y > s0 @ s0 - 1e-9:
            break
        s0 = y
    del sm
    x = lattice(t, g) + s0
    n = (x * x).sum(1)
    x = x[n < 2 + 1e-6]
    return x, (x * x).sum(1), x @ V


def combine(L, V, word, m, norm=2.):
    """All p in word + m V with p^2 = norm: (p, p.V)."""
    out, no, pv = np.zeros((1, 0)), np.zeros(1), np.zeros(1)
    for t, i, g in zip(L.types, V, word, strict=True):
        x, n, q = vectors(t, i, g, m)
        a, b = np.nonzero(no[:, None] + n[None] < norm + 1e-6)
        out, no, pv = np.hstack([out[a], x[b]]), no[a] + n[b], pv[a] + q[b]
    k = np.abs(no - norm) < 1e-6
    return out[k], pv[k]


def vec(L, V):
    return np.concatenate([comp(t)[4][i][1] for t, i in zip(L.types, V, strict=True)])


def states(L, V, want=("gauge", "fermion", "scalar", "tachyon")):
    """Massless states.  V: tuple of indices of Kac labels.  fermion: positive helicity, all sectors.  Each entry: (sector k, a, p)."""
    x = vec(L, V)
    V2 = x @ x
    G = np.array([[16 * V2, 12 * V2], [12 * V2, 9 * V2]]) - RG
    out = {w: [] for w in want}
    tab = right_table()
    if "gauge" in want:
        r = [np.pad(comp(t)[0], ((0, 0), (L.off[c], L.off[-1] - L.off[c + 1]))) for c, t in enumerate(L.types)]
        r = np.vstack(r)
        q = 6 * r @ x
        out["gauge"] = r[np.abs(q / 6 - np.round(q / 6)) < 1e-6]
    if "tachyon" in want:                                               # sector (0, 1), right norm 0, p^2 = 1, p.v and p.delta fixed by the vacuum phase
        n = 0
        for w in L.words:
            p, pv = combine(L, V, w, 3, 1.)
            a = 4 * pv - G[1, 0] / 2
            b = 3 * pv - G[1, 1] / 2 - 0.
            n += int(((np.abs(a - np.round(a)) < 1e-6) & (np.abs(b - np.round(b)) < 1e-6)).sum())
        out["tachyon"] = n
    for name, f in (("fermion", True), ("scalar", False)):
        if name not in want:
            continue
        K, P, R = [], [], []
        for (k, a, ff), rows in tab.items():
            if ff != f:
                continue
            cache = {}
            for j, h, r, fv, fd in rows:
                if (f and h < 0) or (not f and abs(h) > .1):
                    continue
                key = (j, round(fv % 1, 5), round(fd % 1, 5), r)
                cache[key] = cache.get(key, 0) + 1
            for w, j in L.star:
                ks = [(x_, c) for x_, c in cache.items() if x_[0] == j]
                if not ks:
                    continue
                p, pv = combine(L, V, w, 4 * k + 3 * a)
                for (_, fv, fd, r), c in ks:
                    A = 4 * pv - fv - (k * G[0, 0] + a * G[1, 0]) / 2
                    B = 3 * pv - fd - (k * G[0, 1] + a * G[1, 1]) / 2
                    ok = (np.abs(A - np.round(A)) < 1e-5) & (np.abs(B - np.round(B)) < 1e-5)
                    n = int(ok.sum())
                    if n:
                        P.append(np.repeat(p[ok], c, 0))
                        K += [(k, a)] * (n * c)
                        R += [r] * (n * c)
        out[name] = (np.array(K).reshape(-1, 2), np.vstack(P) if P else np.zeros((0, len(x))), np.array(R).reshape(-1, 3))
    return out


def names(L, V):
    """Gauge group from the zeros of the Kac labels, (names, rank of the U(1)s)."""
    from nosusy_z3_class import algebra
    g = states(L, V, ("gauge",))["gauge"]
    al = algebra(g)
    return [n for n, _ in al], 22 - sum(len(s) for _, s in al)


if __name__ == "__main__":
    for k, v in right_table().items():
        c = {}
        for r in v:
            c[r[0], r[1], r[2], round(r[3] % 1, 4), round(r[4] % 1, 4)] = c.get((r[0], r[1], r[2], round(r[3] % 1, 4), round(r[4] % 1, 4)), 0) + 1
        print(k, len(v), c)
    print({t: len(comp(t)[4]) for t in ("A2", "E6", "E8")})
