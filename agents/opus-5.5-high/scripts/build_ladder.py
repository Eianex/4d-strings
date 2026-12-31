# ruff: noqa: E501, E741
"""build-ladder: exact couplings of three, four and FIVE fields at zero momentum for the right turn (1/6, 1/6, 1/3).

Every field is an exponential, so five fields need two picture changes and one double integral over the plane,
   I = int d^2z2 d^2z3 prod_{i<j} |z_ij|^(2 r_ij) z_ij^(l_ij - r_ij),    z1 = 0, z4 = 1, z5 = infinity,
which the contour rule (Kawai-Lewellen-Tye, Dotsenko-Fateev) splits into real line integrals (3F2 at one).
W = g A3 phi^3 + (g/M_P)(lam4/pi) phi^4 + (g/M_P^2)(lam5/pi^2) phi^5, one power g sqrt(alpha')/(2 pi) = 1/(pi M_P) per integral.
Run with PYTHONPATH=src:<scripts of the line>; see the end of the file for the commands.
"""

import itertools
import sys
from collections import Counter, defaultdict
from functools import lru_cache

import m30_engine as eng
import mpmath as mp
import numpy as np
from m30_quartic import Quartic

mp.mp.dps = 30
PAIRS = [(i, j) for i in range(5) for j in range(i + 1, 5)]


# ---------------------------------------------------------------- integrals

N0, KT = 60, 14
WANT = [N0 + 12 * _j for _j in range(KT)]
TAIL = mp.inverse(mp.matrix(KT, KT) + mp.matrix([[mp.mpf(N0) ** j / mp.mpf(n) ** j for j in range(KT)] for n in WANT]))
hurwitz = lru_cache(None)(lambda s: mp.zeta(s, N0))


@lru_cache(200000)
def f32(a, b, c, d, e):
    """3F2(a, b, c; d, e; 1), continued analytically in the excess s = d + e - a - b - c.

    First N0 terms, then the tail  n^(-s-1) (c0 + c1/n + ...) with Hurwitz zeta functions."""
    s = d + e - a - b - c
    t, tot, y = mp.mpf(1), mp.mpf(0), []
    for n in range(WANT[-1] + 1):
        if n < N0:
            tot += t
        elif (n - N0) % 12 == 0:
            y.append(t * mp.mpf(n) ** (s + 1))
        t = t * (a + n) * (b + n) * (c + n) / ((d + n) * (e + n) * (1 + n))
    x = TAIL * mp.matrix(y)
    return tot + sum(x[j] * mp.mpf(N0) ** j * hurwitz(s + 1 + j) for j in range(KT))


def beta(x, y):
    return mp.gamma(x) * mp.gamma(y) * mp.rgamma(x + y)


def simplex(a, b, c, d, e):
    """int over 0 < x < y < 1 of x^a y^b (1-x)^c (1-y)^d (y-x)^e."""
    p = a + b + e + 2
    return beta(p, d + 1) * beta(a + 1, e + 1) * f32(-c, p, a + 1, p + d + 1, a + e + 2)


def inside(r, x, y):
    """z1 = 0 < z_x < z_y < z4 = 1."""
    return simplex(r[0, x], r[0, y], r[x, 3], r[y, 3], r[1, 2])


def outside(r, x, y):
    """0 > z_x > z_y > -infinity; with u = -z/(1 - z) it is a simplex again (z4 and z5 exchanged)."""
    return simplex(r[0, x], r[0, y], r[x, 4], r[y, 4], r[1, 2])


def double(l, r):
    """The double integral; l, r: dicts (i, j) -> exponent, rows summing to -2, l - r integer."""
    s = lambda t: mp.sin(mp.pi * t)                                     # noqa: E731
    n = {p: int(mp.nint(l[p] - r[p])) for p in PAIRS}
    out = mp.mpf(0)
    for x, y in ((1, 2), (2, 1)):
        z = {0: 0.0, 3: 1.0, x: 0.3, y: 0.6, 4: 9e9}
        sg = 1
        for p in PAIRS:
            if z[p[0]] < z[p[1]] and n[p] % 2:
                sg = -sg
        # momentum kernel: same order of the two on both sides, or opposite
        same = s(r[0, x]) * s(r[0, y] + r[1, 2])
        oppo = s(r[0, x]) * s(r[0, y])
        out += sg * inside(l, x, y) * (same * outside(r, x, y) + oppo * outside(r, y, x))
    return out


def rows(e):
    return [sum(e[min(i, j), max(i, j)] for j in range(5) if j != i) for i in range(5)]


DIRS = []
for _k in range(3):
    # exact directions with every row equal to zero, generic: k_i.k_j of five massless momenta
    _a = [mp.mpf(x) / 97 for x in ((31, -17, 23, 11, -41), (-19, 37, 13, -29, 7), (43, 5, -31, 17, 23))[_k]]
    _d = {}
    # five cyclic invariants s12, s23, s34, s45, s51
    s12, s23, s34, s45, s51 = _a
    _d[0, 1], _d[1, 2], _d[2, 3], _d[3, 4], _d[0, 4] = s12, s23, s34, s45, s51
    _d[0, 2] = s45 - s12 - s23
    _d[1, 3] = s51 - s23 - s34
    _d[2, 4] = s12 - s34 - s45
    _d[0, 3] = s23 - s45 - s51
    _d[1, 4] = s34 - s51 - s12
    assert max(abs(x) for x in rows(_d)) < mp.mpf(10) ** -25
    DIRS.append(_d)


# ---------------------------------------------------------------- fields and couplings

class Five(Quartic):
    def prepare(self):
        """For every boson: the pieces of its vertex in picture zero, (plane, root, vector, coefficient)."""
        self.v0 = []
        q = self.s.q
        for m in range(len(self.s.P)):
            out = []
            for a, r, v in self.pc:
                e4 = -float((v * self.d) @ self.b1[m])
                if e4 > 1e-6:
                    continue
                assert abs(e4) < 1e-6
                c = complex(self.C[a, r])
                if abs(c) > 1e-10:
                    out.append((a, r, self.b1[m] + v, c * self.eps(self.co(v)[0], self.co(self.b1[m])[0])))
            self.v0.append(out)
        self.P2 = np.round(self.s.P @ self.s.P.T, 9)
        self.qk = np.round(q * 1000).astype(int)
        return self

    def lam3(self, i, j, n):
        a, b, c = self.co(self.fp[i])[0], self.co(self.fm[j])[0], self.co(self.b1[n])[0]
        return self.eps(a, b) * self.eps(a + b, c)

    def lam4(self, *t):
        """Four fields; zero when the picture change vanishes (see build_steps.lam)."""
        a, need = int(np.argmax(self.s.H[list(t)].sum(0))), -self.s.q[list(t)].sum(0)
        if max([abs(c) for (x, r), c in self.C.items() if x == a and np.abs(self.R[r] - need).max() < 1e-6], default=0) < 1e-9:
            return 0.0, False
        return self.lam(*t)

    def terms5(self, t):
        """[(coefficient with sign, l, r)] of the five-field amplitude, order (i, m, n, j, k): i at 0, m and n integrated, j at 1, k at infinity.

        i, j fermions, k boson in picture -1, m, n bosons in picture 0."""
        i, j, k, m, n = t
        NP = self.np
        tot = -self.s.q[list(t)].sum(0)
        dh = np.round(self.s.H[list(t)].sum(0) - 1).astype(int)
        out = []
        for a, r, vm, cm in self.v0[m]:
            for b, u, vn, cn in self.v0[n]:
                if np.abs(self.R[r] + self.R[u] - tot).max() > 1e-6 or not np.array_equal(np.eye(3, dtype=int)[a] + np.eye(3, dtype=int)[b], dh):
                    continue
                V = [self.fp[i], vm, vn, self.fm[j], self.b1[k]]
                C = [self.co(x)[0] for x in V]
                sg, acc = 1, C[0]
                for c in C[1:]:
                    sg *= self.eps(acc, c)
                    acc = acc + c
                l = {p: rat(V[p[0]][:NP] @ V[p[1]][:NP]) for p in PAIRS}
                w = {p: rat(-(V[p[0]][NP:] * self.d[NP:]) @ V[p[1]][NP:]) for p in PAIRS}
                assert max(abs(x + 2) for x in rows(l) + rows(w)) < 1e-9
                out.append((cm * cn * sg, l, w))
        return out

    def lam5(self, i, j, k, m, n):
        """(coefficient, massless exchange?)."""
        T = self.terms5((i, j, k, m, n))
        tot = defaultdict(complex)
        keep = {}
        for c, l, r in T:
            key = tuple(l[p] for p in PAIRS), tuple(r[p] for p in PAIRS)
            tot[key] += c
            keep[key] = l, r
        val = [mp.mpc(0)] * 2
        eps = mp.mpf(10) ** -11
        for x, c in tot.items():
            if abs(c) < 1e-10:
                continue
            l, r = keep[x]
            for a in range(2):
                val[a] += mp.mpc(c) * reg_cached(tuple(l[p] for p in PAIRS), tuple(r[p] for p in PAIRS), a, eps)
        return complex(val[0]), abs(val[0] - val[1]) > 1e-6 * (1 + abs(val[0]))


@lru_cache(None)
def reg_cached(l, r, a, eps):
    d = DIRS[a]
    return double({p: x + eps * d[p] for p, x in zip(PAIRS, l, strict=True)}, {p: x + eps * d[p] for p, x in zip(PAIRS, r, strict=True)})


def rat(x):
    n = round(float(x) * 36)
    assert abs(n / 36 - float(x)) < 1e-6, x
    return mp.mpf(n) / 36


class E8E8E6:
    """The laboratory of build-amp: E8 x E8 x E6, exp(2 pi i Y) in both E8, whole spectrum with P, q, H."""

    def __init__(self):
        c = 2 * np.eye(8)
        for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (4, 7)):
            c[i, j] = c[j, i] = -1
        s = np.linalg.cholesky(c)
        w = np.linalg.inv(s).T
        rt = eng.short(s, np.zeros(8), 2 + 1e-7)
        rt = rt[(rt * rt).sum(1) > 1]
        assert len(rt) == 240
        high = rt[np.argmax(rt @ w.sum(0))]
        node = int(np.argmax(np.round(high @ w.T)))
        v = w[node] / 6
        assert round(high @ w[node]) == 6
        self.V, self.vr = np.r_[v, v], eng.RHO / 6
        lev = 2 * v @ v - self.vr @ self.vr - eng.PHI @ eng.PHI
        g = rt[np.abs(rt @ v - np.round(rt @ v)) < 1e-6]
        self.gauge = np.vstack([np.hstack([g, 0 * g]), np.hstack([0 * g, g])])
        out = []
        for k in range(4):
            x = eng.short(s, k * v, 2 + 1e-7)
            m = (x * x).sum(1)
            a, b = np.nonzero(np.abs(m[:, None] + m[None] - 2) < 1e-6)
            p = np.hstack([x[a], x[b]])
            for h in eng.fermions(k):
                qq = 1 - h @ h
                q = eng.right(k, 0, qq + 1e-7)
                q = q[np.abs((q * q).sum(1) - qq) < 1e-6]
                if not len(q):
                    continue
                f = (p @ self.V)[:, None] - (q @ self.vr)[None] - h @ eng.PHI - k / 2 * lev
                out += [(p[a], q[b], h, k) for a, b in zip(*np.nonzero(np.abs(f - f.round()) < 1e-6), strict=True)]
        self.P, self.q, self.H = (np.array([r[n] for r in out]) for n in range(3))
        self.k = np.array([r[3] for r in out])


def key(x):
    return tuple(np.round(np.atleast_1d(x) * 720).astype(int).tolist())


def test_integrals():
    """KLT against direct integration, one and two points."""
    # an exactly known case: |z2|^2a |1-z2|^2b nested with a fusion z2 -> z3 (Dotsenko-Fateev / Selberg for the plane, n = 2)
    a, b, rho = mp.mpf(-3) / 10, mp.mpf(-7) / 20, mp.mpf(-1) / 5
    r = {(0, 1): a, (0, 2): a, (1, 3): b, (2, 3): b, (1, 2): 2 * rho}
    fill(r)
    v = double(r, r)
    G = mp.gamma
    g = lambda x: G(x) / G(1 - x)                                       # noqa: E731
    ds = 2 * mp.pi**2 * g(1 - rho) ** 2 * g(rho) * g(2 * rho)
    for k in range(2):
        ds *= g(1 + a + k * rho) * g(1 + b + k * rho) * g(-1 - a - b - (1 + k) * rho)
    print("Selberg integral of the plane, two points: ratio", mp.nstr(v / ds, 15))


def test_moebius(n=6):
    """The integral with random exponents, l - r random integers, must not depend on which three points are fixed (up to the sign of the order)."""
    rng = np.random.default_rng(3)
    for _ in range(n):
        while True:
            r = {p: mp.mpf(rng.uniform(-.6, .4)) for p in [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]}
            fill(r)
            k = {p: int(rng.integers(-1, 2)) for p in [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]}
            k[1, 4], k[2, 4] = -k[0, 1] - k[1, 2] - k[1, 3], -k[0, 2] - k[1, 2] - k[2, 3]
            A, B, C = -k[0, 1] - k[0, 2], -k[1, 3] - k[2, 3], -k[1, 4] - k[2, 4]
            if (A + B - C) % 2 == 0 and any(k.values()):
                k[0, 3], k[0, 4], k[3, 4] = (A + B - C) // 2, (A + C - B) // 2, (B + C - A) // 2
                break
        l = {p: r[p] + k[p] for p in PAIRS}
        v = double(l, r)
        w = []
        for pm in ((1, 0, 2, 3, 4), (3, 1, 4, 0, 2), (2, 4, 0, 1, 3), (4, 3, 2, 1, 0), (1, 3, 4, 2, 0)):
            sg = 1
            for i, j in PAIRS:
                if pm[i] > pm[j] and k[pm[j], pm[i]] % 2:
                    sg = -sg
            f = lambda e, pm=pm: {(i, j): e[min(pm[i], pm[j]), max(pm[i], pm[j])] for i, j in PAIRS}   # noqa: E731
            w.append(sg * double(f(l), f(r)) / v)
        print("value", mp.nstr(v, 10), "ratios after exchanging the points", [mp.nstr(x, 12) for x in w])


def fill(r):
    """Complete the exponents of z4 with z1 and of z5 with all from rows = -2."""
    r[1, 4] = -2 - r[0, 1] - r[1, 2] - r[1, 3]
    r[2, 4] = -2 - r[0, 2] - r[1, 2] - r[2, 3]
    # unknown r03, r04, r34 from the three remaining rows
    A, B, C = -2 - r[0, 1] - r[0, 2], -2 - r[1, 3] - r[2, 3], -2 - r[1, 4] - r[2, 4]
    r[0, 3], r[0, 4], r[3, 4] = (A + B - C) / 2, (A + C - B) / 2, (B + C - A) / 2


def draw(s, rng, by, sec):
    """One random set of five matter fields with the sectors sec that closes P and H, or None."""
    if not hasattr(s, "code"):
        s.code = s.P @ np.random.default_rng(99).normal(size=s.P.shape[1])
        s.table = {k: (np.array(v)[np.argsort(s.code[v])], np.sort(s.code[v])) for k, v in by.items()}
    i, j, a = (int(rng.choice(by[k])) for k in sec[:3])
    if s.P[[i, j, a]].sum(0) @ s.P[[i, j, a]].sum(0) > 8 + 1e-6:
        return None
    x = np.array(by[sec[3]])
    idx, srt = s.table[sec[4]]
    need = -s.code[[i, j, a]].sum() - s.code[x]
    lo, hi = np.searchsorted(srt, need - 1e-7), np.searchsorted(srt, need + 1e-7)
    good = []
    for n in np.flatnonzero(hi > lo):
        for c in idx[lo[n]:hi[n]]:
            t = [i, j, a, int(x[n]), int(c)]
            d = s.H[t].sum(0) - 1
            if d.min() > -1e-6 and abs(d.sum() - 2) < 1e-6 and np.abs(d - d.round()).max() < 1e-5 and len(set(t)) == 5:
                good.append(tuple(t))
    return good[rng.integers(len(good))] if good else None


def load(name):
    if name == "lab":
        s = E8E8E6()
        s.triples = []
        return s
    import json

    from m30_values import DATA, Values
    d = json.loads((DATA / "sixth_susy.json").read_text())
    x = next(z for z in d["strings"] if z["label"] == name)
    return Values(tuple(x["V"]), x["Y"])


def by_sector(s):
    """Matter fields by sector (gauge field strengths have H integer and q = 0)."""
    by = defaultdict(list)
    for i in range(len(s.P)):
        by[int(s.k[i])].append(i)
    return by


def test_symmetry(name="S1", n=4, sec="01122"):
    """|lam5| must not depend on which fields are fermions, on the pictures, nor on the points that are fixed."""
    s = load(name)
    F = Five(s, 0).prepare()
    rng, by, done = np.random.default_rng(1), by_sector(s), 0
    for _ in range(20000):
        f = draw(s, rng, by, [int(x) for x in sec])
        if f is None or done >= int(n):
            continue
        v = [F.lam5(*(f[a] for a in pm)) for pm in itertools.islice(itertools.permutations(range(5)), 0, 120, 11)]
        z = [abs(x) for x, _ in v]
        if max(z) < 1e-5:
            continue
        done += 1
        print(f, "sectors", sec, "massless exchange", {p for _, p in v}, "N5", round(z[0] / np.pi**2, 8), f"largest relative difference in {len(z)} orders {(max(z) - min(z)) / max(z):.1e}")


def find(s, R, C, H, S):
    """Allowed by P and H: {4: [(q, u, h, x)], 5: [(q, u, h, x, y)]} with neutral fields x <= y of S."""
    w = np.random.default_rng(0).normal(size=s.P.shape[1])
    S = np.array(sorted(S))
    h = s.P[S] @ w
    a, b = np.triu_indices(len(S))
    two = h[a] + h[b]
    o1, o2 = np.argsort(h), np.argsort(two)
    h1, h2 = h[o1], two[o2]
    out = {4: [], 5: []}
    for t in itertools.product(R, C, H):
        v = -(s.P[list(t)].sum(0) @ w)
        c4 = [(int(S[x]),) for x in o1[np.searchsorted(h1, v - 1e-7):np.searchsorted(h1, v + 1e-7)]]
        c5 = [(int(S[a[x]]), int(S[b[x]])) for x in o2[np.searchsorted(h2, v - 1e-7):np.searchsorted(h2, v + 1e-7)]]
        for x in c4 + c5:
            f = [*map(int, t), *x]
            d = s.H[f].sum(0) - 1
            if d.min() > -1e-6 and abs(d.sum() - len(x)) < 1e-6 and np.abs(d - d.round()).max() < 1e-5 and np.abs(s.P[f].sum(0)).max() < 1e-6:
                out[len(f)].append(tuple(f))
    return out


def classes(s, val):
    """Join the copies (same P, H, k; different q): {class: tensor over the copies}.  Its largest value on unit vectors does not depend on the frame."""
    cl = defaultdict(list)
    for i in range(len(s.P)):
        cl[key(s.P[i]) + key(s.H[i]) + (int(s.k[i]),)].append(i)
    of = {i: (n, v.index(i), len(v)) for n, v in enumerate(cl.values()) for i in v}
    out = {}
    for f, v in val.items():
        c = tuple(of[i][0] for i in f)
        T = out.setdefault(c, np.zeros([of[i][2] for i in f], complex))
        T[tuple(of[i][1] for i in f)] = v
        if len(f) == 5 and c[3] == c[4]:
            T[tuple(of[i][1] for i in (*f[:3], f[4], f[3]))] = v
    return out


def spectral(T, tries=6):
    """Largest |T(v1, v2, ...)| over unit vectors, by alternating maximisation."""
    rng, best = np.random.default_rng(0), 0
    for _ in range(tries):
        v = [rng.normal(size=n) + 1j * rng.normal(size=n) for n in T.shape]
        v = [x / np.linalg.norm(x) for x in v]
        old = 0
        for _ in range(300):
            for a in range(len(v)):
                M = np.moveaxis(T, a, 0)
                for b in range(len(v) - 1, -1, -1):
                    if b != a:
                        M = M @ v[b]
                z = np.linalg.norm(M)
                if z < 1e-14:
                    break
                v[a] = M.conj() / z
            if abs(z - old) < 1e-12:
                break
            old = z
        best = max(best, z)
    return float(best)


def neutrals(s):
    return [i for i in range(len(s.P)) if not s.col[i] and s.yy[i] == 0 and s.t3[i] == 0]


def values(F, sets):
    """{fields: N} with N = lam4/pi or lam5/pi^2, and the list with a massless exchange."""
    out, pole = {4: {}, 5: {}}, {4: [], 5: []}
    for n in (4, 5):
        for t in sets[n]:
            v, p = (F.lam4 if n == 4 else F.lam5)(*t)
            if p:
                pole[n].append(t)
            elif abs(v) > 1e-5:
                out[n][t] = v / np.pi ** (n - 3)
    return out, pole


def ladder(name="S2", kinds="ude", seed=0):
    """All couplings quark-quark-Higgs with one and two neutral values: exact numbers."""
    s = load(name)
    F = Five(s, int(seed)).prepare()
    S = neutrals(s)
    res = {}
    for w in kinds:
        r, c, h, t = s.yukawa(w)
        sets = find(s, r, c, h, S)
        val, pole = values(F, sets)
        res[w] = val
        print(f"== {name} {w}: three fields {int(np.abs(t).sum())}")
        for n in (4, 5):
            T = classes(s, val[n])
            sp = [spectral(x) for x in T.values()]
            print(f"  {n} fields: by charges {len(sets[n])}, massless exchange {len(pole[n])}, not zero {len(val[n])}, classes {len(T)}")
            if n == 5:
                print("     classes with the same field twice:", dict(Counter((c[3] == c[4], round(z, 4)) for c, z in zip(T, sp, strict=True))))
            print("     largest per class on unit vectors:", dict(sorted(Counter(np.round(sp, 4).tolist()).items())))
            print("     rows:", {i: sorted({round(abs(v), 3) for f, v in val[n].items() if f[0] == i}) for i in r})
            print("     sectors", dict(Counter(tuple(int(s.k[i]) for i in f[:3]) + tuple(sorted(int(s.k[i]) for i in f[3:])) for f in val[n])), "poles in", dict(Counter(tuple(int(s.k[i]) for i in f) for f in pole[n])))
    return s, F, res


def sample(name="lab", n=30, *secs):
    """Random left classes of five different fields (P, H fixed), every copy: size on unit vectors, by sectors and plane."""
    s = load(name)
    F = Five(s, 0).prepare()
    cl, by = defaultdict(list), by_sector(s)
    for i in range(len(s.P)):
        cl[key(s.P[i]) + key(s.H[i]) + (int(s.k[i]),)].append(i)
    of = {i: v for v in cl.values() for i in v}
    print(name, "fields", len(s.P), "copies per class", dict(Counter((int(s.k[v[0]]), len(v)) for v in cl.values())))
    for sec in secs or [x for x in map("".join, itertools.combinations_with_replacement("0123", 5)) if sum(map(int, x)) % 6 == 0]:
        rng, seen, res = np.random.default_rng(0), set(), Counter()
        for _ in range(6000):
            f = draw(s, rng, by, [int(x) for x in sec])
            if f is None:
                continue
            c = tuple(sorted(of[x][0] for x in f))
            if c in seen:
                continue
            seen.add(c)
            val, pole, cut = {}, 0, 0
            for g in itertools.product(*(of[x] for x in f)):
                T = F.terms5(g)
                cut += len(T) > 0
                v, p = F.lam5(*g) if T else (0, False)
                pole += p
                if abs(v) > 1e-5 and not p:
                    val[g] = v / np.pi**2
            size = tuple(round(spectral(x), 4) for x in classes(s, val).values())
            res[tuple(np.round(s.H[list(f)].sum(0) - 1).astype(int).tolist()), pole > 0, size or ("adds up to zero" if cut else "no picture closes q")] += 1
            if len(seen) >= int(n):
                break
        print("sectors", sec, "sets", len(seen), {(z[0], "MASSLESS EXCHANGE" if z[1] else "finite", z[2]): m for z, m in sorted(res.items())}, flush=True)


def full(name="lab", sec="01122", most=60, seed=0):
    """Every set of five left classes (P, H, k) with these sectors, then the numbers of a random part of them."""
    s = load(name)
    F = Five(s, 0).prepare()
    cl = defaultdict(list)
    for i in range(len(s.P)):
        cl[key(s.P[i]) + key(s.H[i]) + (int(s.k[i]),)].append(i)
    of = {i: v for v in cl.values() for i in v}
    rep = defaultdict(list)
    for v in cl.values():
        rep[int(s.k[v[0]])].append(v[0])
    A, B, C, D, E = (np.array(rep[int(x)]) for x in sec)
    w = np.random.default_rng(99).normal(size=s.P.shape[1])
    # momentum H in units 1/6 in the same hash is not possible (three targets): test it afterwards
    h = s.P @ w
    de = np.array([(a, b) for a in D for b in E if D is not E or a <= b])
    hde = h[de].sum(1)
    o = np.argsort(hde)
    de, hde = de[o], hde[o]
    found = set()
    for a in A:
        for b in B:
            v = -(h[a] + h[b] + h[C])
            lo, hi = np.searchsorted(hde, v - 1e-7), np.searchsorted(hde, v + 1e-7)
            for n in np.flatnonzero(hi > lo):
                t = np.c_[np.tile([a, b, C[n]], (hi[n] - lo[n], 1)), de[lo[n]:hi[n]]]
                d = s.H[t].sum(1) - 1
                ok = (d.min(1) > -1e-6) & (np.abs(d.sum(1) - 2) < 1e-6) & (np.abs(d - d.round()).max(1) < 1e-5)
                found |= {tuple(sorted(x)) for x in t[ok].tolist()}
    found = sorted(found)
    print(name, sec, "sets of classes by charges", len(found), Counter(tuple(np.round(s.H[list(f)].sum(0) - 1).astype(int).tolist()) for f in found))
    rng = np.random.default_rng(int(seed))
    res, shown = Counter(), {}
    for n in rng.permutation(len(found))[:int(most)]:
        val, pole = {}, 0
        for g in itertools.product(*(of[x] for x in found[n])):
            v, p = F.lam5(*g)
            pole += p
            if abs(v) > 1e-5 and not p:
                val[g] = v / np.pi**2
        T = classes(s, val)
        k = tuple(np.round(s.H[list(found[n])].sum(0) - 1).astype(int).tolist()), "MASSLESS EXCHANGE" if pole else "finite", "two equal" if len(set(found[n])) < 5 else "", tuple(round(spectral(x), 4) for x in T.values())
        res[k] += 1
        shown.setdefault(k, next(iter(val), found[n]))
    for k, m in sorted(res.items()):
        print("   ", *k, ":", m, "e.g.", shown[k])


G0 = float(np.sqrt(4 * np.pi / 25))                                     # g with alpha = 1/25


def dflat(s, S, cost=None):
    """Solution of sum X P = -(sum of all P)/12, X >= 0 (known one-loop rule); X = (4 pi)^2 |S|^2/(g M_P)^2."""
    from scipy.optimize import linprog
    A = s.P.sum(0)
    r = linprog(np.ones(len(S)) if cost is None else cost, A_eq=s.P[S].T, b_eq=-A / 12, bounds=(0, None), method="highs-ds")
    return r.x if r.status == 0 else None


def least(s, R, C, H, on, top):
    """Smallest number of values (repetitions allowed) for each entry R x C, any Higgs: P and H rules only."""
    w = np.random.default_rng(0).normal(size=s.P.shape[1])
    T = np.full((len(R), len(C)), 99)
    need = [(a, b, -(s.P[i] + s.P[j] + s.P[h]) @ w, s.H[[i, j, h]].sum(0) - 1, s.P[i] + s.P[j] + s.P[h]) for a, i in enumerate(R) for b, j in enumerate(C) for h in H]
    vec, H0, P0 = np.array([z[2] for z in need]), np.array([z[3] for z in need]), np.array([z[4] for z in need])
    o = np.argsort(vec)
    srt = vec[o]
    for n in range(top + 1):
        sets = np.array(list(itertools.combinations_with_replacement(on, n)), int).reshape(-1 if n else 1, n)
        x = s.P[sets].sum(1) @ w if n else np.zeros(1)
        lo, hi = np.searchsorted(srt, x - 1e-6), np.searchsorted(srt, x + 1e-6)
        for k in np.flatnonzero(hi > lo):
            for z in o[lo[k]:hi[k]]:
                a, b = need[z][:2]
                if T[a, b] <= n:
                    continue
                d = H0[z] + s.H[sets[k]].sum(0)
                if d.min() > -1e-6 and np.abs(d - d.round()).max() < 1e-5 and np.abs(P0[z] + s.P[sets[k]].sum(0)).max() < 1e-6:
                    T[a, b] = n
    return T


def size(name="S2", top=5):
    """Size of the values fixed by the anomalous U(1), and what the smallest solution switches on."""
    s = load(name)
    F = Five(s, 0).prepare()
    S = neutrals(s)
    A = s.P.sum(0)
    c = s.P[S] @ A
    print(name, "|sum P|^2", round(A @ A, 4), "; projections p.(sum P) of the neutral fields", dict(sorted(Counter(np.round(c, 3).tolist()).items())))
    one = -(A @ A) / 12 / c[c < -1e-6]
    print("  one field alone along the anomalous direction (not D = 0 in the others): S/M_P from", round(G0 * one.min()**.5 / 4 / np.pi, 4), "to", round(G0 * one.max()**.5 / 4 / np.pi, 4))
    x = dflat(s, S)
    if x is None:
        print("  no solution")
        return
    on = [S[i] for i in np.flatnonzero(x > 1e-9)]
    val = dict(zip(on, (G0 * x[x > 1e-9]**.5 / 4 / np.pi).tolist(), strict=True))
    print("  smallest sum of X", round(x.sum(), 4), "fields on: S/M_P", {k: round(v, 4) for k, v in val.items()}, "sectors", s.k[on].tolist())
    rng = np.random.default_rng(0)
    big, every, tot = [], [], []
    for _ in range(300):
        y = dflat(s, S, rng.exponential(size=len(S)))
        y = G0 * y[y > 1e-9]**.5 / 4 / np.pi
        big.append(y.max())
        tot.append((y @ y)**.5)
        every += y.tolist()
    print("  300 corner solutions: each value S/M_P, percent 5 50 95", np.round(np.percentile(every, [5, 50, 95]), 4), "largest of each solution", np.round(np.percentile(big, [0, 50, 100]), 4), "root of the sum", np.round(np.percentile(tot, [0, 50, 100]), 4))
    for w in "ude":
        r, q, h, t = s.yukawa(w)
        T = least(s, r, q, h, on, int(top))
        print("  ", w, "least number of values, charges only (99: none up to", top, "), rows", r, "\n", T)
        sets = find(s, r, q, h, on)
        v, pole = values(F, sets)
        for n in (4, 5):
            print("     ", n, "fields with these values: by charges", len(sets[n]), "not zero", {f: round(abs(z), 3) for f, z in v[n].items()}, "exchange", pole[n])


def quiet(name="S2", top=7):
    """D = 0 with every value switched off that gives a light up quark a mass at step two: does a smallest solution exist, and at which step do the masses come?"""
    s = load(name)
    F = Five(s, 0).prepare()
    S = neutrals(s)
    A = s.P.sum(0)
    for nm, f in (("colour", s.colour), ("weak", s.weak)):               # normalisation of the anomaly: sum T_a P = (sum P)/24
        t = (s.P @ f[0] / 2) ** 2 @ s.P
        print(name, "index of", nm, "times 24 over the sum of P: ratio", round(float(t @ A / (A @ A) * 24), 6), "error", f"{np.abs(24 * t - A).max():.1e}")
    r, q, h, t = s.yukawa("u")
    top1 = {r[a] for a in np.nonzero(t)[0]}
    low = [i for i in r if i not in top1]
    v, _ = values(F, {4: find(s, low, q, h, S)[4], 5: []})
    bad = {f[3] for f in v[4]}
    keep = [i for i in S if i not in bad]
    x = dflat(s, keep)
    print("  heavy rows", sorted(top1), "light rows", low, "; neutral fields that give them a mass with one value:", len(bad), "of", len(S), "; D = 0 without them:", "no solution" if x is None else round(x.sum(), 4))
    if x is None:
        return
    on = [keep[i] for i in np.flatnonzero(x > 1e-9)]
    y = G0 * x[x > 1e-9]**.5 / 4 / np.pi
    print("  fields on: S/M_P", dict(zip(on, np.round(y, 4).tolist(), strict=True)))
    T = least(s, r, q, h, on, int(top))
    print("  least number of values for rows", r, "\n", T)


def far(name="S2"):
    """Light up quarks with three and four values taken from the neutral fields that give them nothing at step two: charges only."""
    s = load(name)
    F = Five(s, 0).prepare()
    S = neutrals(s)
    r, q, h, t = s.yukawa("u")
    low = [i for i in r if i not in {r[a] for a in np.nonzero(t)[0]}]
    v, _ = values(F, {4: find(s, low, q, h, S)[4], 5: []})
    K = np.array([i for i in S if i not in {f[3] for f in v[4]}])
    w = np.random.default_rng(0).normal(size=s.P.shape[1])
    a, b = np.triu_indices(len(K))
    two, H2 = (s.P[K[a]] + s.P[K[b]]) @ w, s.H[K[a]] + s.H[K[b]]
    o = np.argsort(two)
    srt = two[o]
    for n in (3, 4):
        x, Hx, ids = (s.P[K] @ w, s.H[K], K[:, None]) if n == 3 else (two, H2, np.c_[K[a], K[b]])
        cnt, one = Counter(), {}
        for f in itertools.product(low, q, h):
            need = -(s.P[list(f)].sum(0) @ w) - x
            lo, hi = np.searchsorted(srt, need - 1e-7), np.searchsorted(srt, need + 1e-7)
            m = np.repeat(np.arange(len(x)), hi - lo)
            if not len(m):
                continue
            k = o[np.concatenate([np.arange(c, d) for c, d in zip(lo, hi, strict=True) if d > c])]
            d = s.H[list(f)].sum(0) - 1 + Hx[m] + H2[k]
            ok = (d.min(1) > -1e-6) & (np.abs(d - d.round()).max(1) < 1e-5)
            sets = np.unique(np.sort(np.c_[ids[m[ok]], K[a[k[ok]]], K[b[k[ok]]]], 1), axis=0)
            if len(sets):
                cnt[f[0]] += len(sets)
                one.setdefault(f[0], (*f, *map(int, sets[0])))
        print(name, "light up quarks with", n, "values, terms allowed by charges:", dict(cnt), "e.g.", one)


def nature():
    """Steps that the measured numbers ask for, with y_n = g N_n (S/M_P)^(n-1) and N_n = 1, 3.161, 12.590 (then the same alternation)."""
    a, b = 3 * float(mp.gamma(mp.mpf(1) / 3)) ** 6 / (8 * 2**.5 * np.pi**3), 0
    b = a * 2 ** (1 / 3)
    print("N4", a, b, "N5", a * b, "N5/N4^2", b / a, "g", G0, "g/(4 pi)", G0 / 4 / np.pi)
    for S in (G0 / 4 / np.pi / 3**.5, G0 / 4 / np.pi):
        print(f"S/M_P {S:.4f}: step 2/step 1 = {a * S:.3f} or {b * S:.3f}; step 3/step 2 = {b * S:.3f} or {a * S:.3f}; mean ratio per step {(a * b)**.5 * S:.3f}; y of steps 1 to 5", [f"{G0 * (a * b) ** (n / 2) * S**n:.1e}" for n in range(5)])
        for nm, y in (("top", .54), ("charm", 1.36e-3), ("up", 2.8e-6), ("mixing 0.225 (ratio)", .225 * G0)):
            print("    ", nm, "values needed", round(float(np.log(y / G0) / np.log((a * b) ** .5 * S)), 1))


def split(name="S2", top=6):
    """For every single value S that gives the light up quarks a mass at step two: singular values of the matrix (light Q) x (all u), Higgs by Higgs; and is it on in some D = 0 solution without the others?"""
    s = load(name)
    S = neutrals(s)
    r, q, h, t = s.yukawa("u")
    low = [i for i in r if i not in {r[a] for a in np.nonzero(t)[0]}]
    sets = {4: find(s, low, q, h, S)[4], 5: []}
    v = [values(Five(s, k).prepare(), sets)[0][4] for k in (0, 1)]
    bad = sorted({f[3] for f in v[0]})
    for x in bad:
        out = {}
        for y in sorted({f[2] for f in v[0] if f[3] == x}):
            M = [np.zeros((len(low), len(q)), complex) for _ in v]
            for m, val in zip(M, v, strict=True):
                for f, z in val.items():
                    if f[2] == y and f[3] == x:
                        m[low.index(f[0]), q.index(f[1])] = z
            out[y] = [np.round(np.linalg.svd(m, compute_uv=False), 3).tolist() for m in M]
        keep = [i for i in S if i not in bad or i == x]
        sol = with_value(s, keep, x)
        print(f"  value {x} sector {int(s.k[x])}: Higgs -> singular values (two frames)", out, "; D = 0 with it on (X >= 0.1) and the other", len(bad) - 1, "off:", "impossible" if sol is None else "yes")
        one = all(z[0][0] > 1 and z[0][1] < 1e-6 for z in out.values())
        if sol is None or not one:
            continue
        on = [keep[i] for i in np.flatnonzero(sol > 1e-9)]
        T = least(s, r, q, h, on, int(top))
        print("       smallest solution S/M_P", {i: round(G0 * z**.5 / 4 / np.pi, 4) for i, z in zip(on, sol[sol > 1e-9].tolist(), strict=True)}, "least number of values for rows", r, T.tolist())


def with_value(s, keep, x, low=.1):
    from scipy.optimize import linprog
    b = [(low if i == x else 0, None) for i in keep]
    r = linprog(np.ones(len(keep)), A_eq=s.P[keep].T, b_eq=-s.P.sum(0) / 12, bounds=b, method="highs-ds")
    return r.x if r.status == 0 else None


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
