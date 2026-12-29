# ruff: noqa: E501, E741, B023
r"""CORE-48: M53 (class 49 of core_hyper.py) by a second route, and its mass terms  (report core-m53.md, R11640 to R11659)

Second route: whole numbers only (E8 x E8 in units of 1/12, right side in units of 1/6), two separate operations (the sign zeta, the turn theta of thirds with its lines).
The phases that the vacuum of a turned class can carry are NOT taken from the usual formula: they are left free and fixed by the cancellation of anomalies.

Selection rules for  fermion fermion scalar^n  (n = 1, 2, 3), scalars or their antiparticles:
  gauge charge P adds to 0;  power k of the operation adds to 0 mod 6;  fixed points: sum of +-f_i = 0 mod 3 in each plane;
  right side: sum r_i + s_i = 0 in each plane, s_i = net change made by the n - 1 picture-changing operators, |s_1| + |s_2| + |s_3| <= n - 1 and of the same parity;
  turn of each plane by itself: sum (r_i + N_i) = 0 mod 3, N_i = left oscillators.
Commands: check | half | photon | forces | masses | quarks | small | torus | all  (forces needs the files that core_m50.py and core_hyper.py leave in /tmp)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_m53.py all
"""
import itertools
import math
import sys
from collections import Counter, defaultdict

import numpy as np

V6 = np.array([-1, 1, 1, 1, 1, 1, 3, 9] * 2)                                    # 12 V
A1 = np.array([0] * 8 + [-6, -6, -2, -2, 2, 2, -2, -2])                         # 12 A
A2 = np.array([-4, 4, 0, 0, 0, -4, 4, 0, 0, 0, 4, 0, 4, 0, 0, 0])
W12, U12 = 3 * V6, 4 * V6                                                       # sign, thirds
TH = np.array([0, 2, 2, -4])                                                    # 6 x the turn of thirds
Y6 = -np.array([0, 0, 1, 1, 1, 0, 0, 3, -3, 3, 0, 0, 0, 0, 0, 0])               # 6Y

E = 12 * np.eye(16, dtype=int)
FRAME = np.array([E[4] - E[3], E[3] - E[2], E[0] + E[1], E[8] + E[9]])         # colour (two roots), weak, hidden; with this sign of Y the left-handed Q is (0, 1 | 1)_{1/6}


def e8_near(c, top):
    """vectors of E8 + c/12 with norm <= top (norm in units 1/144)"""
    out = []
    for h in (0, 6):
        def rec(i, v, n, par):
            if i == 8:
                if par % 2 == 0:
                    out.append(v)
                return
            a = int(c[i]) + h
            m = -((a + 17) // 12)
            while a + 12 * m <= 17:
                x = a + 12 * m
                if n + x * x <= top:
                    rec(i + 1, (*v, x), n + x * x, par + m)
                m += 1
        rec(0, (), 0, 0)
    return np.array(out, int).reshape(-1, 8)


CACHE = {}


def left(c, norm):
    """vectors of E8 x E8 + c / 12 with this norm x 144"""
    key = tuple(c % 144), norm
    if key not in CACHE:
        a, b = e8_near(c[:8], norm), e8_near(c[8:], norm)
        na, nb = (a * a).sum(1), (b * b).sum(1)
        i, j = np.nonzero(na[:, None] + nb == norm)
        CACHE[key] = np.c_[a[i], b[j]]
    return CACHE[key]


def right(k):
    """massless right states of sector k (k mod 3 = power of the thirds, k mod 2 = power of the sign), 6 r"""
    out = []
    t = {0: 0, 1: 1, 2: 2}[k % 3]                                               # power of theta = U: U^t, turn t (2, 2, -4) / 6 x 2 ...
    sh = np.array([6 * (k % 2), 0, 0, 0]) + t * np.array([0, 2, 2, -4])
    goal = 36 if t == 0 else 12                                                 # r^2 = 1 or 1/3
    for bos in (True, False):
        c = np.array([6, 0, 0, 0]) if bos else np.full(4, 3)
        for x in itertools.product(range(-3, 4), repeat=4):
            if sum(x) % 2 == 0:
                r = 6 * np.array(x) + c + sh
                if r @ r == goal:
                    out.append((bos, r))
    return out


def raw():
    """massless states before the two projections that the matching of levels does not make: list of dicts with the phase that is left to test"""
    st = []
    for k in range(6):
        t, z = k % 3, k % 2
        for f in (list(itertools.product(range(3), repeat=2)) if t else [(0, 0)]):
            loc = U12 + f[0] * A1 + f[1] * A2                                   # theta at this fixed point; k = t mod 3 and z mod 2
            c = t * loc + z * W12
            for bos, r in right(k):
                if not t:
                    P = left(c, 288)
                    for p in P:
                        if z or (p @ W12 / 144 - r[0] / 6) % 1 in (0., 1.):       # sector 0 has no vacuum phase
                            st.append((k, f, bos, r, p, (0, 0, 0)))
                else:
                    # E_L = P^2/2 - 2/3 + oscillators; plane i turned by +-1/3: one oscillator of 1/3 (kind +), or of 2/3 (kind -)
                    sg = -1 if t == 1 else 1                                  # N counts like r: checked in `String`
                    one = [tuple(sg * int(i == j) for j in range(3)) for i in range(3)]
                    two = [tuple(np.add(a, b)) for a, b in itertools.combinations_with_replacement(one, 2)] + [tuple(-x for x in a) for a in one]
                    for N, L in ((0, [(0, 0, 0)]), (1, one), (2, two)):
                        P = left(c, 288 - 96 - 96 * N)
                        for p in P:
                            for o in L:
                                st.append((k, f, bos, r, p, o))
    return st


# in this code an oscillator of energy 1/3 in class theta^t has the charge that N counts like r (see `sign_of_N`)
def phases(s):
    """eigenvalue (in twelfths of a turn or thirds) still to be projected: untwisted -> theta and both lines; t != 0 -> the sign zeta"""
    k, f, bos, r, p, o = s
    if k % 3 == 0:
        a = p @ U12 * 1 / 144 - r @ np.array([0, 2, 2, -4]) / 36
        return a % 1, (p @ A1 / 144) % 1, (p @ A2 / 144) % 1
    return ((p @ W12) / 144 - r[0] / 6) % 1,


def anomaly(F):
    """largest failure of sum (P.t)^3 = c (T.t) t^2 over random t"""
    P = np.array([p for *_, p in F]) / 12
    n = np.array([m for m, _ in F], float)
    T = n @ P
    tt = np.random.default_rng(1).normal(size=(8, 16))
    c, l = np.array([n @ (P @ t)**3 for t in tt]), np.array([(T @ t) * (t @ t) for t in tt])
    k = c @ l / (l @ l) if l @ l > 1e-9 else 0.
    return float(np.abs(c - k * l).max()), k


def spectrum(verbose=False):
    st = raw()
    U, T = defaultdict(list), defaultdict(list)
    for s in st:
        ph = phases(s)
        if s[0] % 3 == 0:
            U[s[0], round(ph[0] * 12) % 12, round(ph[1] * 12) % 12, round(ph[2] * 12) % 12].append(s)
        else:
            T[s[0], s[1], round(ph[0] * 12) % 12].append(s)
    if verbose:
        print("phases found, sectors 0 and 3 (twelfths; theta, line 1, line 2):", {k: sorted({q[1:] for q in U if q[0] == k})[:12] for k in (0, 3)})
        print("phases found, turned sectors (zeta):", sorted({(q[0], q[2]) for q in T}))
    return U, T


def fix(verbose=True):
    """choose the free vacuum phases by the anomalies: theta and the lines in sector 3 (3 x 3 x 3), the sign in the sectors 2 and 4 at the nine kinds of fixed point (2^9), and in 1 and 5 (which must all pass by level matching)"""
    U, T = spectrum()
    tt = np.random.default_rng(1).normal(size=(6, 16))

    def vec(L, m):
        P = np.array([s[4] for s in L if not s[2] and s[3][0] > 0]).reshape(-1, 16) / 12
        return m * np.r_[((P @ tt.T)**3).sum(0), P.sum(0)]
    base = vec(U.get((0, 0, 0, 0), []), 1)
    k3 = {q[1:]: vec(L, 1) for q, L in U.items() if q[0] == 3}
    tw = {}
    for k in (1, 2, 4, 5):
        for f in itertools.product(range(3), repeat=2):
            tw[k, f] = {q[2]: vec(L, 3) for q, L in T.items() if q[:2] == (k, f)}
    n2 = (tt * tt).sum(1)
    odd = {(k, f): list(d) for (k, f), d in tw.items() if k in (1, 5)}
    fixed = sum(v for (k, f), d in tw.items() if k in (1, 5) for v in d.values()) + base
    good = []
    fs = list(itertools.product(range(3), repeat=2))
    # sectors 2 and 4 are each other's antiparticles: one sign for both at each fixed point
    ch = {f: {e: tw[2, f].get(e, 0 * base) + tw[4, f].get(e, 0 * base) for e in sorted(set(tw[2, f]) | set(tw[4, f]))} for f in fs}
    for a, b in k3.items():
        for es in itertools.product(*(list(ch[f]) for f in fs)):
            x = fixed + b + sum(ch[f][e] for f, e in zip(fs, es, strict=True))
            c, l = x[:6], (tt @ x[6:]) * n2
            k = c @ l / (l @ l) if l @ l > 1e-9 else 0.
            if np.abs(c - k * l).max() < 1e-6:
                good.append((a, es))
    if verbose:
        print("sectors 1 and 5, phases of zeta (one per fixed point: level matching already fixes them):", sorted({(k, *d) for (k, f), d in odd.items()}))
        print("vacuum phases tried:", len(k3), "x", math.prod(len(ch[f]) for f in fs), "; free of anomalies:", good)
    return U, T, good


def states():
    """[(k, f1, f2, boson, 6r, 12P, N)], every state times three (third plane) when k mod 3 is not 0"""
    U, T, good = fix(False)
    assert len(good) == 1
    a, es = good[0]
    e = dict(zip(itertools.product(range(3), repeat=2), es, strict=True))
    out = U[0, 0, 0, 0] + U[(3, *a)]
    for (k, f, x), L in T.items():
        if k in (1, 5) or x == e[f]:
            out += L
    return out


class String:
    def __init__(self):
        st = states()
        self.vec = np.array([s[4] for s in st if s[2] and abs(s[3][0]) == 6 and s[3][0] > 0])
        self.fer = [s for s in st if not s[2] and s[3][0] > 0]
        self.sca = [s for s in st if s[2] and s[3][0] == 0]
        for k, f, _b, r, p, N in st:                                             # total turn of a turned state under its own theta is 1: this fixes the sign of N
            if k % 3:
                loc = U12 + f[0] * A1 + f[1] * A2
                ph = p @ loc / 144 - r @ TH / 36 - np.array(N) @ TH[1:] / 6 - (k % 3) * (loc @ loc / 144 - TH @ TH / 36) / 2 - (k % 2) * (loc @ W12) / 144 / 2
                z = (4 * ph) % 1                                                 # up to a fourth root of 1 of the vacuum; thirds are what N changes
                assert min(z, 1 - z) < 1e-9, (k, ph)
        assert {tuple(x) for x in self.vec} == {tuple(e * x) for x in (*FRAME, FRAME[0] + FRAME[1]) for e in (1, -1)}

    def lab(self, p):
        return *(int(x) // 144 for x in FRAME @ p), int(p @ Y6) // 12


def mult(s):
    return 3 if s[0] % 3 else 1


def is_half(l):
    """fractional charge that no colour can hide"""
    return round(6 * ((l[4] / 6 + (2 * l[0] + l[1]) / 3 + l[2] / 2) % 1)) % 6 != 0


def check():
    print("== check: second route")
    print("k V, lines: 6V in the lattice, A.A =", A1 @ A1 / 144, A2 @ A2 / 144, "A1.A2 =", A1 @ A2 / 144)
    low = {}
    for n1, n2 in itertools.product(range(3), repeat=2):
        for t, z in ((1, 0), (2, 0), (1, 1), (2, 1)):
            c = t * (U12 + n1 * A1 + n2 * A2) + z * W12
            m = min((a * a).sum(1).min() for a in (e8_near(c[:8], 288),)) + min((a * a).sum(1).min() for a in (e8_near(c[8:], 288),))
            low[n1, n2, t, z] = round(m / 288 - 2 / 3, 4)
    print("lowest left energy of the 36 turned classes:", sorted(Counter(low.values()).items()))
    fix()
    s = String()
    nf, ns = sum(map(mult, s.fer)), sum(map(mult, s.sca))
    print("force bosons", len(s.vec) + 16, "; Weyl fermions", nf, "; charged complex scalars", ns // 2, "+ 9 of the torus; N_b - N_f =", 2 * (len(s.vec) + 16) + 4 + ns + 18 - 2 * nf)
    print("anomaly:", anomaly([(mult(x), x[4]) for x in s.fer]), " sum of Y:", sum(mult(x) * int(x[4] @ Y6) for x in s.fer))
    print("k_Y = 2 Y.Y =", 2 * (Y6 @ Y6) / 36, "; Y orthogonal to all roots:", not (s.vec @ Y6).any())
    for nm, L in (("fermions", s.fer), ("scalars", s.sca)):
        c = Counter()
        for x in L:
            l = s.lab(x[4])
            if min(l[:4]) >= 0:
                c[l] += mult(x)
        print(nm, "(colour, weak, hidden, 6Y): copies", {f"({a}{b}|{w}|{h})_{y}": n for (a, b, w, h, y), n in sorted(c.items())})
    print("half-charged fermions:", sum(mult(x) for x in s.fer if is_half(s.lab(x[4]))), "by sector", sorted(Counter(x[0] for x in s.fer for _ in range(mult(x)) if is_half(s.lab(x[4]))).items()))
    import core_m50 as M
    v, f, c = M.split(M.spectrum([A1.reshape(2, 8) / 12, A2.reshape(2, 8) / 12]))
    one = Counter()
    for k, _r, p, m in f:
        one[k, tuple(np.round(12 * p).astype(int))] += m
    two = Counter()
    for x in s.fer:
        two[x[0], tuple(map(int, x[4]))] += mult(x)
    print("first program: fermions", sum(one.values()), "; found by both, same sector and same 16 charges:", sum(min(one[k], two[k]) for k in one), "; scalars", sum(m for *_, m in c))


RNG = np.random.default_rng(11)
HP, HR = RNG.integers(2**24, 2**26, 16), RNG.integers(2**24, 2**26, 3)            # linear labels of (P, r): sums of labels = labels of sums
MOD = np.array([6, 3, 3, 3])
SIGN = {0: 0, 1: 1, 2: -1}


def copies(L):
    """states with the third plane written out: (k, (f1, f2, f3), 6 r, 12 P).  No left oscillator survives in M53 (nothing turned starts below zero), so N = 0 everywhere"""
    assert not any(any(x[5]) for x in L)
    return [(k, (*f, g), r, p) for k, f, _, r, p, _ in L for g in (range(3) if k % 3 else (0,))]


def bar(x):
    """the antiparticle"""
    return x[0] * 5 % 6, x[1], -x[2], -x[3]


def pack(h, m):
    m = m % MOD
    return h * 162 + ((m[:, 0] * 3 + m[:, 1]) * 3 + m[:, 2]) * 3 + m[:, 3]


def labels(L):
    """h = linear label of (12 P, 6 r), m = [k mod 6, signed fixed points mod 3]"""
    return np.array([p @ HP + r[1:] @ HR for k, f, r, p in L]), np.array([[k, *(np.array(f) * SIGN[k % 3])] for k, f, r, p in L]) % MOD


class Sums:
    """labels of all sums of n switched-on scalars; up to three stored, more by meeting in the middle"""
    def __init__(self, L):
        h, m = labels(L)
        _, i = np.unique(pack(h, m), return_index=True)
        self.S = {0: (np.zeros(1, int), np.zeros((1, 4), int)), 1: (h[i], m[i])}
        for n in (2, 3):
            h = (self.S[n - 1][0][:, None] + self.S[1][0]).ravel()
            m = (self.S[n - 1][1][:, None] + self.S[1][1]).reshape(-1, 4) % MOD
            _, i = np.unique(pack(h, m), return_index=True)
            self.S[n] = h[i], m[i]
        self.key = {n: np.sort(pack(*x)) for n, x in self.S.items()}

    def has(self, h, m, n):
        """is the label (h, m) a sum of n scalars?  arrays"""
        a = min(n, 3)
        out = np.zeros(len(h), bool)
        if n - a > 3:
            raise ValueError
        for hh, mm in zip(*self.S[n - a], strict=True):
            x = pack(h - hh, m - mm)
            j = np.searchsorted(self.key[a], x).clip(max=len(self.key[a]) - 1)
            out |= self.key[a][j] == x
        return out


def shifts(n):
    """changes of the right charge that n picture-changing operators can make: multiples of 3 in each plane"""
    out = []
    for s in itertools.product(range(-(n // 3), n // 3 + 1), repeat=3):
        t = 3 * sum(map(abs, s))
        if t <= n and (n - t) % 2 == 0:
            out.append(3 * np.array(s))
    return out


def order(F, S, top=6):
    """F: list of fermion tuples of the same length q (2 or 4).  Smallest number n of scalars with an allowed term, -1 if none up to `top`"""
    q = len(F[0])
    flat = [x for t in F for x in t]
    h, m = labels(flat)
    h, m = -h.reshape(-1, q).sum(1), -m.reshape(-1, q, 4).sum(1)
    out = np.full(len(F), -1)
    for n in range(top + 1):
        if q == 2 and not n:
            continue
        for sh in shifts(n - 1 if q == 2 else n):                               # q = 3: two fermions and one named scalar; q = 4: four fermions
            i = np.flatnonzero(out < 0)
            if len(i):
                out[i[S.has(h[i] - 6 * int(sh @ HR), m[i], n)]] = n              # sum r + s = 0
    return out


def matrix(A, B, S, top=6):
    return order([(a, b) for a in A for b in B], S, top).reshape(len(A), len(B))


def rank(M, anti=False):
    """generic rank of a matrix with these non-zero places; anti: the weak contraction makes it antisymmetric"""
    Z = RNG.normal(size=M.shape) * (M != 0)
    if anti:
        assert ((M != 0) == (M != 0).T).all()
        Z = np.triu(Z, 1)
        Z = Z - Z.T
    return int(np.linalg.matrix_rank(Z)) if Z.size else 0


def upto(M, n):
    return (M > 0) & (M <= n)


def pick(s, L, l):
    return [x for x in copies(L) if s.lab(x[3]) == l]


def neutral(s):
    return [x for x in copies(s.sca) if not any(s.lab(x[3]))]


def halves(s):
    return [pick(s, s.fer, l) for l in ((0, 0, 0, 0, 3), (0, 0, 0, 0, -3), (0, 0, 1, 0, 0), (0, 0, -1, 0, 0))]


def hnf(rows):
    """echelon basis over the integers"""
    R, out = [list(map(int, r)) for r in rows], []
    for c in range(len(R[0])):
        while True:
            nz = [r for r in R if r[c]]
            if not nz:
                break
            p = min(nz, key=lambda r: abs(r[c]))
            rest = [r for r in nz if r is not p]
            if not rest:
                out.append((c, p))
                R = [r for r in R if r is not p]
                break
            for r in rest:
                q = r[c] // p[c]
                for j in range(len(r)):
                    r[j] -= q * p[j]
    return out


def reduce(basis, v):
    v = list(map(int, v))
    for c, p in basis:
        q = v[c] // p[c]
        if q:
            v = [a - q * b for a, b in zip(v, p, strict=True)]
    return tuple(v)


def residual(L):
    """lattice of charges (12 P, k, fixed points, 6 r) that the fields L switched on no longer conserve: a term of any length exists only if its fermions add up to a vector of it"""
    g = [np.eye(23, dtype=int)[16 + i] * m for i, m in enumerate((6, 3, 3, 3, 18, 18, 18))]
    return hnf([*map(vector, L), *g])


def vector(x):
    k, f, r, p = x
    return np.array([*p, k, *(SIGN[k % 3] * y for y in f), *r[1:]])


def matrix_all(B, A, C):
    """places allowed at some order"""
    a, c = [reduce(B, vector(x)) for x in A], [reduce(B, -vector(x)) for x in C]
    return np.array([[x == y for y in c] for x in a], int)


def half():
    print("== half: the 116 half-charged fermions, all neutral scalars switched on")
    s = String()
    p, m, u, d = halves(s)
    print("singlets +1/2, -1/2:", len(p), len(m), "; weak doublets:", len(u), "; by sector", [dict(Counter(x[0] for x in L)) for L in (p, m, u)])
    N = neutral(s)
    S = Sums(N)
    print("neutral scalars (particle and antiparticle):", len(N), "by sector", dict(sorted(Counter(x[0] for x in N).items())), "; distinct labels, sums of two, of three:", [len(S.S[n][0]) for n in (1, 2, 3)])
    M, D = matrix(p, m, S), matrix(u, d, S)
    for n in range(1, 7):
        a, b = rank(upto(M, n)), rank(upto(D, n), True)
        print(f"   up to {n + 2} fields: singlets {a} of 46 pairs, doublets {b} of 12: heavy {2 * a + 2 * b} of 116; places filled by {n + 2} fields {(M == n).sum()}, {(D == n).sum()}")
    B = residual(N)
    M, D = matrix_all(B, p, m), matrix_all(B, u, d)
    print("   any number of fields: singlets", rank(M), "doublets", rank(D, True), "; commuting charges broken:", sum(c < 16 for c, _ in B), "of 12")


def photon():
    """the charges that no neutral scalar carries, by hand"""
    print("== photon: B - L of M53")
    s = String()
    b = -Y6 * 1.0                                                               # solve B - L = b.P on the known fields, and on every scalar without colour, weak force and Y (0)
    F, val = [], []
    for l, z in (((0, 1, 1, 0, 1), 1 / 3), ((1, 0, 0, 0, -4), -1 / 3), ((1, 0, 0, 0, 2), -1 / 3), ((0, 0, 1, 0, -3), -1), ((0, 0, 0, 0, 6), 1)):
        x = pick(s, s.fer, l)
        F += [y[3] / 12 for y in x]
        val += [z] * len(x)
    N = neutral(s)
    A = np.array(F + [y[3] / 12 for y in N] + [x / 12 for x in FRAME])
    b, _, rk, _ = np.linalg.lstsq(A, np.array(val + [0.] * (len(A) - len(val))), rcond=None)
    print("12 (B - L) =", np.round(12 * b, 6).tolist(), "; largest error", float(np.abs(A @ b - np.array(val + [0.] * (len(A) - len(val)))).max()), "; rank of the conditions", int(rk), "of 16")
    T = sum(mult(x) * x[4] for x in s.fer) / 12
    print("B - L . sum of all charges (anomalous part):", round(float(T @ b), 9), "; B - L . Y =", round(float(b @ Y6) / 6, 4), "; k = 2 |B - L|^2 =", round(2 * float(b @ b), 4))
    for nm, L in (("fermions", s.fer), ("scalars", s.sca)):
        c = Counter()
        for x in L:
            l = s.lab(x[4])
            if min(l[:4]) >= 0:
                c[l, round(float(x[4] @ b) / 12, 4) + 0.] += mult(x)
        print("  ", nm, "; ".join(f"{n} x ({a}{e}|{w}|{h})_Y={y}/6 B-L={z}" for ((a, e, w, h, y), z), n in sorted(c.items())))
    bad = [x for x in s.sca if abs(x[4] @ b) > 1e-6 and not any(s.lab(x[4])[:3]) and not is_half(s.lab(x[4]))]
    print("scalars that carry B - L without colour, weak force or fractional charge:", len(bad))


def masses():
    print("== masses: smallest number of neutral scalars besides the Higgs or triplet named (0 = first order), all of them on")
    s = String()
    S = Sums(neutral(s))
    f = lambda *l: pick(s, s.fer, l)  # noqa: E731
    c = lambda *l: pick(s, s.sca, l)  # noqa: E731
    Q, u, d, L, e, N = f(-1, 0, 1, 0, 1), f(1, 0, 0, 0, -4), f(1, 0, 0, 0, 2), f(0, 0, 1, 0, -3), f(0, 0, 0, 0, 6), f(0, 0, 0, 0, 0)
    Hu, Hd = c(0, 0, -1, 0, 3), c(0, 0, -1, 0, -3)
    print("Higgs doublets:", len(Hu), "by sector", dict(Counter(h[0] for h in Hu)), "; planes (6 r)", [tuple(map(int, h[2][1:])) for h in Hu])

    def three(A, B, H, top=5):
        return order([(a, b, h) for a in A for b in B for h in H], S, top).reshape(len(A), len(B), len(H))
    for nm, A, B, H in (("up", Q, u, Hu), ("down", Q, d, Hd), ("electron", L, e, Hd), ("neutrino", L, N, Hu)):
        M = three(A, B, H)
        print(nm, "terms by number of scalars added:", dict(sorted(Counter(M.ravel().tolist()).items())))
        if nm != "neutrino":
            for n in sorted(set(M.ravel().tolist()) - {-1}):
                print("   up to", n, "added: places (rows left field, columns right field)", (((M >= 0) & (M <= n)).any(2)).astype(int).tolist(), "generic rank", rank(((M >= 0) & (M <= n)).any(2)))
            if nm in ("up", "down"):
                print("   Q planes", [tuple(map(int, x[2][1:])) for x in A], "right planes", [tuple(map(int, x[2][1:])) for x in B], "first-order Higgs", [[np.flatnonzero(M[i, j] == 0).tolist() for j in range(len(B))] for i in range(len(A))])
    Qb = f(1, 0, -1, 0, -1)
    print("extra Q with its partner:", matrix(Q, Qb, S).tolist(), "; extra L pair (hidden doublets):", matrix(f(0, 0, 1, 1, -3), f(0, 0, -1, -1, 3), S).tolist())
    T, Tb = c(-1, 0, 0, 0, -2), c(1, 0, 0, 0, 2)
    print("scalar triplets of whole charge:", len(T), "; Q Q T", dict(Counter(three(f(0, 1, 1, 0, 1), f(1, -1, -1, 0, 1), T, 4).ravel().tolist())), "; u e T", dict(Counter(three(u, e, T, 4).ravel().tolist())), "; Q L Tbar", dict(Counter(three(f(-1, 0, -1, 0, 1), L, Tb, 4).ravel().tolist())), "; u d Tbar", dict(Counter(three(u, f(-1, 1, 0, 0, 2), c(0, -1, 0, 0, 2), 4).ravel().tolist())))
    B = residual(neutral(s))
    con = lambda L: [bar(x) for x in L]  # noqa: E731
    for nm, X in (("Q Q Q L", (f(0, 1, 1, 0, 1), f(1, -1, -1, 0, 1), f(-1, 0, 1, 0, 1), f(0, 0, -1, 0, -3))), ("u u d e", (u, f(-1, 1, 0, 0, -4), f(0, -1, 0, 0, 2), e)),
                  ("Q Q ubar ebar", (f(0, 1, 1, 0, 1), f(1, -1, -1, 0, 1), con(u), con(e))), ("Q L ubar dbar", (f(0, 1, 1, 0, 1), f(0, 0, -1, 0, -3), con(u), con(f(-1, 1, 0, 0, 2))))):
        print("four fermions", nm, dict(Counter(order(list(itertools.product(*X)), S, 4).tolist())), "; allowed at some order:", sum(not any(reduce(B, sum(vector(x) for x in t))) for t in itertools.product(*X)), "of", math.prod(map(len, X)))


def quarks():
    """first-order quark masses with one light Higgs h = sum of the six doublets.  Q_i u_j H_k with eps_ijk (three different planes) and Q_4 u_j H_j, all with the gauge coupling; the partner of the extra Q takes away the direction a of the four Q.
    x, y: parts of h; up = [eps(x); y], down = [eps(y*); x*]"""
    print("== quarks: first-order masses, random (x, y, a); m1 >= m2 >= m3")
    from scipy.optimize import minimize
    eps = np.zeros((3, 3, 3))
    for i, j, k in itertools.permutations(range(3)):
        eps[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])

    def m(z):
        z = z.reshape(-1, 2) @ [1, 1j]
        x, y, a = z[:3], z[3:6], z[6:10]
        a = a / np.linalg.norm(a)
        P = np.linalg.svd(a[None])[2][1:]                                       # the three light Q
        up, dn = np.r_[eps @ x, y[None]], np.r_[eps @ y.conj(), x.conj()[None]]
        return np.linalg.svd(P.conj() @ up)[1], np.linalg.svd(P.conj() @ dn)[1]
    for r in (.3, .1, .03, .01):                                                # smallest charm / top when bottom / top = r
        best = min((minimize(lambda z: (lambda u, d: u[1] / u[0] + 1e3 * max(0, d[0] / u[0] - r)**2)(*m(z)), RNG.normal(size=20) * np.repeat([1, r, 1, .1], [6, 6, 6, 2]), method="Nelder-Mead", options=dict(maxiter=20000, maxfev=20000, adaptive=True)) for _ in range(6)), key=lambda q: q.fun)
        u, d = m(best.x)
        print(f"   bottom / top <= {r}: smallest second / first up-type mass found {u[1] / u[0]:.4f} (bottom / top {d[0] / u[0]:.4f})")


def small():
    """a small set of neutral fields that still allows a mass for every half-charged fermion at some order"""
    global RNG
    RNG = np.random.default_rng(11)                                             # same draws alone or after the other commands
    RNG.integers(2**24, 2**26, 16), RNG.integers(2**24, 2**26, 3)
    print("== small: few fields switched on")
    s = String()
    p, m, u, d = halves(s)
    N = [x for x in neutral(s)]
    one = {}
    for x in N:                                                                 # one entry for a field and its antiparticle
        a, b = tuple(vector(x) % 10**6), tuple(vector(bar(x)) % 10**6)
        one.setdefault(min(a, b), x)
    F = list(one.values())

    def good(L):
        S = Sums(L + [bar(x) for x in L])
        B = residual(L)
        if rank(matrix_all(B, p, m)) < 46 or rank(matrix_all(B, u, d), True) < 12:
            return False
        return rank(upto(matrix(p, m, S, 5), 5)) == 46 and rank(upto(matrix(u, d, S, 5), 5), True) == 12
    best = None
    for _t in range(2):
        L = [F[i] for i in RNG.permutation(len(F))]
        step = 16
        while step:
            i = 0
            while i < len(L):
                K = L[:i] + L[i + step:]
                if K and good(K):
                    L = K
                else:
                    i += step
            step //= 2
        if best is None or len(L) < len(best):
            best = L
    print("complex neutral fields:", len(F), "; smallest set found by removal, two orders (not proved minimal), that leaves every half charge heavy with 7 fields at most:", len(best), "by sector", dict(Counter(x[0] for x in best)))
    B = residual(best)
    print("   commuting charges it breaks:", sum(c < 16 for c, _ in B), "of 12")
    for x in best:
        print("   sector", x[0], "fixed point", x[1], "12 P", [int(z) for z in x[3]])


def torus():
    """tachyon of the strings wound round the torus: lines A1 in plane 1, A2 in plane 2, none in plane 3.  Class of the sign wound (w1, w2): |P|^2 of the lowest state that survives"""
    import core_m50 as M
    print("== torus")
    t = M.tachyon_norm([A1.reshape(2, 8) / 12, A2.reshape(2, 8) / 12])
    print("lowest |P|^2 by line wound:", t)
    q = min(x for x in t.values() if x)
    for nm, z in (("lines met by the projection", q), ("if |P|^2 were 1", 1.)):
        a, b = (math.sqrt(2) - math.sqrt(2 - 2 * (z - 1))) / 2, (math.sqrt(2) + math.sqrt(2 - 2 * (z - 1))) / 2
        print(f"   {nm}: tachyon possible when the shortest winding L is between {a:.4f} and {b:.4f}, L^2 between {a * a:.4f} and {b * b:.4f} (SU(3) point: 1)")


def left_over(vec, fer, sca, c1, c2, t, y):
    """a reading (colour, weak, Y): commuting charges that every scalar without colour, weak force and Y leaves unbroken, apart from Y and from hidden non-abelian forces.
    Returns their number; which kinds of known field have all their net copies charged under them; whether B - L of the net copies is one of them, up to Y; whether one of them can be anomalous"""
    import core_m50 as M
    F, mu, P = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer]), np.array([p for _, _, p, _ in sca])
    n, sign, _ = M.families(fer, c1, c2, t, y)
    assert n == 3
    sm = np.array([c1, c2, t, y])
    N = P[(np.abs(P @ sm.T) < 1e-4).all(1)]
    hid = np.array([a for a in vec if (np.abs(sm @ a) < 1e-4).all()]).reshape(-1, 16)
    _, sv, vt = np.linalg.svd(np.r_[N, sm, hid])
    K = vt[(sv > 1e-6).sum():]
    if not len(K):
        return len(N), 0, "", False, False
    rows, val, acts = [], [], ""
    for nm, a, bl in (("Q", (0, 1, 1, 1), 1 / 3), ("u", (1, 0, 0, -4), -1 / 3), ("d", (1, 0, 0, 2), -1 / 3), ("L", (0, 0, 1, -3), -1), ("e", (0, 0, 0, 6), 1)):
        a = a if sign == 1 else M.CJ(a)
        x = F @ np.array([c1, c2, t, 6 * y]).T
        net, q = Counter(), np.round(F @ K.T, 4) + 0.
        for i in range(len(F)):                                                 # copies minus antiparticles, by the charges left over
            if (np.abs(x[i] - a) < 1e-3).all():
                net[tuple(q[i])] += int(mu[i])
            if (np.abs(x[i] - M.CJ(a)) < 1e-3).all():
                net[tuple(-q[i] + 0.)] -= int(mu[i])
        ch = np.array([z for z, m in net.items() if m])
        acts += nm * bool(np.abs(ch).max(1).min() > 1e-4)
        rows.append(np.c_[ch, np.full(len(ch), a[3] / 6)])
        val.append(np.full(len(ch), sign * bl))
    A, val = np.concatenate(rows), np.concatenate(val)
    good = bool(np.abs(A @ np.linalg.lstsq(A, val, rcond=None)[0] - val).max() < 1e-3)
    return len(N), len(K), acts, good, bool(np.abs(K @ (mu @ F)).max() > 1e-4)


def readings():
    """the readings stored by core_hyper.py (k_Y = 5/3) and core_m50.py (17/3) in /tmp, and k_Y = 8/3 found again here"""
    import json
    import pickle

    import core_hyper as H
    import core_m50 as M
    orb, _ = M.lines()
    one = [r for r in json.load(open("/tmp/core-m50/one.json")) if r["floor"] > -1e-6]
    two = json.load(open("/tmp/core-m50/two_out.json"))
    lines = [[np.array([orb[r["i"]][0], orb[r["j"]][0]]) / 3] for r in one] + [[np.array(a) / 3 for a in r["A"]] for r in two]
    todo = defaultdict(list)
    for r in pickle.load(open("/tmp/core-hyper/scan_1.6667_u1.pkl", "rb")):
        todo[r["n"]].append(("5/3", r))
    surv = {tuple(np.round(np.ravel(r["A"]), 2)): r for r in json.load(open("/tmp/core-m50/survivors.json"))}
    for n, As in enumerate(lines):
        r = surv.get(tuple(np.round(3 * As[0].ravel(), 2))) if n < len(one) else two[n - len(one)]
        for z in r["readings"] if r else []:
            if z["n"] == 3:
                todo[n].append(("17/3", tuple(np.array(x) / 6 for x in z["frame"])))
    for n in (28, 31):
        todo[n].append(("8/3", None))
    U0 = M.w_pool()
    for n, L in sorted(todo.items()):
        vec, fer, sca = M.split(M.spectrum(lines[n]))
        G = H.groups(dict(vec=vec))
        for k, r in L:
            if k == "5/3":
                yield n, k, vec, fer, sca, (*G[r["colour"]][1], G[r["weak"]][1][0], r["y0"])
            elif k == "17/3":
                yield n, k, vec, fer, sca, r
            else:
                U = U0[M.whole(U0 @ np.ravel(lines[n][0]))]
                for (i, (f, c)), (j, (g, w)) in itertools.product(enumerate(G), repeat=2):
                    if f == "A2" and g == "A1":
                        h, sm = np.array([x for q, (_, b) in enumerate(G) if q not in (i, j) for x in b]), np.array([*c, *w])
                        z = U[(np.abs(U @ sm.T - [1, 0, 1]) < 1e-6).all(1)]
                        for y in z - z @ np.linalg.pinv(h) @ h - np.array([1, 0, 1]) @ np.linalg.pinv(sm).T:
                            if abs(2 * y @ y - 8 / 3) < 1e-4 and M.families(fer, *c, w[0], y)[0] == 3:
                                yield n, k, vec, fer, sca, (*c, w[0], y)


def forces():
    print("== forces: commuting charges left when every neutral scalar is switched on, in every stored reading with three families of the strings that obey Zero")
    tot, cl = Counter(), defaultdict(set)
    for n, k, vec, fer, sca, fr in readings():
        x = left_over(vec, fer, sca, *fr)
        tot[k, *x[1:]] += 1
        cl[k, *x[1:]].add(n)
    for k, v in sorted(tot.items()):
        print("  k_Y", k[0], "; extra charges left", k[1], "; act on every net copy of", k[2] or "-", "; B - L among them", k[3], "; anomalous", k[4], ":", v, "readings,", len(cl[k]), "classes", sorted(cl[k]) if len(cl[k]) < 8 else "")


if __name__ == "__main__":
    a = sys.argv[1]
    for nm in ("check", "half", "photon", "forces", "masses", "quarks", "small", "torus") if a == "all" else (a,):
        globals()[nm]()
