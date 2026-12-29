# ruff: noqa: E501, E741
r"""CORE-34: the order-9 string (and the order-8 one) of core-tension: full massless spectrum, forces, families, k_Y  (report core-nine.md)

One operation g of order N: turn v/N of the three planes on both sides (lift v to spinors on the right), shift (V1, V2) of E8 x E8 given by Kac labels.
Sector k: P in E8 x E8 + k V, r in SO(8) weights + k v, left and right oscillators.  Every projection is the average over b of exp(2 pi i b phase) x (points fixed by g^k and g^b).
Torus of generic size: no inner momentum, no winding.

  spectrum  massless states, floors of both sides, N_b - N_f against the eta quotients, anomalies, forces
  anyy      order 9: no hypercharge at all gives three families
  families  every place for colour and weak force, net quark doublets, k_Y
  readings  sectors, Higgs doublets and first-order masses of the readings with families of one string
  planck    the two pieces of the energy in string units and in units of the 4D Planck mass
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_nine.py spectrum | families | anyy | readings [name] | planck
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as Q
from functools import cache

import core_tension as CT
import numpy as np
import turn_theorem_spectrum as T
from origin22_half import components

L8, TOL = T.L8, 1e-6
R8 = L8.R
R16 = np.r_[np.c_[R8, 0 * R8], np.c_[0 * R8, R8]]


def fixed(name):
    """number of points fixed by g^k and g^b together (planes that g^k turns)"""
    if name == "nine":                      # order-9 rotation of one six-dimensional lattice
        return lambda k, b: 1 if k == 0 else 27 if k % 3 == b % 3 == 0 else 3
    if name == "eight":                     # order 8 on four directions, order 4 on two
        def f(k, b):
            if k == 0:
                return 1
            h = np.gcd(np.gcd(k, b), 8)
            four, two = {1: 2, 2: 4, 4: 16, 8: 16}[int(np.gcd(np.gcd(k, b), 8))], {1: 2, 2: 4, 4: 4, 8: 4}[int(h)]
            return four * (1 if k == 4 else two)
        return f
    if name == "six":                       # sixths on two planes, a third on the last one
        def h(k, b):
            if k == 0:
                return 1
            q = int(np.gcd(np.gcd(k, b), 6))
            return {1: 1, 2: 9, 3: 16, 6: 16}[q] * (1 if k == 3 else 3)
        return h
    if name == "four":
        return lambda k, b: 64 if k % 2 else 1
    if name in ("halves", "halves2"):       # a third on one plane, half turns on two
        return lambda k, b: (3 if k % 3 else 1) * (16 if k % 2 else 1)
    return lambda k, b: 27 if k % 3 else 1  # thirds in the three planes; g^3 is the sign


CASE = {"nine": "(10,2,4)/9", "eight": "(9,3,2)/8", "six": "(7,1,2)/6", "four": "(2,2,2)/4, pure sign x half", "halves": "(2,3,3)/6", "halves2": "(8,3,3)/6", "M50b": "second left side, (2,2,2)/6", "M50": "M50, (2,2,2)/6, pure sign x third"}


class String:
    def __init__(self, name):
        self.name = name
        self.N, turn, a, b, self.le, self.ri = CT.CASE[CASE[name]]
        self.turn = turn
        lab = {c[0]: c[1] for c in CT.classes(self.N)}
        self.V = np.array([lab[a], lab[b]]) / (2 * self.N)
        self.v = np.array([0, *turn]) / self.N
        self.V2 = (self.V**2).sum() - self.v @ self.v
        assert abs(self.N * self.V2 / 2 - round(self.N * self.V2 / 2)) < TOL
        self.chi = fixed(name)

    def d(self, k):
        return sum(Q(k * x % self.N, self.N) * (1 - Q(k * x % self.N, self.N)) for x in self.turn) / 2

    @cache  # noqa: B019
    def osc(self, k, side):
        """oscillator states of the two space directions and the three planes with energy <= 1: Counter (energy, phase in 1/N) -> number; side +1 left, -1 right"""
        modes = [(Q(1), 0, "s")] * 2
        for x in self.turn:
            for s in (1, -1):
                e = Q(s * k * x % self.N, self.N) or Q(1)
                modes.append((e, side * s * x, "z"))
                while e + 1 <= 1:
                    e += 1
                    modes.append((e, side * s * x, "z"))
        out = Counter({(Q(0), 0): 1})
        for e, p, _ in modes:
            new = Counter()
            for (e0, p0), m in out.items():
                j = 0
                while e0 + j * e <= 1:
                    new[e0 + j * e, (p0 + j * p) % self.N] += m
                    j += 1
            out = new
        return out

    @cache  # noqa: B019
    def right(self, k):
        """(boson, r, energy, phase of the oscillators, number) with energy <= 0"""
        out, d = [], self.d(k)
        z = np.array([x for x in itertools.product(range(-3, 4), repeat=4)], float) - np.round(k * self.v)
        for bos in (True, False):
            L = z if bos else z + .5
            par = np.round(z.sum(1)) % 2 == (1 if bos else 0)
            L = L[par] + k * self.v
            n = (L * L).sum(1)
            for r in L[n <= 1 + TOL]:
                e = Q(float(r @ r / 2)).limit_denominator(2 * self.N**2) - Q(1, 2) + d
                for (o, p), m in self.osc(k, -1).items():
                    if e + o <= 0:
                        out.append((bos, r, e + o, p, m))
        return out

    def floors(self, k):
        n = [L8.reduce(k * self.V[i]) for i in (0, 1)]
        left = Q(float(sum(x @ x for x in n) / 2)).limit_denominator(2 * self.N**2) - 1 + self.d(k)
        z = np.array([x for x in itertools.product(range(-3, 4), repeat=4)], float) - np.round(k * self.v)
        best = min(((z[z.sum(1) % 2 == p] + h + k * self.v)**2).sum(1).min() for h, p in ((0, 1), (.5, 0)))
        return left, Q(float(best / 2)).limit_denominator(2 * self.N**2) - Q(1, 2) + self.d(k)

    @cache  # noqa: B019
    def vectors(self, k, norm):
        A, B = L8.near(k * self.V[0], float(norm)), L8.near(k * self.V[1], float(norm))
        if k == 0:
            A, B = np.r_[A, np.zeros((1, 8))], np.r_[B, np.zeros((1, 8))]
            A, B = np.unique(A, axis=0), np.unique(B, axis=0)
        i, j = np.nonzero(np.abs((A * A).sum(1)[:, None] + (B * B).sum(1) - float(norm)) < TOL)
        return np.c_[A[i], B[j]]

    def sector(self, k):
        """massless and tachyonic states: (k, boson, r, P, number, energy, left oscillator energy)"""
        N, d, out = self.N, self.d(k), []
        chi = np.array([self.chi(k, b) for b in range(N)], float)
        w = np.exp(2j * np.pi * np.outer(np.arange(N), np.arange(N)) / N)
        mult = (w @ chi).real / N                                                # copies with total phase x / N
        for bos, r, e, pr, mr in self.right(k):
            left = list(self.osc(k, 1).items())
            if k == 0:                                                           # the 16 Cartan currents
                left.append(((Q(1), 0), 16))
            for (o, pl), ml in left:
                norm = 2 * (e + 1 - d - o)
                if norm < 0:
                    continue
                P = self.vectors(k, norm)
                if not len(P):
                    continue
                ph = N * (P @ self.V.ravel() - r @ self.v - k * self.V2 / 2) + pl + pr
                x = np.round(ph).astype(int)
                assert np.abs(ph - x).max() < 1e-5, "phase is not a multiple of 1/N"
                m = mult[x % N]
                if np.gcd(k, N) == 1:
                    assert (x % N == 0).all(), "sector 1: a level-matched state is projected out"
                for p, y in zip(P[m > TOL], m[m > TOL], strict=True):
                    assert abs(y - round(y)) < TOL
                    out.append((k, bos, r, p, round(y) * ml * mr, e, o))
        return out

    @cache  # noqa: B019
    def states(self):
        return [s for k in range(self.N) for s in self.sector(k)]


def matter(S):
    """gauge roots; left-handed Weyl fermions (k, r, P, copies); complex scalars (each once with its partner)"""
    st = S.states()
    vec = np.array([p for k, b, r, p, m, e, o in st if b and abs(abs(r[0]) - 1) < TOL and r[0] > 0 and p @ p > 1])
    fer = [(k, r, p, m) for k, b, r, p, m, e, o in st if not b and r[0] > 0]
    sca = [(k, r, p, m) for k, b, r, p, m, e, o in st if b and abs(r[0]) < TOL]
    return vec, fer, sca


def anomaly(fer):
    n, P = np.array([m for *_, m in fer], float), np.array([p for _, _, p, _ in fer])
    t1 = n @ P
    tt = np.random.default_rng(1).normal(size=(12, 16))
    c, l = np.array([n @ (P @ t)**3 for t in tt]), np.array([(t1 @ t) * (t @ t) for t in tt])
    k = c @ l / (l @ l) if np.abs(t1).max() > TOL else 0.
    return float(np.abs(c - k * l).max()), float(k), t1


def spectrum():
    for name in ("M50", "M50b", "nine", "eight", "six", "four", "halves", "halves2"):
        S = String(name)
        print(f"\n== {name}: turn {S.turn}/{S.N}")
        print("   lowest energy (left, right) per sector:", [f"{k}: {S.floors(k)[0]}, {S.floors(k)[1]}" for k in range(S.N)])
        st = S.states()
        tach = [s for s in st if s[5] < 0]
        print("   tachyons without inner momentum:", len(tach))
        nb, nf = (sum(s[4] for s in st if s[1] == b) for b in (True, False))
        _, end, _ = CT.weight(S.N, S.le, S.ri, 8)
        t = np.array([.13 + .81j], CT.CD)
        c = complex((CT.blocks(CASE[name], t)[1] / CT.quot(S.ri, t))[0]).real
        phi = sum(np.gcd(k, S.N) == 1 for k in range(S.N))
        print(f"   N_b {nb}, N_f {nf}, N_b - N_f {nb - nf}; primitive pairs from the eta quotients {phi / S.N * c * end.real:.4f}")
        vec, fer, sca = matter(S)
        grav = sum(m for k, b, r, p, m, e, o in st if k == 0 and not b and p @ p < TOL)
        print("   forces:", " x ".join(sorted(group(c, vec)[0] for c in simple(vec))), "roots", len(vec), "; neutral fermions of sector 0 (gravitini would be here):", grav)
        a = anomaly(fer)
        print(f"   Weyl fermions {sum(m for *_, m in fer)} by sector {dict(Counter({k: sum(m for q, *_, m in fer if q == k) for k in range(S.N)}))}")
        print(f"   complex scalars {sum(m for *_, m in sca) / 2} by sector (both partners) {({k: sum(m for q, *_, m in sca if q == k) for k in range(S.N)})}")
        print(f"   cubic anomaly after Green-Schwarz {a[0]:.1e}, constant {a[1]:.4f}, |trace vector| {np.sqrt(a[2] @ a[2]):.4f}")
        U = null(vec)
        print("   abelian directions:", len(U), "anomalous trace along them:", np.round(U @ a[2], 4))
        table(fer, vec, U, "Weyl")
        table(sca, vec, U, "scalars")


def null(vec):
    _, s, vt = np.linalg.svd(vec)
    return vt[(s > 1e-8).sum():]


def simple(vec):
    return [np.array(c)[:, :16] for c in components(np.c_[vec, np.zeros((len(vec), 8))])]


def order(c):
    if len(c) == 1:
        return c
    ends = [i for i in range(len(c)) if sum(abs(c[i] @ c[j]) > .5 for j in range(len(c)) if j != i) == 1]
    o = [ends[0]]
    while len(o) < len(c):
        nxt = [j for j in range(len(c)) if j not in o and abs(c[j] @ c[o[-1]]) > .5]
        o += nxt[:1] or [j for j in range(len(c)) if j not in o][:1]                 # branched diagrams: any order that starts at an end
    return c[o]


def group(c, vec):
    """name of a factor and its positive roots as products with the simple roots"""
    R = vec[np.abs(np.linalg.lstsq(c.T, vec.T, rcond=None)[0].T @ c - vec).max(1) < TOL]
    x = np.linalg.lstsq(c.T, R.T, rcond=None)[0].T
    r = len(c)
    name = f"SU({r + 1})" if len(R) == r * (r + 1) else f"SO({2 * r})" if len(R) == 2 * r * (r - 1) else f"E{r}"
    return name, x[x.sum(1) > 0]


def dim(a, pos):
    """dimension of the representation with these labels"""
    return round(float(np.prod(pos @ (np.array(a) + 1) / pos.sum(1))))


def table(states, vec, U, title):
    S = [order(c) for c in simple(vec)]
    S.sort(key=lambda c: (np.abs(c[0][:8]).max() < .1, -len(c)))
    B = np.concatenate(S)
    out = Counter()
    for k, _r, p, m in states:
        w = np.round(B @ p).astype(int)
        if (w >= 0).all():
            out[k, tuple(w), tuple((np.round(U @ p, 3) + 0.).tolist())] += m
    G = [group(c, vec) for c in S]
    print(f"   {title}: (factors {' '.join(g[0] + ('a' if np.abs(c[0][:8]).max() > .1 else 'b') for g, c in zip(G, S, strict=True))})")
    for (k, w, u), m in sorted(out.items()):
        i, part = 0, []
        for c in S:
            part.append(w[i:i + len(c)])
            i += len(c)
        print(f"      sector {k}: {m} x {' '.join(''.join(map(str, x)) for x in part)}  U(1) {u}  dim {' x '.join(str(dim(a, g[1])) for a, g in zip(part, G, strict=True))}")


SM = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}
CJ = lambda a: (a[1], a[0], a[2], -a[3])  # noqa: E731


def places(vec):
    """colour: a factor SU(3) or three nodes less of SU(4); weak force: a factor SU(2), or a root inside another factor.  One representative each"""
    S = [order(c) for c in simple(vec)]
    S.sort(key=lambda c: (np.abs(c[0][:8]).max() < .1, -len(c)))
    nm = Counter()
    out, lab, one = [], [], []
    for c in S:
        g = group(c, vec)[0] + ("a" if np.abs(c[0][:8]).max() > .1 else "b")
        nm[g] += 1
        lab.append(f"{g}{nm[g]}")
        one.append(len(c) == 1)
    for i, c in enumerate(S):
        if len(c) < 2:
            continue
        for j, w in enumerate(S):
            t = w[0]
            if i == j:                                                               # both forces inside one factor, as in SU(5)
                R = vec[(np.abs(vec @ c[0]) < TOL) & (np.abs(vec @ c[1]) < TOL)]
                R = R[np.abs(np.linalg.lstsq(c.T, R.T, rcond=None)[0].T @ c - R).max(1) < TOL] if len(R) else R
                if not len(R):
                    continue
                t = R[0]
            out.append((lab[i], lab[j], len(c) == 2, one[j], c[0], c[1], t))
    return out


def pool(V):
    """W of norm 2 and 4 in E8 x E8; whole = whole product with V, so that every state of the string has whole charge"""
    n = (L8.X**2).sum(1)
    a = L8.X[np.abs(n - 4) < TOL]
    i, j = np.meshgrid(range(240), range(240), indexing="ij")
    W = np.r_[R16, np.c_[a, 0 * a], np.c_[0 * a, a], np.c_[R8[i.ravel()], R8[j.ravel()]]]
    x = W @ V.ravel()
    return W, np.abs(x - np.round(x)) < TOL


def count_q(fer, c1, c2, t):
    """net weak doublets of colour triplets, whatever their hypercharge; net colour triplets without weak force"""
    P, m = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer])
    w = np.round(np.c_[P @ c1, P @ c2, P @ t]).astype(int)
    f = lambda a: int(m[(w == a).all(1)].sum())  # noqa: E731
    return f((1, 0, 1)) - f((0, 1, 1)), f((1, 0, 0)) - f((0, 1, 0))


def family(fer, c1, c2, t, y):
    """(net families, charged net leftovers): net copies of the five fields and number of net states outside them"""
    P, m = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer])
    w = np.round(np.c_[P @ c1, P @ c2, P @ t]).astype(int)
    hi = (w >= 0).all(1)
    net = Counter()
    for a, b, k in zip(w[hi], np.round(6 * (P[hi] @ y), 3) + 0., m[hi], strict=True):
        a = (*map(int, a), float(b))
        net[a] += int(k)
        net[(a[1], a[0], a[2], -a[3] + 0.)] -= int(k)
    best = None
    for sg in (1, -1):
        got = [net.get(tuple(map(float, a if sg == 1 else CJ(a))), 0) for a in SM]
        left = sum(k * (a[0] + 1) * (a[1] + 1) * (a[0] + a[1] + 2) // 2 * (a[2] + 1) for a, k in net.items() if k > 0 and (a[:3] != (0, 0, 0) or a[3]) and not {a, CJ(a)} & {tuple(map(float, z)) for z in SM})
        r = (tuple(got), left)
        if best is None or sum(got) > sum(best[0]):
            best = r
    return best


def families(names=("nine", "eight", "six", "M50", "M50b", "four", "halves", "halves2")):
    for name in names:
        S = String(name)
        vec, fer, _ = matter(S)
        W, ok = pool(S.V)
        print(f"\n== {name}: hypercharges tried: {len(W)} (norm 2: k_Y 5/3, norm 4: k_Y 17/3), with whole charges for every state {[int(ok[:480].sum()), int(ok[480:].sum())]}")
        for c, w, f1, f2, c1, c2, t in places(vec):
            q = count_q(fer, c1, c2, t)
            lam = (2 * c1 + c2) / 3
            hit = (np.abs(W @ c1 - 1) < TOL) & (np.abs(W @ c2) < TOL) & (np.abs(W @ t - 1) < TOL)
            res = Counter()
            for i in np.nonzero(hit)[0]:
                got, left = family(fer, c1, c2, t, W[i] - lam - t / 2)
                res["5/3" if i < 480 else "17/3", bool(ok[i]), got, left] += 1
            good = {k: v for k, v in res.items() if len(set(k[2])) == 1 and k[2][0]}
            clean = {k: v for k, v in good.items() if not k[3]}
            print(f"   colour {c}{'' if f1 else ' (inside)'}, weak {w}{'' if f2 else ' (inside)'}: net (3,2) {q[0]}, net (3,1) {q[1]}; hypercharges {int(hit.sum())}; complete equal families {sum(good.values())}, without leftovers {sum(clean.values())}")
            for k, v in sorted(clean.items(), key=str)[:6]:
                print("        ", k, v)
            if q[0] and not clean:
                for k, v in sorted(res.items(), key=lambda z: (-min(z[0][2]), z[0][3]))[:3]:
                    print("         best:", k, v)


def anyy():
    """Order 9: is there ANY hypercharge, whole or not, with three families and no other net coloured field?
    Only colour SU(3)x_i with weak force inside SU(3)y_i, other E8, has three net (3,2).  There the triplets have charges alpha_i + z_j and gamma_k - alpha_i, the antitriplets
    gamma_k + z_j, plus 3 equal twisted ones; alpha, z, gamma are triples that add up to zero (checked below on the states).  Three families need
        [alpha + z] + [gamma - alpha] - [-(gamma + z)] = 3 [2/3] + 6 [-1/3]          (the twisted ones must be at -1/3 for the sum to vanish).
    The sums of n-th powers for n = 2..8 are polynomials in five unknowns; their ideal is the unit ideal, so there is no solution, not even a complex one."""
    import sympy as sy
    S = String("nine")
    vec, fer, _ = matter(S)
    F = [order(c) for c in simple(vec)]
    P, m = np.array([p for _, _, p, _ in fer]), np.array([k for *_, k in fer])
    y = np.random.default_rng(3).normal(size=16)
    n = 0
    for c, w, _f1, _f2, c1, c2, t in places(vec):
        if abs(count_q(fer, c1, c2, t)[0]) != 3:
            continue
        n += 1
        if count_q(fer, c1, c2, t)[0] == 3:                                          # conjugate reading: exchange 3 and 3bar
            c1, c2 = c2, c1
        me = next(f for f in F if len(f) == 2 and np.linalg.matrix_rank(np.r_[f, [c1]], tol=1e-6) == 2)
        oth = [f for f in F if len(f) == 2 and np.abs(f[0] @ me.T).max() < .1 and np.sign(np.abs(f[0][:8]).max() - .1) == np.sign(np.abs(c1[:8]).max() - .1)]
        weak = next(f for f in F if len(f) == 2 and np.linalg.matrix_rank(np.r_[f, [t]], tol=1e-6) == 2)
        lab = np.round(np.c_[P @ c1, P @ c2]).astype(int)
        part = lambda f, p: np.linalg.pinv(f) @ f @ p  # noqa: E731
        ok = False
        for A, G in (oth, oth[::-1]):
            al, ga, ze = (set() for _ in range(3))
            kinds = Counter()
            for sg, a in ((1, (1, 0)), (-1, (0, 1))):
                for p, k in zip(P[(lab == a).all(1)], m[(lab == a).all(1)], strict=True):
                    pa, pg = part(A, p), part(G, p)
                    pz = p - part(me, p) - pa - pg - part(weak, p)
                    f = lambda v: round(float(v @ y), 6) + 0.  # noqa: E731
                    kinds[sg, bool(pa @ pa > .1), bool(pg @ pg > .1), bool(pz @ pz > .1), int(k)] += 1
                    if sg == 1 and pa @ pa > .1 and pg @ pg < .1:
                        al.add(f(pa)), ze.add(f(pz))
                    if sg == 1 and pa @ pa > .1 and pg @ pg > .1:
                        al.add(-f(pa)), ga.add(f(pg))
                    if sg == -1 and k == 1:
                        ga.add(f(pg)), ze.add(f(pz))
            if [len(x) for x in (al, ga)] == [3, 3] and len(ze) == 3 and max(abs(sum(x)) for x in (al, ga, ze)) < 1e-4:
                ok = True
                break
        assert ok, (c, w, kinds)
    print(f"   places with three net (3,2): {n}, all with the structure alpha, z, gamma: checked")
    Z2, Z3, G2, G3, A3 = sy.symbols("Z2 Z3 G2 G3 A3")

    def sums(p2, p3, top):
        q = [3, 0, p2]
        for k in range(3, top + 1):
            q.append(sy.expand(p2 / 2 * q[k - 2] + p3 / 3 * q[k - 3]))
        return q
    A, Z, G = sums(sy.Rational(1, 3), A3, 8), sums(Z2, Z3, 8), sums(G2, G3, 8)
    eq = []
    for k in range(2, 9):
        left = sum(sy.binomial(k, j) * (A[j] * Z[k - j] + (-1)**j * A[j] * G[k - j] - (-1)**k * G[j] * Z[k - j]) for j in range(k + 1))
        eq.append(sy.expand(left - 3 * sy.Rational(2, 3)**k - 6 * sy.Rational(-1, 3)**k))
    print("   conditions of second, third and fourth powers:", eq[:3])
    for top in (7, 8):
        print(f"   powers 2 to {top}: ideal", sy.groebner(eq[:top - 1], Z2, Z3, G2, G3, A3, order="grevlex").exprs[:1])


def readings(name="six"):
    """the readings with complete families of `name` and whole charges: sector of each field, Higgs doublets, first-order mass terms, extra charged matter.
    A term fermion fermion scalar is allowed when charges, right momenta of the three planes and sectors add up to zero; only scalars without oscillators."""
    S = String(name)
    vec, fer, _ = matter(S)
    sca = [(k, r, p, m) for k, b, r, p, m, e, o in S.states() if b and abs(r[0]) < TOL and o == 0 and abs(r @ r / 2 - .5 + float(S.d(k))) < TOL]
    W, ok = pool(S.V)
    key = lambda x: tuple(np.round(12 * S.N * np.asarray(x)).astype(int) + 0)  # noqa: E731
    scalars = {(k, key(p), key(r[1:])) for k, r, p, _ in sca}
    P, m = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer])
    PS, ms = np.array([p for _, _, p, _ in sca]), np.array([m for *_, m in sca])
    ks, kf = np.array([k for k, *_ in sca]), np.array([k for k, *_ in fer])
    tr = {(0, 0): {(0, 0)}, (1, 0): {(1, 0), (-1, 1), (0, -1)}, (0, 1): {(0, 1), (1, -1), (-1, 0)}}
    for c, w, _f1, _f2, c1, c2, t in places(vec):
        lam = (2 * c1 + c2) / 3
        hit = np.nonzero((np.abs(W @ c1 - 1) < TOL) & (np.abs(W @ c2) < TOL) & (np.abs(W @ t - 1) < TOL) & ok)[0]
        seen = Counter()
        for i in hit:
            y = W[i] - lam - t / 2
            got, left = family(fer, c1, c2, t, y)
            if left or len(set(got)) > 1 or not got[0]:
                continue
            lab = lambda q, y=y, c1=c1, c2=c2, t=t: np.round(np.c_[q @ c1, q @ c2, q @ t, 6 * (q @ y)], 3) + 0.  # noqa: E731
            F, H = lab(P), lab(PS)
            top = lambda a, L=F: np.nonzero((np.abs(L - np.array(a)) < 1e-3).all(1))[0]  # noqa: E731
            anyw = lambda a, F=F: [j for j in np.nonzero(np.abs(F[:, 3] - a[3]) < 1e-3)[0] if (F[j, 0], F[j, 1]) in tr[a[:2]] and abs(F[j, 2]) == a[2]]  # noqa: E731
            net = Counter()
            for x in map(tuple, SM):
                net[x] = m[top(x)].sum() - m[top(CJ(x))].sum()
            f = SM if net[0, 1, 1, 1] > 0 else {CJ(x): n for x, n in SM.items()}
            by = {n: {int(k): (int(m[[j for j in top(x) if kf[j] == k]].sum()), int(m[[j for j in top(CJ(x)) if kf[j] == k]].sum())) for k in sorted({*kf[top(x)], *kf[top(CJ(x))]})} for x, n in f.items()}
            hig = {int(k): int(ms[[j for j in (*top((0, 0, 1, 3), H), *top((0, 0, 1, -3), H)) if ks[j] == k]].sum()) // 2 for k in sorted({*ks[top((0, 0, 1, 3), H)], *ks[top((0, 0, 1, -3), H)]})}
            inv = {n: x for x, n in f.items()}
            term = {}
            for a, b in (("Q", "u"), ("Q", "d"), ("L", "e")):
                z = Counter()
                for j in top(inv[a]):
                    for h in anyw(inv[b]):
                        k = (-kf[j] - kf[h]) % S.N
                        if (k, key(-P[j] - P[h]), key(-fer[j][1][1:] - fer[h][1][1:])) in scalars:
                            z[int(kf[j]), int(kf[h]), int(k)] += 1
                term[a + b] = dict(sorted(z.items()))
            charged = int(m[(F != 0).any(1)].sum()) - 15 * abs(got[0])
            seen[str(dict(families=got[0], fields=by, higgs=hig, terms=term, extra_charged_Weyl=charged)), "k_Y " + ("5/3" if i < 480 else "17/3")] += 1
        for (z, k), n in seen.most_common():
            print(f"   {c}, {w}, {k}, {n} hypercharges: {z}", flush=True)


def planck():
    """V (string units) = a v + b: a v the piece of the whole inner space of volume v (M_s = 1), b the piece of the fixed points.
    Tree level: M_P^2 = 4 M_s^2 / g^2 with g the unified force (standard heterotic relation, not derived here; the factor depends on conventions), and v / g_s^2 = c / g^2.
    In units of M_P: V / M_P^4 = (a v + b) g^4 / 16 = (a / v + b / v^2) K^2, K = v g^2 / 4 fixed by the ten-dimensional coupling."""
    print("   factor on each piece when every inner length doubles (v -> 64 v)")
    for unit, f in (("string units", lambda x: 1), ("Planck units, 4D force g fixed", lambda x: 1), ("Planck units, 10D coupling fixed", lambda x: Q(1, x * x))):
        print(f"      {unit}: whole space x {64 * f(64)}, fixed points x {1 * f(64)}")
    a = 3.785e-6
    print(f"   volume at which a weight of 0.03 M_s^4 equals the piece of the whole space of M50 (a / 3): v = {.09 / a:.3g} = ({(.09 / a)**(1 / 6):.2f} / M_s)^6; circles at the self-dual size: {(2 * np.pi)**6:.3g}")
    obs = (2.3e-3 / 2.435e27)**4
    for g2 in (.5,):
        for n, v in (("M50 at the E6 point, weight 0", .1158), ("order 9, all of it weight", .027392707), ("order 8, all of it weight", .028123575), ("(7,1,2)/6, all of it weight", .013213309)):
            print(f"      g^2 = {g2}: {n}: V = {v:.4f} M_s^4 = {v * g2 * g2 / 16:.1e} M_P^4; observed about {obs:.0e} M_P^4")
    print("   slopes d ln V / d(field / M_P): dilaton 2 sqrt 2 =", round(8**.5, 3), ", size (4D dilaton fixed): fixed points 0, whole space sqrt 6 =", round(6**.5, 3), ", both together", round(14**.5, 3), "; accelerated expansion needs less than sqrt 2")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
