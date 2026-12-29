# ruff: noqa: E501, E741
"""CORE-26: 'at each step, the shortest operation that brings what is missing' (report core-short.md, R11200 to R11219)

  copies   net number of copies of any charged massless type, for one operation that turns only the right side:
           complete finite table of right states, so it holds for every left side glued to that right lattice
  odd      E8 x E8 strings of order 4 on the two other right lattices of (1,1,2)/4: is the net number of a type ever odd?
  pair     symmetries that commute with the turn (1,1,2)/4 and what their commutators leave invariant (rule of core_pairs.py)
  prime    prime orders: turns of a six-dimensional lattice that leave no plane still, with three phases that sum to zero
  kac      E8 elements by order: the first that leaves SU(3) and SU(2) as separate forces; elements of order 6 = (order 3) x (order 2)
  second   what an order-2 operation can do to the right turn (1,1,1)/3
  ladder   E8 x E8 x E6 with order 3 alone, order 2 alone and both: forces and net fields

Momenta: (left ; y | r), y in L* shifted by k u, r a spinor of SO(8) shifted by k v; u is the shift of the right lattice L
conjugate to the turn. A massless right state has y^2 + r^2 = 1. The left side only sees the class of y in L*/L and one phase.
"""

import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import gcd

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
from core_check import DUAL8, E8N, E8V, HIGH, V8, components, shell, simple_of, spinors, turn_shift  # noqa: E402

ROOTS = E8V[abs(E8N - 2) < 1e-9]
MARKS = np.round(HIGH @ DUAL8.T).astype(int)


# ---------- right side ----------
def blocks(*names):
    """Simple roots and rho (block by block) of a sum of A_n and D_n."""
    size = {n: int(n[1:]) + (n[0] == "A") for n in names}
    dim = sum(size[n] for n in names)
    S, at, rho = [], 0, []
    for n in names:
        r, e = int(n[1:]), np.eye(dim)[at:]
        s = [e[i] - e[i + 1] for i in range(r if n[0] == "A" else r - 1)] + ([e[r - 2] + e[r - 1]] if n[0] == "D" else [])
        S += s
        rho.append(np.linalg.pinv(np.array(s)) @ np.ones(r))
        at += size[n]
    return np.array(S), rho


def setting(name):
    """simple roots, shift u, turn, order"""
    if name.startswith("E6"):
        turn, n = {"E6 (1,1,1)/3": ((1, 1, 1), 3), "E6 (1,1,2)/6": ((1, 1, 2), 6)}[name]
        from core_check import S6
        return S6, turn_shift(turn, n)[0][0][0], turn, n
    if name == "A2+A2+A2 (1,1,1)/3":
        S, r = blocks("A2", "A2", "A2")
        return S, sum(r) / 3, (1, 1, 1), 3
    if name == "D6 (1,1,2)/4":
        return blocks("D6")[0], np.array([1, 1, 2, 2, 0, 0]) / 4, (1, 1, 2), 4
    if name == "A3+A3 (1,1,2)/4":
        S, r = blocks("A3", "A3")
        return S, sum(r) / 4, (1, 1, 2), 4
    if name == "D4+A1+A1 (1,1,2)/4":
        S, r = blocks("D4", "A1", "A1")
        return S, r[0] / 4 + r[1] / 2 + r[2] / 2, (1, 1, 2), 4
    if name == "A2+D4 (1,2,3)/6":
        S, r = blocks("A2", "D4")
        return S, r[0] / 3 + r[1] / 6, (1, 2, 3), 6
    if name == "A6 (1,2,4)/7":
        S, r = blocks("A6")
        return S, r[0] / 7, (1, 2, 4), 7
    raise KeyError(name)


NAMES = ["E6 (1,1,1)/3", "A2+A2+A2 (1,1,1)/3", "D6 (1,1,2)/4", "A3+A3 (1,1,2)/4", "D4+A1+A1 (1,1,2)/4", "E6 (1,1,2)/6", "A2+D4 (1,2,3)/6", "A6 (1,2,4)/7"]


class Dual:
    """Vectors of L* near the origin with their class in L*/L."""

    def __init__(self, S):
        self.S = S
        C = np.round(S @ S.T).astype(int)
        self.W = np.linalg.pinv(S).T
        m = np.array(list(itertools.product(range(-4, 5), repeat=6)))
        n = np.einsum("ij,jk,ik->i", m, np.linalg.inv(C), m)
        m = m[n < 8.1]
        self.y = m @ self.W
        co = m @ np.linalg.inv(C)  # simple-root coordinates; class = these modulo 1
        self.c = [tuple(int(round(120 * 7 * x)) % 840 for x in a) for a in co]
        zero = np.array([not any(a) for a in self.c])
        self.root = self.y[zero]

    def near(self, s, top):
        while True:  # reduce by the lattice L only
            n = ((self.root - s) ** 2).sum(1)
            i = int(np.argmin(n))
            if n[i] > s @ s - 1e-9:
                break
            s = s - self.root[i]
        y = self.y + s
        n = (y**2).sum(1)
        k = np.where(n <= top + 1e-7)[0]
        return y[k], n[k], [self.c[i] for i in k]


def table(name):
    """(sector, class, phase in 1/(24 n)) -> [states of helicity -1/2, states of helicity +1/2]"""
    S, u, turn, n = setting(name)
    D = Dual(S)
    v = np.array([0, turn[0], turn[1], turn[2] if sum(turn) == n and n == 7 else -turn[2]], float) / n
    if n == 7:
        v = np.array([0, 1, 2, -3]) / 7  # 4/7 is -3/7
    if turn == (1, 1, 1):
        v = np.array([0, 1, 1, -2]) / 3
    out = defaultdict(lambda: [0, 0])
    for k in range(n):
        y, yn, yc = D.near(k * u, 1.0)
        for r in spinors(k * v):
            for a, b, c in zip(y, yn, yc, strict=True):
                if abs(b + r @ r - 1) < 1e-6:
                    q = round(24 * n * (a @ u + r @ v)) % (24 * n)
                    out[k, c, q][int(r[0] > 0)] += 1
    return out, u, v, n


def copies():
    print("net copies = states of helicity -1/2 minus states of helicity +1/2, for each sector, class of the right lattice and phase")
    for name in NAMES:
        t, *_ = table(name)
        by = defaultdict(Counter)
        for (k, _, _), (a, b) in t.items():
            by[k][a - b] += 1
        g = 0
        for a, b in t.values():
            g = gcd(g, a - b)
        print(f"  {name:22s} largest common divisor {g}; values by sector " + "; ".join(f"{k}: {sorted({abs(x) for x in c})}" for k, c in sorted(by.items())))


# ---------- complete left side E8 x E8 x L ----------
def kac_list(order):
    marks, out = [1, *MARKS], []

    def rec(i, rest, s):
        if i == 9:
            if rest == 0:
                out.append(tuple(s))
            return
        for x in range(rest // marks[i] + 1):
            rec(i + 1, rest - x * marks[i], [*s, x])

    rec(0, order, [])
    return out


def element(s):
    v = np.array(s[1:]) @ DUAL8 / (s[0] + np.array(s[1:]) @ MARKS)
    x = ROOTS @ v
    return v, ROOTS[abs(x - np.round(x)) < 1e-6]


def left_nets(name, V1, V2, V3, tab):
    """gauge roots and net number of each charged massless momentum"""
    t, u, v, n = tab
    D = left_nets.cache.setdefault(name, Dual(setting(name)[0]))
    G2 = V1 @ V1 + V2 @ V2 + V3 @ V3 - u @ u - v @ v
    roots, net = [], Counter()
    for k in range(n):
        need = {key[1:]: a - b for key, (a, b) in t.items() if key[0] == k}
        A, B, Z = shell(E8V, k * V1), shell(E8V, k * V2), D.near(k * V3, 2.0)
        by = defaultdict(list)
        for j, x in enumerate(np.round(B[1], 4)):
            by[x].append(j)
        pa, pb, pz = A[0] @ V1, B[0] @ V2, Z[0] @ V3
        for m, (zn, zc) in enumerate(zip(Z[1], Z[2], strict=True)):
            for i, an in enumerate(A[1]):
                for x, js in by.items():
                    if abs(an + x + zn - 2) > 1e-4:
                        continue
                    for j in js:
                        q = 24 * n * (pa[i] + pb[j] + pz[m] - k * G2 / 2)
                        p = tuple(np.round(np.concatenate([A[0][i], B[0][j], Z[0][m]]), 10) + 0.0)
                        if k == 0 and not any(zc) and round(q) % (24 * n) == 0:
                            roots.append(p)
                        c = need.get((zc, round(q) % (24 * n)), 0)
                        if c:
                            assert abs(q - round(q)) < 1e-3
                            net[p] += c
    left_nets.G2 = G2
    return np.array(roots), Counter({p: c for p, c in net.items() if c})


left_nets.cache = {}


def factors(roots):
    s = simple_of(roots)
    left, out = set(range(len(s))), []
    while left:
        comp, stack = set(), [left.pop()]
        while stack:
            i = stack.pop()
            comp.add(i)
            for j in list(left):
                if abs(s[i] @ s[j]) > 0.5:
                    left.discard(j)
                    stack.append(j)
        out.append(s[sorted(comp)])
    return out


def numbers(roots, net):
    """For each simple factor, net number of each representation (highest weight), all other charges added up."""
    P, m = np.array(list(net)), np.array(list(net.values()))
    out = []
    if not len(roots):
        return out
    for b in factors(roots):
        lab = np.round(P @ b.T).astype(int)
        c = Counter()
        for l, x in zip(map(tuple, lab), m, strict=True):
            if min(l) >= 0 and any(l):
                c[tuple(int(y) for y in l)] += int(x)
        out.append((b, {l: x for l, x in c.items() if x}))
    return out


def check(S, net):
    """cubic anomaly: must be (a.x) x^2"""
    P, m = np.array(list(net)), np.array(list(net.values()), float)
    X = np.random.default_rng(26).normal(size=(60, P.shape[1]))
    X[:, 16:] = X[:, 16:] @ np.linalg.pinv(S) @ S  # directions of the lattice only
    cub = ((P @ X.T) ** 3 * m[:, None]).sum(0)
    lin = X * (X**2).sum(1)[:, None]
    a, *_ = np.linalg.lstsq(lin, cub, rcond=None)
    return abs(cub - lin @ a).max() / abs(P @ X.T).max() ** 3


def families(roots, net):
    """|net number| of 10 of SU(5), 16 of SO(10), 27 of E6, for the factors where one family lives inside one simple force"""
    out = []
    for b, c in numbers(roots, net):
        kind = components(closed(b))[0]
        size = {"SU(5)": 10, "SO(10)": 16, "E6": 27}.get(kind)
        if size:
            hits = {abs(x) for l, x in c.items() if sum(l) == 1 and orbit(b, l) == size}
            out += [(kind, x) for x in hits or {0}]
    return out


def closed(b):
    """all roots generated by simple roots b"""
    got = {tuple(np.round(x, 6) + 0.0) for x in np.vstack([b, -b])}
    while True:
        new = {tuple(np.round(np.array(x) - round(float(np.array(x) @ s)) * s, 6) + 0.0) for x in got for s in b} - got
        if not new:
            return np.array(sorted(got))
        got |= new


def orbit(b, lab):
    car = np.round(b @ b.T).astype(int)
    got, new = {lab}, {lab}
    while new:
        new = {tuple(int(x) for x in np.array(w) - w[i] * car[i]) for w in new for i in range(len(b)) if w[i]} - got
        got |= new
    return len(got)


def odd():
    for name in ("E6 (1,1,1)/3", "A2+A2+A2 (1,1,1)/3", "D6 (1,1,2)/4", "A3+A3 (1,1,2)/4", "D4+A1+A1 (1,1,2)/4"):
        tab = table(name)
        _, u, v, n = tab
        S = setting(name)[0]
        els = [(s, element(s)[0]) for s in kac_list(n)]
        D = Dual(S)
        co = np.linalg.solve(np.round(S @ S.T), S @ (n * u))  # n u in simple roots; its class is what is left modulo 1
        cls = tuple(int(round(840 * x)) % 840 for x in co)
        # V3 = x/n, one x of each norm up to 2 in the class of n u: enough for examples, not a complete list
        V3s = {round(nn, 4): y / n for y, nn, c in zip(*D.near(0 * u, 2.0), strict=True) if c == cls}
        seen, fam, built = Counter(), Counter(), 0
        for (s1, V1), (s2, V2) in itertools.combinations_with_replacement(els, 2):
            for V3 in V3s.values():
                G2 = V1 @ V1 + V2 @ V2 + V3 @ V3 - u @ u - v @ v
                if abs(n * G2 / 2 - round(n * G2 / 2)) > 1e-6:
                    continue
                roots, net = left_nets(name, V1, V2, V3, tab)
                if not net:
                    continue
                built += 1
                assert check(S, net) < 1e-8, (name, s1, s2)
                g = 0
                for _, c in numbers(roots, net):
                    for x in c.values():
                        g = gcd(g, x)
                seen[g % n if n == 3 else g % 2] += 1
                fam.update(families(roots, net))
        print(f"{name}: chiral strings built {built}; common divisor of the net numbers of representations, modulo {3 if n == 3 else 2}: {dict(sorted(seen.items()))}")
        print("   net families inside one simple force (force, number): how often", dict(sorted(fam.items())))


# ---------- symmetries of the turn (1,1,2)/4 ----------
def pair():
    import core_pairs as cp
    from core_split import eigen
    from core_split import roots as rt
    for lat in ("D6", "A3+A3", "D4+A1+A1"):
        cp.TURNS["x"] = (lat, (4, 1, 1, 2))
        w, Z, S, t = cp.setting("x")
        assert len(rt(lat)) == 6
        T = np.linalg.pinv(S)[None] @ Z @ S[None]
        E = [eigen(w, S, 0.25), eigen(w, S, 0.5)]
        assert [e.shape[1] for e in E] == [2, 2]
        full = [cp.direct([e.conj().T @ M @ e for e in E]) for M in np.transpose(T, (0, 2, 1))]
        C = cp.commutators(full)
        A, B = [m[:2, :2] for m in C], [m[2:, 2:] for m in C]
        print(f"{lat}: {len(Z)} symmetries (Weyl group only), commutators {len(C)}, orders {cp.orders(C)}; on the pair of planes: dimension of p.pbar {cp.invariants(A, [m.conj() for m in A])}, of p.p {cp.invariants(A, A)}, single p {cp.invariants(A)}; determinant {sorted({complex(np.round(np.linalg.det(m), 6)).real for m in A})}; on the half-turn plane: untouched {all(np.allclose(m, np.eye(2)) for m in B)}")


# ---------- prime orders ----------
def prime():
    for p in (2, 3, 5, 7, 11, 13):
        # a rational 6x6 matrix of prime order p without fixed vector needs (p - 1) | 6
        fits = 6 % (p - 1) == 0
        if not fits:
            print(f"p = {p}: a turn of a six-dimensional lattice leaves something still ({p - 1} does not divide 6)")
            continue
        per = 6 // (p - 1)
        sets = set()
        for a in itertools.combinations_with_replacement(range(1, p), 3):
            c = Counter(x % p for t in a for x in (t, -t))
            if all(c[x] == per for x in range(1, p)):
                sets.add(a)
        good = [a for a in sets if sum(a) % p == 0]
        chir = [a for a in sets if p > 2]
        print(f"p = {p}: turns without a still plane {sorted(sets)}; with one supersymmetry {sorted(good)}; matter different from antimatter possible: {bool(chir)}")


# ---------- E8 elements ----------
def kac():
    print("smallest order with SU(3) and SU(2) as separate forces of one E8")
    for o in range(1, 8):
        hits = []
        for s in kac_list(o):
            if o > 1 and np.gcd.reduce(s) > 1:
                continue
            c = components(element(s)[1])
            if "SU(3)" in c and "SU(2)" in c:
                hits.append((s, c, 8 - sum(rank(x) for x in c)))
        print(f"  order {o}: {len(hits)}", *hits)
    print("elements of order 6 = one of order 3 times one of order 2 of its forces; first the order-3 part, then the order-2 part, then what is left")
    out = Counter()
    for s in kac_list(6):
        if np.gcd.reduce(s) > 1:
            continue
        v, r = element(s)
        left = lambda x: " x ".join(components(ROOTS[abs(ROOTS @ x - np.round(ROOTS @ x)) < 1e-6]))  # noqa: E731
        out[left(2 * v), left(3 * v), " x ".join(components(r)), 8 - len(simple_of(r))] += 1
    for k, c in sorted(out.items()):
        print(f"  {c}  {k[0]:14s} {k[1]:12s} -> {k[2]}  U(1)^{k[3]}")


def rank(name):
    return {"E8": 8, "E7": 7, "E6": 6}.get(name) or (int(name[3:-1]) - 1 if name[:2] == "SU" else int(name[3:-1]) // 2)


# ---------- the 2 after the 3 ----------
def small(t):
    t = t % 1
    return min(t, 1 - t)


def second():
    print("order-2 operation h times (1,1,1)/3, planes commuting: angles of h, spinor phases of h, result, is one supersymmetry left")
    base = (Fr(1, 3), Fr(1, 3), Fr(-2, 3))
    seen = {}
    for h in itertools.product((Fr(0), Fr(1, 2)), repeat=3):
        for lift in (0, 1):  # extra full turn: sign on the spinors
            g = [a + b for a, b in zip(base, h, strict=True)]
            g[0] += lift
            susy = any((g[0] + s * g[1] + t * g[2]) % 2 == 0 for s in (1, -1) for t in (1, -1))
            hs = (sum(h) + lift) % 2
            order = "2" if (2 * hs) % 2 == 0 else "4 on spinors"
            key = (tuple(sorted(map(str, h))), lift)
            seen[key] = (order, tuple(sorted(map(small, g))), susy)
    for (h, lift), (o, g, s) in sorted(seen.items()):
        print(f"  h = ({', '.join(h)}){' with (-1)^F' if lift else ''}: order {o}; result ({', '.join(map(str, g))}); supersymmetry {s}")


def ladder():
    e3 = next(s for s in kac_list(3) if "E6" in components(element(s)[1]))
    V3 = element(e3)[0]
    for name, V, tab in (("order 3: E6 x SU(3) in both E8, turn (1,1,1)/3", V3, table("E6 (1,1,1)/3")), ("order 2 x 3: exp(2 pi i Y) in both E8, turn (1,1,2)/6", V8, table("E6 (1,1,2)/6"))):
        nm = "E6 (1,1,1)/3" if tab[3] == 3 else "E6 (1,1,2)/6"
        roots, net = left_nets(nm, V, V, np.zeros(8), tab)
        print(name, "| forces", " x ".join(components(roots)), "| net fields of one hand", sum(abs(x) for x in net.values()) // 2, "| values of net copies", sorted({abs(x) for x in net.values()}), "| anomaly", f"{check(setting(nm)[0], net):.1e}")
        for b, c in numbers(roots, net):
            print("    ", components(np.vstack([b, -b]))[0] if len(b) == 1 else f"rank {len(b)}", c)
    v = V8
    left = lambda x: " x ".join(components(ROOTS[abs(ROOTS @ x - np.round(ROOTS @ x)) < 1e-6]))  # noqa: E731
    print("powers of exp(2 pi i Y): g", left(v), "| g^2", left(2 * v), "| g^3", left(3 * v))
    print("order-6 pairs over E6 x SU(3) in both E8 that fit the turn (1,1,2)/6 on the E6 lattice (level matching, no further shift)")
    six = []
    for s in kac_list(6):
        x, r = element(s)
        if np.gcd.reduce(s) == 1 and left(2 * x) == "E6 x SU(3)":
            six.append((shell(E8V, x)[1].min(), " x ".join(components(r)), s))
    for a, b in itertools.combinations_with_replacement(sorted(six), 2):
        ok = abs(3 * (a[0] + b[0] - 2 / 3) - round(3 * (a[0] + b[0] - 2 / 3))) < 1e-6
        print("   ", "fits " if ok else "fails", f"{a[1]} | {b[1]}  left vacuum {-1 + (a[0] + b[0]) / 2:+.4f}")


if __name__ == "__main__":
    for x in ARGS or ["copies", "pair", "prime", "kac", "second", "ladder", "odd"]:
        print(f"== {x}")
        globals()[x]()
