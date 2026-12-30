# ruff: noqa: E501, E741
r"""core-m1law: the law 24 + 2, 8 + 2, 8 - 6 + 2 told with M1 = 551D40AD725A beside M56  (report core-m1law.md, R13120 to R13139)

M1 = lattice with left part E6 + 8 A2 (rank 22) and right part 3 A2, divided by two operations:
  A (order 6): right turn (1, 1, -2)/6, left exchange nu of two pairs of A2 planes together with the phases of h;   B (order 3): right turn (1, -1, 0)/3, left phases of s.
classes : the classes A^m B^n: right turn and lowest right energy, lowest left energy (before projection), and where each stored massless field lives; every field is checked against the lattice and the energy of its class
planes  : energy of one direction and of one plane, term by term
balance : for the operations of order 6 that turn the three planes (A, AB, AB^2; M56): 1 + 6 d1 + 3 d2 + 2 d3 = space + zeros, d = depth of the lowest left level that survives in the class of g, g^2, g^3
          M1: from the exact theta sums of the insertion (1, g), moved to the other classes by SL(2, Z) and read as Fourier coefficients.  M56: lattice vectors and phases (program of core-check56)
law     : colour and weak representations of M1 and M56 with their net numbers; prices of the sextets at levels (1, 1) and (2, 2)
four    : symmetries of the glue code of M1 and what they do to the four exchanged planes
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts CORE_DATA=<folder with the stored data> python core_m1law.py classes | planes | balance | law | four       (all together about a minute)
"""
import itertools
import json
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

import a2cubed_lattices as al
import numpy as np

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parents[1] / "data"))
KEY = "551D40AD725A"
NAMES = {(3, 2, 1): "Q", (-3, 1, -4): "u", (-3, 1, 2): "d", (1, 2, -3): "L", (1, 1, 6): "e"}
frac = lambda x, d=144: Q(float(x)).limit_denominator(d)                     # noqa: E731


def data(name):
    return json.loads((DATA / name).read_text())


class M1:
    def __init__(self):
        m = next(m for m in data("a2cubed_wide.json")["models"] if m["key"] == KEY)
        self.lat = list(al.cases().values())[int(m["case"])]
        self.h, self.s = np.array(m["432 h"]) / 432, np.array(m["432 s"]) / 432
        self.f = data(f"a2cubed_{KEY}_fields.json")

    def shift(self, m, n):
        """left shift of the class A^m B^n (A^2 = phases of 2 h + chi)"""
        v = m * self.h + (m // 2) * self.lat.chi + n * self.s
        return v if m % 2 == 0 else v @ self.lat.PI

    def low(self, m, n, top=2.):
        """left levels below zero, before projection: {energy: states}"""
        x, no = (self.lat.dual_points if m % 2 == 0 else self.lat.proj_dual_points)(self.shift(m, n), top)
        e0 = Q(-1) if m % 2 == 0 else Q(-3, 4)
        c = Counter(e0 + frac(v / 2) for v in no)
        assert all(abs(float(frac(v / 2)) - v / 2) < 1e-6 for v in no)
        return dict(sorted((e, k) for e, k in c.items() if e < 0)), min(c, default=None)

    def inside(self, m, n, p):
        """is the charge p a momentum of the class?"""
        if m % 2 == 0:
            z = self.lat.ip(p - self.shift(m, n), self.lat.L)
        else:
            z = self.lat.ip(p - self.shift(m, n), self.lat.I)
        return np.abs(z - np.round(z)).max() < 1e-4


def turn(m, n):
    return tuple(min(x % 1, -x % 1) for x in (Q(m, 6) + Q(n, 3), Q(m, 6) - Q(n, 3), Q(-m, 3)))


def name(a, b, w, y):
    """from the dominant weight (a, b; w; 6Y), ours: Q = (1, 0; 1; 1)"""
    r = {(0, 0): 1, (1, 0): 3, (0, 1): -3, (1, 1): 8, (2, 0): 6, (0, 2): -6}[a, b]
    return r, w + 1, y


def labels(M):
    """(a, b, w, 6Y) of every stored field; the stored colour is the opposite of ours"""
    f = M.f
    G, q = np.array(f["gram"], float), np.array([x["charge"] for x in f["fields"]]) / 432
    r, y = np.array(f["sm roots a, b, w"]) / 432, np.array(f["6Y functional (6 q gram y / 432)"])
    n = np.einsum("ij,jk,ik->i", r, G, r)
    lab = np.c_[2 * q @ G @ r.T / n, 6 * q @ G @ y]
    assert np.abs(lab - lab.round()).max() < 1e-4
    lab = lab.round().astype(int) * [-1, -1, 1, 1]
    return q, lab, (2 / n).round(6), 2 * y @ G @ y


def classes():
    M = M1()
    q, lab, lev, ky = labels(M)
    print("lattice", M.lat.kinds, "; exchange of blocks", M.lat.perm, "signs", M.lat.sign, "; left directions still", int(np.trace(M.lat.nu) + 22) // 2, "of 22, moved", int(22 - np.trace(M.lat.nu)) // 2, "; plus 2 of space")
    print("levels", lev.tolist(), "k_Y", round(float(ky), 6))
    here = defaultdict(list)
    odd = np.array([f["odd"] for f in M.f["fields"]]) / 432                   # part of the momentum along the four exchanged directions (even classes only)
    q = q + odd
    for i, f in enumerate(M.f["fields"]):
        m, n = f["n"]
        assert m % 2 == 0 or not odd[i].any()
        # the stored label is that of the fermion: the charge may be that of the class or of its inverse
        ok = [s for s in (1, -1) if M.inside(s * m % 6, s * n % 3, q[i])]
        assert ok, (i, f["n"])
        e = Q(-1 if m % 2 == 0 else Q(-3, 4)) + frac(q[i] @ M.lat.gram @ q[i] / 2, 144)
        assert e <= 0 and (2 * e if m % 2 else e).denominator == 1, (i, f["n"], e)
        k = min((m, n), (-m % 6, -n % 3))
        here[k].append((i, e, ok))
    done = set()
    for m, n in itertools.product(range(6), range(3)):
        k = min((m, n), (-m % 6, -n % 3))
        if k in done:
            continue
        done.add(k)
        t = turn(*k)
        er = Q(-1, 2) + sum(t) / 2
        low, first = M.low(*k)
        c = Counter()
        for i, _, _ in here[k]:
            a, b, w, y = lab[i]
            if min(a, b, w) >= 0:
                c[name(a, b, w, y)] += 1
        sm = Counter()
        for (r, w, y), x in c.items():
            if (r, w, y) in NAMES:
                sm[NAMES[r, w, y]] += x
            elif (r if abs(r) in (1, 8) else -r, w, -y) in NAMES:
                sm["anti-" + NAMES[r if abs(r) in (1, 8) else -r, w, -y]] += x
            else:
                sm[{(1, 1, 0): "neutral", (8, 1, 0): "octet", (1, 3, 0): "weak triplet"}[int(r), int(w), int(y)]] += x
        osc = Counter(str(-e) for _, e, _ in here[k])
        print(f"A^{k[0]} B^{k[1]}: right turn ({', '.join(map(str, t))}), planes still {t.count(0) + 1}, right start {er}; left start {first}, below zero {({str(e): x for e, x in low.items()})}; fields {len(here[k])}, left oscillators used {dict(osc)}; {dict(sm)}")


def planes():
    B = lambda x: Q(-1, 24) + x * (1 - x) / 4                                 # noqa: E731    one real boson whose modes start at x (its partner direction at 1 - x)
    print("one direction: boson, fermion of the surface (half-integer modes when the direction is still), sum; and the plane = -1/8 + t/2")
    for t in (Q(0), Q(1, 6), Q(1, 3), Q(1, 2)):
        b, f = B(t), -B((t + Q(1, 2)) % 1)
        assert 2 * (b + f) == Q(-1, 8) + t / 2
        print(f"   t = {t}: {b} {f} = {b + f}; plane {2 * (b + f)}")
    print("left: still", B(Q(0)), "; exchanged and odd", B(Q(1, 2)), "; class with the exchange: 20 x", B(Q(0)), "+ 4 x", B(Q(1, 2)), "=", 20 * B(Q(0)) + 4 * B(Q(1, 2)))
    print("still direction by class, divided by the order: ", [str(Q(w, 24 * 6)) for w in (6, 3, 2, 1)], "sum", Q(12, 24 * 6), "; space over the 12 ways: 2 x 12/24 =", Q(2 * 12, 24))


# ---------- the balance ----------
class Theta:
    """sum over I (vectors of L fixed by the exchange) of e(p.V) q^(p^2/2), as a finite sum of products of A2 sums"""

    def __init__(self, M, V):
        L = M.lat
        self.pieces, orbs = [], sorted({tuple(sorted({i, L.perm[i]})) for i in range(len(L.kinds))})
        VI = V @ L.PI
        pair = lambda i, x: float(np.r_[np.zeros(L.off[i]), x, np.zeros(22 - L.off[i] - len(x))] @ L.gram @ VI)     # noqa: E731
        w1 = np.array([2, 1]) / 3
        for o in orbs:
            i = o[0]
            if L.kinds[i] == "6":
                e = np.eye(6)
                th = np.array([1, 2, 2, 3, 2, 1.])                            # highest root of E6 (order 1..6 = 1, 2, 3, 4, 5, 6 of Bourbaki)
                pl = [(e[0], e[2]), (e[4], e[5]), (e[1], -th)]
                C = al.cartan("6")
                assert all(np.array_equal(np.array([[x @ C @ y for y in p] for x in p]), al.A2) for p in pl)
                opt = defaultdict(list)
                for k in itertools.product(range(3), repeat=3):
                    x = sum(k[j] * (w1[0] * pl[j][0] + w1[1] * pl[j][1]) for j in range(3))
                    for c in range(3):
                        if np.abs(x - c * al.GEN["6"] - np.round(x - c * al.GEN["6"])).max() < 1e-9:
                            opt[c].append(k)
                assert sorted(map(len, opt.values())) == [3, 3, 3]
                self.pieces.append((1, [tuple(pair(i, r) for r in p) for p in pl], dict(opt), i))
            else:
                f = len(o)                                                    # an exchanged pair: vectors (x, nu x), twice the norm, V.(x, nu x) = 2 V.x because V is fixed
                assert f == 2 or L.sign[i] == 1
                self.pieces.append((f, [tuple(f * pair(i, r) for r in np.eye(2))], {c: [(c,)] for c in range(3)}, i))
        words = al.span3(L.code)
        img = np.zeros_like(words)
        for i in range(len(L.kinds)):
            img[:, L.perm[i]] = L.sign[i] * words[:, i] % 3
        self.words = words[(img == words).all(1)]
        x = np.arange(-16, 17)
        self.a, self.b = (z.ravel() for z in np.meshgrid(x, x, indexing="ij"))

    def a2(self, c, v, tau):
        x, y = self.a + 2 * c / 3, self.b + c / 3
        n = x * x - x * y + y * y
        return np.exp(2j * np.pi * (x * v[0] + y * v[1])) @ np.exp(2j * np.pi * np.outer(n, tau))

    def __call__(self, tau):
        T = [{c: sum(np.prod([self.a2(k, v, f * tau) for k, v in zip(ks, pl, strict=True)], axis=0) for ks in opt) for c, opt in ch.items()} for f, pl, ch in ((f, pl, ch) for f, pl, ch, _ in self.pieces)]
        return sum(np.prod([t[int(w[i])] for t, (_, _, _, i) in zip(T, self.pieces, strict=True)], axis=0) for w in self.words)


def eta(tau):
    out = np.exp(2j * np.pi * tau / 24)
    for n in range(1, 200):
        out = out * (1 - np.exp(2j * np.pi * n * tau))
    return out


def m1_levels(M, m, n):
    """{class power k: {left energy: coefficient}} below zero for g = A^m B^n (m odd): Fourier series of (c tau + d) F(gamma tau), F = Theta / (eta^16 eta(2 tau)^4), weight -1"""
    th = Theta(M, M.shift(m, n))
    F = lambda t: th(t) / (eta(t)**16 * eta(2 * t)**4)                        # noqa: E731
    out = {}
    for k, (a, b, c, d) in {0: (1, 0, 0, 1), 1: (0, -1, 1, 0), 2: (1, 0, 2, 1), 3: (1, 0, 3, 1)}.items():
        N, y, width = 72, .8, {0: 1, 1: 6, 2: 3, 3: 2}[k]
        x = np.arange(N) / N * width - (d / c + width / 2 if k else 0)        # centred where gamma tau is highest
        r = []
        for yy in (y, y * 1.15):
            t = x + 1j * yy
            G = (c * t + d) * F((a * t + b) / (c * t + d))
            r1 = (c * (t[:1] + width) + d) * F((a * (t[:1] + width) + b) / (c * (t[:1] + width) + d)) / G[0]
            assert abs(abs(r1[0]) - 1) < 1e-6, ("period", r1)
            off = float(np.angle(r1[0])) / (2 * np.pi * width)                # levels = off + whole / width
            z = np.fft.fft(G * np.exp(-2j * np.pi * off * x)) / N                 # moduli only: the origin of x is a phase
            r.append({frac(off + j / width): z[j % N] * np.exp(2 * np.pi * (off + j / width) * yy) for j in range(-width, 1)})
        assert all(abs(abs(r[0][e]) - abs(r[1][e])) < 1e-5 * max(1, abs(r[0][e])) for e in r[0]), (k, r)
        out[k] = {e: round(float(abs(v)), 4) for e, v in r[0].items() if abs(v) > 1e-4}
    return out


def add(tag, d):
    parts = [Q(1), 6 * d[0], 3 * d[1], 2 * d[2]]
    print(f"   {tag}: depths g, g^2, g^3 = {[str(x) for x in d]}; {' + '.join(map(str, parts))} = {sum(parts)} = space 1 + zeros {sum(parts) - 1}")


def balance():
    M = M1()
    for m, n in ((1, 0), (1, 1), (1, 2)):
        l = m1_levels(M, m, n)
        g2, g3 = turn(2 * m, 2 * n % 3), turn(3 * m, 3 * n % 3)
        print(f"M1, g = A^{m} B^{n}, right turn {tuple(map(str, turn(m, n)))}; g^2 {tuple(map(str, g2))}, g^3 {tuple(map(str, g3))}")
        for k, x in l.items():
            print(f"      class g^{k}, left levels up to zero that survive:", {str(e): v for e, v in x.items()})
        assert min(l[0]) == -1
        add("balance", [-min((e for e in l[k] if e < 0), default=Q(0)) for k in (1, 2, 3)])
    m56()


def m56():
    import core_check56 as cc
    cc.DATA = DATA
    S = cc.String(data("core_check56_input.json"))
    T = {(m, c): c * S.g + m * S.W for m in (1, 2, 3) for c in (range(3) if m < 3 else (0,))}
    r = S.near(list(T.values()), Q(1999, 1000))
    d = []
    print("M56, one operation of order 6, right turn (1, 1, 2)/6, no left turn")
    for m in (1, 2, 3):
        lev = {}
        for (k, _), (p, den, no, dn) in zip(T, r, strict=True):
            if k != m:
                continue
            WC = np.array(S.W @ cc.C, dtype=object)
            for v, z in zip(p, no, strict=True):
                e = Q(int(z), dn) / 2 - 1
                ph = {1: 0, 2: 3, 3: 2}[m] * sum(Q(int(a), den) * b for a, b in zip(v, WC, strict=True))
                a = lev.setdefault(e, [0, 0j])
                a[0] += 1
                a[1] += np.exp(2j * np.pi * float(ph % 1))
        lev = {e: (x, round(float(abs(z)), 3)) for e, (x, z) in sorted(lev.items())}
        print(f"      class g^{m}: left energy: (states, |sum of phases|)", {str(e): x for e, x in lev.items()})
        d.append(-min((e for e, (_, z) in lev.items() if z > 1e-2), default=Q(0)))
    add("balance", d)


# ---------- the sentence of the law ----------
def law():
    M = M1()
    _, lab, _, _ = labels(M)
    c = Counter(map(tuple, lab.tolist()))
    three = [(1, 0), (-1, 1), (0, -1)]
    W = {1: Counter({(0, 0): 1}), 3: Counter(three), -3: Counter((-a, -b) for a, b in three)}
    W[8] = Counter((a + x, b + y) for a, b in W[3] for x, y in W[-3]) - Counter({(0, 0): 1})
    W[6] = Counter(tuple(np.add(*p).tolist()) for p in itertools.combinations_with_replacement(three, 2))
    W[-6] = Counter({(-a, -b): k for (a, b), k in W[6].items()})
    out = Counter()
    for r, top in ((8, (1, 1)), (6, (2, 0)), (-6, (0, 2)), (3, (1, 0)), (-3, (0, 1)), (1, (0, 0))):
        for w in (3, 2, 1, 0):
            for y in {k[3] for k in c}:
                z = c[*top, w, y]
                if z > 0:
                    out[r, w + 1, y] += z
                    for (a, b), k in W[r].items():
                        for j in range(w + 1):
                            c[a, b, w - 2 * j, y] -= z * k
    assert not any(c.values()), "whole representations"
    print("M1, left-handed, (colour, weak, Y): copies", {f"({r}, {w}, {Q(y, 6)})": k for (r, w, y), k in sorted(out.items())}, "| components", sum(abs(r) * w * k for (r, w, _), k in out.items()))
    conj = lambda r, w, y: (r if r in (1, 8) else -r, w, -y)                  # noqa: E731
    net = {k: v - out[conj(*k)] for k, v in out.items() if v > out[conj(*k)] and k != conj(*k)}
    print("   net:", {f"({r}, {w}, {Q(y, 6)})": k for (r, w, y), k in net.items()})
    print("   sextets", out[6, 1, 0] + sum(v for (r, *_), v in out.items() if abs(r) == 6), "; net octets", sum(v for (r, *_), v in net.items() if r == 8), "; octets, weak triplets", sum(v for (r, *_), v in out.items() if r == 8), sum(v for (_, w, _), v in out.items() if w == 3))
    print("   left quarks - left antiquarks (components with colour 3 and 3bar):", sum(v * w * (r > 0 or -1) for (r, w, _), v in net.items() if abs(r) == 3), "; antiquark doublets, all and net:", out[-3, 2, -1], net.get((-3, 2, -1), 0))
    print("M56, from the numbers stored in core-check56: net Q, u, d, L, e = 3 each; colour levels one: no octet and no sextet of matter fits")
    for k in (1, 2):
        kY = Q(5, 3) * k
        co, we = {3: Q(4, 3) / (3 + k), 8: Q(3) / (3 + k), 6: Q(10, 3) / (3 + k)}, {1: Q(0), 2: Q(3, 4) / (2 + k), 3: Q(2) / (2 + k)}
        fit = {r: k >= {3: 1, 8: 2, 6: 2}[r] for r in co}
        print(f"   level {k}: quark {co[3]}, octet {co[8]}, sextet {co[6]} (allowed: {fit[6]}); weak doublet {we[2]}; Q = {co[3] + we[2] + Q(1, 36) / kY}; sextet doublet with Y = 1/6 = {co[6] + we[2] + Q(1, 36) / kY}, without Y {co[6] + we[2]}; sextet singlet with Y = -1/3 = {co[6] + Q(1, 9) / kY}")
    print("   sextet at colour level 2 with a doublet at weak level 1, without Y:", Q(2, 3) + Q(1, 4))


def four():
    """symmetries of the glue code (permutations of the 8 A2 blocks and signs, sign of the E6 block) that commute with the exchange"""
    L = M1().lat
    code, n = {tuple(int(x) for x in w) for w in al.span3(L.code)}, len(L.kinds)
    form = [{"6": 2, "2": 1}[k] for k in L.kinds]
    print("words by (E6 used, number of A2 used):", dict(Counter((int(w[0] != 0), sum(x != 0 for x in w[1:])) for w in code)), "; norms of the glue", sorted(Counter(Q(2, 3) * sum(f for x, f in zip(w, form, strict=True) if x) for w in code).items()))
    gen = [tuple(int(x) for x in w) for w in L.code]
    found = []

    def go(i, perm, sign):
        if i == n:
            found.append((tuple(perm), tuple(sign)))
            return
        for j in range(n):
            if j in perm or L.kinds[j] != L.kinds[i]:
                continue
            for s in (1, 2):
                p, z = [*perm, j], [*sign, s]
                # partial test: the images of the generators restricted to the blocks reached must extend to words
                part = [{p[a]: z[a] * w[a] % 3 for a in range(i + 1)} for w in gen]
                if all(any(all(c[b] == v for b, v in q.items()) for c in code) for q in part):
                    go(i + 1, p, z)
    go(0, [], [])
    nu = (tuple(L.perm), tuple(x % 3 for x in L.sign))
    mul = lambda f, g: (tuple(g[0][f[0][i]] for i in range(n)), tuple(f[1][i] * g[1][f[0][i]] % 3 for i in range(n)))      # noqa: E731    first f, then g
    ok = [f for f in found if all(tuple((lambda im: [im[b] for b in range(n)])({f[0][a]: f[1][a] * w[a] % 3 for a in range(n)})) in code for w in gen)]
    com = [f for f in ok if mul(f, nu) == mul(nu, f)]
    moved = [i for i in range(n) if L.perm[i] != i]
    pairs = sorted({tuple(sorted((i, L.perm[i]))) for i in moved})
    act = Counter(tuple(f[0][i] for i in moved) for f in com)
    print("symmetries of the code", len(ok), "; that commute with the exchange", len(com), "; exchanged planes", moved, "pairs", pairs)
    print("   images of the four exchanged planes:", dict(act), "; the colour pair goes to the weak pair:", any(set(f[0][i] for i in pairs[0]) == set(pairs[1]) for f in com))
    orb = {frozenset(f[0][i] for f in ok) for i in range(1, n)}
    print("   A2 blocks that the whole code symmetry mixes:", [sorted(o) for o in orb])
    M = M1()
    e = np.eye(2)
    for i, j in pairs:
        print("   pair", (i, j), "phases of h on the simple roots:", [str(frac(float(x @ al.A2 @ M.h[L.off[b]:L.off[b] + 2]) % 1)) for b in (i, j) for x in e], "of s:", [str(frac(float(x @ al.A2 @ M.s[L.off[b]:L.off[b] + 2]) % 1)) for b in (i, j) for x in e])


if __name__ == "__main__":
    for c in sys.argv[1:] or ("classes", "planes", "balance", "law", "four"):
        print("==", c)
        globals()[c]()
