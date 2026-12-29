# ruff: noqa: E501, E741, E731
r"""CORE-19: what belongs to the string and what to the way of writing it  (report core-invariant.md, R11060 to R11079)

  ten      the SO(16) x SO(16) string in D = 10: its seven sign gradings, i.e. every way to write it as (parent) / (order 2) that keeps SO(16)^2
  thirty2  M50 written from Spin(32)/Z2: fewest charge directions left still by the same operation, and energies of its sectors
  splits   exp(2 pi i Y) in one E8 as turns + shifts: every split of 5/12, one-line identity
  count    number of left states with the charges of a sector, level by level: its unique product form
  right    the 692-field string in its three writings: lowest right and left energy of every class of states that is in the string
  ways     the count "ways to close" in the three writings
  parents  left lattices E8 x E8 (or Spin(32)/Z2) that contain the same SU(6)^2 x SU(3)^2 x SU(2)^2
  copies   symmetries visible in each writing
Exact integers and fractions except right and copies (doubles, tolerances 1e-3 and 1e-6).  No scan.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python core_invariant.py ten | ... | all
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import gcd

H = F(1, 2)


# ---------------------------------------------------------------- 1. SO(16) x SO(16) and its parents
# classes of SO(2n): o = (0,0), v = (1,1), s = (1,0), c = (0,1)
NAME = {(0, 0): "o", (1, 1): "v", (1, 0): "s", (0, 1): "c"}
add = lambda a, b: tuple((x + y) % 2 for x, y in zip(a, b, strict=True))
WL = {"o": F(0), "v": H, "s": F(1), "c": F(1)}                              # lowest weight of an SO(16) class
ER = {"o": -H, "v": F(0), "s": F(0), "c": F(0)}                             # lowest right energy of an SO(8) class


def lab(x):
    """(left 1, left 2, right) names; the right entry is stored relative to the vector class"""
    return NAME[x[:2]] + NAME[x[2:4]], NAME[add(x[4:], (1, 1))]


def eL(x):
    return WL[lab(x)[0][0]] + WL[lab(x)[0][1]] - 1


def q(x):
    return (eL(x) - ER[lab(x)[1]]) % 1


def span(g):
    out = {(0,) * 6}
    for v in g:
        out |= {add(v, w) for w in out}
    return out


def ten():
    inv = {v: k for k, v in NAME.items()}
    el = lambda ab, r: inv[ab[0]] + inv[ab[1]] + add(inv[r], (1, 1))
    T = span([el("ss", "v"), el("os", "s"), el("vv", "c")])
    assert len(T) == 8 and all(q(x) == 0 for x in T)
    print("classes (left; right) of the string:", sorted(map(lab, T)))
    G = [x for x in itertools.product((0, 1), repeat=6)]
    b = lambda x, y: (q(add(x, y)) - q(x) - q(y)) % 1
    halves = {frozenset(y for y in T if b(x, y) == 0) for x in G}
    halves = [h for h in halves if len(h) == 4]
    assert len(halves) == 7
    for T0 in sorted(halves, key=lambda h: sorted(map(lab, h))):
        perp = [x for x in G if all(b(x, y) == 0 for y in T0)]
        rest = [x for x in perp if x not in T]
        new = [x for x in rest if q(x) == 0]
        P = set(T0) | set(new)
        turned = (T - T0) | {x for x in rest if q(x)}                       # sector of the operation before projections
        dim = 240 + sum({"os": 128, "so": 128, "vv": 256}.get(lab(x)[0], 0) for x in P if lab(x)[1] == "v")
        susy = any(lab(x)[0] == "oo" and lab(x)[1] in "sc" for x in P)
        tach = any(lab(x)[1] == "o" and eL(x) == -H for x in P)
        cur = {lab(x)[0] for x in P if lab(x)[1] == "v"}
        group = {240: "SO(16) x SO(16)", 368: "SO(16) x E8", 496: "SO(32)" if "vv" in cur else "E8 x E8"}[dim]
        still = {240: 16, 368: 8, 496: 0}[dim]                              # 16 - rank of the symmetric space (E8/SO(16): 8, SO(32)/SO(16)^2: 16)
        print(f"   parent {group:16s} supersymmetric {susy!s:5s} tachyon {tach!s:5s} | fewest charge directions still {still:2d} | operation's sector: lowest left {min(map(eL, turned))}, lowest right {min(ER[lab(x)[1]] for x in turned)}")
    print("   in the finished string: lowest left energy apart from the class of the vacuum:", min(eL(x) for x in T if lab(x)[0] != "oo"), "; lowest right energy:", min(ER[lab(x)[1]] for x in T))
    print("   E8 x E8 (oo+ss+os+so) and Spin(32)/Z2 (oo+ss+vv+cc) share oo+ss: the first is the second divided by -1 on the 16 charges, right side untouched; energy of that left sector", -F(24, 24) + F(16, 16))


# ---------------------------------------------------------------- 2. M50 from Spin(32)/Z2
def coset_theta(cosets, top):
    """{norm/2: number} for the union of Z^n cosets (list of (vector, None | 0 | 1)): x in Z^n + vector, n summing to even (0), odd (1)"""
    den = 144
    tot = Counter()
    for vec, par in cosets:
        poly = {(0, 0): 1}
        for a in vec:
            new = Counter()
            for n in range(-6, 7):
                e = (n + a) ** 2 / 2 * den
                assert e.denominator == 1
                if e > top * den:
                    continue
                for (x, p), m in poly.items():
                    if x + e <= top * den:
                        new[x + int(e), (p + n) % 2] += m
            poly = new
        for (x, p), m in poly.items():
            if p == par:
                tot[F(x, den)] += m
    return dict(sorted(tot.items()))


def e8(v, top):
    return coset_theta([(v, 0), (tuple(a + H for a in v), 0)], top)


def d16(v, top):
    return coset_theta([(v, 0), (tuple(a + H for a in v), 0)], top)


THIRD = (F(1, 3),) * 6 + (F(0),) * 2
VEC = (F(1),) + (F(0),) * 7
SPI = (H,) * 8
plus = lambda *v: tuple(sum(x) for x in zip(*v, strict=True))
mul = lambda k, v: tuple(k * x for x in v)
X8 = plus(THIRD, VEC)
X32 = plus(THIRD, SPI) + THIRD


def convolve(a, b, top):
    out = Counter()
    for x, m in a.items():
        for y, n in b.items():
            if x + y <= top:
                out[x + y] += m * n
    return dict(sorted(out.items()))


def thirty2():
    # eigenvalues of the operation on the 32: exponent k of exp(2 pi i k/6)
    want = Counter()
    for x in X32:
        for s in (x, -x):
            want[int(6 * s) % 6] += 1
    print("   the operation on the vector of SO(32), eigenvalue exp(2 pi i k/6): count", dict(sorted(want.items())))
    # a torus carried to itself = 16 coordinates permuted with signs. Negative cycle d: all 2d-th roots (no still direction).
    # Positive cycle d: a x (d-th roots) and conjugates (one still direction).
    pieces = {}
    for d in range(1, 17):
        if 6 % (2 * d) == 0:
            pieces[f"-{d}"] = (Counter(k * 6 // (2 * d) % 6 for k in range(2 * d)), 0, d)
        if 6 % d == 0:
            for a in range(6):
                c = Counter((s * (a + k * 6 // d)) % 6 for k in range(d) for s in (1, -1))
                pieces[f"+{d}[{a}]"] = (c, 1, d)
    uniq = {}
    for n, (c, s, d) in pieces.items():
        uniq.setdefault((tuple(sorted(c.items())), s, d), n)
    items = [(n, dict(c), s, d) for (c, s, d), n in uniq.items()]
    best = {}

    def rec(i, left, room, still, used):
        if room == 0:
            if not any(left.values()):
                best.setdefault(still, used)
            return
        if i == len(items):
            return
        n, c, s, d = items[i]
        k = 0
        while k * d <= room and all(left[x] >= k * m for x, m in c.items()):
            rec(i + 1, Counter({x: left[x] - k * c.get(x, 0) for x in range(6)}), room - k * d, still + k * s, [*used, (n, k)] if k else used)
            k += 1
    rec(0, Counter(want), 16, 0, [])
    print("   charge directions that can be left still when written from Spin(32)/Z2:", sorted(best), "; fewest with cycles", best[min(best)])
    # control: from E8 x E8 none is still.  Same count of invariant gauge bosons in both writings
    dim = lambda ang: 8 + sum(1 for r in e8_roots() if sum(x * y for x, y in zip(r, ang, strict=True)).denominator == 1)
    turn = [F(0), F(0)] + [F(1, 3)] * 3 + [F(2, 3)] * 3
    tr = {k: 0 for k in range(6)}
    for k in range(6):                                                      # trace on the 248 of -(thirds): 86/3-type classes
        tr[k] = {0: 248, 1: 1, 2: 5, 3: -8, 4: 5, 5: 1}[k]
    assert dim(X8) == sum(tr.values()) // 6 == 42 and len(turn) == 8
    print("   from E8 x E8: minus the turn of thirds in each block, no charge direction still (R11047); invariant dimension per block", dim(X8))
    print("   lowest left energy (space 2 still, torus 6 by thirds) of the sectors k = 1, 2, 3")
    for name, f in (("E8 x E8", lambda k: 2 * min(e8(mul(k, X8), 3))), ("Spin(32)/Z2", lambda k: min(d16(mul(k, X32), 3)))):
        print(f"     {name}:", [str(-1 + f(k) + (F(1, 3) if k % 3 else 0)) for k in (1, 2, 3)])
    print("   lowest right energy of the same sectors (sign of the spinors + thirds): 1:", -H + H, " 2:", -H + H, " 3 (the sign alone, class o of SO(8)):", -H)
    top = F(3)
    A = convolve(e8(X8, top), e8(X8, top), top)
    B = d16(X32, top)
    print("   states in sector 1 by charge norm / 2, E8 x E8 :", {str(x): m for x, m in list(A.items())[:6]})
    print("   states in sector 1 by charge norm / 2, SO(32)  :", {str(x): m for x, m in list(B.items())[:6]}, "equal:", A == B)


def e8_roots():
    out = [tuple(F(x) for x in v) for v in itertools.product((-1, 0, 1), repeat=8) if sum(x * x for x in v) == 2]
    return out + [tuple(F(x, 2) for x in v) for v in itertools.product((-1, 1), repeat=8) if sum(v) % 4 == 0]


# ---------------------------------------------------------------- 3. the splits of 5/12
def cycles(pts):
    """all ways to cut a set of phases (mod 1) into cycles of d points spaced by 1/d"""
    if not pts:
        yield []
        return
    a = min(pts)
    for d in range(1, len(pts) + 1):
        c = {(a + F(j, d)) % 1 for j in range(d)}
        if c <= pts:
            for r in cycles(pts - c):
                yield [sorted(c), *r]


def splits():
    """In SU(n) the element is conjugate to diag of n equally spaced phases x in (-1/2, 1/2); energy = sum x^2 / 2.
    A cycle of d of them: sum x^2/2 = d m^2/2 + (d^2 - 1)/(24 d), m = mean.  Second term = energy of the turn."""
    out, lists = Counter(), {}
    for n in (6, 3, 2):
        x = [F(2 * k + 1 - n, 2 * n) for k in range(n)]
        full = sum(t * t for t in x) / 2
        lists[n] = []
        for cut in cycles({t % 1 for t in x}):
            turn = sum(F(len(c) ** 2 - 1, 24 * len(c)) for c in cut)
            lists[n].append((sorted((len(c) for c in cut), reverse=True), turn, full - turn))
            back = [[t if t < H else t - 1 for t in c] for c in cut]
            mom = sum(F(len(c)) * (sum(c) / len(c)) ** 2 / 2 for c in back)
            wide = any(max(c) - min(c) != F(len(c) - 1, len(c)) for c in back)
            assert wide or mom == full - turn
        print(f"   SU({n}): energy {full}; cuts (cycles, energy of the turn, energy of the shift):", [(c, str(t), str(m)) for c, t, m in lists[n]])
    for a, b, c in itertools.product(lists[6], lists[3], lists[2]):
        out[a[1] + b[1] + c[1], a[2] + b[2] + c[2]] += 1
    assert all(x + y == F(5, 12) for x, y in out)
    print("   one E8:", sum(out.values()), "writings, always 5/12 =", ", ".join(f"{x} + {y}" for x, y in sorted(out)))
    print("   vacuum with two blocks: -1 + 5/12 + 5/12 =", -1 + F(5, 6))
    force = [F(5, 12) - F(5, 24), -F(2, 24), -F(1, 24)]
    cyc = [F(d - 1, 24 * d) for d in (6, 3, 2)]
    assert sum(force) == sum(cyc) == F(5, 12) - F(8, 24)
    print("   lightest state of one block, energy by surviving force SU(6), SU(3), SU(2):", [str(z) for z in force], "; by cycles 6, 3, 2:", [str(z) for z in cyc], "; both add 1/12")


# ---------------------------------------------------------------- 4. count of states and its product form
def product_form(series, step, top):
    """series {energy: number} = c x^e0 prod (1 - x^m)^(-a(m)), x = q^step -> c, e0, a(1..top) (exact)"""
    e0 = min(series)
    c = series[e0]
    s = [F(series.get(e0 + k * step, 0), c) for k in range(top + 1)]
    b = [F(0)] * (top + 1)                                                  # n s_n = sum b_j s_(n-j), b_j = sum over m | j of m a(m)
    for n in range(1, top + 1):
        b[n] = n * s[n] - sum(b[j] * s[n - j] for j in range(1, n))
    a = [F(0)] * (top + 1)
    for n in range(1, top + 1):
        a[n] = (b[n] - sum(m * a[m] for m in range(1, n) if n % m == 0)) / n
    return c, e0, a[1:]


def series(v, top):
    """states of one E8 with charges in E8 + v: charge vectors times eight free vibrations, energy above -8/24"""
    th = e8(v, top)
    osc = [1] + [0] * int(top + 1)
    for _ in range(8):
        for m in range(1, len(osc)):
            for n in range(m, len(osc)):
                osc[n] += osc[n - m]
    out = Counter()
    for x, m in th.items():
        for n, k in enumerate(osc):
            if x + n <= top:
                out[x + n] += m * k
    return dict(sorted(out.items()))


def towers(a, N=6):
    """exponents a(m) that depend only on gcd(m, N) -> numbers of towers with steps D/N (D | N)"""
    assert all(a[m - 1] == a[gcd(m, N) - 1] for m in range(1, len(a) + 1)), "not of this form"
    D = [d for d in range(1, N + 1) if N % d == 0]
    t = {}
    for d in D:
        t[d] = a[d - 1] - sum(t[x] for x in t if d % x == 0)
    return {F(d, N): int(x) for d, x in t.items()}


def count():
    import numpy as np
    from core_check import V8
    Y8 = tuple(F(float(x)).limit_denominator(144) for x in V8)
    assert np.allclose([float(x) for x in Y8], V8)
    top = F(5)
    for name, v in (("exp(2 pi i Y)", Y8), ("minus the turn of thirds (M50)", X8)):
        s = series(v, top)
        e0 = min(s)
        n = int((top - e0) * 6)
        c, e0, a = product_form(s, F(1, 6), n)
        t = towers(a)
        print(f"   {name}: numbers by level (steps of 1/6) {[s.get(e0 + F(k, 6), 0) for k in range(9)]}, checked to level {n}/6")
        print(f"      = {c} x product of free towers; number of towers by step {dict((str(k), x) for k, x in t.items())}; -sum(towers x step)/24 = {-sum(k * x for k, x in t.items()) / 24} = {e0} - 8/24")
        assert -sum(k * x for k, x in t.items()) / 24 == e0 - F(8, 24)
        w = {}
        for k in t:
            space = {"exp": {F(1): 8}, "min": {F(1): -1, F(1, 3): 3}}[name[:3]]   # E6 torus and space still / space still and torus by thirds
            w[k] = 2 * t[k] + space.get(k, 0)
        print("      whole left side, two blocks with space and torus:", {str(k): x for k, x in w.items()}, "; terms of the vacuum:", {str(k): str(-x * k / 24) for k, x in w.items()}, "sum", -sum(k * x for k, x in w.items()) / 24)
    st = [1] + [0] * 6
    for d in (1, 2, 3, 6):                                                  # two towers of each step d/6, in units of 1/6
        for _ in range(2):
            for m in range(d, 7, d):
                for n in range(m, 7):
                    st[n] += st[n - m]
    print("   whole left side with exp(2 pi i Y), no E6 charge: 36 x", st, "=", [36 * x for x in st], "at energies -1/6, 0, 1/6, ...")
    print("   first step = (sum of steps) / 24:", {k: str(v) for k, v in {"24 towers of 1": F(24, 24), "8 x (1 + 1/2)": 8 * (1 + H) / 24, "2 x (1 + 1/2 + 1/3 + 1/6)": 2 * (1 + H + F(1, 3) + F(1, 6)) / 24}.items()})
    print("   Dirichlet: a product of (1 - x^m)^(-a(m)) fixes every a(m), so the towers are unique")
    f = lambda d: F(1, d)
    print("   other face, trace of the phase exp(2 pi i Y) on the untwisted states: towers", {d: -t for d, t in {1: 3, 2: -1, 3: -1, 6: -1}.items()}, "per block; at each of the four ends of its modular group (widths 1, 2, 3, 6) vacuum x width =", [str(-f(d) * d) for d in (1, 2, 3, 6)])


# ---------------------------------------------------------------- 5. right and left energies of the finished string
def right():
    import numpy as np
    from core_check import E8V, V8, right_theta, shell, turn_shift
    left = {}
    for k in range(6):
        y, n = shell(E8V, k * V8, 2.0)
        z = np.round(6 * (y @ V8) - 6 * k * float(V8 @ V8)).astype(int) % 6
        for ph, x in zip(z, n, strict=True):
            left[k, int(ph)] = min(left.get((k, int(ph)), 9.), round(float(x) / 2, 6))
    allowed = {}
    for (k, p1), a in left.items():
        for (k2, p2), b in left.items():
            if k == k2:
                key = (k, (p1 + p2) % 6)
                allowed[key] = min(allowed.get(key, 9), a + b)
    for turn, n in (((1, 1, 2), 6), ((1, 2, 3), 6), ((1, 4, 5), 12)):
        vac = {}
        for k in range(1, n // 2 + 1):
            vac[k] = str(-H + sum(min(F(k * t, n) % 1, -F(k * t, n) % 1) for t in turn) / 2)
        u = turn_shift(turn, n)[0][0][0]
        th = right_theta(turn, n, u)
        seen, ghost = Counter(), Counter()
        for (_k, _c, _b, lev, kind, _r0), m in th.items():
            (seen if kind in "vs" else ghost)[F(lev, 24)] += m
        print(f"   {turn}/{n}: sector vacua before projections {vac}")
        print(f"      states of the finished string: lowest right energy {min(seen)}, levels {[str(x) for x in sorted(seen)[:4]]}")
        full = {(k, c, b) for k, c, b, _, kind, _ in th if kind in "vs"}
        assert min(seen) == 0 and len(full) == 108                          # every class of the left side (sector, E6 class, phase) has a partner
    lows = sorted({F(x - 1).limit_denominator(144) for (k, _), x in allowed.items() if k})
    print("   left energies of the charge classes of the turned sectors (same left side in the three writings):", [str(x) for x in lows[:6]])
    print("   the class with left -1/6 (a 6 of each SU(6)) needs right energy -1/6 + whole number and none is negative: at least 5/6, a massive state")


# ---------------------------------------------------------------- 6. ways to close
def ways():
    from core_three import SPIN, plane
    from core_three import ways as W
    for N, turn in ((6, (0, 1, 1, 2)), (6, (0, 1, 2, 3)), (12, (0, 1, 4, 5)), (3, (0, 1, 1, 2)), (3, (0, 0, 1, 2))):
        kept, e = 0, F(0)
        for (a, b), (s, u) in itertools.product(W(N), SPIN):
            if any((F(a * k, N) + s).denominator == 1 and (F(b * k, N) + u).denominator == 1 for k in turn):
                continue
            kept += 1
            e += sum(plane(F(a * k, N), s) for k in turn)
        print(f"   {turn}/{N}: ways {kept}, negative energy {-e}, 24 x {-e} / {kept} = {24 * -e / kept}")
    print("   steps by powers: (1,1,2)/6 -> order 2: 4 still, order 3: 2; (1,2,3)/6 -> order 2: 4, order 3: 4; both together 2")
    print("   left element: orders 1, 2, 3, 6 -> (1 + 2)(1 + 3) = 12 ways, energies 1 x 1, 2 x 1/2, 3 x 1/3, 6 x 1/6: total 4, still 24 x 4 / 12 = 8 (two of space, six charges of E6)")


# ---------------------------------------------------------------- 7. left lattices with the same forces
def parents():
    """classes (a, b, c) of SU(6) x SU(3) x SU(2), twice; weights a(6-a)/12, b(3-b)/6... ; even self-dual gluings of order 36"""
    M = (6, 3, 2, 6, 3, 2)
    w = lambda x: sum(F(x[i] * (6 - x[i]), 12) + (F(1, 3) if x[i + 1] else 0) + F(x[i + 2], 4) for i in (0, 3))
    dims = {0: 1, 1: 6, 2: 15, 3: 20, 4: 15, 5: 6}
    G = list(itertools.product(*map(range, M)))
    iso = [x for x in G if w(x).denominator == 1]
    ad = lambda x, y: tuple((p + r) % m for p, r, m in zip(x, y, M, strict=True))

    def gen(gs):
        S = {(0,) * 6}
        while True:
            N = {ad(s, g) for s in S for g in gs} | S
            if N == S:
                return frozenset(S)
            S = N
    two = [x for x in iso if any(x) and ad(x, x) == (0,) * 6]
    three = [x for x in iso if any(x) and ad(ad(x, x), x) == (0,) * 6]
    A = {S for p in itertools.combinations(two, 2) if len(S := gen(p)) == 4 and all(w(x).denominator == 1 for x in S)}
    B = {S for p in itertools.combinations(three, 2) if len(S := gen(p)) == 9 and all(w(x).denominator == 1 for x in S)}
    top = F(8, 3)

    @lru_cache(None)
    def theta(n, a):
        """vectors of the class a of SU(n) by norm / 2"""
        poly = {(F(0), 0): 1}
        for _ in range(n):
            new = Counter()
            for (x, t), m in poly.items():
                for k in range(-3, 4):
                    y = x + (k - F(a, n)) ** 2 / 2
                    if y <= top:
                        new[y, t + k] += m
            poly = new
        return {x: m for (x, t), m in poly.items() if t == a}

    @lru_cache(None)
    def block(a, b, c):
        return convolve(convolve(theta(6, a), theta(3, b), top), theta(2, c), top)

    res, counts = Counter(), {}
    for a, b in itertools.product(A, B):
        S = {ad(x, y) for x in a for y in b}
        roots = 2 * (30 + 6 + 2)
        for x in S:
            if w(x) == 1:
                roots += dims[x[0]] * dims[x[3]] * 3 ** ((x[1] > 0) + (x[4] > 0)) * 2 ** (x[2] + x[5])
        # the element: the class (1,0,0,1,0,0) up to signs; sector = S + element, energies of its 36 classes
        sec = sorted(w(ad(x, (1, 0, 0, 1, 0, 0))) for x in S)
        res[roots, min(sec) - 1, tuple(str(z) for z in sorted(set(sec)))] += 1
        tot = Counter()
        for x in S:
            y = ad(x, (1, 0, 0, 1, 0, 0))
            for z, m in convolve(block(*y[:3]), block(*y[3:]), top).items():
                tot[z] += m
        glue = [{i for i in range(6) if x[i]} for x in S if w(x) == 1]      # which factors are joined into one simple group
        block0 = {0}
        for _ in range(6):
            block0 = block0.union(*(g for g in glue if g & block0))
        kind = "E8 x E8" if len(block0) == 3 else "Spin(32)/Z2"
        counts.setdefault(tuple(sorted(tot.items())), Counter())[kind] += 1
    print("   gluings:", sum(res.values()))
    for (r, e, s), m in sorted(res.items()):
        print(f"   {m} with {r} roots; sector of a 6 of each SU(6): lowest left energy {e}, class weights {s}")
    print("   different counts of charge vectors by norm in that sector, up to norm / 2 =", top, ":", len(counts), "; parents", [dict(c) for c in counts.values()])
    for c in counts:
        print("      ", {str(x): m for x, m in c[:8]})


# ---------------------------------------------------------------- 8. visible symmetries
def copies():
    import numpy as np
    from core_check import R6, S6
    B = np.linalg.qr(S6.T)[0]
    S = S6 @ B
    R = np.round(R6 @ B, 9)
    refl = [np.eye(6) - np.outer(s, s) for s in S]
    G = np.linalg.inv(S @ S.T)
    key = lambda g: tuple(np.round(S @ g @ S.T @ G).astype(int).ravel())
    seen, front = {key(np.eye(6)): np.eye(6)}, [np.eye(6)]
    while front:
        nxt = []
        for g in front:
            for r in refl:
                h = g @ r
                k = key(h)
                if k not in seen:
                    seen[k] = h
                    nxt.append(h)
        front = nxt
    W = np.array(list(seen.values()))
    assert len(W) == 51840 and len(R) == 72
    for turn, n in (((1, 1, 2), 6), ((1, 2, 3), 6), ((1, 4, 5), 12)):
        want = [sum(2 * np.cos(2 * np.pi * k * t / n) for t in turn) for k in range(1, n)]
        P = np.broadcast_to(np.eye(6), W.shape)
        ok = np.ones(len(W), bool)
        for k in range(1, n):
            P = P @ W
            ok &= np.abs(np.trace(P, axis1=1, axis2=2) - want[k - 1]) < 1e-6
        g = W[np.nonzero(ok)[0][0]]
        C = W[np.abs(W @ g - g @ W).max((1, 2)) < 1e-6]
        ev, U = np.linalg.eig(g)
        dims = {}
        ph = np.round(np.angle(ev) / (2 * np.pi) * n).astype(int) % n
        for t in sorted(set(ph)):
            Q = np.linalg.qr(U[:, ph == t])[0]
            chi = np.trace(Q.conj().T @ C @ Q, axis1=1, axis2=2)
            dims[int(t)] = (int((ph == t).sum()), round(float((abs(chi)**2).mean())))
        comm = np.abs(np.einsum("aij,bjk->abik", C, C) - np.einsum("bij,ajk->abik", C, C)).max((2, 3)) < 1e-6
        print(f"   {turn}/{n}: symmetries of E6 that keep the glue and commute with the turn {len(C)}, commuting among themselves {bool(comm.all())}; eigenvalue -> (planes' directions, irreducible pieces) {dims}")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    for f in (ten, thirty2, splits, count, right, ways, parents, copies):
        if what in ("all", f.__name__):
            print("==", f.__name__)
            f()
