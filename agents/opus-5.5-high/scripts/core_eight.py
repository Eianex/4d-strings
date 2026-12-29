# ruff: noqa: E501, E741, E731
r"""CORE-27: 24 = 8 + 16, about the string or about the way of writing it?  (report core-eight.md, R11220 to R11239)

  writings  exp(2 pi i Y) in both E8: how many of the 24 left directions stay still in each way of writing it
  sums      the 30 elliptic rotations of E8: net number of towers and sum of the cycle lengths, always 0 and 0 per block (8 and 24 in all)
  equal     cycle patterns of 24 with 8 cycles and the same number of each length
  shapes    every pattern of 24 with 8 cycles whose first quantum pays the vacuum energy
  pairs     the 465 pairs of elliptic elements: which counts have only positive towers, and which of them have a massless first quantum
  five      the order 5 string: E8 x E8 x A4 | A4, turn (0,0,1,2)/5, its tachyons
  nine      the pattern 3^8: turn (1,2,4)/9, equal energy below zero on both sides
  four      the pattern 2^4 4^4: (SU(8) x SU(2)) in both E8, turn (1,2,3)/8 on D6, a complete string (engine of core_join.py)
  quarks    the same for quarks, leptons and Higgs fields of M30 and M51 in their stored readings
  matter    Y + Y, M51 and M30: lowest left energy of each class and the quantum that makes each massless field
Exact fractions except four and matter (doubles, tolerance 1e-5).  No search.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_eight.py writings | ... | all
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as F

import numpy as np


def show(m):
    return " ".join(f"{d}^{m[d]}" for d in sorted(m) if m[d])


def vac(m):
    """lowest energy of the towers m = {cycle length d: number}: a tower of step 1/d starts at -1/(24 d)"""
    return -sum(F(k, 24 * d) for d, k in m.items())


# ---------------------------------------------------------------- the writings
def cuts(n):
    """partitions of n equally spaced phases into equally spaced cycles: list of cycle lengths"""
    out = set()

    def rec(rest, got):
        if not rest:
            out.add(frozenset(got))
            return
        x = min(rest)
        for d in (d for d in range(1, n + 1) if n % d == 0):
            c = frozenset((x + n // d * j) % n for j in range(d))
            if c <= rest:
                rec(rest - c, [*got, c])
    rec(frozenset(range(n)), [])
    return out


def writings():
    one = Counter(sum(len(p) - 1 for p in t) for t in itertools.product(cuts(6), cuts(3), cuts(2)))
    print("   one E8:", sum(one.values()), "writings; charge directions left still:", dict(sorted(one.items())))
    two = Counter()
    for (a, x), (b, y) in itertools.product(one.items(), repeat=2):
        two[8 + a + b] += x * y
    print("   both E8 and the 8 vibrations of space and torus:", sum(two.values()), "writings; left directions still:", dict(sorted(two.items())))
    print("   same in all: forces of rank 16 in the E8 blocks and 22 in all; left minus right directions 24 - 8 = 16; lowest left energy -1/6")


# ---------------------------------------------------------------- towers of the elliptic elements
def phi(n):
    """cyclotomic polynomial as cycles {d: exponent}, prod (x^d - 1)^exponent"""
    def mu(k):
        r, p = 1, 2
        while k > 1:
            if k % p == 0:
                k //= p
                if k % p == 0:
                    return 0
                r = -r
            p += 1
        return r
    return Counter({d: mu(n // d) for d in range(1, n + 1) if n % d == 0 and mu(n // d)})


def times(*ms):
    out = Counter()
    for m in ms:
        for d, k in m.items():
            out[d] += k
    return Counter({d: k for d, k in out.items() if k})


A = lambda n: Counter({n + 1: 1, 1: -1})
neg = lambda d: Counter({2 * d: 1, d: -1})
D = lambda n, k=0: times(neg(n - 1 - k), neg(k + 1))
P = lambda *ns: times(*map(phi, ns))
ELL = {
    "E8": P(30), "E8(a1)": P(24), "E8(a2)": P(20), "E8(a3)": P(12, 12), "E8(a4)": P(18, 6), "E8(a5)": P(15), "E8(a6)": P(10, 10), "E8(a7)": P(12, 6, 6), "E8(a8)": P(6, 6, 6, 6),
    "E7+A1": times(P(2, 18), A(1)), "E7(a2)+A1": times(P(2, 6, 12), A(1)), "E7(a4)+A1": times(P(2, 6, 6, 6), A(1)), "E6+A2": times(P(3, 12), A(2)), "E6(a2)+A2": times(P(3, 6, 6), A(2)),
    "D8": D(8), "D8(a1)": D(8, 1), "D8(a2)": D(8, 2), "D8(a3)": D(8, 3), "D6+2A1": times(D(6), A(1), A(1)), "D5(a1)+A3": times(D(5, 1), A(3)), "D4+4A1": times(D(4), *[A(1)] * 4),
    "2D4": times(D(4), D(4)), "2D4(a1)": times(D(4, 1), D(4, 1)), "A8": A(8), "A7+A1": times(A(7), A(1)), "A5+A2+A1": times(A(5), A(2), A(1)), "2A4": times(A(4), A(4)), "4A2": times(*[A(2)] * 4),
    "2A3+2A1": times(A(3), A(3), A(1), A(1)), "8A1": times(*[A(1)] * 8)}
FREE = Counter({1: 8})


def value(m, z):
    return np.prod([(z**d - 1.)**k for d, k in m.items()])


def sums():
    assert len(ELL) == 30
    for m in ELL.values():
        # degree 8, no eigenvalue 1: sum of d x exponent = 8, sum of exponents = 0
        assert sum(d * k for d, k in m.items()) == 8 and sum(m.values()) == 0
    print("   all 30: net towers 0, sum (length x number) 8 per block; with the 8 free vibrations the left side has 8 net towers and total length 24")


def equal():
    for k in range(1, 9):
        if 8 % k:
            continue
        for s in itertools.combinations(range(1, 25), k):
            if 8 // k * sum(s) == 24:
                m = Counter(dict.fromkeys(s, 8 // k))
                n = np.lcm.reduce(s)
                full = [d for d in range(1, n + 1) if n % d == 0] == list(s)
                e = vac(m)
                print(f"   {show(m):18s} order {n:2d}  all divisors {full!s:5s}  vacuum {e!s:7s} order x vacuum {e * int(n)!s:6s} first quantum {F(1, max(s))}  pays it: {-e == F(1, max(s))}")


def parts(n, k, top):
    if k == 0:
        if n == 0:
            yield ()
        return
    for x in range(min(top, n - k + 1), 0, -1):
        if x * k < n:
            break
        for r in parts(n - x, k - 1, x):
            yield (x, *r)


def shapes():
    for cyc in (24, 8):
        a = [Counter(p) for p in parts(24, cyc, 24)]
        ok = [m for m in a if -vac(m) == F(1, max(m))]
        print(f"   24 strands in {cyc} cycles: {len(a)} patterns; first quantum = - vacuum in {len(ok)}:", [show(m) for m in ok])
    a = [Counter(p) for k in range(1, 25) for p in parts(24, k, 24)]
    ok = Counter()
    for m in a:
        if -vac(m) == F(1, max(m)):
            ok[sum(m.values()), show(m), max(m)] += 1
    print(f"   any number of cycles: {len(a)} patterns; the condition holds in {len(ok)}:")
    for (n, s, x) in sorted(ok, reverse=True):
        print(f"      {n:2d} cycles  {s:18s} 1/{x}")


def pairs():
    good, n = [], 0
    for (a, x), (b, y) in itertools.combinations_with_replacement(ELL.items(), 2):
        n += 1
        m = times(FREE, x, y)
        assert sum(m.values()) == 8 and sum(d * k for d, k in m.items()) == 24
        if min(m.values()) > 0:
            good.append((vac(m), a, b, m))
    print(f"   {n} pairs; only positive towers in {len(good)}:")
    for e, a, b, m in sorted(good, key=lambda t: t[0]):
        print(f"      {a:9s} + {b:9s} {show(m):26s} vacuum {e!s:8s} first quantum {F(1, max(m))!s:5s} {'<- massless with one quantum' if -e == F(1, max(m)) else ''}")


# ---------------------------------------------------------------- strings
def five():
    """Lattice E8 + E8 + A4 | A4 ; SO(8).  The turn is the shift rho/5 of the right A4.  Exact fractions."""
    n = 5
    V = tuple(F(x, 5) for x in (2, 1, 0, -1, -2))                           # SU(5) part of the element in one E8 (rho/5 of one A4), and u
    dot = lambda a, b: sum(x * y for x, y in zip(a, b, strict=True))
    v = (F(0), F(0), F(1, 5), F(-3, 5))
    V2 = 2 * dot(V, V)                                                      # 2/5 + 2/5 would be the regular element; the node of mark 5 has norm 4/5
    assert V2 == F(4, 5)
    G2 = 2 * V2 - dot(V, V) - dot(v, v)
    print("   level matching: order x G^2 / 2 =", n * G2 / 2)
    for k in range(1, 5):
        EL = -1 + 2 * F(2, 5)
        t = [F(min(k * a % 5, -k * a % 5), 5) for a in (1, 2)]
        ER = -F(1, 2) + sum(t) / 2
        print(f"   class {k}: lowest left energy {EL}, turn {tuple(map(str, t))}, lowest right energy {ER}")
    # sector 1, explicit state: P = (V1, V2, 0 | u ; r + v), r = (0,0,0,1)
    r = (F(0), F(0), F(0), F(1))
    w = tuple(a + b for a, b in zip(r, v, strict=True))
    phase = 2 * V2 - dot(V, V) - dot(w, v) - G2 / 2
    mL, mR = 2 * V2 / 2 - 1, dot(V, V) / 2 + dot(w, w) / 2 - F(1, 2)
    print(f"   lightest state of class 1: left {mL}, right {mR}, phase {phase} (whole = it survives); 5 x 5 = 25 copies per class, energy below zero: tachyon")
    print("   still planes: 2 of 4, so 4 transverse directions, D = 6; supersymmetry needs +-1 +-2 = 0 modulo 5 or 10 for the two angles in fifths:", any((a + 2 * b) % 5 == 0 for a in (1, -1) for b in (1, -1)))


def nine():
    """3^8: SU(9) in both E8, turn (1,2,4)/9 on E6 (right only)."""
    G2 = 2 * F(8, 9) - F(14, 27) - F(1 + 4 + 25, 81)                         # u^2 / 2 = sum t (1 - t) / 2 = 7/27, v = (1,2,-5)/9
    print("   level matching: order x G^2 / 2 =", 9 * G2 / 2, "; left", -1 + F(8, 9), "; right", -F(1, 2) + F(1 + 2 + 4, 18), "; supersymmetry possible:", any((a + 2 * b + 4 * c) % 9 == 0 for a, b, c in itertools.product((1, -1), repeat=3)))


def four():
    from core_check import DUAL8, E8V, HIGH, shell
    from core_join import components, content, string, tachyon, zeros
    from core_join import show as tell
    marks = [1, *np.round(HIGH @ DUAL8.T).astype(int)]
    for i, m in enumerate(marks):
        w, r = zeros([int(j == i) for j in range(9)])
        if m == 4 and "SU(8)" in components(r):
            break
    u, v = np.array([1, 2, 3, 2, 4, 0]) / 8, np.array([0, 1, 2, -3]) / 8
    print("   element of order", m, "in both E8, leaves", " x ".join(components(r)), "; right turn (0,1,2,3)/8")
    for k in range(1, 5):
        e = shell(E8V, k * w)[1].min()
        t = [min(k * a % 8, -k * a % 8) / 8 for a in (1, 2, 3)]
        print(f"   class {k}: lowest left energy, no torus charge {e - 1:+.4f}; free right energy {-.5 + sum(t) / 2:+.4f}")
    res = string(w, w, u, v, 8)
    f, net = tell(res)
    print("   right energy below zero in the string:", tachyon(u, v, 8))
    for x, n in sorted(content(f, res[1]).items()):
        print(f"      {n} {x}")


# ---------------------------------------------------------------- how chiral matter pays
def pay(name, V, currents, low, matter):
    """currents: roots r of the left lattice; matter: [(class, p, copies)] massless; low: {class: {energy: states}}"""
    print(f"   {name}: phases of the {len(currents)} charged forces of the starting lattice, in sixths:", dict(sorted(Counter((np.round(6 * currents @ V).astype(int) % 6).tolist()).items())))
    for a in sorted(low):
        ps = [(p, n) for c, p, n in matter if c == a]
        how = Counter()
        for p, n in ps:
            q = 2 - currents @ p                                              # (p - r)^2 / 2 - 1 = 1 - r.p, p^2 = r^2 = 2
            e = q - 1
            how[str(F(float(-e.min())).limit_denominator(72)) if e.min() < -1e-6 else "0"] += n
        lv = {str(F(x).limit_denominator(72)): low[a][x] for x in sorted(low[a])[:4]}
        print(f"      class {a}: lowest levels {lv}; massless chiral states {sum(n for _, n in ps)}, by the largest single force quantum that makes them: {dict(sorted(how.items()))}")


def net_of(ch):
    """[(class, p)] of all left-handed fields -> those without an opposite, by total charge"""
    key = lambda p: tuple((np.round(72 * p) + 0.).astype(int).tolist())
    n = Counter(key(p) for _, p in ch)
    left, out = {k: max(0, m - n[tuple(-x for x in k)]) for k, m in n.items()}, []
    for a, p in ch:
        if left[key(p)] > 0:
            left[key(p)] -= 1
            out.append((a, p, 1))
    return out


def matter():
    import json
    from pathlib import Path

    import sixth_lattices_engine as Q
    from core_families import YY, ZERO, Net, right
    from core_families_h import e6_elements
    from core_families_states import build, chirals
    from nosusy_e6_engine import vec
    from nosusy_e6_engine import vectors as part
    from sixth_susy_engine import chirals as chirals6
    row = json.loads((Path(__file__).resolve().parent.parent / "data" / "core_families_h.json").read_text())[271]
    X = {k[2]: k for k in e6_elements()}
    for name, S in (("Y + Y", Net([YY, YY, ZERO]).net(right()[0])), ("M51", build(*map(tuple, row["h"][:2]), X[row["h"][2][2]], row["t"]))):
        r = S.points(0, 0, 2)
        ch = chirals(S)
        low = {a: Counter(np.round((np.concatenate([S.points(a, c, 2, exact=False) for c in range(3)])**2).sum(1) / 2 - 1, 5).tolist()) for a in range(4)}
        pay(name, S.v, r, low, net_of([(c[0], c[1]) for c in ch]))
    sh = (0, 23, 37, 3, 15)
    L = Q.E.Left("E6E6E6A2A2")
    V = vec(L, sh)

    def coset(a, cls):
        out = []
        for w in [w for w, j in L.star if j in cls]:
            y, no = np.zeros((1, 0)), np.zeros(1)
            for t, i, g in zip(L.types, sh, w, strict=True):
                x, n, _ = part(t, i, g, a)
                p, q = np.nonzero(no[:, None] + n[None] < 2 + 1e-6)
                y, no = np.c_[y[p], x[q]], no[p] + n[q]
            out.append(y)
        return np.vstack(out)
    r = coset(0, (0,))
    r = r[np.abs((r * r).sum(1) - 2) < 1e-5]
    low = {a: Counter(np.round((coset(a, (0, 1, 2))**2).sum(1) / 2 - 1, 5).tolist()) for a in range(4)}
    pay("M30", V, r, low, net_of([(c[0], c[1]) for c in chirals6(L, sh)]))


def quarks():
    """The same for the fields of the known kinds.  M51 needs core_level2_*.py (branch core-level2) in the path."""
    import json
    from pathlib import Path

    from sixth_susy_yukawa import Model
    data = Path(__file__).resolve().parent.parent / "data"

    def line(name, f, cls, P, r):
        c = Counter((int(a), str(F(float(max(0., (r @ p).max() - 1))).limit_denominator(72))) for a, p in zip(cls, P, strict=True))
        print(f"   {name} {f:3s}", ", ".join(f"{n} in class {a} pay {q}" for (a, q), n in sorted(c.items())))
    d = json.loads((data / "sixth_susy.json").read_text())["strings"][0]
    assert d["V"] == [0, 23, 37, 3, 15]
    M = Model("e6", tuple(d["V"]), d["c"], d["w"], d["Y"])
    zero = [w for w, j in M.L.star if j == 0]
    from nosusy_e6_engine import combine
    r = np.vstack([combine(M.L, d["V"], w, 0, 2.)[0] for w in zero])
    r = r[np.abs((r * r).sum(1) - 2) < 1e-5]
    assert len(r) == 228
    for f, i in M.at.items():
        if len(i):
            line("M30", f, M.K[i], M.P[i], r)
    try:
        from core_level2_best import reading
        from core_level2_orders import load
        from core_level2_scan import components
    except ImportError:
        print("   M51: core_level2_*.py not in the path")
        return
    S, _, M = load(json.loads((data / "core_families_h.json").read_text())[271])
    *_, g, lab = reading(S, M)
    r = S.points(0, 0, 2)
    for f, i in components(lab, g).items():
        if len(i):
            line("M51", f, M.a[i], M.P[i], r)


if __name__ == "__main__":
    ARGS = sys.argv[1:]
    sys.argv = sys.argv[:1]
    for name in ("writings", "sums", "equal", "shapes", "pairs", "five", "nine", "four", "matter", "quarks") if ARGS in ([], ["all"]) else ARGS:
        print(f"== {name}", flush=True)
        globals()[name]()
