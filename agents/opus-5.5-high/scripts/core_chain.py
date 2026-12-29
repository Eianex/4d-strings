"""CORE-40 (core-chain): small exact checks for the law 26 -> 10 -> 4 stated once.

turns  : which (dimension, turn) survive S + O + T + P + C (names in the report)
copies : phases of the four internal spinor states of each hand, order 4 against 2 x 3
six    : a D = 6 string with sign x third and no tachyon, one left class at -1/3 (control)
lines  : order 4 with Wilson lines of order 2, how many independent ones keep C
All phases are exact integers; run with one of the names or `all`.
"""

import itertools
import random
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd

import numpy as np


def psi(n):
    """Ways to close: n times the product of (1 + 1/p)."""
    out = F(n)
    for p in range(2, n + 1):
        if n % p == 0 and all(p % q for q in range(2, p)):
            out *= 1 + F(1, p)
    return int(out)


# ---------------------------------------------------------------- turns
def admissible(planes, order):
    """Turns (whole turns kept mod 2) of the inner planes, none still, with a power = pure sign."""
    found = set()
    for k in itertools.combinations_with_replacement(range(1, order), planes):
        for extra in (0, 1):  # one whole turn more = the sign of the spinors
            t = [F(x, order) for x in k]
            t[0] += extra
            for m in range(1, order + 1):
                mt = [m * x for x in t]
                if all(x.denominator == 1 for x in mt):
                    if sum(mt) % 2 == 1 and order % (2 * m) == 0:
                        # up to reversing a plane: angle x ~ 1 - x (the sign is tracked by m)
                        key = tuple(sorted(min(x % 1, 1 - x % 1) for x in t))
                        found.add((2 * m, key))
                    break
    return sorted(found)


def euler(n):
    return sum(gcd(i, n) == 1 for i in range(1, n + 1))


def crystal(planes, key):
    """A lattice of rank 2*planes needs whole cyclotomic blocks."""
    need = 0
    for d, c in Counter(x.denominator for x in key).items():
        block = max(1, euler(d) // 2)
        if c % block:
            return False
        need += c
    return need == planes


def turns():
    print("ways to close:", {n: psi(n) for n in range(1, 14)})
    for dim in (10, 8, 6, 4):
        s, planes = dim - 2, (10 - dim) // 2
        top = F(24, s)
        orders = [n for n in range(2, 13, 2) if psi(n) <= top]
        print(f"D = {dim}: still {s}, inner planes {planes}, ways <= {top}, even orders {orders}")
        if planes == 0:
            print("   nothing to turn: the sign alone, order 2")
            continue
        for n in orders:
            for right, key in admissible(planes, n):
                if crystal(planes, key):
                    print(f"   order {n}: turn {tuple(str(x) for x in key)}, right order {right}")


# ---------------------------------------------------------------- copies
def copies():
    for name, t in (
        ("order 4, half turns", (F(1, 2),) * 3),
        ("order 2 x 3, thirds", (F(1, 3),) * 3),
    ):
        hand = defaultdict(list)
        for s in itertools.product((1, -1), repeat=3):
            phase = sum(F(a, 2) * x for a, x in zip(s, t, strict=True)) % 1
            hand[np.prod(s)].append(str(phase))
        print(name, {("+" if h > 0 else "-"): sorted(v) for h, v in hand.items()})
    odd = 256
    third_odd = F(9 - 1, 2)  # traces 9 (third) and 1 (both): odd part = (9 - 1)/2
    n1 = (odd - third_odd) / 3
    print(f"ceiling, step 3: sign-odd weights {odd} = {n1 + third_odd} + {n1} + {n1}")
    print("largest |p|^2 of a massless weight at a fixed point: thirds 4/3, halves 5/4, both < 2")


# ---------------------------------------------------------------- E8 tools
def e8_vectors(norm):
    """E8 vectors with |v|^2 = norm (<= 4), doubled to stay whole."""
    out = []
    for v in itertools.product((-4, -2, 0, 2, 4), repeat=8):
        if sum(x * x for x in v) == 4 * norm and sum(v) % 4 == 0:
            out.append(v)
    for v in itertools.product((-3, -1, 1, 3), repeat=8):
        if sum(x * x for x in v) == 4 * norm and sum(v) % 4 == 0:
            out.append(v)
    return np.array(out, dtype=np.int64)


SHELL = {}


def shells():
    if not SHELL:
        SHELL[0] = np.zeros((1, 8), dtype=np.int64)
        SHELL[2] = e8_vectors(2)
        SHELL[4] = e8_vectors(4)
        assert (len(SHELL[2]), len(SHELL[4])) == (240, 2160)
    return np.concatenate([SHELL[0], SHELL[2], SHELL[4]])


def minimal(u, n):
    """Shortest representative of u/(2n) modulo E8; u is whole, returns (vector, |.|^2 * 4n^2)."""
    pts = shells()[1:] * n
    u = np.array(u, dtype=np.int64)
    while True:
        w = u + pts
        q = (w * w).sum(1)
        i = int(q.argmin())
        if q[i] >= (u * u).sum():
            return u, int((u * u).sum())
        u = w[i]


def coset(u, n, top):
    """All vectors of u/(2n) + E8 with |.|^2 <= top, as whole vectors over 2n (u minimal)."""
    w = np.array(u) + shells() * n
    q = (w * w).sum(1)
    return w[q <= top * 4 * n * n]


MARKS = (2, 3, 4, 6, 5, 4, 3, 2)  # Bourbaki order; the affine node has mark 1


def fundamental():
    """Fundamental weights of E8 (Bourbaki), doubled."""
    h = F(1, 2)
    simple = [[h, -h, -h, -h, -h, -h, -h, h], [1, 1, 0, 0, 0, 0, 0, 0]]
    for i in range(6):
        v = [0] * 8
        v[i], v[i + 1] = -1, 1
        simple.append(v)
    a = np.array([[float(x) for x in v] for v in simple])
    w = np.linalg.inv(a).T * 2
    out = np.rint(w).astype(np.int64)
    assert np.allclose(out, w)
    return out


def elements(n):
    """One shift u/(2n) for every element of E8 with g^n = 1 (Kac), with its Kac labels."""
    w = fundamental()
    out = []
    for s in itertools.product(*(range(n // m + 1) for m in MARKS)):
        rest = n - sum(a * b for a, b in zip(s, MARKS, strict=True))
        if rest >= 0:
            out.append(((rest,) + s, np.array(s) @ w))
    return out


def norm(u, n):
    return F(minimal(u, n)[1], 4 * n * n)


# ---------------------------------------------------------------- D = 6 control
def six():
    """D = 6, sign x third in two planes, third class at -1/3 on the left: no tachyon."""
    n = 6
    table = []
    for lab, u in elements(n):
        table.append((lab, u, norm(u, n), norm(2 * u, n), norm(3 * u, n)))
    print("elements of one E8 with g^6 = 1:", len(table))
    good = [t for t in table if t[4] == 1]  # g^3 leaves SO(16)
    pairs = [
        (x, y)
        for x, y in itertools.combinations_with_replacement(good, 2)
        if x[2] + y[2] == F(14, 9) and x[3] + y[3] == F(8, 9)
    ]
    print("pairs with left energies (g, g^2, g^3) = (0, -1/3, 0):", len(pairs))
    for x, y in pairs:
        spectrum6(x, y)


def spectrum6(x, y):
    n = 6
    v = np.array([0, 0, F(1, 3), F(2, 3)], dtype=object)  # third in two planes and the sign
    U = np.concatenate([minimal(x[1], n)[0], minimal(y[1], n)[0]])
    V2 = F(int(U @ U), 144)
    v2 = sum(a * a for a in v)
    if (V2 - v2) * 6 % 2:
        print("   level fails", V2)
        return
    states = Counter()  # (weight, hand) -> number of 6D Weyl spinors
    forces = 16
    spin = [r for r in itertools.product([F(a, 2) for a in range(-9, 5, 2)], repeat=2)]
    osc = set()
    lowest = {}
    for k in range(6):
        Uk = [minimal(k * U[:8], n)[0], minimal(k * U[8:], n)[0]]
        shift = k % 3 != 0
        zero = -1 + (F(2, 9) if shift else 0)
        lowest[k] = zero + F(int(Uk[0] @ Uk[0] + Uk[1] @ Uk[1]), 288)
        top = -2 * zero
        a, b = coset(Uk[0], n, top), coset(Uk[1], n, top)
        qa, qb = (a * a).sum(1), (b * b).sum(1)
        for i in range(len(a)):
            for j in np.nonzero(qa[i] + qb <= top * 144)[0]:
                P = np.concatenate([a[i], b[j]])
                P2 = F(int(P @ P), 144)
                left = -zero - P2 / 2  # oscillator level needed
                if left not in ((0, F(1, 3), F(2, 3)) if shift else (0, 1)):
                    continue
                base = F(int(P @ U), 144) - F(k, 2) * (V2 - v2)
                if not shift and left == 1:
                    base_osc = [(0, 16), (F(1, 3), 2), (F(2, 3), 2)]  # Cartan; torus planes
                elif left == 0:
                    base_osc = [(0, 1)]
                else:
                    base_osc = None
                if k == 0 and left == 0 and base % 1 == 0:
                    forces += 1
                for r in spin:
                    q = [r[0] + k * v[2], r[1] + k * v[3]]
                    want = F(1, 2) if not shift else F(1, 18)
                    if q[0] ** 2 + q[1] ** 2 != want:
                        continue
                    ph = base - q[0] * v[2] - q[1] * v[3]
                    hand = 1 if (r[0] + r[1]) % 2 == 1 else -1
                    if base_osc is None:
                        # one oscillator of frequency 1/3: phase x fixed by the g^2 condition
                        sol = [z for z in (F(1, 3), F(2, 3)) if (2 * (ph + z)) % 1 == 0]
                        if len(sol) != 1:
                            continue
                        osc.add((k, left, hand, sol[0]))
                        assert left == F(1, 3)
                        mult = 2 * ((ph + sol[0]) % 1 == 0)
                    else:
                        mult = sum(m for z, m in base_osc if (ph + z) % 1 == 0)
                    if mult:
                        states[(tuple(P), hand)] += mult * (9 if shift else 1)
    right = {}
    for k in range(6):  # lowest right energy of each class, world-sheet vector states
        best = []
        for r in itertools.product(range(-5, 3), repeat=2):
            for t in (0, 1):
                if (r[0] + r[1] + t) % 2:
                    q2 = t + (r[0] + k * v[2]) ** 2 + (r[1] + k * v[3]) ** 2
                    best.append(q2 / 2 - F(1, 2) + (F(2, 9) if k % 3 else 0))
        right[k] = str(min(best))
    print("   lowest right energies", right)
    print("  ", x[0], y[0], "lowest left energies", {k: str(e) for k, e in lowest.items()})
    plus = sum(c for (p, h), c in states.items() if h > 0)
    minus = sum(c for (p, h), c in states.items() if h < 0)
    neutral = {h: states[((0,) * 16, h)] for h in (1, -1)}
    print(f"   forces of the two E8: {forces}; fermions + {plus}, - {minus}; neutral {neutral}")
    rng = np.random.default_rng(1)
    P = np.array([p for (p, h) in states]) / 12.0
    c = np.array([h * m for (p, h), m in states.items()], dtype=float)
    ratios = []
    for _ in range(4):
        z = rng.normal(size=16)
        q = P @ z
        ratios.append((c @ q**4) / ((z @ z) * (c @ q**2)))
    print("   sum q^4 / (|x|^2 sum q^2) in four random directions:", np.round(ratios, 9))
    back = max(abs(states[(tuple(-a for a in p), h)] - m) for (p, h), m in list(states.items()))
    print("   largest difference between a weight and its opposite at equal hand:", back)


# ---------------------------------------------------------------- order 4 with lines
def lines(seed=0, tries=3000):
    n = 4
    w2 = fundamental()  # doubled weights; a basis of E8
    combos = np.array(list(itertools.product((0, 1), repeat=8)), dtype=np.int64)
    half = combos @ w2  # doubled lattice vectors; A = lambda/2, over 2n = 8 this is 2 * half
    fours = [(lab, minimal(u, n)[0]) for lab, u in elements(n) if norm(2 * u, n) == 1]
    print(
        "E8 elements of order 4 whose square leaves SO(16):",
        [(lab, str(norm(u, n))) for lab, u in fours],
    )
    tab = {}
    for lab, u in fours:
        tab[lab] = np.array([minimal(u + 2 * h, n)[1] for h in half])  # over 64
    lam2 = (half * half).sum(1) // 4  # |lambda|^2
    rng = random.Random(seed)
    for (la, ua), (lb, ub) in itertools.combinations_with_replacement(fours, 2):
        base = tab[la][0] + tab[lb][0]
        if base < 80 or (base - 48) % 32:
            continue
        tot = tab[la][:, None] + tab[lb][None, :]
        q = (lam2[:, None] + lam2[None, :]) % 4 == 0
        good = q & (tot >= 80) & ((tot - 48) % 32 == 0)
        g = set((int(i) << 8) | int(j) for i, j in zip(*np.nonzero(good), strict=True)) - {0}
        level = int((q & ((tot - 48) % 32 == 0)).sum())
        best = 0
        items = sorted(g)
        for _ in range(tries):
            span, cand, dim = [0], items, 0
            while cand:
                x = rng.choice(cand)
                span = span + [s ^ x for s in span]
                dim += 1
                here = set(span)
                cand = [c for c in cand if c not in here and all((c ^ s) in g for s in span if s)]
            if dim > best:
                best = dim
        energy = F(int(base), 128) - F(5, 8)
        print(f"   base {la} {lb}: energy {energy}, level-matched lines {level - 1}")
        print(f"      lines keeping C {len(g)}, most independent ones found {best}")
        for count, samples in ((0, 200), (3, 400), (5, 600), (6, 1500)):
            families4(np.concatenate([ua, ub]), half, items, rng, count, samples)


def families4(V, half, items, rng, count, samples):
    """Net quark doublets of order-4 strings with `count` independent lines, random subspaces."""
    n = 4
    shells()
    good = set(items)
    z = np.zeros((1, 8), dtype=np.int64)
    roots = np.concatenate(
        [
            np.concatenate([SHELL[2], np.repeat(z, 240, 0)], 1),
            np.concatenate([np.repeat(z, 240, 0), SHELL[2]], 1),
        ]
    )  # over 2
    U2 = [minimal(2 * V[:8], n)[0], minimal(2 * V[8:], n)[0]]
    sign = []
    a, b = coset(U2[0], n, 2), coset(U2[1], n, 2)
    qa, qb = (a * a).sum(1), (b * b).sum(1)
    for i in range(len(a)):
        for j in np.nonzero(qa[i] + qb == 128)[0]:
            sign.append(np.concatenate([a[i], b[j]]))
    sign = np.array(sign)  # over 8
    assert len(sign) == 256
    vec = {x: np.concatenate([half[x >> 8], half[x & 255]]) for x in items}
    # vec = lambda over 2, and the line is A = lambda/2
    vec[0] = np.zeros(16, dtype=np.int64)
    V2 = int(V @ V)
    assert V2 == 80
    fixed = {}

    def point(x):
        if x not in fixed:
            u = V + 2 * vec[x]
            c = [minimal(u[:8], n)[0], minimal(u[8:], n)[0]]
            a, b = coset(c[0], n, F(5, 4)), coset(c[1], n, F(5, 4))
            qa, qb = (a * a).sum(1), (b * b).sum(1)
            got = [
                np.concatenate([a[i], b[j]])
                for i in range(len(a))
                for j in np.nonzero(qa[i] + qb == 80)[0]
            ]
            fixed[x] = np.array(got, dtype=np.int64).reshape(-1, 16)
        return fixed[x]

    hist, groups, inside, bad = Counter(), Counter(), Counter(), 0
    done = 0
    under_v = roots[(roots @ V) % 16 == 0]
    whole = np.array([vec[x] for x in items])
    pool = []
    while done < samples:
        if done % 10 == 0:  # a random SU(3) x SU(2) left by V; keep only lines that respect it
            while True:
                a1 = under_v[rng.randrange(len(under_v))]
                b1 = under_v[(under_v @ a1) == -4]
                if not len(b1):
                    continue
                b1 = b1[rng.randrange(len(b1))]
                c1 = under_v[((under_v @ a1) == 0) & ((under_v @ b1) == 0)]
                if len(c1):
                    break
            c1 = c1[rng.randrange(len(c1))]
            ok = ((whole @ np.array([a1, b1, c1]).T) % 8 == 0).all(1)
            pool = [x for x, y in zip(items, ok, strict=True) if y]
        span, cand = [0], pool
        basis = []
        while cand and len(basis) < count:
            x = rng.choice(cand)
            basis.append(x)
            span = span + [t ^ x for t in span]
            here = set(span)
            cand = [c for c in cand if c not in here and all((c ^ t) in good for t in span if t)]
        if len(basis) < count:
            continue
        done += 1
        lam = np.array([vec[x] for x in basis] or [vec[0]])  # A = lam / 4 in true units
        ok = ((roots @ lam.T) % 8 == 0).all(1)
        ph = (roots @ V) % 16  # p.V = ph / 16
        gauge = roots[ok & (ph == 0)] * 4  # over 8
        plus = [(roots[ok & (ph == 12)] * 4, 4), (roots[ok & (ph == 4)] * 4, -4)]
        two = (2 * (lam @ V)) % 32  # 2 V.A = two / 32
        oks = ((sign @ lam.T - two) % 32 == 0).all(1)
        phs = (sign @ V) % 64
        plus += [(sign[oks & (phs == 48)], 4), (sign[oks & (phs == 16)], -4)]
        for x in span:
            w = point(x)
            plus += [(w, -(2 ** (6 - count))), (-w, 2 ** (6 - count))]
        W = np.concatenate([a for a, _ in plus])
        c = np.concatenate([np.full(len(a), k) for a, k in plus])
        d = (W @ np.array([a1, b1, c1]).T) // 16  # Dynkin labels; W over 8, roots over 2
        inside[abs(int(c[(d[:, 0] == 1) & (d[:, 1] == 0) & (d[:, 2] == 1)].sum()))] += 1
        bad += int(c[(d[:, 0] == 1) & (d[:, 1] == 0)].sum()) != 0
        comps = simple_factors(gauge)
        groups[" ".join(sorted(f"{r}:{k}" for r, k, _ in comps))] += 1
        three = [s for r, k, s in comps if (r, k) == (2, 6)]
        weak = [s for r, k, s in comps if (r, k) == (1, 2)]
        for t in three:
            d = (W @ t.T) // 64
            net3 = int(c[(d[:, 0] == 1) & (d[:, 1] == 0)].sum())
            bad += net3 != 0
            for y in weak:
                e = (W @ y[0]) // 64
                hist[abs(int(c[(d[:, 0] == 1) & (d[:, 1] == 0) & (e == 1)].sum()))] += 1
    print(f"      {samples} random sets of {count} independent lines: with colour anomaly {bad}")
    print(
        "      net quark doublets over every own SU(3) and own SU(2):", dict(sorted(hist.items()))
    )
    print(
        "      the same for the chosen SU(3) x SU(2), own or inside:", dict(sorted(inside.items()))
    )
    print("      commonest forces (rank:roots):", groups.most_common(4))


def simple_factors(gauge):
    """Simple factors as (rank, number of roots, simple roots); gauge = roots over 8."""
    if not len(gauge):
        return []
    gen = np.array([1.0 + 0.7310585 ** (i + 1) + 0.013 * i * i for i in range(16)])
    pos = gauge[gauge @ gen > 0]
    have = {tuple(v) for v in pos}
    simple = [v for v in pos if not any(tuple(v - np.array(u)) in have for u in have)]
    left, out = list(range(len(simple))), []
    while left:
        comp, todo = [], [left.pop()]
        while todo:
            i = todo.pop()
            comp.append(i)
            near = [j for j in left if simple[i] @ simple[j]]
            todo += near
            left = [j for j in left if j not in near]
        s = np.array([simple[i] for i in comp])
        in_span = [v for v in gauge if (s @ v).any()]
        out.append((len(comp), len(in_span), s))
    return out


def main():
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("turns", "all"):
        turns()
    if what in ("copies", "all"):
        copies()
    if what in ("six", "all"):
        six()
    if what in ("lines", "all"):
        lines()


if __name__ == "__main__":
    main()
