"""core-loop12: what one loop with a sign allows for the two contents, and what fits.

Exact arithmetic (fractions, integer matrices, integer q-series). A few seconds.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil

NMAX = 14


# ---------- 1. the sign: orbit NS+, NS-, R+ ----------
def sign_sum(delta):
    """Coefficients (a, b) of NS- and R+ if the sum over the sign closes, else None.

    T: NS+ -> w^-1 NS-, NS- -> w^-1 NS+, R+ -> w^2 R+, with w = exp(2 pi i delta/24).
    S: NS- <-> R+. Phases are fractions of a turn.
    """
    w = F(delta) / 24
    a = -w % 1  # from NS+ -> NS-
    if (a - w) % 1 != 0 or (2 * w) % 1 != 0:
        return None
    return (1 if a == 0 else -1,) * 2


# ---------- 2. the 6 + 6 and 18 + 6 examples ----------
def modular_check():
    """A1 x A1 (weights 0, 1/4) and E7 x E7 (0, 3/4); S = [[1,1],[1,-1]]/sqrt 2 for both."""
    s2 = [[(-1) ** (a * c + b * d) for c, d in product((0, 1), repeat=2)]
          for a, b in product((0, 1), repeat=2)]  # times 1/2
    cls = list(product((0, 1), repeat=2))
    # left-only sign: untwisted diagonal, twisted has both left classes flipped
    phys = [[0] * 4 for _ in cls]
    for i, (a, b) in enumerate(cls):
        if (a + b) % 2:
            phys[i][i] += 1
            phys[cls.index((1 - a, 1 - b))][i] -= 1
    v = [0, 1, -1, 0]
    rank_one = phys == [[x * y for y in v] for x in v]
    sv = [sum(s2[i][j] * v[j] for j in range(4)) for i in range(4)]
    ok = {"rank one": rank_one, "S v = -v": sv == [-2 * x for x in v]}
    for name, h, c in (("6", F(1, 4), 6), ("18", F(3, 4), 18)):
        ok[f"T on the side of {name}"] = h - F(c, 24) == 0
    return ok


def mul(p, q):
    r = defaultdict(int)
    for (n, s), x in p.items():
        for (m, t), y in q.items():
            if n + m <= NMAX:
                r[n + m, s + t] += x * y
    return r


def oscillator(s2):
    """prod 1/(1 - z^(s2/2) q^n); spins are stored doubled."""
    r = {(0, 0): 1}
    for n in range(1, NMAX + 1):
        r = mul(r, {(n * k, s2 * k): 1 for k in range(NMAX // n + 1)})
    return r


def side_of_six():
    """Bosons and fermions of one side: 2 positions, 2 free circles, A1 x A1.

    Own spin sqrt2 p1 + p2/sqrt2. Weight counted from 1/4. Doubled spins.
    """
    osc = {(0, 0): 1}
    for s in (2, -2, 0, 0, 0, 0):
        osc = mul(osc, oscillator(s))
    out = []
    for o1, o2 in ((1, 0), (0, 1)):
        lat = defaultdict(int)
        for m, n in product(range(-9, 10), repeat=2):
            if (m - o1) % 2 or (n - o2) % 2:
                continue
            w = F(m * m + n * n, 4) - F(1, 4)
            if w <= NMAX:
                assert w.denominator == 1
                lat[int(w), 2 * m + n] += 1
        out.append(mul(osc, lat))
    return out


def level(p, n):
    return {s: x for (m, s), x in p.items() if m == n and x}


def tensor(p, q):
    r = defaultdict(int)
    for s, x in p.items():
        for t, y in q.items():
            r[s + t] += x * y
    return r


def add(p, q):
    r = defaultdict(int, p)
    for s, x in q.items():
        r[s] += x
    return r


def groups(p):
    """Number of complete SO(3) groups of each doubled spin."""
    top = max(p)
    return {j: p.get(j, 0) - p.get(j + 2, 0) for j in range(top + 1)
            if p.get(j, 0) - p.get(j + 2, 0)}


def filling():
    """All pairs (left level n, right level m), whatever the momentum on the free circles.

    Returns massless helicities, levels where one side alone is not complete, and
    the pairs that are not complete once both sides are put together.
    """
    bos, fer = side_of_six()
    lev = [(level(bos, n), level(fer, n)) for n in range(NMAX + 1)]
    massless = [dict(add(tensor(lev[0][0], lev[0][i]), tensor(lev[0][1], lev[0][1 - i])))
                for i in (0, 1)]
    alone = [n for n, (b, f) in enumerate(lev)
             if min(groups(b).values()) < 0 or min(groups(f).values()) < 0]
    bad = []
    for n, (b, f) in enumerate(lev):
        assert sum(b.values()) == sum(f.values())
        for m, (b2, f2) in enumerate(lev):
            tb = add(tensor(b, b2), tensor(f, f2))
            tf = add(tensor(b, f2), tensor(f, b2))
            if min(groups(tb).values()) < 0 or min(groups(tf).values()) < 0:
                bad.append((n, m))
    return massless, alone, bad


# ---------- 3. room for our forces on one side of cost a < 1 ----------
def least(a, dual):
    """Least level with an adjoint carrier of weight at most a."""
    return max(1, ceil(F(dual) / a - dual))


def room(a, parts):
    """(needed, available) content; parts among 3, 2, 1."""
    need = F(0)
    for p in parts:
        if p == 1:
            need += 1
        else:
            k = least(a, p)
            need += F((p * p - 1) * k, k + p)
    return need, 24 * a - 3


def least_cost(parts):
    """Least a, to 1/10000, from which the parts fit."""
    for i in range(1, 10000):
        if (lambda r: r[0] <= r[1])(room(F(i, 10000), parts)):
            return F(i, 10000)
    return None


def e7_copies():
    """Vectors of E7 (56) as in SU(8): norm 3/2; charges under each root direction."""
    vec = []
    for i in range(8):
        for j in range(i + 1, 8):
            x = [F(-1, 4)] * 8
            x[i] = x[j] = F(3, 4)
            vec += [x, [-y for y in x]]
    root = [1, -1] + [0] * 6
    q = [sum(a * b for a, b in zip(root, x, strict=False)) for x in vec]
    norms = {sum(y * y for y in x) for x in vec}
    return len(vec), norms, {c: q.count(c) for c in sorted(set(q))}, sum(c * c for c in q)


def main():
    print("1. SIGN ONLY: difference of contents, coefficients of NS- and R+")
    print("  ", {d: sign_sum(d) for d in range(0, 25) if sign_sum(d)})
    for pair in ((24, 24), (12, 12), (24, 12), (24, 6), (12, 6), (18, 6), (6, 6), (24, 8),
                 (24, F(24, 5)), (8, 8), (F(16, 3), F(16, 3))):
        d = F(pair[0]) - pair[1]
        print(f"   {pair[0]} + {pair[1]}: difference {d}, sign: "
              f"{'yes' if sign_sum(d) else 'no'}, least order {(d / 24).denominator}")
    print("\n2. ONE CHANNEL AND ONE GRAVITON: 2(aL + aR) whole, aL - aR in halves")
    q = [F(i, 48) for i in range(1, 49)]
    print("  ", [(int(24 * x), int(24 * y)) for x in q for y in q if x >= y
                 and (2 * (x + y)).denominator == 1 and (2 * (x - y)).denominator == 1])
    print("\n3. EXAMPLE 6 + 6 (and 18 + 6 with E7 x E7)")
    print("  ", modular_check())
    massless, alone, bad = filling()
    print("   massless, doubled helicity: how many; bosons, fermions:", massless)
    print("   bosons = fermions at every level up to", NMAX)
    print("   levels not complete on one side alone:", alone)
    print("   pairs of levels not complete with both sides:", bad)
    print("   E7: states, norm, charges, sum of squares:", e7_copies())
    print("\n4. ROOM ON A SIDE OF COST a < 1 (needed, available)")
    names = (("colour", (3,)), ("weak", (2,)), ("weak+Y", (2, 1)), ("all", (3, 2, 1)))
    for a in (F(2, 9), F(1, 4), F(2, 7), F(1, 3), F(2, 5), F(1, 2), F(3, 4)):
        txt = []
        for name, parts in names:
            n, r = room(a, parts)
            txt.append("{} {} {}".format(name, n, "fits" if n <= r else "NO"))
        print("   a = {}, content {}, free {}: {}".format(a, 24 * a, 24 * a - 3, "; ".join(txt)))
    for name, parts in names:
        x = least_cost(parts)
        print(f"   {name}: least cost {x:.4f}, content {24 * x:.2f}")
    joining_powers()


def joining_powers():
    """Power 2 aL s + 2 aR s' of a short string (core-joining 3.3) minus its helicity."""
    print("\n5. JOINING, 18 + 6: excess power for (s, s'); it must be whole")
    q, h = F(1, 4), F(1, 2)
    for name, s, t in (("graviton", 1, 1), ("force on one side", 0, 1), ("the same", 1, 0),
                       ("force shared", h, h), ("quark", h, 0), ("quark", 0, h),
                       ("quark shared", q, q)):
        x = F(3, 2) * s + F(1, 2) * t - (s + t)
        print(f"   {name:18} ({s}, {t}): {x} {'ok' if x.denominator == 1 else 'NO'}")


if __name__ == "__main__":
    main()
