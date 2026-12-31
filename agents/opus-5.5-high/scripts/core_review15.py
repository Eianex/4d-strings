"""core-review15: second reading of core-loop12, core-law (third edition) and the discard lemma.

Exact arithmetic; written without looking at core_loop12.py.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product

NMAX = 10


def mul(a, b, top):
    out = defaultdict(int)
    for (n, s), x in a.items():
        for (m, t), y in b.items():
            if n + m <= top:
                out[n + m, s + t] += x * y
    return out


def side(cls, top):
    """Levels N = p^2/2 + osc - 1/4 and own spin (in halves) of one side of the 6 + 6 loop.

    cls = 0: p1 in the weight-1/4 class; cls = 1: p2 there. p_i = n_i / sqrt 2, n_i of fixed parity.
    """
    lat = defaultdict(int)
    r = range(-9, 10)
    for n1 in r:
        for n2 in r:
            if (n1 % 2, n2 % 2) == ((1, 0) if cls == 0 else (0, 1)):
                lev = F(n1 * n1 + n2 * n2, 4) - F(1, 4)
                assert lev.denominator == 1
                if lev <= top:
                    lat[int(lev), 2 * n1 + n2] += 1  # 2 S = 2 n1 + n2
    # six bosons: X+- carry spin +-1, four carry none
    for n in range(1, top + 1):
        for spin in (2, -2, 0, 0, 0, 0):
            step = defaultdict(int)
            for k in range(top // n + 1):
                step[k * n, k * spin] = 1
            lat = mul(lat, step, top)
    return lat


def so3(char):
    """Multiplicities of SO(3) spins (2j -> number) from a helicity count."""
    top = max(char)
    return {h: char.get(h, 0) - char.get(h + 2, 0) for h in range(top, -1, -1)}


def loop66():
    a, b = side(0, NMAX), side(1, NMAX)

    def lev(s, n):
        return {h: m for (k, h), m in s.items() if k == n}

    ok_all, bf = True, True
    first = {}
    for nl in range(NMAX + 1):
        for nr in range(NMAX + 1):
            bos, fer = defaultdict(int), defaultdict(int)
            for x, fx in ((a, 0), (b, 1)):
                for y, fy in ((a, 0), (b, 1)):
                    tgt = fer if (fx + fy) % 2 else bos
                    for h, m in lev(x, nl).items():
                        for g, k in lev(y, nr).items():
                            tgt[h + g] += m * k
            bf &= sum(bos.values()) == sum(fer.values())
            bf &= all(h % 2 == 0 for h in bos) and all(h % 2 for h in fer)
            if (nl, nr) == (0, 0):
                first = {F(h, 2): m for h, m in sorted((bos | fer).items(), reverse=True)}
            for c in (bos, fer):
                ok_all &= min(so3(c).values()) >= 0 and all(c[h] == c[-h] for h in list(c))
    single = {
        n: min(min(so3(lev(a, n)).values()), min(so3(lev(b, n)).values())) >= 0
        for n in range(NMAX + 1)
    }
    print("6 + 6, massless helicities:", {str(k): v for k, v in first.items()})
    print("6 + 6, bosons = fermions and spin matches sign, all level pairs up to", NMAX, ":", bf)
    print(
        "6 + 6, positive SO(3) multiplets in all level pairs (0,0 = with circle momentum):", ok_all
    )
    print("6 + 6, one side alone fills SO(3) at level:", single)
    assert ok_all and bf


def colour_min(groups, u1, own):
    """Least content of a side holding SU(N) factors: 24a - 2 - own >= sum c, adjoint <= a."""
    best = None
    for ks in product(range(2, 40), repeat=len(groups)):  # the adjoint is not a primary at level 1
        c = u1 + sum(F((n * n - 1) * k, k + n) for n, k in zip(groups, ks, strict=True))
        a = max([F(2 + own + c, 24)] + [F(n, k + n) for n, k in zip(groups, ks, strict=True)])
        if best is None or a < best:
            best = a
    return best, 24 * best


def survivors():
    """Pairs of costs (a >= b). Loop: a - b in {0, 1/2}. Joining total 6 - 3(a + b)."""
    print(
        "\nBoth costs below 1. m = 6 - 4(a+b) = levels in the joining besides the graviton partner:"
    )
    rows = []
    for num in range(1, 48):
        for diff in (F(0), F(1, 2)):
            b = F(num, 48)
            a = b + diff
            m = 6 - 4 * (a + b)
            if a < 1 and m >= 2 and m.denominator == 1:
                rows.append((24 * a, 24 * b, m, (2 * (a + b)).denominator == 1))
    for r in rows:
        light = None
        a, b = r[0] / 24, r[1] / 24
        if a == b:
            light = "yes" if (2 * a).denominator == 1 else "no"
        else:  # 2 a s + 2 b (1 - s) whole, 0 <= s <= 1
            sols = [((n - 2 * b) / (2 * (a - b))) for n in range(5)]
            light = "own spin on the big side = " + ", ".join(str(s) for s in sols if 0 <= s <= 1)
        fit = "colour fits" if r[0] >= F(25, 3) else "no colour"
        print(
            f"  {r[0]} + {r[1]}: m = {r[2]}, 2(a+b) whole: {r[3]}, "
            f"light in the same field: {light}, {fit}"
        )
    keep = [(r[0], r[1]) for r in rows if r[3] and r[0] >= F(25, 3)]
    print(
        "  kept by loop + joining weight + whole powers + colour, no use of light:",
        [f"{x} + {y}" for x, y in keep],
    )
    assert keep == [(18, 6), (12, 12)] or keep == [(12, 12), (18, 6)]


def hands():
    print("\nHand of the antiparticle. CRT reflects one direction and conjugates.")
    for d in range(3, 12):
        n = d - 2  # fast: little group SO(D-2); CRT acts there as conjugation only
        fast = "none" if n % 2 else ("opposite" if n % 4 == 2 else "same")
        n = d - 1  # rest: conjugation and one reflection
        rest = "none" if n % 2 else ("same" if n % 4 == 2 else "opposite")
        print(f"  D = {d}: fast {fast}, at rest {rest}")


if __name__ == "__main__":
    print(
        "Loop: identity gets w^-2 = 1 with w = exp(2 pi i Delta/24): Delta =",
        [d for d in range(-23, 24) if (F(d, 12)).denominator == 1],
    )
    loop66()
    print("\nLeast (cost, content), own spin on the colour side / not there:")
    for name, g, u in (
        ("weak", (2,), 0),
        ("weak+Y", (2,), 1),
        ("colour", (3,), 0),
        ("colour+weak+Y", (3, 2), 1),
    ):
        print(
            f"  {name}: {[str(x) for x in colour_min(g, u, 1)]} / "
            f"{[str(x) for x in colour_min(g, u, 0)]}"
        )
    survivors()
    hands()
