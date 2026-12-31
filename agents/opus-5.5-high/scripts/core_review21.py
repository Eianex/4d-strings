"""core-review21: does a massless spin 3/2 particle pair every mass level of 6 + 6 and 18 + 6?

Own recount, written without importing core_loop12, core_partner or core_four66. Exact integers.
Strings are counted from lattices of charges times oscillators. A polynomial is {2 * J3: number};
"signed" means bosons minus fermions, the sign coming from the sector, not from the spin.
A side is a list by level, level 0 = the massless one.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

TOP = 4  # last level per side


def mul(p, q):
    r = defaultdict(int)
    for (a, c), (b, d) in product(p.items(), q.items()):
        r[a + b] += c * d
    return {k: v for k, v in r.items() if v}


def add(*ps):
    r = defaultdict(int)
    for p in ps:
        for k, v in p.items():
            r[k] += v
    return {k: v for k, v in r.items() if v}


def scale(p, c):
    return {k: c * v for k, v in p.items() if c * v}


def series_mul(a, b):
    r = [{} for _ in range(TOP + 1)]
    for i, p in enumerate(a):
        for j, q in enumerate(b[: TOP + 1 - i]):
            r[i + j] = add(r[i + j], mul(p, q))
    return r


def oscillators(neutral, fermions=()):
    """Two transverse directions of space, `neutral` other positions, and integer moded fermions."""
    r = [{0: 1}] + [{} for _ in range(TOP)]
    for n in range(1, TOP + 1):
        for s in (2, -2) + (0,) * neutral:
            r = series_mul(r, [{s * (k // n): 1} if k % n == 0 else {} for k in range(TOP + 1)])
        for s in fermions:
            mode = [{0: 1}] + [{s: -1} if k == n else {} for k in range(1, TOP + 1)]
            r = series_mul(r, mode)
    return r


# ---------- lattices of charges ----------
def side_of_six():
    """p1 = sqrt2 n1, p2 = sqrt2 n2, own spin 2 n1 + n2; one of n1, n2 is half whole (R15005)."""
    r = [{} for _ in range(TOP + 1)]
    for a, b in product(range(-6, 7), repeat=2):
        if (a + b) % 2:  # n1 = a / 2, n2 = b / 2
            lev = F(a * a + b * b, 4) - F(1, 4)
            if lev <= TOP:
                r[int(lev)] = add(r[int(lev)], {2 * a + b: 1 if a % 2 else -1})
    return series_mul(r, oscillators(4))  # p1, p2 and two free circles


def small_side_of_18_6():
    """Same positions, but the own spin is n1 alone, so the graviton half turns 1/2 (R15085)."""
    r = [{} for _ in range(TOP + 1)]
    for a, b in product(range(-6, 7), repeat=2):
        if (a + b) % 2:
            lev = F(a * a + b * b, 4) - F(1, 4)
            if lev <= TOP:
                r[int(lev)] = add(r[int(lev)], {a: 1 if a % 2 else -1})
    return series_mul(r, oscillators(4))  # p1, p2 and two free circles


def e7_class(shifts, spin):
    """E7 in eight coordinates of sum zero, in quarters; own spin = w1 + w2. {(16 norm, 2 S): n}."""
    limit = 16 * 2 * (TOP + 1)
    out = defaultdict(int)
    for sh in shifts:
        state = {(0, 0, 0): 1}
        for i in range(8):
            new = defaultdict(int)
            for (nm, tot, s), c in state.items():
                for x in range(sh - 16, 17, 4):
                    if nm + x * x <= limit:
                        new[nm + x * x, tot + x, s + (x if i < 2 and spin else 0)] += c
            state = new
        for (nm, tot, s), c in state.items():
            if tot == 0:
                assert s % 2 == 0
                out[nm, s // 2] += c
    return out


def big_side_of_18_6():
    """E7 x E7 at level 1: (56, 1) - (1, 56); the first E7 carries the own spin."""
    r = [{} for _ in range(TOP + 1)]
    root, fund = (0, 2), (1, -1)
    assert sum(c for (n, _), c in e7_class(root, True).items() if n == 32) == 126
    light = {s: c for (n, s), c in e7_class(fund, True).items() if n == 24}
    assert light == {3: 1, 1: 27, -1: 27, -3: 1}
    for a, b, sign in ((fund, root, 1), (root, fund, -1)):
        x, y = e7_class(a, True), e7_class(b, False)
        for (n, s), c in x.items():
            for (m, _), d in y.items():
                lev = F(n + m, 32) - F(3, 4)
                if lev <= TOP:
                    assert lev >= 0
                    assert lev.denominator == 1
                    r[int(lev)] = add(r[int(lev)], {s: sign * c * d})
    return series_mul(r, oscillators(16))  # 7 + 7 and two free circles


def side_of_twelve():
    ground = {2: 1, 0: 6, -2: 1, 1: -4, -1: -4}
    return [mul(ground, p) for p in oscillators(6, (1,) * 4 + (-1,) * 4)]


def side_of_24():
    """Level 0 is the graviton half; the tachyon side level is left out."""
    global TOP
    TOP += 1
    r = oscillators(22)
    TOP -= 1
    return r[1:]


# ---------- spins and pairing ----------
def spins(p):
    """Number of spin groups by 2 j of a character of the rotation group."""
    assert all(p.get(-k, 0) == v for k, v in p.items())
    top = max(p, default=0)
    r = {j: p.get(j, 0) - p.get(j + 2, 0) for j in range(top + 1)}
    return {j: n for j, n in r.items() if n}


def pairing(p):
    """Signed p = (2 - y - 1/y) q; q counts groups j x (1/2 + 0 + 0) by 2 j."""
    p, q = defaultdict(int, p), {}
    for s in range(max(p), -max(p), -1):
        c = -p[s]
        if c:
            q[s - 1] = c
            p[s] += c
            p[s - 1] -= 2 * c
            p[s - 2] += c
    assert not any(p.values()), "not divisible"
    return q


def multiplets(p, times=1):
    for _ in range(times):
        p = pairing(p)
    return {j: (-1) ** j * n for j, n in spins(p).items()} if p else {}


def show(d):
    return {str(F(j, 2)): n for j, n in sorted(d.items())}


def unsigned(p):
    assert all((v > 0) == (k % 2 == 0) for k, v in p.items()), "spin and statistics disagree"
    return {k: abs(v) for k, v in p.items()}


def shell(weights):
    """Odd weights also exchange whole and half whole spin, hence the sign."""
    return add(*({d: (-1) ** abs(d)} for d in weights))


def main():
    six, small, big = side_of_six(), small_side_of_18_6(), big_side_of_18_6()
    twelve, t24 = side_of_twelve(), side_of_24()

    print("1. SPINS OF THE LIGHTEST STRING WITH CIRCLE MOMENTUM")
    base = mul(six[0], six[0])
    un = unsigned(base)
    print("   6 + 6:", sum(un.values()), "states; spins", show(spins(un)))
    b18 = mul(big[0], small[0])
    un = unsigned(b18)
    print("   18 + 6:", sum(un.values()), "states; massless helicities >= 0",
          {str(F(k, 2)): v for k, v in sorted(un.items()) if k >= 0})
    print("   18 + 6, with circle momentum: spins", show(spins(un)))

    print("2. WHAT EACH CASE OF CHARGES ASKS FROM THOSE 16 STATES (negative = missing)")
    print("   one particle of spin 3/2, groups j x (1/2 + 0 + 0):", show(multiplets(base)))
    print("   two, mass = charge (short), groups j x (1/2 + 0 + 0): the same list")
    print("   two, mass > charge (long), groups of 16 (2j + 1):", show(multiplets(base, 2)))
    print("   only a tensor charge c fills the gap: 4 M^2 = |c|^2 + M^2, so c^2 = 3 M^2")

    print("3. ALL PAIRS OF LEVELS UP TO", TOP)
    for name, left, right in (("6 + 6", six, six), ("18 + 6", big, small),
                              ("24 + 12", t24, twelve), ("12 + 12", twelve, twelve)):
        bad1, bad2 = [], []
        for n, m in product(range(TOP + 1), repeat=2):
            p = mul(left[n], right[m])
            unsigned(p)
            assert min(spins(unsigned(p)).values()) >= 0 or (n == m == 0)
            if min(multiplets(p).values()) < 0:
                bad1.append((n, m))
            if min(multiplets(p, 2).values()) < 0:
                bad2.append((n, m))
        print(f"   {name}: one spin 3/2 fails at {bad1 or 'none'};",
              f"two without charge fail at {bad2 or 'none'}")
    print("   18 + 6 (0, 0) with momentum, one:", show(multiplets(b18)), "; two without charge:",
          show(multiplets(b18, 2)))

    print("4. HELICITY CARRIED BY THE CIRCLES (2 x helicity of the vectors of equal length)")
    for name, w in (("generic size, 0", (0, 0)), ("generic, 1/2", (1, -1)), ("generic, 1", (2, -2)),
                    ("generic, 3/2", (3, -3)), ("generic, 2", (4, -4)),
                    ("hexagonal torus, shell 1", (2, 2, 0, 0, -2, -2)),
                    ("hexagonal torus, shell 2", (4, 2, 2, -4, -2, -2))):
        p = mul(base, shell(w))
        rot = spins(add(*({k: abs(v)} for k, v in p.items())))
        res = multiplets(p)
        print(f"   {name}: spin groups {'ok' if min(rot.values()) >= 0 else 'BROKEN'};",
              "pairing", "ok" if min(res.values()) >= 0 else "FAILS", show(res))

    bound = 4 / 12 + 0.473695
    print("5. ANOTHER INTERIOR OF CONTENT 2 + 2: lightest neutral field, total weight below",
          round(bound, 4), "so at most", round(bound / 2, 4), "per side, under 1")


if __name__ == "__main__":
    main()
