"""Small checks for reports/core-review19.md (draft of the law read whole).

1. Side by side weights of the joining: which pairs pass the sum and which pass side by side.
2. The rule G on a side of 12: closure of the own push R^i = psi^i G on Fock states, for G, 2G, G/2.
3. Collisions: the leading gravity matrix with one and with two gravitons, and the rank
   that kills a charge with two indices.
4. Dimensions left when one condition is removed, with relativity put where the hand uses it.
The lemmas themselves are by hand.

Run: python agents/opus-5.5-high/scripts/core_review19.py   (a few seconds)
"""

from fractions import Fraction as F

import numpy as np


def joining():
    print("1. weight of the joining point: per side c/16 + w/2, c = 24 h; the boost asks for sum 3")
    for name, sides in {
        "24 + 24": ((F(1), 0), (F(1), 0)),
        "24 + 12": ((F(1), 0), (F(1, 2), F(3, 2))),
        "12 + 12": ((F(1, 2), F(3, 2)),) * 2,
        "18 + 6, pair alone": ((F(3, 4), F(7, 4)), (F(1, 4), F(5, 4))),
        "6 + 6, pair one level up": ((F(1, 4), F(9, 4)),) * 2,
    }.items():
        each = [24 * h / 16 + F(w) / 2 for h, w in sides]
        print(f"   {name}: {each[0]} + {each[1]} = {sum(each)}")
        assert sum(each) == 3


# Fock states: {(fermions, bosons): coefficient}; fermion = (name, 2r), 2r odd; boson = level n
def fermion(state, name, two_r):
    out = {}
    for (fs, bs), c in state.items():
        key = (name, abs(two_r))
        if two_r < 0 and key not in fs:
            new = tuple(sorted((*fs, key)))
        elif two_r > 0 and key in fs:
            new = tuple(x for x in fs if x != key)
        else:
            continue
        place = (new if two_r < 0 else fs).index(key)
        out[new, bs] = out.get((new, bs), 0) + c * (-1) ** place
    return out


def boson(state, n):
    out = {}
    for (fs, bs), c in state.items():
        if n < 0:
            new, f = tuple(sorted((*bs, -n))), 1
        elif n in bs:
            left = list(bs)
            left.remove(n)
            new, f = tuple(left), n * bs.count(n)
        else:
            continue
        out[fs, new] = out.get((fs, new), 0) + c * f
    return out


def add(a, b, x=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + x * v
    return {k: v for k, v in out.items() if v}


def push(state, i, scale, top=9):
    """R^i_0 = sum_r psi^i_{-r} G_r, G_r = scale * sum_s chi_s y_{r-s}, all fermions half-moded."""
    out = {}
    for two_r in range(-top, top + 1, 2):
        for two_s in range(-top, top + 1, 2):
            n = (two_r - two_s) // 2
            if n:
                new = fermion(fermion(boson(state, n), "chi", two_s), f"psi{i}", -two_r)
                out = add(out, new, scale)
    return out


def inner_l(state, n):
    """L_n = {G_r, G_s} / 2 with r + s = n > 0, written out in modes, without using G."""
    out = {}
    for m in range(1, n):
        out = add(out, boson(boson(state, m), n - m), F(1, 2))
    for m in range(1, 9):
        out = add(out, boson(boson(state, n + m), -m))
    for two_s in range(-9, 10, 2):
        two_t = 2 * n - two_s
        out = add(out, fermion(fermion(state, "chi", two_s), "chi", two_t), F(two_s, 4))
    return out


def turn(state):
    """Own turn in the plane 12: sum_r psi1_{-r} psi2_r."""
    out = {}
    for two_r in range(-9, 10, 2):
        out = add(out, fermion(fermion(state, "psi2", two_r), "psi1", -two_r))
    return out


def level(key):
    """Weight of the inner part (chi and y)."""
    return sum(F(r, 2) for n, r in key[0] if n == "chi") + sum(key[1])


def closure(scale):
    """States with one psi2 and an inner primary: [R1, R2] against 2 h x turn."""
    worst = 0
    chi3, chi1 = ("chi", 3), ("chi", 1)
    primaries = [
        {((chi1,), ()): F(1)},  # h = 1/2
        {((), (1,)): F(1)},  # h = 1
        {((chi1,), (1,)): F(1)},  # h = 3/2
        {((chi1, chi3), ()): F(2), ((), (1, 1)): F(1)},  # h = 2
    ]
    for inner in primaries:
        assert not any(inner_l(inner, n) for n in (1, 2, 3))  # primary
        state = fermion(inner, "psi2", -1)
        a, b = push(push(state, 2, scale), 1, scale), push(push(state, 1, scale), 2, scale)
        h = level(next(iter(inner)))
        want = {k: 2 * h * v for k, v in turn(state).items()}
        rest = add(add(a, b, -1), want, 1)
        back = add(add(a, b, -1), want, -1)
        miss = min(max(map(abs, rest.values()), default=0), max(map(abs, back.values()), default=0))
        worst = max(worst, miss)
    return worst


def collisions():
    print("3. leading gravity matrix on two strings, strings labelled by sector A, B")
    one = np.eye(2)
    diff = np.diag([1.0, -1.0])
    for name, k in {
        "one graviton, two sectors with no other contact": np.kron(one, one),
        "two gravitons, one per sector": np.kron(one, one) + np.kron(diff, diff),
    }.items():
        det = np.linalg.det(k)
        print(f"   {name}: diagonal AA, AB, BA, BB = {np.diag(k)}, determinant {det:.0f}")
    print("   charges g_a p_a p_a conserved in a collision that turns: free solutions")
    rng = np.random.default_rng(19)
    for dim in (4, 6, 8, 10):
        for m1, m2 in ((1.0, 1.0), (1.0, 2.0), (0.0, 0.0)):
            n = rng.normal(size=(2, dim - 1))
            n /= np.linalg.norm(n, axis=1)[:, None]
            k = 1.3
            es = [np.hypot(k, m1), np.hypot(k, m2)]
            ps = [np.r_[e, sign * k * v] for v in n for e, sign in zip(es, (1, -1), strict=True)]
            mat = np.array([np.outer(p, p).ravel() for p in ps]).T  # signs do not change the rank
            assert np.linalg.matrix_rank(mat) == 4
    print("   none, D = 4, 6, 8, 10, masses (1, 1), (1, 2), (0, 0): no long-range pull of spin 3")


USES = {  # hand-made table; relativity (9) now sits also in the hand
    "above 26": "1 2 3 4 5 7 9 11 12",
    "above 10": "1 2 3 4 5 7 8 9 11 12 F1",
    "odd": "3 9 F2",
    "2, 6, 10": "3 6 9 F2",
    "8": "1 2 3 4 5 6 7 8 9 11 12 13 F1 F2 F3 F4",
}


def left(removed):
    ok = {k: removed not in v.split() for k, v in USES.items()}
    return [d for d in range(2, 31) if not (
        ok["above 26"] and d > 26 or ok["above 10"] and d > 10 or ok["odd"] and d % 2
        or ok["2, 6, 10"] and d % 4 == 2 or ok["8"] and d == 8)]


def main():
    joining()
    print("2. closure of the own push on a side of 12, worst miss over four states")
    for name, scale in (("G", 1), ("2 G", 2), ("half of G", F(1, 2))):
        print(f"   {name}: {closure(scale)}")
    assert closure(1) == 0 and closure(2) != 0
    collisions()
    print("4. dimensions from 2 to 30 not excluded when one row goes")
    assert left("none") == [4]
    for row in "1 2 3 4 5 6 7 8 9 11 12 13 F1 F2 F3 F4".split():
        ds = left(row)
        print(f"   {row}: {', '.join(map(str, ds[:8]))}{', ...' if len(ds) > 8 else ''}")


if __name__ == "__main__":
    main()
