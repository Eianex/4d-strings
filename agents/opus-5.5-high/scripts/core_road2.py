"""core-road2 (R16460-79): exact checks for the second road to 24 and 12.

1. Pulls on heavy strings: the four insertions of a soft graviton agree on the
   forward residue Q = sum_a G_a^dagger x G_a only if there is one graviton per world.
2. R14881 (cost 1/3, content 8): every spin 2 has non-trivial triality.
3. The relatives with SU(2) at level K: one spin 2, neutral under the centre;
   heavy levels fill whole turns; weight that the joint would need.
Exact integers and fractions; under a few seconds.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product

import sympy as sp


def residue_ok(gs):
    """True if G_b gives the same Q on the four legs, for every b."""
    kron = sp.kronecker_product
    one = sp.eye(gs[0].rows)
    q = sum((kron(g.H, g) for g in gs), sp.zeros(one.rows**2))
    for g in gs:
        a, b = kron(g, one), kron(one, g)
        gaps = (a * q - b * q, q * a - a * q, q * b - a * q)
        if any(sp.simplify(m) != sp.zeros(*q.shape) for m in gaps):
            return False
    return True


def pulls():
    shift = sp.Matrix(3, 3, lambda i, j: int((i - j) % 3 == 1))
    d = sp.diag
    return {
        "one graviton, equal pull": [d(2, 2, 2)],
        "two worlds, one graviton each": [d(2, 2, 0), d(0, 0, 3)],
        "one graviton, unequal pull": [d(2, 2, 3)],
        "two gravitons on the same strings": [d(1, 1, 1), d(1, 1, 2)],
        "charge 1 of Z3 (mixes three sectors)": [shift],
        "charges 1 and 2 of Z3": [shift, shift.T],
        "charges 0, 1 and 2 of Z3 (three worlds, rotated)": [sp.eye(3), shift, shift.T],
    }


def su3_side():
    """SU(3)_1 lattice vectors of weight at most 1: (weight, triality, own turn)."""
    # lattice vectors as Dynkin labels; the own turn is T3 of SO(3), with 3 -> 1, 0, -1
    out = []
    for p, q in product(range(-4, 5), repeat=2):
        w = F(p * p + p * q + q * q, 3)
        if w <= 1:
            out.append((w, (p - q) % 3, p + q))
    return out


def trunc(poly, n):
    return Counter({k: v for k, v in poly.items() if k[0] <= n and v})


def mul(a, b, n):
    out = Counter()
    for (i, m), x in a.items():
        for (j, k), y in b.items():
            if i + j <= n:
                out[i + j, m + k] += x * y
    return trunc(out, n)


def geometric(level, turn, n):
    return Counter({(level * r, turn * r): 1 for r in range(n // level + 1)})


def su2_sector(level_k, twice_j, n):
    """Weyl-Kac: multiplicities by (level, 2m) of the su(2)_K sector j."""
    out = Counter()
    top, wide = level_k + 2, twice_j + 1
    for s in range(-n - 2, n + 3):
        e = s * (wide + top * s)
        if 0 <= e <= n:
            # numerator z^(wide+2*top*s) - z^-(...), divided by z - 1/z
            x = wide + 2 * top * s
            sign = 1 if x > 0 else -1
            for m in range(-abs(x) + 1, abs(x), 2):
                out[e, m] += sign
    for r in range(1, n + 1):
        for t in (2, 0, -2):
            out = mul(out, geometric(r, t, n), n)
    return out


def full_turns(level_k, n=5):
    """Are helicities non-increasing on every heavy left level (X1, X2 and su(2)_K, plus Y)?"""
    ok, tested = True, 0
    for twice_j in range(level_k + 1):
        side = su2_sector(level_k, twice_j, n)
        for r in range(1, n + 1):
            for t in (2, 0, -2):
                side = mul(side, geometric(r, t, n), n)
        gap = F(twice_j * (twice_j + 2), 4 * (level_k + 2)) - F(2, level_k + 2)
        for e in range(n + 1):
            if gap + e <= 0:
                continue
            tested += 1
            for m in range(twice_j % 2, 2 * n + level_k + 2, 2):
                ok &= side[e, m] >= side[e, m + 2] and side[e, m] == side[e, -m]
    return ok, tested


def main():
    print("1. SAME INSERTION ON THE FOUR LEGS OF THE FORWARD RESIDUE")
    for name, gs in pulls().items():
        print(f"   {name}: {residue_ok(gs)}")

    print("2. R14881, ONE SIDE: weight, triality, own turn")
    side = su3_side()
    half = [x for x in side if x[0] == F(1, 3) and abs(x[2]) == 1]
    print("   weight 1/3 and turn +-1:", sorted((t, s) for _, t, s in half))
    neutral = sorted({(str(w), s) for w, t, s in side if t == 0 and w < 1})
    print("   triality 0 below weight 1 (weight, turn):", neutral)
    assert all(t for _, t, _ in half) and neutral == [("0", 0)]

    print("3. SU(2) LEVEL K: cost, content, room left, massless 2j, weight missing at the joint")
    for k in range(2, 8):
        a = F(2, k + 2)
        c = 24 * a
        # K = 2 is the superstring: there Y also has its fermion inside su(2)_2
        room = c - 3 - F(3 * k, k + 2)
        massless = [j for j in range(k + 1) if F(j * (j + 2), 4 * (k + 2)) == a]
        missing = (6 - 6 * a) - (2 + 2 * a)
        full = full_turns(k)
        head = f"   K={k}: {a}, {c}, room {room}, 2j={massless}"
        print(f"{head}, missing {missing}, full turns {full}")
        assert massless == [2] and full[0]


if __name__ == "__main__":
    main()
