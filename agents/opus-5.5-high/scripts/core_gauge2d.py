"""core-gauge2d: surface supersymmetry against the ladder 26, 10, 4 (exact fractions).

Part 1  ghosts of O(N) surface supersymmetry: what they ask from matter, third difference.
Part 2  free vibrations and lowest energy left by the gauge symmetry, against the owner's ladder.
Part 3  spectral flow by one unit in n = (10 - D)/2 inner planes: classes 0, +1, -1.
Part 4  massless right states of supersymmetric turns: charge, hand, image under the flow.
Part 5  the published c = 6 = (outer) + (inner) splitting for every D.

Usage: PYTHONPATH=agents/opus-5.5-high/scripts python core_gauge2d.py
"""

from fractions import Fraction as F
from itertools import pairwise, product
from math import comb, floor


def ghost(spin):
    """Central charge of the ghost pair of a current of that spin; sign flipped if half-integer."""
    c = -2 * (6 * spin * spin - 6 * spin + 1)
    return c if spin.denominator == 1 else -c


def demand(n):
    """Matter central charge asked by O(n) surface supersymmetry: C(n,k) of spin 2-k/2."""
    return -sum(comb(n, k) * ghost(F(2) - F(k, 2)) for k in range(n + 1))


def ghost_energy(n):
    """Lowest NS energy 1 - n/2 for n <= 2: +c ghost gives 1, each supersymmetry ghost takes 1/2."""
    return F(1) - F(n, 2)


def turned(theta):
    """Zero point of a complex boson turned by theta, relative to the unturned one."""
    t = theta % 1
    return t * (1 - t) / 2


def massless(turn, order, k):
    """Massless right states of sector k: (kind, outer weights, inner weights).

    SO(8) weights r in the vector (NS) or one spinor (R) class, shifted by k * turn; mass zero means
    (r + k v)^2 / 2 + zero point = 1/2.  Only states without oscillators; before the projections.
    """
    planes = len(turn)
    v = [F(0)] * (4 - planes) + [F(k * t, order) for t in turn]
    zero = sum(turned(x) for x in v)
    free = 4 - planes
    out = []
    for half in (0, 1):
        near = [range(floor(-x) - 2, floor(-x) + 4) for x in v]  # beyond, the weight is too long
        for r in product(*near):
            w = [F(a) + F(half, 2) for a in r]
            s = sum(w)
            if half == 0 and s % 2 != 1:
                continue
            if half == 1 and s % 2 != 0:
                continue
            p = [a + b for a, b in zip(w, v, strict=True)]
            rest = F(1, 2) - sum(a * a for a in p) / 2 - zero
            if rest != 0:
                continue
            out.append(("R" if half else "NS", tuple(p[:free]), tuple(p[free:])))
    return out


def flow_image(state, planes):
    """Move the inner weights by one full unit of flow in every plane, both ways; weight excess."""
    _, _, q = state
    j = sum(q)
    res = []
    for sign in (1, -1):
        new = [a + sign for a in q]
        res.append((j + sign * planes, (sum(a * a for a in new) - sum(a * a for a in q)) / 2))
    return j, res


def main():
    print("PART 1  matter asked by O(N) surface supersymmetry")
    vals = [demand(n) for n in range(8)]  # n > 4: formal binomial identity, no such algebra
    for n, c in enumerate(vals):
        cur = ", ".join(f"{comb(n, k)} of spin {F(2) - F(k, 2)}" for k in range(n + 1))
        print(f"  N={n}: c = {c}   currents: {cur}")
        if n == 4:
            break
    assert vals[:3] == [26, 15, 6] and not any(vals[3:])
    d1 = [b - a for a, b in pairwise(vals)]
    d2 = [b - a for a, b in pairwise(d1)]
    print("  first differences", *d1[:4], "| second", *d2[:4])
    small = -(ghost(F(2)) + 4 * ghost(F(3, 2)) + 3 * ghost(F(1)))
    print(f"  small N=4 (1, 4, 3 currents, none redundant): c = {small}, D = {small / F(3, 2)}")
    assert small == -12

    print("PART 2  what is left after the gauge symmetry")
    per = {0: F(1), 1: F(3, 2), 2: F(3, 2)}
    owner = {0: (24, F(1), F(1)), 1: (8, F(1, 2), F(1, 2)), 2: (2, F(1, 6), F(1, 6))}
    for n in range(3):
        d = demand(n) / per[n]
        gone = 4 if n == 2 else 2  # one more current of spin 1 removes two more directions
        left = d - gone
        energy = -left * per[n] / 24
        assert energy == -ghost_energy(n)
        o = owner[n]
        print(
            f"  N={n}: D = {demand(n)}/({per[n]}) = {d} = {gone} + {left}; lowest energy {energy};"
            f" free c = {left * per[n]} | owner: D = 2 + {o[0]}, energy {-o[1]}, free c {24 * o[1]}"
        )

    print("PART 3  one unit of flow in n inner planes (charge n, weight n/2)")
    for n in range(5):
        c = 3 * n
        q = {s: s % n if n else s for s in (0, 1, -1)}
        weight = F(1, 2) - 1 + F(c, 6)
        print(
            f"  n={n} D={10 - 2 * n}: inner c {c}; +1 -> {1 - n} with weight {weight};"
            f" classes 0,+1,-1 distinct: {len(set(q.values())) if n else 'no charge'}"
        )

    print("PART 4  massless right states by sector")
    turns = [
        ((1, -1), 2), ((1, -1), 3), ((1, -1), 4), ((1, -1), 6),
        ((1, 1, -2), 3), ((1, 1, -2), 4), ((1, 1, -2), 6), ((1, 2, -3), 6),
        ((1, 2, -3), 7), ((1, 2, -3), 8), ((1, 4, -5), 12),
    ]  # fmt: skip
    for turn, order in turns:
        planes = len(turn)
        same = both = 0
        charges, bad = set(), 0
        for k in range(1, order):
            if any(k * t % order == 0 for t in turn):
                continue  # a still inner plane: extra charges, not the generic case
            st = massless(turn, order, k)
            ns = [s for s in st if s[0] == "NS"]
            ra = [s for s in st if s[0] == "R"]
            for s in ns:
                j, img = flow_image(s, planes)
                charges.add(j)
                back = [a for a, dh in img if dh == 0]
                both += bool(back)
                same += not back
            for s in ra:
                j = sum(s[2])
                charges.add(j)
                if planes == 3:
                    # helicity is the outer weight; it must be fixed by the inner charge
                    bad += s[1][0] != -j
        print(
            f"  D={10 - 2 * planes} turn {turn}/{order}: inner charges {sorted(map(str, charges))};"
            f" scalars whose flow image is massless {both}, not {same}"
            + ("; hand fixed by the charge" if planes == 3 else "")
        )
        assert (both == 0) if planes == 3 else (same == 0)
        assert bad == 0

    print("PART 5  c = 6 = outer (spinor partners) + inner")
    for d in (2, 4, 6, 8, 10):
        outer, inner = F(3 * (d - 6), 2), F(3 * (10 - d), 2)
        assert outer + inner == 6
        print(f"  D={d}: {outer} + {inner} = 6; same D with vector partners {F(3 * d, 2)}")
    # D = 4 by fields: 4 x, four (p, theta) pairs of weight one, one chiral boson
    assert 4 - 2 * 4 + 1 == -3

    print("PART 6  fractional surface symmetry (Argyres-Tye), D = 2 + 24 v / c0")
    for k in (2, 4, 8, 16):
        v, c0 = F(2, k + 2), F(3 * k, k + 2)
        d = 2 + 24 * v / c0
        assert d == 2 + F(16, k)
        print(f"  K={k}: first excitation {v}, size per direction {c0}, D = {d}")
    v, c0 = F(1, 6), F(2)
    print(f"  owner's step 3: first excitation {v}, size per direction {c0}, D = {2 + 24 * v / c0}")
    print("  critical charge 2 c0 + 24/K (Tye, eq. 6); room = (24/K) / c0")
    for k in (1, 2, 4, 6, 8):
        c0 = F(3 * k, k + 2)
        ask, room = 2 * c0 + F(24, k), F(24, k) / c0
        assert k > 2 or (ask, room) == ((26, 24), (15, 8))[k - 1]
        print(f"  K={k}: asks {ask}, free {F(24, k)}, per direction {c0}, room {room}")


if __name__ == "__main__":
    main()
