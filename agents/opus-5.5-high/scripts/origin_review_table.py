# ruff: noqa: E501, E741
"""Which D admits a quark pattern (N_c, weak SU(2)), from the charge-sum law alone.

S(c, w, y) = sum over the fermions of (hand) exp(charge). Two readings of the measured fact:
  C: at one hand, quark and antiquark differ      -> odd degrees, D = 4, 8
  P: the two hands of the quark differ            -> even degrees, D = 2, 6, 10
Without net gravitini the law is S_n = 0 for n < D/2 - 1 and
S_(D/2+1) = (K/24) S_(D/2-1), K = k3 tr c^2 + 2 k2 w^2 + (kY/2) y^2 with positive levels.
Exact rationals at random points; no code of origin*_*.py is used.
"""

import random
from fractions import Fraction as F
from itertools import product
from math import factorial

DIMS = (2, 4, 6, 8, 10)


def pattern(nc, leptons, hand=1):
    """[(hand, colour index or None, weak sign, y)] of one family: q+ doublet, q- singlets.

    hand = -1 gives the lepton doublet the hand opposite to the quark doublet (a choice only for D = 4k + 2)."""
    b = F(1, 2 * nc)
    out = []
    for col in [*range(nc), *([None] if leptons else [])]:
        y = b if col is not None else F(-1, 2)
        h = 1 if col is not None else hand
        out += [(h, col, s, y) for s in (1, -1)]
        out += [(-h, col, 0, y + s * F(1, 2)) for s in (1, -1)]
    return out


def quarks_b(nc):
    """Quarks only, U(1) = baryon number, singlets not told apart by it."""
    return [(1, c, s, F(1)) for c in range(nc) for s in (1, -1)] + [
        (-1, c, 0, F(1)) for c in range(nc) for _ in (1, -1)
    ]


def sums(pat, c, w, y, n):
    t = F(0)
    for h, col, s, q in pat:
        x = (c[col] if col is not None else 0) + s * w + q * y
        t += h * x**n
    return t / factorial(n)


def solve(rows):
    """Exact solution of an overdetermined linear system [(a, b)], or None; free unknowns -> None entry."""
    m = [list(a) + [b] for a, b in rows]
    k = len(m[0]) - 1
    piv, r = [], 0
    for j in range(k):
        i = next((i for i in range(r, len(m)) if m[i][j] != 0), None)
        if i is None:
            continue
        m[r], m[i] = m[i], m[r]
        m[r] = [x / m[r][j] for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][j] != 0:
                f = m[i][j]
                m[i] = [x - f * z for x, z in zip(m[i], m[r], strict=False)]
        piv.append(j)
        r += 1
    if any(row[k] != 0 for row in m[r:]):
        return None
    return [m[piv.index(j)][k] if j in piv else None for j in range(k)]


def fits(pat, nc, D, seed=0):
    """'blind' (the pattern is invisible in this parity), None (no levels) or (k3, k2, kY)."""
    rng = random.Random(seed)
    pts = []
    for _ in range(14):
        c = [F(rng.randint(-9, 9)) for _ in range(nc - 1)]
        c.append(-sum(c, F(0)))
        pts.append((c, F(rng.randint(1, 9)), F(rng.randint(1, 9))))
    par = (D // 2 + 1) % 2
    if all(sums(pat, *p, n) == 0 for p in pts for n in range(par, 12, 2)):
        return "blind"
    if any(sums(pat, *p, n) != 0 for p in pts for n in range(par, D // 2 - 1, 2)):
        return None
    if all(sums(pat, *p, n) == 0 for p in pts for n in (D // 2 - 1, D // 2 + 1)):
        return "free"
    rows = []
    for c, w, y in pts:
        s = sums(pat, c, w, y, D // 2 - 1) / 24
        rows.append(([sum(x * x for x in c) * s, 2 * w * w * s, y * y / 2 * s], sums(pat, c, w, y, D // 2 + 1)))
    k = solve(rows)
    if k is None or any(x is not None and x <= 0 for x in k):
        return None
    return tuple(k)


def fits_weak(nc, m, leptons, D, seed=0):
    """Reading C with weak SU(m): Q (N, M), M antiquarks and, with leptons, N conjugate M; no U(1)."""
    rng = random.Random(seed)

    def s(c, w, n):
        t = sum((a + b) ** n for a in c for b in w) - m * sum(a**n for a in c)
        return (t - (nc * sum(b**n for b in w) if leptons else 0)) / factorial(n)

    def traceless(k):
        v = [F(rng.randint(-9, 9)) for _ in range(k - 1)]
        return [*v, -sum(v, F(0))]

    pts = [(traceless(nc), traceless(m)) for _ in range(12)]
    if all(s(c, w, n) == 0 for c, w in pts for n in range(1, 14, 2)):
        return "blind"
    if any(s(c, w, n) != 0 for c, w in pts for n in range(1, D // 2 - 1, 2)):
        return None
    if all(s(c, w, n) == 0 for c, w in pts for n in (D // 2 - 1, D // 2 + 1)):
        return "free"
    rows = []
    for c, w in pts:
        t = s(c, w, D // 2 - 1) / 24
        rows.append(([sum(x * x for x in c) * t, sum(x * x for x in w) * t], s(c, w, D // 2 + 1)))
    k = solve(rows)
    if k is None or any(x is not None and x <= 0 for x in k):
        return None
    return tuple(k)


def ten():
    """SO(16) x SO(16) in D = 10: net matter under colour x weak x weak' inside the first SO(16).

    Colour turns planes 1-3, weak SU(2) x SU(2)' are planes 4, 5. Returns {(class, w, w'): net}
    with fields counted together with their CPT image."""
    d = {}

    def add(v, m):
        c = tuple(sorted(v[:3]))
        key = (c, v[3] + v[4], v[3] - v[4])  # Dynkin labels of the two SU(2)
        d[key] = d.get(key, 0) + m

    h = F(1, 2)
    for s in product((h, -h), repeat=8):
        if s.count(-h) % 2 == 0:
            add(s, 1)
    for i in range(8):
        for s in (1, -1):
            v = [F(0)] * 8
            v[i] = F(s)
            add(v, -16)
    add([F(0)] * 8, 128)
    # remove the U(1) of U(3): colour weight = c - mean
    e = {}
    for (c, a, b), m in d.items():
        t = sum(c) / 3
        e[(tuple(x - t for x in c), a, b)] = e.get((tuple(x - t for x in c), a, b), 0) + m
    return {k: v for k, v in e.items() if v}


def main():
    print("one full family (quarks, lepton, right neutrino); entry = levels (k3, k2, kY) forced")
    for name, f in (("family", lambda n: pattern(n, True)), ("quarks + U(1)_B", quarks_b)):
        for nc in range(1, 13):
            print(name, "N_c =", nc, {D: str(fits(f(nc), nc, D)).replace("Fraction", "") for D in DIMS})
    print("lepton doublet of the other hand, N_c = 3:", {D: fits(pattern(3, True, -1), 3, D) for D in DIMS})
    print("weak SU(M), reading C, no U(1): (N_c, M, leptons) -> D = 4, D = 8")
    for lep in (True, False):
        for nc, m in product(range(2, 6), repeat=2):
            print("  ", nc, m, lep, [str(fits_weak(nc, m, lep, D)) for D in (4, 8)])
    print("D = 10, SO(16) x SO(16):")
    for k, v in sorted(ten().items()):
        print("  colour", [str(x) for x in k[0]], "weak", k[1], k[2], "net", v)


if __name__ == "__main__":
    main()
