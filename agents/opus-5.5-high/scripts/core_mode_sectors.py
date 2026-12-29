# ruff: noqa: E501, I001
"""Right-moving states of a turned sector, exact fractions (task core-mode, R10700-R10705).

A plane = two real bosons and two real fermions, turned by the angle t.  One complex fermion has the modes
1/2 + t + n (H charge +1) and 1/2 - t + n (charge -1) over a vacuum of charge t; the R sector is t -> t + 1/2.
Every state is (energy, H, boson modes, fermion modes), with H = (helicity; three internal charges).
Class of the state: H - k.phi in D4: O or V (NS), S or C (R).  The superstring keeps V and S.
Run: python core_mode_sectors.py
"""
from collections import Counter
from fractions import Fraction as F
from math import floor

H2 = F(1, 2)


def red(x):
    """Representative in [-1/2, 1/2)."""
    return x - floor(x + H2)


def states(turn, ramond, top):
    """States with energy <= top of one chiral half (four planes, turn[0] = spacetime)."""
    e0, h0, modes = F(0), [], []
    for a, t in enumerate(turn):
        f, h = t % 1, red(t + (H2 if ramond else 0))
        e0 += -F(1, 12) + f * (1 - f) / 2 - F(1, 24) + h * h / 2
        h0.append(h)
        for n in range(3):
            for e, c in ((f + n, 1), (1 - f + n, -1)):
                if e > 0:
                    modes.append((e, False, a, c))
            modes += [(H2 + h + n, True, a, 1), (H2 - h + n, True, a, -1)]
    modes = [m for m in modes if m[0] <= top - e0]
    out = []

    def go(i, e, h, names):
        if i == len(modes):
            out.append((e, tuple(h), tuple(names)))
            return
        me, fermion, a, c = modes[i]
        k = 0
        while e + k * me <= top and (k < 2 if fermion else k < 9):
            g = list(h)
            g[a] += c * k if fermion else 0
            go(i + 1, e + k * me, g, names + [("psi" if fermion else "alpha", a, me, c)] * k)
            k += 1
    go(0, e0, h0, [])
    return e0, sorted(out)


def cls(h, turn, ramond):
    d = [x - t for x, t in zip(h, turn, strict=True)]
    if ramond:                                          # S contains V - (-1/2, 1/2, 1/2, 1/2)
        d = [x + s for x, s in zip(d, (-H2, H2, H2, H2), strict=True)]
    assert all(x.denominator == 1 for x in d), d
    odd = sum(d) % 2 == 1
    return ("S" if odd else "C") if ramond else ("V" if odd else "O")


def helicity(names, h):
    return h[0] + sum(c for k, a, _, c in names if k == "alpha" and a == 0)


def show(title, turn, top=F(1, 6)):
    print(f"\n{title}: turn {tuple(map(str, turn))}")
    res = {}
    for ramond in (False, True):
        e0, out = states(turn, ramond, top)
        print("  ", "R " if ramond else "NS", "vacuum", e0)
        for e, h, names in out:
            c = cls(h, turn, ramond)
            res.setdefault((c, e), []).append(helicity(names, h))
            if e <= 0:
                print(f"      E = {str(e):5} class {c} {'kept' if c in 'VS' else 'cut '} H = ({', '.join(map(str, h))})",
                      " ".join(f"{k}[{a}]_-{m}" for k, a, m, _ in names) or "vacuum")
    for (c, e), hel in sorted(res.items(), key=lambda x: (x[0][1], x[0][0])):
        print(f"   level {str(e):5} class {c}: {len(hel):3} states, helicities", dict(sorted((str(k), v) for k, v in Counter(hel).items())))
    for e in {e for _, e in res}:                        # one supersymmetry: as many S as V states
        assert len(res.get(("V", e), [])) == len(res.get(("S", e), [])), e
    return res


def spinor_angles(t):
    """|angle| on the vector and on the two spinors of SO(8)."""
    from itertools import product
    v = sorted([abs(red(x)) for x in t] * 2)
    s = {1: [], -1: []}
    for e in product((1, -1), repeat=4):
        p = e[0] * e[1] * e[2] * e[3]
        s[p].append(abs(red(sum(a * b for a, b in zip(e, t, strict=True)) / 2)))
    return v, sorted(s[1]), sorted(s[-1])


def cycles(shape, top):
    """24 bosons in cycles {length: how many}: energy of the vacuum and number of states by level."""
    e0 = -sum(F(m, 24 * d) for d, m in shape.items())
    modes = [F(n, d) for d, m in shape.items() for _ in range(m) for n in range(1, 3 * d) if F(n, d) <= top - e0]
    lev = Counter({e0: 1})
    for m in modes:
        new = Counter()
        for e, n in lev.items():
            while e <= top:
                new[e] += n
                e += m
        lev = new
    return e0, dict(sorted(lev.items()))


if __name__ == "__main__":
    t = (F(0), F(1, 6), F(1, 6), -F(1, 3))
    for k in range(6):
        show(f"T{k} of (1/6, 1/6, 1/3)", tuple(k * x for x in t), F(1, 3) if k == 1 else F(0))
    show("right partner of 6A, two 3-cycles", (F(0), F(0), F(1, 3), -F(1, 3)))
    print("\n|angles| on vector, spinor, conjugate spinor")
    for x in (t, (F(0), F(0), F(1, 3), -F(1, 3))):
        v, s, c = spinor_angles(x)
        print("  ", *([str(y) for y in w] for w in (v, s, c)), "same:", v == s == c)
    print("\nleft 6A:", *(f"{e}: {n}," for e, n in cycles({1: 2, 2: 2, 3: 2, 6: 2}, F(1, 6))[1].items()))
    print("\nterm by term, energy per real field and lowest mode, T1")
    for a, x in enumerate(map(abs, t)):
        b, f = (-F(1, 24) + x * (1 - x) / 4, -F(1, 48) + x * x / 4)
        print(f"   plane {a} angle {x}: boson {b} from {x or 1}, fermion {f} from {H2 - x}, plane {2 * b + 2 * f}")
    # lowest kept state massless <=> largest angle = sum of the others (angles in [0, 1/2], one plane still)
    n = 0
    for N in range(2, 25):
        for i in range(N // 2 + 1):
            for j in range(i, N // 2 + 1):
                for m in range(j, N // 2 + 1):
                    e = -H2 + F(i + j + m, 2 * N) + H2 - F(m, N)
                    assert (e == 0) == (i + j == m)
                    n += 1
    print("\nmassless lowest fermion mode <=> t3 = t1 + t2:", n, "angle triples checked")
    pool = [F(i, 12) for i in range(7)]
    print("vacuum -1/6 and first fermion mode 1/6 (steps of 1/12):",
          [tuple(map(str, (a, b, c))) for a in pool for b in pool for c in pool if a <= b <= c and (a + b + c) / 2 == F(1, 3) and H2 - c == F(1, 6)])
