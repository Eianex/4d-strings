"""core-lean4: how far the realisation built in Lean goes (exact, Gaussian rationals).

Free bosons only, R = 0, no momentum.  `Pushed` asks the bracket of the two pushes to be the turn
times the energy on the vibrations of a position over the calm state.  Lean proves it for every n;
this program repeats it for n <= 4 and then asks the SAME on states that `Pushed` does not mention.

A state is {tuple of sorted (boson, n): (re, im)}.  Bosons 0, 1 are the positions of the plane;
`own` is the boson of the own turn, or None.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement


def add(out, key, c):
    old = out.get(key, (0, 0))
    new = (old[0] + c[0], old[1] + c[1])
    if new == (0, 0):
        out.pop(key, None)
    else:
        out[key] = new


def comb(*pairs):
    out = {}
    for c, v in pairs:
        re, im = c if isinstance(c, tuple) else (c, 0)
        for key, (x, y) in v.items():
            add(out, key, (re * x - im * y, re * y + im * x))
    return out


def a(e, n, v):
    out = {}
    if n == 0:
        return out
    for key, c in v.items():
        if n < 0:
            add(out, tuple(sorted((*key, (e, -n)))), c)
        elif (k := key.count((e, n))):
            rest = list(key)
            rest.remove((e, n))
            add(out, tuple(rest), (c[0] * k * n, c[1] * k * n))
    return out


def level(v):
    return max((sum(n for _, n in key) for key in v), default=0)


class Side:
    def __init__(self, bosons, own, cost):
        self.bosons, self.own, self.cost = bosons, own, cost

    def L(self, m, v):
        top = level(v) + abs(m)
        terms = []
        for e in range(self.bosons):
            for k in range(-top, top + 1):
                lo, hi = sorted((m - k, k))
                terms.append((F(1, 2), a(e, lo, a(e, hi, v))))
        return comb(*terms)

    def Q(self, i, v):
        terms = []
        for m in range(1, level(v) + 1):
            terms.append((F(1, m), a(i, -m, self.L(m, v))))
            terms.append((-F(1, m), self.L(-m, a(i, m, v))))
            if self.own is not None:
                j, sign = 1 - i, (0, 1 if i == 0 else -1)
                terms.append((sign, a(j, -m, a(self.own, m, v))))
                terms.append((sign, a(self.own, -m, a(j, m, v))))
        return comb(*terms)

    def J(self, v):
        """[J, a^1] = a^0 and [J, a^0] = -a^1; the own turn of the calm state is zero."""
        out = {}
        for key, c in v.items():
            for pos, (e, n) in enumerate(key):
                if e in (0, 1):
                    new = tuple(sorted((*key[:pos], (1 - e, n), *key[pos + 1:])))
                    s = 1 if e == 1 else -1
                    add(out, new, (s * c[0], s * c[1]))
        return out

    def defect(self, key):
        """([Q0, Q1] + (M^2/2) J) on one state, with M^2/4 = level - cost."""
        v = {key: (F(1), F(0))}
        return comb((1, self.Q(0, self.Q(1, v))), (-1, self.Q(1, self.Q(0, v))),
                    (2 * (level(v) - self.cost), self.J(v)))


def main():
    sides = [("24: 2 positions + 22", Side(24, None, F(1)), 2),
             ("12: 2 positions + own turn + 9", Side(12, 2, F(1, 2)), 3)]
    for name, side, spare in sides:
        asked = [bool(side.defect(((1, n),))) for n in range(1, 5)]
        kinds = (0, 1, 2, spare)
        quanta = sorted({(e, n) for e in kinds for n in (1, 2, 3)})
        others = [key for r in (1, 2, 3) for key in combinations_with_replacement(quanta, r)
                  if sum(n for _, n in key) <= 3]
        bad = [key for key in others if side.defect(key)]
        print(f"{name}: asked by Pushed, n = 1..4, failures {sum(asked)}/4; "
              f"other states up to level 3, failures {len(bad)}/{len(others)}; first: {bad[:1]}")
        if side.own is None:
            assert not any(asked) and not bad
        else:
            assert not any(asked) and ((2, 2),) in bad


if __name__ == "__main__":
    main()
