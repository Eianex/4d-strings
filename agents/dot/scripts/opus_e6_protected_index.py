"""Refine the local E6 chirality index by the surviving abelian current.

Read the full R6000 export from Opus-high (pin 1283bc1).
Run with PYTHONPATH pointing at that checkout's src.
"""

from collections import Counter
from fractions import Fraction as F

from strings4d import e6_three_three_one as e

# X = 3(A - 4W), Y = A + W; A is the hidden part of Y.
# Complete SU(5) representations organize the SM labels only.
FIVE = ((3, 1, F(-1, 3)), (1, 2, F(1, 2)))
BAR_FIVE = ((-3, 1, F(1, 3)), (1, 2, F(-1, 2)))
TEN = ((3, 2, F(1, 6)), (-3, 1, F(-2, 3)), (1, 1, F(1)))
ONE = ((1, 1, F(0)),)


def conjugate(key):
    c, d, y, x = key
    return (-c if abs(c) == 3 else c, d, -y, -x)


def content(t, witness):
    c, w, y = witness
    family = 3 - c - w
    out = Counter()
    for _, rep, q in e.multiplets(t):
        ab = e.dot(q, y)
        for dim, ww in e._weak_parts(rep[w]):
            x = 3 * (ab - 4 * ww)
            assert x.denominator == 1
            out[rep[c], dim, ab + ww, int(x)] += abs(rep[family])
    return out


def index(full):
    return +Counter({key: n - full[conjugate(key)] for key, n in full.items()})


def trace(full):
    """Charge traces for chiral matter only (no vector multiplets)."""
    return tuple(
        sum(abs(c) * d * n * u(y, x) for (c, d, y, x), n in full.items())
        for u in (lambda y, x: y * y, lambda y, x: y * x, lambda y, x: x * x)
    )


def main():
    level_a, level_w = F(8, 3), F(2, 3)
    assert 3 * (level_a - 4 * level_w) == 0
    assert 9 * (level_a + 16 * level_w) == 120
    expected = Counter()
    for multiplet, x, n in ((TEN, -2, 3), (BAR_FIVE, 1, 6), (FIVE, 4, 3), (ONE, -5, 6)):
        expected.update({(*p, x): n for p in multiplet})
    assert sum(abs(c) * d * n for (c, d, _, _), n in expected.items()) == 81
    assert trace(expected) == (15, 0, 540)
    count = 0
    for t in e.load().values():
        assert e.census_ok(t)
        for witness in t["witnesses"]:
            assert e.k_y(t, witness) == level_a + level_w
            full = content(t, witness)
            assert index(full) == expected
            assert trace(full) == (24, -48, 1296)
            # All SM-singlet directions except the six W3 components
            # are neutral under both commuting abelian currents.
            assert {x: n for (c, d, y, x), n in full.items() if (c, d, y) == (1, 1, 0)} == {
                0: 63,
                -5: 6,
            }
            # Each retained chiral SU(5) block separately has Tr(YX)=0.
            for multiplet, x in ((TEN, -2), (BAR_FIVE, 1), (FIVE, 4), (ONE, -5)):
                assert trace(Counter({(*p, x): 1 for p in multiplet}))[1] == 0
            count += 1
    assert count == 144
    print(count, "canonical witnesses; protected Weyl components: 81")
    print("chiral-matter traces (YY,YX,XX): full (24,-48,1296), protected (15,0,540)")


if __name__ == "__main__":
    main()
