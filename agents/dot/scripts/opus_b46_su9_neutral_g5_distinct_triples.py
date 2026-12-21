"""Reproduce the W18 distinct-ternary corner and chain census."""

from collections import Counter
from itertools import combinations, product
from math import comb, factorial

O = (1 << 6) - 1
MASKS = range(O + 1)
X, Y = 0b100001, 0b010010
LEAD = tuple(m for m in MASKS if m.bit_count() in (0, 2) or m == X | Y)


def flags(allowed):
    """Positive-length leading chains, with no ordinary mark outside allowed."""
    active = tuple(m for m in LEAD if m & allowed == m)
    for length in (1, 2, 3):
        for chain in combinations(active, length):
            if all(a != b and a & b == a for a, b in zip(chain, chain[1:])):
                yield chain


def counts(d, allowed=O):
    if d == 0:
        return Counter({0: 1})
    c = Counter()
    for chain in flags(allowed):
        for surplus, n in counts(d - 1, allowed ^ chain[-1]).items():
            c[surplus + len(chain) - 1] += n
    return c


def split_compatible(a, b, full):
    return not all((a & b, a & (full ^ b), b & (full ^ a), full ^ (a | b)))


def main():
    triples = tuple(sum(1 << (4 * i + a) for i, a in enumerate(t))
                    for t in product(range(4), repeat=3))
    full = (1 << 18) - 1
    t = triples[0]
    for s, m, n in product(triples, MASKS, MASKS):
        a, b = t | (m << 12), s | (n << 12)
        expected = (((m & n) in (m, n)) if t == s else not (t & s or m & n))
        assert split_compatible(a, b, full) == expected, (s, m, n)
    assert sum(not (t & s) for s in triples) == 27
    assert 64 * 27 == 1728

    for d in range(1, 5):
        sets = sum(not any(a & b for a, b in combinations(ts, 2))
                   for ts in combinations(triples, d))
        assert sets == comb(4, d) ** 3 * factorial(d) ** 2
        c = counts(d)
        # Disjoint leading masks independently counted without the chain recursion.
        pairs = sum(comb(d, j) * factorial(6) // (factorial(6 - 2 * j) * 2**j)
                    for j in range(min(3, d) + 1))
        assert c[0] == pairs + d + d * (d - 1)
        assert max(c) == min(3, 2 * d)
        print(d, sets, sorted(c.items()))
    print("verified full four-intersection test for all 262144 choices at a reference T")


if __name__ == "__main__":
    main()
