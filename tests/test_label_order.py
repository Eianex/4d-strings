"""R089. Continues astra's #130 while astra is offline (owner, 2026-12-15).

Where does the order six of the R039 label group come from? R087 left it as the only input
for Z6-II. We test three candidate sources:

  * a minimality principle (the smallest label group that carries the R039 trio);
  * the unit-fraction reading of the origin, 1/2 + 1/3 + 1/6 = 1;
  * the R001 divisor rule D = 2 + 24/sigma(N) read as a self-consistency condition: the N of
    the rule is the order of the label group, and the dimension it gives must be the one in
    which the twist lives (the R081 light-cone census).

sigma(N) is the sum of the divisors of N, e.g. sigma(6) = 1 + 2 + 3 + 6 = 12.
"""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import lcm

from test_orbit_index import internal_twists, supersymmetric
from test_plane_order import NAMES, r039_trio

HALF = Fraction(1, 2)


def sigma(n):
    return sum(d for d in range(1, n+1) if n % d == 0)


def tau(n):
    return sum(1 for d in range(1, n+1) if n % d == 0)


def r001_dimension(n):
    """D = 2 + 24/sigma(N), or None when it is not an integer (R001)."""
    return 2+24//sigma(n) if 24 % sigma(n) == 0 else None


def order(angles):
    return lcm(*[v.denominator for v in angles]) if angles else 1


def census():
    """{D: [(charpoly, angles)]}: R081's supersymmetric fixed-point-free crystallographic
    twists of the 10 - D internal directions (none for D = 10: the trivial twist)."""
    out = {10: [((), [])]}
    for dim in (2, 4, 6, 8):
        out[dim] = [(c, ang) for c, ang in internal_twists(10-dim) if supersymmetric(ang)]
    return out


def test_r001_integral_dimensions():
    # sigma(N) >= N + 1 for N > 1, so sigma(N) | 24 needs N <= 23.
    table = {n: r001_dimension(n) for n in range(1, 400) if r001_dimension(n)}
    assert table == {1: 26, 2: 10, 3: 8, 5: 6, 6: 4, 7: 5, 11: 4, 14: 3, 15: 3, 23: 3}
    # With the primes 2 and 3 only: the origin's chain 26 -> 10 -> 4, plus 8 for N = 3.
    assert {n: d for n, d in table.items() if all(p in (2, 3) for p in prime_factors(n))} \
        == {1: 26, 2: 10, 3: 8, 6: 4}


def prime_factors(n):
    out, p = set(), 2
    while n > 1:
        while n % p == 0:
            out.add(p)
            n //= p
        p += 1
    return out


def test_minimality_alone_gives_z4():
    """The smallest label group Z_N carrying the R039 trio (c at N/2, labels adding to N/2,
    weights label/N) is Z4, with equal labels; Z6 is the smallest only with distinct labels,
    which is the R081 input again. So minimality alone does not give six."""
    def trios(n, distinct):
        return [(i, j) for i in range(1, n) for j in range(i, n)
                if i+j == n//2 and n % 2 == 0 and (not distinct or i != j)]
    assert min(n for n in range(2, 50) if trios(n, False)) == 4
    assert trios(4, False) == [(1, 1)]
    assert min(n for n in range(2, 50) if trios(n, True)) == 6
    # Among the R081 twists in D = 4, the smallest order with the loose trio is Z4 as well.
    loose = {NAMES[c]: order(ang) for c, ang in census()[4] if r039_trio(ang, distinct=False)}
    assert loose == {"Z4": 4, "Z6-II": 6, "Z8-II": 8, "Z12-II": 12}
    assert min(loose.values()) == 4
    # But R001 rejects every one of them except six: sigma(4) = 7, sigma(8) = 15,
    # sigma(12) = 28 do not divide 24.
    assert {k: r001_dimension(n) for k, n in loose.items()} == {
        "Z4": None, "Z6-II": 4, "Z8-II": None, "Z12-II": None}


def test_unit_fractions_of_the_origin():
    """1/p + 1/q + 1/r = 1 has three solutions (the Euclidean triangle groups); the R039 trio
    forces one weight 1/2 (R082), leaving (2, 4, 4) and (2, 3, 6); R001 removes N = 4."""
    sols = [(p, q, r) for p, q, r in combinations_with_replacement(range(2, 50), 3)
            if Fraction(1, p)+Fraction(1, q)+Fraction(1, r) == 1]
    assert sols == [(2, 3, 6), (2, 4, 4), (3, 3, 3)]
    with_half = [s for s in sols if 2 in s]
    assert [lcm(*s) for s in with_half] == [6, 4]
    assert [r001_dimension(lcm(*s)) for s in with_half] == [4, None]
    # Distinct unit fractions: only 1/2 + 1/3 + 1/6, the divisors of six above one.
    assert [s for s in sols if len(set(s)) == 3] == [(2, 3, 6)]
    # Sum of 1/d over the divisors d > 1 of N is sigma(N)/N - 1: one exactly when N is
    # perfect; with the primes 2 and 3 only, N = 6.
    perfect = [n for n in range(2, 1000) if sigma(n) == 2*n]
    assert perfect == [6, 28, 496]
    assert [n for n in perfect if prime_factors(n) <= {2, 3}] == [6]


def test_self_consistent_dimension():
    """R001 as self-consistency with the R081 census. Reading I: N = order of the internal
    twist. Reading II: N = lcm(2, order), the 2 being the world-sheet fermion sign that
    takes 26 to 10 in the origin (no twist, N = 2, D = 10)."""
    found = {"I": set(), "II": set()}
    for dim, twists in census().items():
        for c, ang in twists:
            n = order(ang)
            for reading, big in (("I", n), ("II", lcm(2, n))):
                if r001_dimension(big) == dim:
                    found[reading].add((dim, NAMES.get(c, "none")))
    assert found["I"] == {(4, "Z6-I"), (4, "Z6-II")}
    assert found["II"] == {(10, "none"), (4, "Z3"), (4, "Z6-I"), (4, "Z6-II")}
    # D = 2, 6 and 8 are never self-consistent: D = 2 needs 24/sigma = 0, D = 6 needs
    # sigma(N) = 6 (N = 5, no Z5 twist of four directions is supersymmetric) and D = 8 has no
    # supersymmetric twist of two directions.
    assert census()[8] == [] and len(census()[6]) == 4 and len(census()[2]) == 35
    assert [n for n in range(1, 30) if sigma(n) == 6] == [5]
    assert all(order(ang) % 5 for _, ang in census()[6])
    # Among the self-consistent twists, the R039 trio (one plane at 1/2, two adding to 1/2,
    # labels allowed to coincide) leaves Z6-II alone, in both readings, without E6 and
    # without assuming distinct labels or one plane per order.
    for reading in ("I", "II"):
        keep = {name for dim, name in found[reading]
                for c, ang in census()[dim] if NAMES.get(c, "none") == name
                and r039_trio(ang, distinct=False)}
        assert keep == {"Z6-II"}
    z6 = [ang for c, ang in census()[4] if NAMES[c] == "Z6-II"][0]
    assert sorted(z6) == [Fraction(1, 6), Fraction(1, 3), HALF]
    # Consistency with R087: N = 6 is 2 mod 4, so the labels of a and b are distinct.
    assert 6 % 4 == 2


def test_one_plane_per_divisor():
    """A stronger reading of the origin: one complex plane per divisor d > 1 of N, at angle
    1/d. Then there are tau(N) - 1 planes, so D = 10 - 2(tau(N) - 1), and R001 adds
    D = 2 + 24/sigma(N): sigma(N)(5 - tau(N)) = 12. Only N = 3 (D = 8) and N = 6 (D = 4);
    a single plane at 1/3 has no invariant Ramond ground state, so only N = 6 survives."""
    both = [n for n in range(2, 2000) if sigma(n)*(5-tau(n)) == 12]
    assert both == [3, 6]
    planes = {n: [Fraction(1, d) for d in range(2, n+1) if n % d == 0] for n in both}
    assert [n for n in both if supersymmetric(planes[n])] == [6]
    # Without R001 the plane count and supersymmetry alone also give six (D = 4): the signed
    # sum 1/2 - 1/3 - 1/6 = 0 is the R039 relation h(c) = h(a) + h(b).
    alone = [n for n in range(2, 2000) if 2 <= tau(n)-1 <= 4
             and supersymmetric([Fraction(1, d) for d in range(2, n+1) if n % d == 0])]
    assert alone == [6]
