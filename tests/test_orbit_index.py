"""R080 and R081. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R080: the signed norm-two index of the order-six orbit 000123, resolved by A2 + 2A1
weights and both primitive abelian charges, compared with the 000240 index of R067.
R081: which transverse splittings survive the light-cone anomaly, the Ramond intercept
and a fixed-point-free crystallographic twist of the internal directions.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd

import sympy as sp

from test_orbit_twist import G, W, invariant_simple_roots, shifted_shell

THETA = sp.Matrix([[1, 2, 3, 2, 1, 2]])
EMBED = (sp.eye(7)[:5, :]-sp.eye(7)[1:6, :]).col_join(sp.eye(7)[6, :])
LATTICE = sp.eye(6)[:5, :].col_join(THETA).inv()*EMBED
METRIC = sp.diag(1, 1, 1, 1, 1, 1, 2)
s, t, a, b, x, y = sp.symbols('s t a b x y')


def norm_two_index(rep, orientation, half, sectors=range(6)):
    """R067 pairing: left p in L + cW + kA with p² = 2, right spinor shell of R062.

    Returns the signed count (twice the right helicity) per left momentum 12p,
    summed over the sectors k in `sectors` (all six by default)."""
    shift = [int(v) for v in 2*sp.Matrix([rep])*LATTICE]
    center = [int(v) for v in 12*W*LATTICE]
    index = Counter()
    for k, c, glue in product(sectors, range(3), (0, 6)):
        helicity = Counter()
        for v, j in shifted_shell(k, half, 6, c*orientation):
            helicity[j] += v[8]//6
        opts = [[n for n in range(-16, 17) if (n-k*u-c*r-glue) % 12 == 0]
                for u, r in zip(shift, center, strict=True)]
        for p in product(*opts):
            if sum(p[:6]) or sum(n*n for n in p)+p[-1]**2 != 288:
                continue
            phase = sum((2*n-k*u)*u for n, u in zip(p, shift, strict=True))
            phase += (2*p[-1]-k*shift[-1])*shift[-1]
            assert phase % 48 == 0
            index[p] += helicity[phase//48 % 6]
    return index


def labelled(index, rows):
    full = sp.Matrix(rows)*LATTICE
    out = Counter()
    for p, n in index.items():
        out[tuple(sp.Matrix([p])*METRIC*full.T/12)] += n
    return {k: n for k, n in out.items() if n}


def laurent(label_map, variables):
    return sp.expand(sum(n*sp.prod([v**e for v, e in zip(variables, k, strict=True)])
                         for k, n in label_map.items()))


def test_mixed_abelian_index():
    rep = (0, 0, 0, 1, 2, 3)
    simple, phases = invariant_simple_roots(rep)
    # Zero-phase roots: A1 (alpha_5), A1 (alpha_3), A2 (alpha_1, alpha_0).
    assert simple.tolist() == [[0, 0, 0, 0, 0, 1], [0, 0, 0, 1, 0, 0],
                               [0, 1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0]]
    assert phases == (10, 12, 15, 8, 15, 12)
    # Primitive basis of the root lattice orthogonal to A2 + 2A1. Each vector is
    # alpha + 2 beta for an A2 that contains one A1, so it is the charge that tells
    # a triplet (1, 1, -2) from its conjugate.
    charges = sp.Matrix([[0, 0, 0, 1, 2, 0], [2, 4, 6, 4, 2, 3]])
    assert charges*G*sp.Matrix(simple.T) == sp.zeros(2, 4)
    assert charges*G*charges.T == sp.diag(6, 6)
    beta3, beta5 = sp.Matrix([[0, 0, 0, 0, 1, 0]]), sp.Matrix([[1, 2, 3, 2, 1, 1]])
    assert charges.row(0) == sp.eye(6).row(3)+2*beta3
    assert charges.row(1) == sp.eye(6).row(5)+2*beta5
    assert (beta3*G*beta3.T)[0] == (beta5*G*beta5.T)[0] == 2
    assert (beta3*G*sp.eye(6).row(3).T)[0] == (beta5*G*sp.eye(6).row(5).T)[0] == -1
    # They span the whole complement in the root lattice: an integral vector
    # u = i r0 + j r1 needs i, j integral (the 6x6 Gram minor has gcd one).
    complement = (G*sp.Matrix(simple.T)).T.nullspace()
    assert len(complement) == 2
    minors = [charges[:, list(cols)].det() for cols in combinations(range(6), 2)]
    assert sp.gcd_list(minors) == 1

    rows = sp.Matrix(simple).col_join(charges)
    chi_s, chi_t = s+1/s, t+1/t
    big_x, big_y = x+1/x, y+1/y
    # T - T* for the resolved A2 (Dynkin variables a, b).
    triplet = a+b/a+1/b-(1/a+a/b+b)
    f = chi_s*chi_t+(big_x-2*big_y)*chi_s+(big_y-2*big_x)*chi_t+big_x*big_y
    expected = sp.expand(-triplet*(x-1/x)*(y-1/y)*f)
    for orientation, half in product((-1, 1), (-6, 6)):
        index = labelled(norm_two_index(rep, orientation, half), rows)
        assert Counter(index.values()) == {1: 108, -1: 108, 2: 48, -2: 48}
        poly = laurent(index, (s, t, a, b, x, y))
        assert sp.expand(poly-(-half//6)*expected) == 0
    # F is irreducible, not a multiple of three and, with the natural pairing
    # (t with x, s with y), equals the R067 block product plus a mixing term.
    numerator = sp.expand(f*s*t*x*y)
    assert sp.factor_list(numerator)[1] == [(numerator, 1)]
    assert sp.Poly(numerator, s, t, x, y).content() == 1
    block = (chi_t-big_x)*(chi_s-big_y)
    assert sp.expand(f-block-2*(big_x-big_y)*(chi_s-chi_t)) == 0
    # Forgetting either abelian charge, or the A2 charge that separates T and T*,
    # cancels every label. Forgetting only the A1 weights does not.
    assert sp.expand(expected.subs(x, 1)) == sp.expand(expected.subs(y, 1)) == 0
    # b -> 1 keeps only the A1 of the first A2 root and forgets its commuting charge.
    assert sp.expand(expected.subs(b, 1)) == 0
    assert sp.expand(expected.subs({s: 1, t: 1})) != 0


def test_order_three_block_restriction():
    """R067 kept the triplet charge; here we restrict two of its A2 blocks to
    A1 + U(1) with charge alpha + 2 beta and recover the form compared above."""
    rep = (0, 0, 0, 2, 4, 0)
    simple, _ = invariant_simple_roots(rep)
    rows = sp.Matrix(simple[[0, 5, 1, 2, 3, 4]])
    index = labelled(norm_two_index(rep, 1, -6), rows)
    # Dynkin (l1, l2) of a block -> A1 weight l1 and charge l1 + 2 l2.
    images = Counter()
    for k, n in index.items():
        images[(k[0], k[1], k[2], k[2]+2*k[3], k[4], k[4]+2*k[5])] += n
    poly = laurent(images, (a, b, t, x, s, y))
    triplet = a+b/a+1/b-(1/a+a/b+b)
    block_t = (x-1/x)*(t+1/t-x-1/x)
    block_s = (y-1/y)*(s+1/s-y-1/y)
    assert sp.expand(poly+3*triplet*block_t*block_s) == 0
    # Keeping the complementary charges, the restricted index does not cancel.
    assert poly != 0


def planes(order):
    """Angles a/m of the complex planes of one cyclotomic factor Phi_m (m >= 2)."""
    if order == 2:
        return [Fraction(1, 2)]
    return [Fraction(k, order) for k in range(1, (order+1)//2) if gcd(k, order) == 1]


def euler_phi(m):
    return sum(gcd(k, m) == 1 for k in range(1, m+1))


def supersymmetric(angles):
    # An invariant Ramond ground state exists for some spin lift iff a signed sum
    # of the angles is an integer (shift one angle by that integer).
    return any(sum(e*v for e, v in zip(signs, angles, strict=True)).denominator == 1
               for signs in product((-1, 1), repeat=len(angles)))


def internal_twists(rank):
    """Fixed-point-free integral rotations of a rank-`rank` internal lattice, by
    characteristic polynomial: products of Phi_m (m >= 2) of total degree `rank`,
    with Phi_2 in pairs so that every factor fills whole complex planes."""
    if rank % 2:
        return []  # an odd rotation in SO(rank) always fixes a direction
    factors = [m for m in range(2, 40) if (2 if m == 2 else euler_phi(m)) <= rank]
    out = []
    for size in range(1, rank//2+1):
        for combo in combinations_with_replacement(factors, size):
            if sum(2 if m == 2 else euler_phi(m) for m in combo) == rank:
                out.append((combo, [v for m in combo for v in planes(m)]))
    return out


def test_transverse_selection():
    # Light-cone anomaly: c = 12 on the right in transverse free fields with world-sheet
    # supersymmetry means 8 bosons and 8 Majorana fermions, and the Ramond ground energy
    # 8(-1/24) + 8(1/24) = 0 is the intercept. d of each are external, 8 - d internal.
    assert 8*Fraction(1) + 8*Fraction(1, 2) == 12
    assert 8*Fraction(-1, 24)+8*Fraction(1, 24) == 0
    census = {}
    distinct = {}
    for d in range(9):
        twists = internal_twists(8-d)
        good = [(combo, ang) for combo, ang in twists if supersymmetric(ang)]
        census[d] = len(good)
        # Orders of the complex planes, pairwise distinct (one plane per order).
        distinct[d] = [combo for combo, ang in good
                       if len({v.denominator for v in ang}) == len(ang)]
    # Anomaly plus intercept plus a fixed-point-free twist leave d = 0, 2, 4 (D = 2, 4, 6).
    assert {d for d, n in census.items() if n} == {0, 2, 4}
    assert census == {0: 35, 1: 0, 2: 9, 3: 0, 4: 4, 5: 0, 6: 0, 7: 0, 8: 0}
    # D = 6: the K3 orders 2, 3, 4, 6. D = 4: the nine supersymmetric Z_N of the
    # literature (Z3, Z4, Z6-I, Z6-II, Z7, Z8-I, Z8-II, Z12-I, Z12-II).
    good4 = [c for c, ang in internal_twists(6) if supersymmetric(ang)]
    assert good4 == [(7,), (2, 8), (2, 12), (3, 12), (4, 8), (2, 3, 6), (2, 4, 4),
                     (3, 3, 3), (3, 6, 6)]
    # One complex plane per order (no order repeated) selects a single case.
    assert {d: o for d, o in distinct.items() if o} == {2: [(2, 3, 6)]}
    assert planes(2)+planes(3)+planes(6) == [Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)]
    # Those orders are exactly the divisors of six above one.
    assert [m for m in range(2, 7) if 6 % m == 0] == [2, 3, 6]
