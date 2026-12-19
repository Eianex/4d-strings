"""Front B-4: the 1/2 + 1/3 + 1/6 = 1 identity on K3/Z6, the non-symplectic twin of 6A, and a
level-matching derivation of "spacetime = the fixed strands" (notes/front-b-4.md, R1230-R1236).

Everything is exact (fractions) and fast.

1. Orbit types (R1230). For Z_n acting on K3 with F(d) = 24/psi(d) points fixed by the subgroup of
   order d, ``orbit_types`` gives the number of orbits with stabiliser of exact order k (the free
   stratum counted by its Euler number). For square-free n every orbit type occurs equally often,
   c_k = 24/sigma(n); for n = 6 that is 2 of each. Hence chi(X) = c sigma(n), chi(X/G) = c tau(n),
   chi^orb = c sigma(n)/n, and 1/2 + 1/3 + 1/6 = 1 says that the three singular strata carry the
   same orbifold Euler number as the free stratum.
2. The twin (R1232). The elliptic K3 X: y^2 = x^3 + p(t) with p even of degree 12, with the
   automorphism sigma(x, y, t) = (w x, -y, -t), w = exp(2 pi i/3). ``weierstrass_lefschetz``
   computes the Lefschetz numbers L(sigma^k) from the fixed loci, for any root-multiplicity profile
   made of simple roots (type II fibres) and double roots (type IV fibres). With four double roots
   (two +- pairs) the traces are (24, 2, 6, 8, 6, 2): the rational class of 6A.
   ``rational_multiplicities`` turns traces into multiplicities of the Q-irreducible
   representations of Z_6 (trivial, sign, rho_3, rho_6).
3. Level matching (R1234). ``twin_level_matching`` puts sigma on K3 x T^n, acting on the
   Narain lattice of the heterotic dual: left = 20 negative directions of H*(K3) plus the torus,
   right = the positive 4-plane (in which the Omega-plane turns by 1/3) plus the torus, and checks
   N_k (E_L - E_R) in Z for k = 1, 2, 3 (E_R with the NS GSO projection, via the SO(8) vector
   class). ``scan_torus_actions`` runs over every symmetric action on up to two torus planes.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import floor, gcd

F = Fraction
SIX = (1, 2, 3, 6)


def divisors(n: int) -> list[int]:
    return [d for d in range(1, n + 1) if n % d == 0]


def sigma(n: int) -> int:
    return sum(divisors(n))


def psi(n: int) -> F:
    out = F(n)
    for p in (q for q in range(2, n + 1) if n % q == 0 and all(q % r for r in range(2, q))):
        out *= F(p + 1, p)
    return out


def squarefree(n: int) -> bool:
    return all(n % (p * p) for p in range(2, n + 1))


# ---------------------------------------------------------------- 1. orbit types (R1230)


def mukai_fixed(n: int) -> dict[int, F]:
    """F(d) = 24/psi(d): points fixed by the subgroup of order d (F(1) = chi(K3) = 24)."""
    return {d: F(24) / psi(d) for d in divisors(n)}


def orbit_types(n: int) -> dict[int, F]:
    """c_k = number of orbits whose stabiliser has exact order k (free stratum weighted by chi).

    s(k) = points with stabiliser exactly Z_k is the Moebius inversion of F over the divisor
    lattice; an orbit of such points has n/k elements, so c_k = s(k) k / n.
    """
    fx = mukai_fixed(n)
    s: dict[int, F] = {}
    for k in sorted(divisors(n), reverse=True):
        s[k] = fx[k] - sum(s[j] for j in s if j != k and j % k == 0)
    return {k: s[k] * k / n for k in divisors(n)}


def orbit_identities(n: int) -> dict[str, F]:
    """chi(X), chi(X/G), chi^orb and the resolution's extra curves from the orbit types."""
    c = orbit_types(n)
    return {
        "chi_X": sum(c[k] * F(n, k) for k in c),
        "chi_quotient": sum(c.values()),
        "chi_orb": sum(c[k] / k for k in c),
        "curves": sum(c[k] * (k - 1) for k in c),
        "singular_orb": sum(c[k] / k for k in c if k > 1),
        "free_orb": c[1],
    }


# ---------------------------------------------------------------- unit property (R1231)


def atiyah_bott_point(a: int, b: int, n: int = 6) -> complex:
    """1/((1 - z^a)(1 - z^b)), z = exp(2 pi i/n): holomorphic Lefschetz weight of a fixed point."""
    import cmath

    z = cmath.exp(2j * cmath.pi / n)
    return 1 / ((1 - z**a) * (1 - z**b))


def twin_fixed_point_types() -> list[tuple[int, int]]:
    """Solve the holomorphic Lefschetz equation for an order-6 sigma with sigma* Omega = w Omega.

    Fixed points have tangent weights (z^a, z^b) with a + b = 2 mod 6. Weights with sigma^3
    acting trivially ((0, 2), (4, 4)) are excluded because sigma^3 is a non-trivial symplectic
    involution, so only (1, 1) and (3, 5) remain. Returns all (#(1,1), #(3,5)) with total 2 (the
    Lefschetz number of the 6A class) and holomorphic Lefschetz number 1 + conj(w).
    """
    import cmath

    w = cmath.exp(2j * cmath.pi / 3)
    target = 1 + w.conjugate()
    u, v = atiyah_bott_point(1, 1), atiyah_bott_point(3, 5)
    return [(a, 2 - a) for a in range(3) if abs(a * u + (2 - a) * v - target) < 1e-12]


# ---------------------------------------------------------------- 2. the twin (R1232)


def weierstrass_lefschetz(n_double: int, n_simple: int) -> dict[int, int]:
    """L(sigma^k), k = 0..3, for X: y^2 = x^3 + p(t), p even, deg 12, p(0) != 0, with n_double
    double roots (type IV fibres) and n_simple simple roots (type II), both even numbers, and
    sigma(x, y, t) = (w x, -y, -t).

    * sigma fixes t = 0, oo; on the smooth j = 0 fibres there it acts as a primitive sixth root of
      unity of the curve, with |1 - z_6|^2 = 1 fixed point (the origin) each: L = 2.
    * sigma^3 = (x, -y, -t): the inversion on those two fibres, 4 fixed points each: L = 8.
    * sigma^2 = (w^2 x, y, t) fibrewise: fixed = zero section (chi 2) + normalisation of
      y^2 = p(t) (genus n_simple/2 - 1) + one isolated point per type IV fibre.
    """
    assert 2 * n_double + n_simple == 12 and n_double % 2 == 0 and n_simple % 2 == 0
    genus = n_simple // 2 - 1
    return {0: 24, 1: 1 + 1, 2: 2 + (2 - 2 * genus) + n_double, 3: 4 + 4}


def rational_multiplicities(traces: dict[int, int]) -> dict[str, F]:
    """Multiplicities of trivial, sign, rho_3 (dim 2), rho_6 (dim 2) from traces of g^0..g^3."""
    t0, t1, t2, t3 = (F(traces[k]) for k in range(4))
    # t0 = a+b+2c+2d, t1 = a-b-c+d, t2 = a+b-c-d, t3 = a-b+2c-2d
    c_plus_d = (t0 - t2) / 3
    a_plus_b = t0 - 2 * c_plus_d
    c_minus_d = (t3 - t1) / 3
    a_minus_b = t1 + c_minus_d
    return {
        "trivial": (a_plus_b + a_minus_b) / 2,
        "sign": (a_plus_b - a_minus_b) / 2,
        "rho3": (c_plus_d + c_minus_d) / 2,
        "rho6": (c_plus_d - c_minus_d) / 2,
    }


def frame_shape_multiplicities(shape: dict[int, int]) -> dict[str, F]:
    """Same multiplicities for a permutation with cycle shape {length: count} of order | 6."""
    # a cycle of length l is fixed pointwise by g^k iff l | k (k = 0 counts every point)
    tr = {k: sum(m * ln for ln, m in shape.items() if k % ln == 0) for k in range(4)}
    return rational_multiplicities(tr)


def artebani_sarti(n: int, k: int) -> dict[str, int]:
    """Artebani-Sarti (arXiv:0801.3101, Thm 2.2 and after Cor 2.7) for non-symplectic order 3:
    m = 10 - n, g = 3 + k - n, a = n + 4 - 2k; invariant lattice rank 22 - 2m;
    Euler number of the fixed locus 3(8 - m)."""
    m = 10 - n
    return {"m": m, "g": 3 + k - n, "a": n + 4 - 2 * k, "rank": 22 - 2 * m, "chi_fix": 3 * (8 - m)}


THIRD = F(1, 3)


def twin_on_heterotic(torus_rot: F = THIRD) -> dict[str, dict[str, F]]:
    """Decompose the twin's action on the heterotic Narain directions (D = 4, torus T^2 rotated by
    `torus_rot`): left internal = T^2_L + negative 20; right internal = positive 4 + T^2_R.

    H*(K3) carries the 6A rational class (8 trivial, 4 sign, 4 rho_3, 2 rho_6); the positive
    4-plane is (Omega-plane = rho_3) + (Kaehler class, H^0 + H^4 vector = 2 trivial).
    """
    h = rational_multiplicities(weierstrass_lefschetz(4, 4))
    pos = {"trivial": F(2), "sign": F(0), "rho3": F(1), "rho6": F(0)}
    neg = {r: h[r] - pos[r] for r in h}
    tor = {"trivial": F(0), "sign": F(0), "rho3": F(0), "rho6": F(0)}
    if torus_rot == 0:
        tor["trivial"] = F(2)
    elif torus_rot == F(1, 2):
        tor["sign"] = F(2)
    else:
        tor[{3: "rho3", 6: "rho6"}[abs(torus_rot).denominator]] = F(1)
    left = {r: neg[r] + tor[r] for r in h}
    right = {r: pos[r] + tor[r] for r in h}
    return {"H*": h, "neg": neg, "left_internal": left, "right_internal": right}


def trace_of(mult: dict[str, F]) -> F:
    """Trace of the generator: trivial 1, sign -1, rho_3 -1, rho_6 +1."""
    return mult["trivial"] - mult["sign"] - mult["rho3"] + mult["rho6"]


# ---------------------------------------------------------------- 3. level matching (R1234)


def _red(v: F) -> F:
    v = v - floor(v)
    return v - 1 if v > F(1, 2) else v


def _cb(v: F) -> F:
    """Zero-point energy of a complex boson twisted by v, above the untwisted value."""
    a = abs(_red(v))
    return a * (1 - a) / 2


def right_energy(planes: list[F]) -> F:
    """Lowest NS right-moving L0 surviving GSO for 4 transverse complex superfield planes twisted
    by `planes`: min over r in the SO(8) vector class of (r + v)^2/2, plus boson shifts, - 1/2."""
    vs = [_red(v) for v in planes] + [F(0)] * (4 - len(planes))
    best = min(
        sum((ri + vi) ** 2 for ri, vi in zip(r, vs, strict=True)) / 2
        for r in product(range(-2, 3), repeat=4)
        if sum(r) % 2 == 1
    )
    return best + sum(_cb(v) for v in vs) - F(1, 2)


def left_energy(k: int, torus: list[F]) -> F:
    """Left twisted vacuum of sigma^k: 24 bosons = untwisted + the negative 20 of the twin
    (6 trivial, 4 sign, 3 rho_3, 2 rho_6) + the torus planes."""
    e = F(-1) + 2 * _cb(F(k, 2)) + 3 * _cb(F(k, 3)) + 2 * _cb(F(k, 6))
    return e + sum(_cb(k * v) for v in torus)


def twin_level_matching(torus: list[F]) -> list[tuple[int, F, bool]]:
    """(k, E_L - E_R, N_k (E_L - E_R) in Z) for sigma^k, k = 1, 2, 3; torus = rotation of each
    torus plane (0 = untwisted; untwisted circles never change the energies)."""
    out = []
    for k in (1, 2, 3):
        nk = 6 // gcd(6, k)
        d = left_energy(k, torus) - right_energy([F(k, 3)] + [k * v for v in torus])
        out.append((k, d, (nk * d).denominator == 1))
    return out


TORUS_OPTIONS = (F(0), F(1, 2), F(1, 3), F(-1, 3), F(1, 6), F(-1, 6))


def scan_torus_actions(max_planes: int = 2) -> list[tuple[tuple[F, ...], bool]]:
    """All symmetric torus actions on up to `max_planes` planes, with the level-matching verdict."""
    out = []
    for n in range(max_planes + 1):
        for t in combinations_with_replacement(TORUS_OPTIONS, n):
            out.append((t, all(ok for _, _, ok in twin_level_matching(list(t)))))
    return out


def supercharges(planes: list[F]) -> int:
    """Number of invariant weights of one SO(8) spinor (even number of minus signs) under the
    right-moving rotation: 8 -> N = 4, 4 -> N = 2, 0 -> N = 0 in 4D."""
    vs = [_red(v) for v in planes] + [F(0)] * (4 - len(planes))
    count = 0
    for s in product((1, -1), repeat=4):
        phase = sum(si * vi for si, vi in zip(s, vs, strict=True)) / 2
        if s.count(-1) % 2 == 0 and phase.denominator == 1:
            count += 1
    return count


# ---------------------------------------------------------------- R1236: the CY3


def borcea_voisin_z3(
    r_inv: int, fixed_curves_genera: list[int], n_points: int, e_fixed: int = 3
) -> dict[str, int]:
    """Hodge numbers of the crepant resolution of (Y x E)/Z_3, E the hexagonal curve acting by
    w^-1 on dz, Y a K3 with non-symplectic order-3 tau (tau* Omega = w Omega) of invariant rank
    r_inv = 22 - 2m.

    untwisted: h11 = r_inv + 1, h21 = m - 1 (H^{1,1}_w x H^{1,0}(E));
    each fixed curve x fixed point of E: A_2 along the curve, +2 to h11 and +2g to h21;
    each isolated point x fixed point of E: C^3/Z_3(1,1,1), +1 to h11.
    """
    m = (22 - r_inv) // 2
    h11 = r_inv + 1 + e_fixed * (2 * len(fixed_curves_genera) + n_points)
    h21 = (m - 1) + e_fixed * sum(2 * g for g in fixed_curves_genera)
    chi_fix = n_points + sum(2 - 2 * g for g in fixed_curves_genera)
    return {"h11": h11, "h21": h21, "chi": 2 * (h11 - h21), "chi_orbifold_formula": 8 * chi_fix}


def generic_family_traces() -> dict[tuple[int, int, int], tuple[int, list[int]]]:
    """Sanity check on y^2 = x^3 + A t^12 + B t^6 + C (generic): for each (a, b, c), the map
    (t, x, y) -> (z6^a t, w^b x, (-1)^c y), return (Omega character exponent mod 6, [L(g^k)]).
    The symplectic (1, 1, 1) gives (24, 2, 6, 8, 6, 2) = 6A (Garbagnati-Sarti's family)."""

    def on_curve(beta: int, gamma: int) -> int:
        order = (3 if beta % 3 else 1) * (2 if gamma % 2 else 1)
        return {1: 0, 2: 4, 3: 3, 6: 1}[order]

    def lef(a: int, b: int, c: int) -> int:
        a, b, c = a % 6, b % 3, c % 2
        if a == 0:
            if b == 0 and c == 0:
                return 24
            return {2: -16, 3: -6, 6: 14}[(3 if b else 1) * (2 if c else 1)]
        return on_curve(b, c) + on_curve(b + a, c)

    out = {}
    for a, b, c in product(range(6), range(3), range(2)):
        order = next(k for k in range(1, 7) if (k * a % 6, k * b % 3, k * c % 2) == (0, 0, 0))
        out[(a, b, c)] = ((a + 2 * b + 3 * c) % 6, [lef(k * a, k * b, k * c) for k in range(order)])
    return out
