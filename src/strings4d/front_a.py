"""Front A-1: the rule of 4 written natively in 4D free-fermion language (notes/front-a-1.md).

Light-cone gauge, one chiral side at a time, exact rational arithmetic (``fractions.Fraction``).
Conventions:

* A complex fermion with modes in ``a + Z`` (``0 <= a < 1``) has vacuum energy
  ``1/12 - a(1-a)/2`` (``a = 1/2``: NS, -1/24; ``a = 0``: R, +1/12). A real fermion has half.
* A complex boson with modes in ``a + Z`` has ``-1/12 + a(1-a)/2``; a real untwisted boson -1/24.
* KLT-style phase ``alpha = 2a - 1`` in (-1, 1]: ``alpha = 0`` is NS, ``alpha = 1`` is R.

Results R1100-R1107 (results/registry.toml). Only the primes 2 and 3 are used for physics claims;
the general enumerations below are kept only to show where the primes enter.
"""
from __future__ import annotations

from fractions import Fraction as F
from functools import reduce
from math import gcd

# ---------------------------------------------------------------------------------------------
# 1. Single cycles: bosons, fermions, superfields
# ---------------------------------------------------------------------------------------------


def complex_fermion_energy(a: F) -> F:
    """Vacuum energy of one complex fermion with modes in a + Z, 0 <= a < 1."""
    a = a % 1
    return F(1, 12) - a * (1 - a) / 2


def complex_boson_energy(a: F) -> F:
    """Vacuum energy of one complex boson with modes in a + Z (a = 0: two real untwisted bosons)."""
    a = a % 1
    return F(-1, 12) + a * (1 - a) / 2


def boson_cycle_offsets(length: int) -> list[F]:
    """Mode offsets of a cycle of `length` real bosons X_j -> X_{j+1}: the Fourier twists k/l."""
    return [F(k, length) for k in range(length)]


def real_fermion_cycle_offsets(length: int) -> list[F]:
    """Real NS fermions permuted by the *same* permutation as their bosonic partners.

    This is the lift that preserves the worldsheet supercurrent T_F = sum psi^j dX^j. Fourier
    offsets 1/2 + k/l (mod 1).
    """
    return [(F(1, 2) + F(k, length)) % 1 for k in range(length)]


def long_complex_fermion_offsets(length: int) -> list[F]:
    """Complex NS fermions permuted with the lift whose l-th power is -1: offsets (2k+1)/(2l).

    This is one NS complex fermion on an l times longer string (the fermionic "long string").
    """
    return [F(2 * k + 1, 2 * length) for k in range(length)]


def boson_cycle_energy(length: int) -> F:
    """Real-boson cycle: half the sum of complex-boson energies over the Fourier offsets."""
    return sum((complex_boson_energy(a) for a in boson_cycle_offsets(length)), F(0)) / 2


def real_fermion_cycle_energy(length: int) -> F:
    return sum((complex_fermion_energy(a) for a in real_fermion_cycle_offsets(length)), F(0)) / 2


def long_complex_fermion_energy(length: int) -> F:
    return sum((complex_fermion_energy(a) for a in long_complex_fermion_offsets(length)), F(0))


def lowest_positive_mode(offsets: list[F]) -> F:
    """Smallest positive frequency among modes in a + Z (and -a + Z for the conjugate)."""
    cands = []
    for a in offsets:
        if a == 0:
            cands.append(F(1))
        else:
            cands.extend([a, 1 - a])
    return min(cands)


def superfield_cycle_energy(length: int) -> F:
    """Cycle of (X, psi) superfields under a T_F-preserving permutation.

    Odd l: -(1/24 + 1/48)/l = -1/(16 l). Even l: the fermion is periodic on the long string and
    cancels the boson exactly: 0. This is how worldsheet supersymmetry absorbs the prime 2.
    """
    return boson_cycle_energy(length) + real_fermion_cycle_energy(length)


def superfield_cycle_lowest_mode(length: int) -> F:
    return min(lowest_positive_mode(boson_cycle_offsets(length)),
               lowest_positive_mode(real_fermion_cycle_offsets(length)))


# ---------------------------------------------------------------------------------------------
# 2. Cycle shapes: the bosonic (left) and the superconformal (right) rule
# ---------------------------------------------------------------------------------------------

Shape = tuple[tuple[int, int], ...]  # ((length, multiplicity), ...), lengths increasing


def partitions(n: int, max_part: int | None = None):
    """All partitions of n as non-increasing tuples."""
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    for p in range(min(n, max_part), 0, -1):
        for rest in partitions(n - p, p):
            yield (p,) + rest


def to_shape(parts) -> Shape:
    out: dict[int, int] = {}
    for p in parts:
        out[p] = out.get(p, 0) + 1
    return tuple(sorted(out.items()))


def shape_str(shape: Shape) -> str:
    return " ".join(f"{length}^{m}" if m > 1 else f"{length}" for length, m in shape)


def order(shape: Shape) -> int:
    return reduce(lambda x, y: x * y // gcd(x, y), (length for length, _ in shape), 1)


def fixed(shape: Shape) -> int:
    return dict(shape).get(1, 0)


def primes_of(n: int) -> set[int]:
    out, p = set(), 2
    while n > 1:
        while n % p == 0:
            out.add(p)
            n //= p
        p += 1
    return out


def boson_shape_energy(shape: Shape) -> F:
    return sum((m * boson_cycle_energy(length) for length, m in shape), F(0))


def boson_shape_first_level(shape: Shape) -> F:
    return min(F(1, length) for length, _ in shape)


def super_shape_energy(shape: Shape) -> F:
    return sum((m * superfield_cycle_energy(length) for length, m in shape), F(0))


def super_shape_first_level(shape: Shape) -> F:
    return min(superfield_cycle_lowest_mode(length) for length, _ in shape)


def p1_boson(shape: Shape) -> bool:
    """First twisted level massless on the bosonic side (24 transverse bosons)."""
    return boson_shape_energy(shape) + boson_shape_first_level(shape) == 0


def p1_super(shape: Shape) -> bool:
    """First twisted level massless on the superconformal side (8 transverse superfields, NS)."""
    return super_shape_energy(shape) + super_shape_first_level(shape) == 0


def is_even(shape: Shape) -> bool:
    """Sign of the permutation is +1, i.e. it lies in SO(n) and maps the GSO-selected spinor
    chirality 8_s of the transverse superfields to itself."""
    return sum((length - 1) * m for length, m in shape) % 2 == 0


def super_rule_shapes(n: int = 8, require_even: bool = True) -> list[tuple[str, int, F]]:
    """All permutations of n superfields (T_F-preserving lift) with a massless first twisted level,
    and at least one fixed superfield. Returns (shape, D = 2 + fixed, ground energy)."""
    out = []
    for parts in partitions(n):
        s = to_shape(parts)
        if fixed(s) >= 1 and p1_super(s) and (is_even(s) or not require_even):
            out.append((shape_str(s), 2 + fixed(s), super_shape_energy(s)))
    return out


def heterotic_pairs(
    allowed_primes: set[int] | None = None, require_even: bool = True
) -> list[dict]:
    """Pairs (left shape on 24 bosons, right shape on 8 superfields) such that

    (i) both twisted sectors have a massless first level (P1 on both sides);
    (ii) the twisted ground states are level matched, E_L = E_R;
    (iii) the fixed strands are the spacetime directions on both sides, m1(L) = m1(R) = D - 2 >= 1;
    (iv) the right permutation is even (keeps the GSO chirality), unless require_even is False;
    (v) optionally, only the given primes divide the orders.
    """
    right = []
    for parts in partitions(8):
        s = to_shape(parts)
        if fixed(s) >= 1 and p1_super(s) and (is_even(s) or not require_even):
            right.append(s)
    out = []
    for parts in partitions(24):
        s = to_shape(parts)
        if fixed(s) < 1 or not p1_boson(s):
            continue
        for r in right:
            if fixed(r) != fixed(s) or boson_shape_energy(s) != super_shape_energy(r):
                continue
            used = primes_of(order(s)) | primes_of(order(r))
            if allowed_primes is not None and not used <= allowed_primes:
                continue
            out.append({"left": shape_str(s), "right": shape_str(r), "D": 2 + fixed(s),
                        "E": boson_shape_energy(s), "N_left": order(s), "N_right": order(r)})
    return out


def sigma(n: int) -> int:
    return sum(d for d in range(1, n + 1) if n % d == 0)


# ---------------------------------------------------------------------------------------------
# 3. The 6A x 3^2 twist as a KLT boundary vector
# ---------------------------------------------------------------------------------------------

SIX_A_INTERNAL: Shape = ((2, 2), (3, 2), (6, 2))  # 22 internal left bosons / complex fermions
RIGHT_INTERNAL: Shape = ((3, 2),)  # on the 6 internal right superfields


def alpha(a: F) -> F:
    """KLT phase in (-1, 1] for offset a (alpha = 2a - 1, 0 = NS)."""
    x = 2 * a - 1
    while x <= -1:
        x += 2
    while x > 1:
        x -= 2
    return x


def left_klt_phases() -> list[F]:
    """Phases of the 22 internal left complex fermions for 6A (long-string lift)."""
    out = []
    for length, m in SIX_A_INTERNAL:
        for _ in range(m):
            out.extend(alpha(a) for a in long_complex_fermion_offsets(length))
    return out


def right_klt_phases() -> tuple[list[F], list[F]]:
    """Right internal fermions (chi, y, w for 6 superfields = 18 real) under 3^2.

    Each triple of real fermions -> one real fermion (alpha 0) + one complex fermion (alpha 2/3).
    Returns (real phases, complex phases).
    """
    real, cplx = [], []
    n_triples = 3 * 2  # (chi, y, w) x two 3-cycles
    for _ in range(n_triples):
        real.append(F(0))
        cplx.append(alpha(F(1, 2) + F(1, 3)))
    return real, cplx


def klt_energy_left(phases_complex: list[F]) -> F:
    """E_L = -1 + sum_complex alpha^2 / 8 (2 spacetime bosons + 22 complex fermions, NS base)."""
    return -1 + sum((x * x for x in phases_complex), F(0)) / 8


def klt_energy_right(phases_complex: list[F]) -> F:
    """E_R = -1/2 + sum_complex alpha^2 / 8 (NS base: 2 X, 2 psi, 18 real internal fermions)."""
    return F(-1, 2) + sum((x * x for x in phases_complex), F(0)) / 8


def klt_products() -> dict[str, F]:
    """b.b, b.1, b.S counting each complex fermion as two real ones (left minus right)."""
    lc = left_klt_phases()
    _, rc = right_klt_phases()
    bb = 2 * sum((x * x for x in lc), F(0)) - 2 * sum((x * x for x in rc), F(0))
    b1 = sum(lc, F(0)) * 2 - sum(rc, F(0)) * 2
    # S: periodic on psi^mu and the six chi; the chi live in 2 of the 6 right triples.
    bS = -2 * sum(rc[:2], F(0))
    return {"b.b": bb, "b.1": b1, "b.S": bS, "order": 12}


def untwisted_left_gauge(phases: list[F]) -> dict:
    """Currents of SO(44)_1 that commute with the left boundary vector.

    alpha = 0 or 1 (n complex) -> SO(2n); |alpha| in (0,1) with n_+ + n_- complex -> U(n_+ + n_-).
    Returns group labels, total dimension and rank. These are only the untwisted currents.
    """
    mult: dict[F, int] = {}
    for x in phases:
        mult[abs(x)] = mult.get(abs(x), 0) + 1
    groups, dim, rank = [], 0, 0
    for x, n in sorted(mult.items()):
        if x in (0, 1):
            groups.append(f"SO({2 * n})")
            dim += n * (2 * n - 1)
        else:
            groups.append(f"U({n})")
            dim += n * n
        rank += n
    return {"groups": groups, "dim": dim, "rank": rank}


# ---------------------------------------------------------------------------------------------
# 4. Powers of the twist, supersymmetry and chirality of the right-moving action
# ---------------------------------------------------------------------------------------------


def shape_power(shape: Shape, k: int) -> Shape:
    out: dict[int, int] = {}
    for length, m in shape:
        g = gcd(length, k)
        out[length // g] = out.get(length // g, 0) + m * g
    return tuple(sorted(out.items()))


def level_matching_table() -> list[tuple[int, F, F]]:
    """(k, E_L(g^k), E_R(g^k)) for the full twist: left 1^2 x 6A-internal, right 1^2 x 3^2."""
    left = ((1, 2),) + SIX_A_INTERNAL
    right = ((1, 2),) + RIGHT_INTERNAL
    rows = []
    for k in range(1, 6):
        sl, sr = shape_power(left, k), shape_power(right, k)
        rows.append((k, boson_shape_energy(sl), super_shape_energy(sr)))
    return rows


def super_fermion_first_level(shape: Shape) -> F:
    """Lowest fermionic mode among the superfield cycles (odd l: 1/(2l); even l: 1/l)."""
    return min(lowest_positive_mode(real_fermion_cycle_offsets(length)) for length, _ in shape)


def level_matching_gso_table() -> list[dict]:
    """Level matching sector by sector for g = (1^2 x 6A-internal | 1^2 x 3^2), after the NS GSO.

    Right: the NS GSO keeps an odd number of fermion excitations, so the lowest right level is
    E_R + (lowest fermion mode), and further right levels move in steps 1/order. Left levels move
    in steps 1/order of the left shape. Condition: E_L - (E_R + mu_F) in (1/N_k) Z, N_k = ord(g^k).
    """
    left = ((1, 2),) + SIX_A_INTERNAL
    right = ((1, 2),) + RIGHT_INTERNAL
    rows = []
    for k in range(1, 6):
        sl, sr = shape_power(left, k), shape_power(right, k)
        n_k = 6 // gcd(6, k)
        el = boson_shape_energy(sl)
        er = super_shape_energy(sr) + super_fermion_first_level(sr)
        ok = ((el - er) * n_k).denominator == 1
        rows.append({"k": k, "N_k": n_k, "E_L": el, "E_R_gso": er, "ok": ok})
    return rows


def rotation_angles(shape: Shape) -> list[F]:
    """Eigen-angles (in turns, 0 <= t <= 1/2) of a permutation matrix, one per real 2-plane.

    Each l-cycle contributes the eigenvalues e^{2 pi i k/l}; pairs (k, l-k) give a plane, the
    eigenvalue 1 (and -1 for even l) are paired among themselves.
    """
    angles: list[F] = []
    ones = 0
    minus = 0
    for length, m in shape:
        for _ in range(m):
            for k in range(length):
                t = F(k, length)
                if t == 0:
                    ones += 1
                elif t == F(1, 2):
                    minus += 1
                elif t < F(1, 2):
                    angles.append(t)
    if ones % 2 or minus % 2:
        raise ValueError("odd number of real eigenvalues +-1: not a product of planes")
    return [F(0)] * (ones // 2) + [F(1, 2)] * (minus // 2) + sorted(angles)


def spinor_phase_multisets(angles: list[F]) -> tuple[list[F], list[F]]:
    """Phases (mod 1) of the two chiral spinors of SO(2n) under a rotation with these angles."""
    from itertools import product

    pos, neg = [], []
    for signs in product((F(1, 2), F(-1, 2)), repeat=len(angles)):
        ph = sum((s * t for s, t in zip(signs, angles, strict=True)), F(0)) % 1
        (pos if sum(1 for s in signs if s < 0) % 2 == 0 else neg).append(ph)
    return sorted(pos), sorted(neg)


def right_susy_and_chirality(shape: Shape = RIGHT_INTERNAL) -> dict:
    """4D supersymmetry count (invariant components of the internal 4 of SU(4)) and whether the
    internal 4 and 4bar carry the same phase multiset (then the untwisted spectrum is
    vector-like)."""
    four, four_bar = spinor_phase_multisets(rotation_angles(shape))
    return {"N": sum(1 for p in four if p == 0), "four": four, "four_bar": four_bar,
            "vector_like": four == four_bar}
