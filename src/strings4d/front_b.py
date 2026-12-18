"""Front B-1: why the class 6A, intrinsically (notes/front-b-1.md, registry R1200-R1206).

The core observation. A permutation g of the 24 transverse bosons, of order N, cycle shape
prod_l l^{m_l}. Its g^a-twisted sector has a massless first level exactly when
N_a * sum_l n_l / l = 24 (n = shape of g^a, N_a = its order); the left side is the orbifold Euler
characteristic of the 24 points under <g^a> (every orbit of size l has a stabiliser of order
N_a / l, which has N_a / l conjugacy classes). Asking this for *every* power of g (the whole
cyclic orbifold, not only its generator) fixes the number of fixed strands of an element of
order d to

    F(d) = 24 * phi(d) / J_2(d) = 24 / psi(d),   psi(d) = d * prod_{p | d} (1 + 1/p),

the index of Gamma_0(d) in SL(2, Z) (Moebius inversion of sum_{e | d} J_2(e) F(e) = 24 d), and a
second Moebius inversion fixes the whole cycle shape. ``forced_shape`` does this; the valid N are
exactly the orders of the M24 classes with a fixed point and the shapes are exactly theirs.

Conventions as in ``frame_shapes``: light-cone, one chiral side, a periodic boson has zero-point
energy -1/24.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd, prod

from strings4d.frame_shapes import Shape, fixed_points, order, twisted_vacuum

# The 21 cycle shapes of the 26 classes of M24 (ATLAS of Finite Groups; same data as
# lean/FourDStrings/PermutationTwist.lean `m24Shapes`).
M24_SHAPES: dict[str, dict[int, int]] = {
    "1A": {1: 24}, "2A": {1: 8, 2: 8}, "2B": {2: 12}, "3A": {1: 6, 3: 6}, "3B": {3: 8},
    "4A": {2: 4, 4: 4}, "4B": {1: 4, 2: 2, 4: 4}, "4C": {4: 6}, "5A": {1: 4, 5: 4},
    "6A": {1: 2, 2: 2, 3: 2, 6: 2}, "6B": {6: 4}, "7AB": {1: 3, 7: 3},
    "8A": {1: 2, 2: 1, 4: 1, 8: 2}, "10A": {2: 2, 10: 2}, "11A": {1: 2, 11: 2},
    "12A": {2: 1, 4: 1, 6: 1, 12: 1}, "12B": {12: 2}, "14AB": {1: 1, 2: 1, 7: 1, 14: 1},
    "15AB": {1: 1, 3: 1, 5: 1, 15: 1}, "21AB": {3: 1, 21: 1}, "23AB": {1: 1, 23: 1},
}


# ---------------------------------------------------------------- arithmetic functions

def divisors(n: int) -> list[int]:
    return [d for d in range(1, n + 1) if n % d == 0]


def primes_of(n: int) -> list[int]:
    return [p for p in range(2, n + 1) if n % p == 0 and all(p % q for q in range(2, p))]


def mobius(n: int) -> int:
    ps = primes_of(n)
    if any(n % (p * p) == 0 for p in ps):
        return 0
    return (-1) ** len(ps)


def euler_phi(n: int) -> int:
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def jordan2(n: int) -> int:
    """J_2(n): number of pairs (a, b) mod n generating Z/n (pairs with gcd(a, b, n) = 1)."""
    return sum(1 for a in range(n) for b in range(n) if gcd(gcd(a, b), n) == 1)


def dedekind_psi(n: int) -> int:
    """psi(n) = [SL(2,Z) : Gamma_0(n)] = n prod_{p|n} (1 + 1/p) = |P^1(Z/n)|."""
    return int(n * prod(Fraction(p + 1, p) for p in primes_of(n)))


def sigma(n: int) -> int:
    return sum(divisors(n))


# ---------------------------------------------------------------- cycle shapes

def power_shape(shape: Shape, a: int) -> dict[int, int]:
    """Cycle shape of g^a: an l-cycle splits into gcd(l, a) cycles of length l / gcd(l, a)."""
    out: dict[int, int] = {}
    for ln, m in shape.items():
        g = gcd(ln, a)
        out[ln // g] = out.get(ln // g, 0) + m * g
    return out


def orbifold_euler(shape: Shape) -> Fraction:
    """Orbifold Euler characteristic of the permuted points under <g>: N * sum m_l / l."""
    return order(shape) * sum(Fraction(m, ln) for ln, m in shape.items())


def massless(shape: Shape) -> bool:
    """First twisted level 1/N is massless: twisted vacuum energy = -1/N."""
    return twisted_vacuum(shape) == -Fraction(1, order(shape))


def all_powers_massless(shape: Shape) -> bool:
    """Every non-trivial power g^a (a | N, a < N) has a massless first level."""
    n = order(shape)
    return all(massless(power_shape(shape, a)) for a in divisors(n) if a < n)


def forced_fixed(d: int) -> Fraction:
    """Fixed strands of an element of order d when every subgroup has orbifold Euler number 24."""
    return Fraction(24 * euler_phi(d), jordan2(d))


def forced_shape(n: int) -> dict[int, int] | None:
    """The unique cycle shape on 24 points of order n with all powers massless, or None.

    G(a) = fix(g^a) = F(n / a) = sum_{l | a} l m_l, so l m_l = sum_{a | l} mu(l / a) G(a).
    """
    big_g = {a: forced_fixed(n // a) for a in divisors(n)}
    shape: dict[int, int] = {}
    for ln in divisors(n):
        lm = sum(mobius(ln // a) * big_g[a] for a in divisors(ln))
        if lm < 0 or lm.denominator != 1 or lm % ln:
            return None
        if lm:
            shape[ln] = int(lm) // ln
    if order(shape) != n or sum(ln * m for ln, m in shape.items()) != 24:
        return None
    return shape


def principle_solutions(nmax: int = 40) -> dict[int, dict[int, int]]:
    """All n <= nmax with a forced shape. psi(n) >= n + 1, so n <= 23 is enough."""
    return {n: s for n in range(1, nmax + 1) if (s := forced_shape(n)) is not None}


def eta_weight(shape: Shape) -> Fraction:
    """Weight of eta_g = prod_l eta(l tau)^{m_l}: half the number of cycles."""
    return Fraction(sum(shape.values()), 2)


def fricke_level(shape: Shape) -> int:
    """Level of eta_g: (shortest cycle) * (longest cycle)."""
    return min(shape) * max(shape)


def eta_character_discriminant(shape: Shape) -> int:
    """eta_g has the character d -> ((-1)^k s / d), s = prod l^{m_l} (k = weight, integral).
    Returns (-1)^k s divided by its largest square factor: 1 means trivial character."""
    k = eta_weight(shape)
    assert k.denominator == 1
    s = (-1) ** int(k) * prod(ln ** m for ln, m in shape.items())
    sign, s = (1 if s > 0 else -1), abs(s)
    core = 1
    for p in primes_of(s):
        e = 0
        while s % p == 0:
            s //= p
            e += 1
        if e % 2:
            core *= p
    return sign * core


def cusp_orders(shape: Shape) -> dict[int, Fraction]:
    """Order of vanishing of eta_g at the cusps 1/c, c | N (N = Fricke level), measured in the
    local parameter of Gamma_0(N) (Ligozat): N / (24 gcd(c, N/c) c) * sum_l gcd(c, l)^2 m_l / l."""
    n = fricke_level(shape)
    return {c: Fraction(n, 24 * gcd(c, n // c) * c)
            * sum(Fraction(gcd(c, ln) ** 2 * m, ln) for ln, m in shape.items())
            for c in divisors(n)}


def genus_x0(n: int) -> int:
    """Genus of X_0(n) (Shimura, Introduction to the arithmetic theory of automorphic functions,
    Prop. 1.40 and 1.43)."""
    def legendre_like(p: int, dsc: int) -> int:  # Kronecker symbol (dsc / p) for dsc = -4, -3
        if dsc == -4:
            return 0 if p == 2 else (1 if p % 4 == 1 else -1)
        return 0 if p == 3 else (1 if p % 3 == 1 else -1)
    ps = primes_of(n)
    nu2 = 0 if n % 4 == 0 else prod(1 + legendre_like(p, -4) for p in ps)
    nu3 = 0 if n % 9 == 0 else prod(1 + legendre_like(p, -3) for p in ps)
    cusps = sum(euler_phi(gcd(d, n // d)) for d in divisors(n))
    g = 1 + Fraction(dedekind_psi(n), 12) - Fraction(nu2, 4) - Fraction(nu3, 3) - Fraction(cusps, 2)
    assert g.denominator == 1
    return int(g)


def eta_product_coeffs(shape: Shape, nmax: int) -> list[int]:
    """q-coefficients a(1..nmax) of eta_g = q * prod_l prod_n (1 - q^{l n})^{m_l}
    (requires sum l m_l = 24, so the leading power is q^1)."""
    assert sum(ln * m for ln, m in shape.items()) == 24
    c = [0] * nmax
    c[0] = 1  # coefficient of q^0 in the product
    for ln, m in shape.items():
        for _ in range(m):
            for k in range(1, nmax // ln + 1):
                e = ln * k
                for i in range(nmax - 1, e - 1, -1):
                    c[i] -= c[i - e]
    return [0] + c[:nmax]  # index i -> coefficient of q^i, i = 0..nmax


def is_hecke_eigenform(shape: Shape, nmax: int = 60) -> bool:
    """Multiplicativity a(mn) = a(m) a(n) for coprime m, n, plus the prime-power recursion
    a(p^{r+1}) = a(p) a(p^r) - chi(p) p^{k-1} a(p^{r-1}) (chi(p) = 0 for p | level)."""
    a = eta_product_coeffs(shape, nmax)
    k = int(eta_weight(shape))
    dsc = eta_character_discriminant(shape)
    lev = fricke_level(shape)

    def chi(p: int) -> int:
        if lev % p == 0:
            return 0
        if dsc == 1:
            return 1
        # Kronecker symbol (dsc / p) for an odd prime p not dividing dsc
        if p == 2:
            return 0 if dsc % 2 == 0 else (1 if dsc % 8 in (1, 7) else -1)
        return 1 if pow(dsc % p, (p - 1) // 2, p) == 1 else -1

    for m in range(2, nmax + 1):
        for n in range(2, nmax // m + 1):
            if gcd(m, n) == 1 and a[m * n] != a[m] * a[n]:
                return False
    for p in primes_of(nmax):
        pr = p
        while pr * p <= nmax:
            prev = a[pr // p] if pr > 1 else 1
            if a[pr * p] != a[p] * a[pr] - chi(p) * p ** (k - 1) * (prev if pr // p >= 1 else 0):
                return False
            pr *= p
    return True


def table_row(name: str, shape: Shape) -> dict:
    n = order(shape)
    row = {
        "class": name, "N": n, "fixed": fixed_points(shape), "massless": massless(shape),
        "all_powers_massless": all_powers_massless(shape), "weight": eta_weight(shape),
        "level": fricke_level(shape), "psi": dedekind_psi(n), "e_orb": orbifold_euler(shape),
        "forced": forced_shape(n) == dict(shape),
    }
    row["D"] = 2 + row["fixed"] if row["massless"] else None
    return row


# ---------------------------------------------------------------- Standard Model centre

# (name, triality t, SU(2) doublet d, hypercharge Y) for one family plus the Higgs.
SM_FIELDS: list[tuple[str, int, int, Fraction]] = [
    ("Q", 1, 1, Fraction(1, 6)), ("u^c", -1, 0, Fraction(-2, 3)), ("d^c", -1, 0, Fraction(1, 3)),
    ("L", 0, 1, Fraction(-1, 2)), ("e^c", 0, 0, Fraction(1)), ("H", 0, 1, Fraction(1, 2)),
]


def z6_phase(t: int, d: int, y: Fraction) -> Fraction:
    """Phase (mod 1) of the generator (e^{2 pi i/3} 1_3, -1_2, e^{2 pi i Y}) of the Z6 in
    SU(3) x SU(2) x U(1)_Y: t/3 + d/2 + Y. The SM group is the quotient by this Z6 when every
    field has phase 0."""
    return (Fraction(t, 3) + Fraction(d, 2) + y) % 1


# ---------------------------------------------------------------- dual Z6 grading on A5

def a5_fixed_blocks(sub_order: int) -> list[list[int]]:
    """Inner grading of su(6) by diag(z^0, ..., z^5), z = e^{2 pi i/6}: each root phase e(r/6),
    r = 1..5, occurs 6 times, the pattern found for the A5 roots of the deep-hole orbifold.
    The subgroup of order ``sub_order`` of the dual Z6 acts on sector r by e(r / sub_order), so it
    fixes the roots e_i - e_j with k_i = k_j mod sub_order. Returns those blocks of indices."""
    blocks: dict[int, list[int]] = {}
    for i in range(6):
        blocks.setdefault(i % sub_order, []).append(i)
    return list(blocks.values())


def root_subsystem(orb, summary: dict, sectors: set[int]) -> list[tuple[int, int, int]]:
    """Components (simple-component index of the full algebra, n_roots, rank) of the roots of the
    weight-one space that lie in the given twisted sectors. ``orb``/``summary`` from
    ``leech_orbifold.SixAOrbifold`` and ``weight_one_summary``."""
    import numpy as np

    gi = orb.lat[1].giq

    def ip(x, y):
        return sum(x[i] * gi[i][j] * y[j] for i in range(8) for j in range(8))

    sel = [(c, k) for (a, c), k in zip(summary["roots"], summary["root_component"], strict=True)
           if a in sectors]
    comp = [-1] * len(sel)
    out = []
    for i in range(len(sel)):
        if comp[i] >= 0:
            continue
        comp[i] = i
        stack, members = [i], [i]
        while stack:
            u = stack.pop()
            for j in range(len(sel)):
                if comp[j] < 0 and ip(sel[u][0], sel[j][0]) != 0:
                    comp[j] = i
                    stack.append(j)
                    members.append(j)
        gram = np.array([[float(ip(sel[p][0], sel[q][0])) for q in members] for p in members])
        out.append((sel[i][1], len(members), int(np.linalg.matrix_rank(gram, tol=1e-9))))
    return sorted(out)
