"""Front B-13: what the Fricke involution of 6A means, and one object behind it.

Author: opus-5.5-high (2026-12-17). Note: notes/front-b-13.md (R1400-R1407). Issue #606.

Four pieces, all exact integer arithmetic except the numerical Atkin-Lehner check of section 3.

1. Sectors = cusps (R1400-R1402). For a permutation g of order N of the 24 transverse bosons, the
   twined trace 1/eta_g is a modular function for Gamma_0(N) (eta_g = prod_l eta(l tau)^{m_l}). The
   cusp 1/c of Gamma_0(N) is where the g^c-twisted sector sits (a modular transformation with lower
   row (c, d) turns the trace with g into the sector twisted by g^c); for square-free N its width
   N/c is the order of g^c, i.e. the denominator of the energies in that sector. The Atkin-Lehner
   involution W_Q (Q || N) sends the untwisted cusp to the cusp of the order-Q sector and acts on
   eta(l tau) by l -> l * Q / gcd(l, Q)^2. Hence: eta_g invariant under the whole Atkin-Lehner
   group (all sectors dual to the untwisted one) <=> m_l is constant on the divisors of N (N
   square-free) <=> m_l = 24 / sigma(N) = D - 2: the divisor rule with no further input. For N = 6
   the Fricke involution W_6 alone already forces 1^2 2^2 3^2 6^2: balance m_1 = m_6, m_2 = m_3 and
   24 strands give 7 m_1 + 5 m_2 = 24, whose only solution in non-negative integers is (2, 2).
2. The fixed lattice (R1403-R1404). Lambda^g of the Leech lattice for 6A is isometric to A2 (x) D4,
   and it is strongly 6-modular: sqrt(6) (Lambda^g)* = Lambda^g, and also the partial duals at 2 and
   3 come back. W_3 is the 3-modularity of the A2 factor, W_2 the 2-modularity of the D4 factor.
   Explicit isometries are found by a backtracking search over the 72 vectors of norm 4.
3. Moonshine (R1405). theta_{Lambda^g} / eta_g - 2 = f + 1/f - 12 with f = (eta(2t) eta(3t) /
   (eta(t) eta(6t)))^12: the hauptmodul of Gamma_0(6)+, i.e. the McKay-Thompson series of the
   Monster class 6A (OEIS A007254: 1/q + 79 q + 352 q^2 + ...). Proved by comparing q-expansions
   beyond the Sturm bound (both sides times eta_g lie in M_4(Gamma_0(6))).
4. Why 6 among perfect numbers (R1406). The divisor rule uses sigma, the K3/strand rule uses
   psi = [SL2(Z) : Gamma_0(N)]; they agree iff N is square-free, and the Atkin-Lehner group is
   transitive on the cusps iff N is square-free. The only square-free perfect number is 6
   (elementary proof in the note; checked here up to 10^6). For the even perfect numbers
   2^(p-1)(2^p - 1): 24/psi = 8/4^(p-1), integral only for p = 2.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd

import numpy as np
import sympy as sp

from strings4d import leech as lch
from strings4d.front_b import (
    dedekind_psi,
    divisors,
    eta_product_coeffs,
    euler_phi,
    primes_of,
    sigma,
)

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}
Shape = dict[int, int]


# ------------------------------------------------------------------ 1. sectors, cusps, Atkin-Lehner

def squarefree(n: int) -> bool:
    return all(n % (p * p) for p in primes_of(n))


def hall_divisors(n: int) -> list[int]:
    """Q || n: Q | n and gcd(Q, n/Q) = 1. These label the Atkin-Lehner involutions W_Q."""
    return [q for q in divisors(n) if gcd(q, n // q) == 1]


def al_divisor(ln: int, q: int) -> int:
    """W_Q sends eta(l tau) to (a constant times) eta(l' tau), l' = l Q / gcd(l, Q)^2."""
    return ln * q // gcd(ln, q) ** 2


def al_image(shape: Shape, q: int) -> Shape:
    out: Counter = Counter()
    for ln, m in shape.items():
        out[al_divisor(ln, q)] += m
    return {k: v for k, v in sorted(out.items()) if v}


def cusp_count(n: int) -> int:
    """Number of cusps of Gamma_0(n): sum over d | n of phi(gcd(d, n/d))."""
    return sum(euler_phi(gcd(d, n // d)) for d in divisors(n))


def sector_table(n: int) -> list[dict]:
    """Square-free n: cusp 1/c <-> sector twisted by g^c, of order n/c = cusp width; the vacuum of a
    balanced shape in that sector is -1/(n/c); W_Q maps the untwisted cusp (c = n) to c = n/Q."""
    assert squarefree(n)
    rows = []
    for c in sorted(divisors(n), reverse=True):
        order = n // c
        rows.append({"cusp": f"1/{c}" if c < n else "inf", "twist": f"g^{c % n}", "order": order,
                     "width": order, "vacuum": Fraction(-1, order),
                     "W": next(q for q in hall_divisors(n) if n // q == c)})
    return rows


def shapes_on(n: int, total: int = 24):
    """All exponent vectors {l: m_l >= 0} on the divisors l of n with sum l m_l = total."""
    ds = divisors(n)

    def rec(i: int, left: int, acc: dict):
        if i == len(ds):
            if left == 0:
                yield {k: v for k, v in acc.items() if v}
            return
        for m in range(left // ds[i] + 1):
            acc[ds[i]] = m
            yield from rec(i + 1, left - m * ds[i], acc)
        acc[ds[i]] = 0

    yield from rec(0, total, {})


def order_of(shape: Shape) -> int:
    out = 1
    for ln in shape:
        out = out * ln // gcd(out, ln)
    return out


def fricke_balanced(shape: Shape, n: int) -> bool:
    return all(shape.get(ln, 0) == shape.get(n // ln, 0) for ln in divisors(n))


def al_invariant(shape: Shape, n: int) -> bool:
    return all(al_image(shape, q) == dict(sorted(shape.items())) for q in hall_divisors(n))


def fricke_shapes(n: int) -> list[Shape]:
    """Permutations of exact order n of 24 strands whose eta product is Fricke-balanced at level n
    (m_l = m_{n/l}) and which fix at least one strand (so the level is exactly n)."""
    return [s for s in shapes_on(n)
            if order_of(s) == n and s.get(1, 0) > 0 and fricke_balanced(s, n)]


def al_shapes(n: int) -> list[Shape]:
    return [s for s in shapes_on(n) if order_of(s) == n and al_invariant(s, n)]


# ------------------------------------------------------------------ 2. the fixed lattice of 6A

A2 = [[2, -1], [-1, 2]]
D4 = [[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]]


def kron(a, b) -> list[list[int]]:
    return [[a[i][j] * b[k][m] for j in range(len(a)) for m in range(len(b))]
            for i in range(len(a)) for k in range(len(b))]


def a2_tensor_d4() -> list[list[int]]:
    return kron(A2, D4)


@cache
def fixed_lattice_gram() -> tuple[tuple[int, ...], ...]:
    """LLL-reduced Gram matrix of Lambda^g, g = ELEMENT_6A in the Golay-code Leech lattice."""
    basis = lch.leech_basis()
    fixed = lch.fixed_sublattice(basis, lch.ELEMENT_6A)
    _, red = lch.lll_gram(lch.gram(fixed).tolist())
    return tuple(tuple(int(x) for x in row) for row in red)


def vectors_by_norm(gram, max_norm: int) -> dict[int, list[tuple[int, ...]]]:
    out: dict[int, list] = {}
    ga = np.array(gram, dtype=np.int64)
    for z in lch.short_vectors(gram, max_norm):
        v = np.array(z, dtype=np.int64)
        out.setdefault(int(v @ ga @ v), []).append(tuple(int(x) for x in z))
    return out


def theta(gram, max_norm: int) -> dict[int, int]:
    return {k: len(v) for k, v in sorted(vectors_by_norm(gram, max_norm).items())}


def find_isometry(src, tgt) -> list[list[int]] | None:
    """Integer matrix X (rows = vectors of the source lattice in its basis) with X src X^T = tgt
    and |det X| = 1, by backtracking over source vectors of the right norms; None if none exists."""
    n = len(tgt)
    if sp.Matrix(src).det() != sp.Matrix(tgt).det():
        return None
    by_norm = vectors_by_norm(src, max(tgt[i][i] for i in range(n)))
    s = np.array(src, dtype=np.int64)
    chosen: list[np.ndarray] = []

    def rec(i: int) -> bool:
        if i == n:
            return True
        for z in by_norm.get(tgt[i][i], []):
            v = np.array(z, dtype=np.int64)
            w = s @ v
            if all(int(c @ w) == tgt[i][j] for j, c in enumerate(chosen)):
                chosen.append(v)
                if rec(i + 1):
                    return True
                chosen.pop()
        return False

    if not rec(0):
        return None
    x = [[int(a) for a in v] for v in chosen]
    assert abs(sp.Matrix(x).det()) == 1  # equal determinants: the image has index 1
    return x


def check_isometry(x, src, tgt) -> bool:
    xm, sm, tm = sp.Matrix(x), sp.Matrix(src), sp.Matrix(tgt)
    return xm * sm * xm.T == tm and abs(xm.det()) == 1


def _lattice_basis(gens: sp.Matrix) -> sp.Matrix:
    """Rows: a Z-basis of the lattice spanned by the rational rows of gens."""
    den = sp.ilcm(*[sp.Rational(x).q for x in gens])
    m = (gens * den).applyfunc(int)
    from sympy.matrices.normalforms import hermite_normal_form
    h = hermite_normal_form(m.T).T  # column-style HNF of the transpose = row lattice basis
    rows = [h.row(i) for i in range(h.rows) if any(h.row(i))]
    return sp.Matrix.vstack(*rows) / den


def partial_dual_rows(gram, d: int) -> sp.Matrix:
    """Basis rows (coordinates w.r.t. the basis of L, Gram G) of L^{#d} = L* cap (1/d) L.
    (L* cap (1/d) L)* = L + d L*, so L^{#d} is the G-dual of span(Z^n, d G^{-1} Z^n)."""
    g = sp.Matrix(gram)
    span = _lattice_basis(sp.Matrix.vstack(sp.eye(g.rows), d * g.inv()))
    return (span * g).inv().T  # rows X with X G span^T = 1: the G-dual basis


def same_lattice(a: sp.Matrix, b: sp.Matrix) -> bool:
    """Do the rational row bases a and b span the same lattice?"""
    m = a * b.inv()
    return all(x.q == 1 for x in m) and abs(m.det()) == 1


def tensor_factor_duals() -> dict[int, bool]:
    """In the basis a_i (x) d_j of A2 (x) D4: L^{#3} = A2* (x) D4 and L^{#2} = A2 (x) D4*, i.e. the
    partial dual at 3 only touches the A2 factor and the one at 2 only the D4 factor."""
    k = a2_tensor_d4()
    a2i, d4i = sp.Matrix(A2).inv(), sp.Matrix(D4).inv()
    kr = (sp.Matrix(kron(a2i.tolist(), sp.eye(4).tolist())),
          sp.Matrix(kron(sp.eye(2).tolist(), d4i.tolist())))
    return {3: same_lattice(partial_dual_rows(k, 3), kr[0]),
            2: same_lattice(partial_dual_rows(k, 2), kr[1]),
            6: same_lattice(partial_dual_rows(k, 6), sp.Matrix(k).inv())}


def partial_dual_gram(gram, d: int) -> list[list[int]]:
    """Gram of sqrt(d) L^{#d} (Quebbemann's partial dual at the Hall divisor d)."""
    g = sp.Matrix(gram)
    inter = partial_dual_rows(gram, d)
    gg = d * inter * g * inter.T
    assert all(x.q == 1 for x in gg)
    return [[int(x) for x in gg.row(i)] for i in range(g.rows)]


def discriminant_invariants(gram) -> list[int]:
    from sympy.matrices.normalforms import smith_normal_form
    s = smith_normal_form(sp.Matrix(gram), domain=sp.ZZ)
    return sorted(abs(int(s[i, i])) for i in range(s.rows) if abs(int(s[i, i])) != 1)


# ------------------------------------------------------------------ 3. moonshine

def series_inverse(a: list[int], m: int) -> list[int]:
    """Power series inverse of a (a[0] = 1) up to q^m."""
    inv = [0] * (m + 1)
    inv[0] = 1
    for k in range(1, m + 1):
        inv[k] = -sum(a[j] * inv[k - j] for j in range(1, min(k, len(a) - 1) + 1))
    return inv


def series_mul(a: list[int], b: list[int], m: int) -> list[int]:
    return [sum(a[j] * b[k - j] for j in range(k + 1) if j < len(a) and k - j < len(b))
            for k in range(m + 1)]


def theta_series(gram, m: int) -> list[int]:
    """theta = sum_v q^{v.v/2}, coefficients of q^0..q^m (even lattice)."""
    t = theta(gram, 2 * m)
    return [t.get(2 * k, 0) for k in range(m + 1)]


def twined_leech_trace(m: int) -> list[int]:
    """Coefficients of q^{-1}, q^0, ..., q^{m-1} of theta_{Lambda^g}(tau) / eta_g(tau): the trace of
    the standard lift of 6A on the Leech lattice VOA (it acts trivially on e^alpha, alpha fixed)."""
    eg = eta_product_coeffs(SIX_A, m + 1)[1:]  # eta_g / q
    return series_mul(theta_series(fixed_lattice_gram(), m), series_inverse(eg, m), m)


def eta_quotient_series(exps: dict[int, int], m: int) -> list[int]:
    """prod_l prod_n (1 - q^{l n})^{e_l}, coefficients of q^0..q^m (the q-power prefactor apart)."""
    c = [0] * (m + 1)
    c[0] = 1
    for ln, e in exps.items():
        if e > 0:
            for _ in range(e):
                for k in range(1, m // ln + 1):
                    for i in range(m, ln * k - 1, -1):
                        c[i] -= c[i - ln * k]
        else:
            for _ in range(-e):  # multiply by 1/(1 - q^{l k}) = sum_j q^{l k j}
                for k in range(1, m // ln + 1):
                    for i in range(ln * k, m + 1):
                        c[i] += c[i - ln * k]
    return c


def hauptmodul_6plus(m: int) -> list[int]:
    """f - 12 + 1/f, f = (eta(2t) eta(3t) / (eta(t) eta(6t)))^12 = q^{-1} (1 + 12 q + ...):
    coefficients of q^{-1}, q^0, ..., q^{m-1}."""
    f = eta_quotient_series({1: -12, 2: 12, 3: 12, 6: -12}, m)        # f = q^{-1} * f
    finv = eta_quotient_series({1: 12, 2: -12, 3: -12, 6: 12}, m)     # 1/f = q * finv
    out = list(f[: m + 1])
    out[1] -= 12
    for k in range(m - 1):
        out[k + 2] += finv[k]
    return out


MONSTER_6A_OEIS = [1, 0, 79, 352, 1431, 4160, 13015]  # A007254 (read on oeis.org, 2026-12-17)


def al_numeric_check(tau: complex, dps: int = 40) -> dict[str, complex]:
    """f(W tau) * f(tau) for W_2, W_3 and f(W_6 tau) / f(tau): all equal 1, so f + 1/f is
    invariant under the whole Atkin-Lehner group of Gamma_0(6) (W_2 = [[2, 1], [6, 4]],
    W_3 = [[3, 1], [6, 3]], W_6 = [[0, -1], [6, 0]])."""
    import mpmath as mp

    mp.mp.dps = dps

    def eta(t):
        return mp.exp(2j * mp.pi * t / 24) * mp.qp(mp.exp(2j * mp.pi * t))

    def f(t):
        return (eta(2 * t) * eta(3 * t) / (eta(t) * eta(6 * t))) ** 12

    t = mp.mpc(tau)
    return {"W2": complex(f((2 * t + 1) / (6 * t + 4)) * f(t)),
            "W3": complex(f((3 * t + 1) / (6 * t + 3)) * f(t)),
            "W6": complex(f(-1 / (6 * t)) / f(t))}


def sturm_bound(k: int, n: int) -> int:
    """k [SL2(Z) : Gamma_0(n)] / 12 (Sturm): two forms in M_k(Gamma_0(n)) agreeing up to this
    power of q are equal."""
    return k * dedekind_psi(n) // 12


# ------------------------------------------------------------------ 4. perfect numbers

def is_perfect(n: int) -> bool:
    return sigma(n) == 2 * n


def squarefree_perfect(limit: int) -> list[int]:
    """Square-free perfect numbers up to limit, from a sieve of sigma."""
    s = [0] * (limit + 1)
    for d in range(1, limit + 1):
        for k in range(d, limit + 1, d):
            s[k] += d
    sqf = [True] * (limit + 1)
    for p in range(2, int(limit ** 0.5) + 1):
        for k in range(p * p, limit + 1, p * p):
            sqf[k] = False
    return [n for n in range(2, limit + 1) if s[n] == 2 * n and sqf[n]]


def even_perfect_row(p: int) -> dict:
    n = 2 ** (p - 1) * (2 ** p - 1)
    return {"p": p, "N": n, "sigma": sigma(n), "psi": dedekind_psi(n),
            "24/sigma": Fraction(24, sigma(n)), "24/psi": Fraction(24, dedekind_psi(n)),
            "cusps": cusp_count(n), "AL": len(hall_divisors(n))}


def squarefree_perfect_proof_cases() -> list[tuple[int, int]]:
    """The finite step of the elementary proof: even square-free N = 2 p q with odd primes p < q
    would need 3 (p + 1)(q + 1) = 4 p q, i.e. (p - 3)(q - 3) = 12. Returns the solutions in odd
    primes (none)."""
    out = []
    for a in divisors(12):
        p, q = a + 3, 12 // a + 3
        if p < q and sp.isprime(p) and sp.isprime(q) and p % 2 and q % 2:
            out.append((p, q))
    return out


def all_small_perfect_scan(limit: int = 10 ** 4) -> list[int]:
    return [n for n in range(2, limit + 1) if is_perfect(n)]


def smooth23(n: int) -> bool:
    return set(primes_of(n)) <= {2, 3}


def balanced_census(nmax: int = 24) -> dict[int, list[Shape]]:
    """For each order n <= nmax built from the primes 2 and 3 (MANDATE 4.4), the Fricke-balanced
    24-strand permutations with a fixed strand."""
    return {n: fricke_shapes(n) for n in range(2, nmax + 1) if smooth23(n)}



# ------------------------------------------------------------------ 5. a family Z3 inside Lambda^g?

def _cycles(perm) -> list[list[int]]:
    seen, out = set(), []
    for i in range(len(perm)):
        if i in seen:
            continue
        c, j = [i], perm[i]
        while j != i:
            c.append(j)
            j = perm[j]
        seen |= set(c)
        out.append(c)
    return out


def monomial_centralizer_orders() -> Counter:
    """Orders of the images in O(Lambda^g) of the monomial elements eps_C * p of Co0 that commute
    with g = ELEMENT_6A: p in M24 commuting with g (permutes equal cycles, rotates inside them) and
    C a Golay word that is a union of cycles of g. Returns Counter(order of the image)."""
    import itertools

    g = lch.ELEMENT_6A
    code = lch.golay_basis()
    cyc = _cycles(g)
    bylen: dict[int, list] = {}
    for c in cyc:
        bylen.setdefault(len(c), []).append(c)
    parts = []
    for ln, cs in bylen.items():
        opts = []
        for order in itertools.permutations(range(len(cs))):
            for rots in itertools.product(range(ln), repeat=len(cs)):
                m = {}
                for a, b in enumerate(order):
                    for k in range(ln):
                        m[cs[a][k]] = cs[b][(k + rots[a]) % ln]
                opts.append(m)
        parts.append(opts)
    perms = []
    for combo in itertools.product(*parts):
        m = {}
        for d in combo:
            m.update(d)
        p = tuple(m[i] for i in range(24))
        if lch.preserves_code(p, code):
            perms.append(p)
    words = []
    for bits in itertools.product((0, 1), repeat=len(cyc)):
        v = np.zeros(24, dtype=np.int64)
        for b, c in zip(bits, cyc, strict=True):
            if b:
                v[c] = 1
        if lch._rref2(np.vstack([code, v]))[0].shape[0] == 12:
            words.append(v)
    fixed = np.array(lch.fixed_sublattice(lch.leech_basis(), g), dtype=np.int64)
    pinv = np.linalg.pinv(fixed.astype(float))
    out: Counter = Counter()
    for p in perms:
        for w in words:
            y = np.zeros_like(fixed)
            for i in range(24):
                y[:, p[i]] = fixed[:, i] * (-1 if w[p[i]] else 1)
            c = np.rint(y @ pinv).astype(np.int64)
            assert (c @ fixed == y).all()
            k, power = 1, c.copy()
            while not (power == np.eye(8, dtype=np.int64)).all():
                power, k = power @ c, k + 1
            out[k] += 1
    return out
