"""Front B-3: the K3 picture of the rule D - 2 = 24/psi(N) and the 4D N = 4 CHL Z6 string
(notes/front-b-3.md, R1220-R1227).

Three computations, all exact (fractions), all fast.

1. Orbifold Euler number of a K3 surface X with a cyclic group G = <g> of order n acting with
   isolated fixed points. F(d) = number of points fixed by the subgroup of order d (F(1) = 24 is
   the Euler number of X itself). The Dixon-Harvey-Vafa-Witten / Hirzebruch-Hoefer orbifold
   Euler number is chi_orb = (1/n) sum over commuting pairs (a, b) of chi(X^{g^a} cap X^{g^b});
   a pair generates a subgroup of order e in J_2(e) ways, so chi_orb = (1/n) sum_e J_2(e) F(e).
   ``chi_orb``.
   The minimal resolution Y of X/G: a point with stabiliser exactly Z_d gives an A_{d-1}
   singularity (d - 1 exceptional curves). ``exact_stabiliser_points``, ``singularities``,
   ``resolved_euler``. Identity: chi(Y) = (1/n) sum_d d^2 s(d) = chi_orb, because
   sum_{e | d} J_2(e) = d^2 (the McKay correspondence for cyclic surface singularities).
2. The equivalence behind R1200: chi_orb(X, H) = 24 for every subgroup H of G  <=>
   F(d) = 24/psi(d) for every d | n. ``forced_k3_fixed`` (Moebius inversion, as in front_b).
3. The CHL bookkeeping. Heterotic string on T^{10-D} = T^4 x T^n (n = 6 - D) is dual to type IIA
   on K3 x T^n; a symplectic g of K3 combined with a 1/N shift on a circle gives the Z_N CHL model.
   As Z_N-modules, the 24 left-moving transverse oscillators = (D - 2 transverse) + (n torus) +
   (20 negative directions of H*(K3)), and H*(K3) = (positive 4-plane, fixed) + (20 negative),
   so both have the same character: the Frame shape of g on H*(K3). ``chl_model``.

Conventions: shapes are {cycle length: multiplicity}, as in strings4d.frame_shapes.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

from strings4d.frame_shapes import Shape, is_balanced, order, twisted_vacuum
from strings4d.front_b import (
    dedekind_psi,
    divisors,
    forced_shape,
    jordan2,
    mobius,
    power_shape,
)

K3_EULER = 24


# ---------------------------------------------------------------- 1. orbifold Euler numbers

def k3_fixed(n: int) -> dict[int, Fraction]:
    """Nikulin-Mukai fixed-point data F(d) = 24/psi(d) for every d | n (F(1) = 24)."""
    return {d: Fraction(K3_EULER, dedekind_psi(d)) for d in divisors(n)}


def chi_orb(fixed: dict[int, Fraction], m: int) -> Fraction:
    """DHVW orbifold Euler number under the subgroup of order m: (1/m) sum_{e|m} J_2(e) F(e)."""
    return Fraction(sum(jordan2(e) * fixed[e] for e in divisors(m)), m)


def exact_stabiliser_points(fixed: dict[int, Fraction], n: int) -> dict[int, Fraction]:
    """s(d) = number of points whose stabiliser in Z_n is exactly the subgroup of order d
    (for d = 1: the Euler number of the free locus). Moebius inversion over d | e | n."""
    return {d: sum(mobius(e // d) * fixed[e] for e in divisors(n) if e % d == 0)
            for d in divisors(n)}


def singularities(fixed: dict[int, Fraction], n: int) -> dict[int, Fraction]:
    """{d: number of A_{d-1} singular points of X/Z_n} (orbits of points with stabiliser Z_d)."""
    s = exact_stabiliser_points(fixed, n)
    return {d: s[d] * d / n for d in divisors(n) if d > 1 and s[d]}


def quotient_euler(fixed: dict[int, Fraction], n: int) -> Fraction:
    """chi(X/Z_n) = chi(free part)/n + number of singular points."""
    s = exact_stabiliser_points(fixed, n)
    return s[1] / n + sum(singularities(fixed, n).values())


def exceptional_curves(fixed: dict[int, Fraction], n: int) -> Fraction:
    """Number of exceptional (-2)-curves of the minimal resolution: (d - 1) per A_{d-1} point."""
    return sum((d - 1) * c for d, c in singularities(fixed, n).items())


def resolved_euler(fixed: dict[int, Fraction], n: int) -> Fraction:
    """chi(Y) for Y the minimal resolution of X/Z_n."""
    return quotient_euler(fixed, n) + exceptional_curves(fixed, n)


def invariant_cohomology(fixed: dict[int, Fraction], n: int) -> Fraction:
    """dim H*(X)^G = (1/n) sum_a tr(g^a | H*) and tr(g^a | H*) = |Fix(g^a)| (Lefschetz)."""
    return Fraction(sum(fixed[n // gcd(a, n)] for a in range(n)), n)


def forced_k3_fixed(n: int) -> dict[int, Fraction]:
    """Solve chi_orb(subgroup of order d) = 24 for all d | n, recursively in d (triangular).
    The solution is F(d) = 24/psi(d) (Moebius: J_2(d) F(d) = 24 phi(d))."""
    out: dict[int, Fraction] = {}
    for d in divisors(n):
        rest = sum(jordan2(e) * out[e] for e in divisors(d) if e < d)
        out[d] = Fraction(K3_EULER * d - rest, jordan2(d))
    return out


def singularity_label(fixed: dict[int, Fraction], n: int) -> str:
    """E.g. '2A5 + 2A2 + 2A1' for n = 6."""
    parts = [f"{int(c) if c != 1 else ''}A{d - 1}"
             for d, c in sorted(singularities(fixed, n).items(), reverse=True)]
    return " + ".join(parts)


# ---------------------------------------------------------------- 2. CHL models

def cycles(shape: Shape) -> int:
    return sum(shape.values())


def chl_model(shape: Shape, dim: int = 4) -> dict:
    """Data of the Z_N CHL model attached to a K3 Frame shape, in spacetime dimension ``dim``.

    * internal left shape: the Frame shape with the D - 2 transverse directions removed from the
      fixed points; it is a genuine permutation of the 26 - D internal bosons iff m_1 >= D - 2;
    * in D = 4: vector multiplets n_v = (invariant left internal directions) = cycles - 2,
      gauge rank = n_v + 6 (graviphotons), Siegel weight k = cycles/2 - 2 (weight of eta_g is
      cycles/2 = k + 2);
    * twisted vacuum of the left oscillators and whether it equals -1/N (front-b-1, R1200).
    """
    n = order(shape)
    m1 = shape.get(1, 0)
    internal = dict(shape)
    internal[1] = m1 - (dim - 2)
    if internal[1] == 0:
        del internal[1]
    c = cycles(shape)
    return {
        "N": n,
        "fixed_strands": m1,
        "internal_left_shape": internal,
        "internal_is_permutation": m1 >= dim - 2,
        "internal_trace": m1 - (dim - 2),
        "max_dim_permutation": 2 + m1,
        "vector_multiplets_4d": c - 2,
        "gauge_rank_4d": c + 4,
        "siegel_weight": Fraction(c, 2) - 2,
        "twisted_vacuum": twisted_vacuum(shape),
        "massless_twisted": twisted_vacuum(shape) == -Fraction(1, n),
        "all_powers_massless": all(twisted_vacuum(power_shape(shape, a)) == -Fraction(1, n // a)
                                   for a in divisors(n) if a < n),
        "fricke_self_dual": is_balanced(shape),
    }


def oscillator_trace(fixed_points_k3: int, dim: int) -> int:
    """Trace of the CHL twist on the 24 left-moving transverse oscillators of the heterotic string
    on T^4 x T^n (n = 6 - dim): (dim - 2) transverse + n torus + (Fix - 4) on the 20 negative
    directions of H*(K3) (the positive 4-plane is fixed by a symplectic automorphism)."""
    n = 6 - dim
    return (dim - 2) + n + (fixed_points_k3 - 4)


def k3_frame_shape(n: int) -> dict[int, int] | None:
    """Frame shape of g on H*(K3, Q) from the traces |Fix(g^a)| = 24/psi(ord g^a)."""
    return forced_shape(n)


def summary_table(orders=(2, 3, 4, 6, 8)) -> list[dict]:
    """K3 + CHL data for the cyclic symplectic orders built from the primes 2 and 3."""
    rows = []
    for n in orders:
        fx = k3_fixed(n)
        shape = k3_frame_shape(n)
        chl = chl_model(shape)
        rows.append({
            "n": n, "shape": shape, "fix": fx[n],
            "singularities": singularity_label(fx, n),
            "curves": exceptional_curves(fx, n),
            "inv": invariant_cohomology(fx, n),
            "chi_Y": resolved_euler(fx, n),
            "n_v": chl["vector_multiplets_4d"], "rank": chl["gauge_rank_4d"],
            "k": chl["siegel_weight"], "D_max": chl["max_dim_permutation"],
        })
    return rows


# ---------------------------------------------------------------- 3. Fricke self-duality

def cycle_shapes(total: int = 24, largest: int | None = None):
    """All cycle shapes (partitions) of ``total`` points: 1575 for 24."""
    if largest is None:
        largest = total
    if total == 0:
        yield {}
        return
    for k in range(min(total, largest), 0, -1):
        for rest in cycle_shapes(total - k, k):
            out = dict(rest)
            out[k] = out.get(k, 0) + 1
            yield out


def all_powers_balanced(shape: Shape) -> bool:
    """Every power g^a has a balanced Frame shape (m_l = m_{N_a / l}, N_a = order of g^a): by the
    Persson-Volpato criterion (arXiv:1504.07260, eq. 1.6) every sub-CHL model is Fricke
    self-dual. Balanced implies twisted vacuum = -1/N (sum m_l / l = sum m_l l / N = 24 / N)."""
    return all(is_balanced(power_shape(shape, a)) for a in divisors(order(shape)))


def fricke_equals_massless(total: int = 24) -> tuple[int, bool]:
    """Exhaustive check over all cycle shapes of 24 points: 'all powers balanced' and 'all powers
    massless' (front_b.all_powers_massless, R1200) select the same shapes; returns (count, equal).
    """
    from strings4d.front_b import all_powers_massless

    bal, mass = set(), set()
    for s in cycle_shapes(total):
        key = tuple(sorted(s.items()))
        if all_powers_balanced(s):
            bal.add(key)
        if all_powers_massless(s):
            mass.add(key)
    return len(bal), bal == mass
