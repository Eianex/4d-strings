"""What is H4+? Meaning, counterexample census and the Gepner-point caveat of R206.

Author: opus-5.5-high (2026-12-16). Note: notes/core-h4.md (R215-R219).

The honest theorem of R208 is: 6A rootless + H3 + C => D in {4, 6}, and D = 4 <=> H4+, where
H4+ says Tr(g | internal left weight-one currents) = m_1 - (D - 2) >= 0. This module checks:

1. Candidate meanings of H4+ (R215):
   * signed-permutation realisation of the internal twist of the 6D model R197;
   * twining characters 1/eta_pi(tau) (untwisted, g inserted) and twisted Fock spaces
     prod_d eta(tau/d)^{-m_d} for the internal shape 1^{4-D} 2^2 3^2 6^2;
   * traces of gauge shifts of E8 on its 248 currents (level-one groups with negative trace).
2. Decompactification bound versus H4+ (R216): for the Leech lattice and the powers of 6A, the
   p-ranks l_p of the fixed lattice; "maximal D" gives D - 2 <= sum m_d - max_p l_p, H4+ gives
   D - 2 <= m_1 = sum m_d - (number of cycles of length > 1).
3. Census of generalised left shapes in D = 4 with right twist (1/6, -1/6, 0) (R217).
4. The R188 / R197 lattices are never at a symmetric T^4 point (R218): the Phi6 part has
   determinant 1296, but a right-moving A2(-1)^2 point exists.

Primes 2 and 3 only. Exact arithmetic (integers, Fractions, sympy) throughout.
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache
from math import gcd

import numpy as np
import sympy as sp

F = Fraction
X = sp.symbols("x")
SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}

# ------------------------------------------------------------------------- frame-shape basics


def charpoly_of_frame(frame: dict[int, int]) -> sp.Expr:
    """prod_d (x^d - 1)^{m_d} (generalised frame shape, exponents may be negative)."""
    return sp.factor(sp.prod([(X**d - 1) ** m for d, m in frame.items()]))


def cyclotomic_multiplicities(frame: dict[int, int]) -> dict[int, int]:
    """Multiplicity of Phi_n in prod (x^d - 1)^{m_d}: sum over d divisible by n of m_d."""
    out = {}
    for n in (1, 2, 3, 6):
        out[n] = sum(m for d, m in frame.items() if d % n == 0)
    return out


def internal_frame(dim: int, frame: dict[int, int] = SIX_A) -> dict[int, int]:
    """Left internal shape: the D - 2 transverse bosons are fixed, so m_1 drops by D - 2."""
    out = dict(frame)
    out[1] = out.get(1, 0) - (dim - 2)
    return out


def trace(frame: dict[int, int], k: int = 1) -> int:
    """Tr g^k on the bosons = sum_{d | k} d m_d."""
    return sum(d * m for d, m in frame.items() if k % d == 0)


def vacuum(frame: dict[int, int], k: int = 1) -> Fraction:
    """Twisted left vacuum of g^k: -(1/24) sum_d m_d gcd(d, k)^2 / d."""
    return -F(1, 24) * sum(F(m * gcd(d, k) ** 2, d) for d, m in frame.items())


# ------------------------------------------------------------------------------ q-series


def _eta_product_inverse(frame: dict[int, int], n: int, scale: int = 1) -> list[int]:
    """Coefficients (in powers of q^{1/scale}) of prod_d prod_{j>=1} (1 - q^{j d/scale})^{-m_d},
    the eta quotient without its q^{-c/24} prefactor, up to order n (exclusive)."""
    c = [0] * n
    c[0] = 1
    for d, m in frame.items():
        step = d  # exponent step in units of q^{1/scale}
        for _ in range(abs(m)):
            if m > 0:  # multiply by 1/(1 - q^{j step}) for all j
                for j in range(step, n, step):
                    for i in range(j, n):
                        c[i] += c[i - j]
            else:  # multiply by (1 - q^{j step})
                for j in range(step, n, step):
                    for i in range(n - 1, j - 1, -1):
                        c[i] -= c[i - j]
    return c


def twining_coefficients(frame: dict[int, int], n: int = 12) -> list[int]:
    """Untwisted sector with g inserted: Tr(g q^{L0}) / q^{-c/24}
    = 1/prod_d prod_j (1 - q^{jd})^{m_d}.
    The q^1 coefficient is Tr(g | weight-one currents) = m_1."""
    return _eta_product_inverse(frame, n)


def twisted_fock_coefficients(frame: dict[int, int], n: int = 36) -> list[int]:
    """g-twisted sector oscillators: prod_d eta(tau/d)^{-m_d} without prefactor, in powers of
    q^{1/6}: a d-cycle is one boson with modes in Z/d. These are numbers of states."""
    return _eta_product_inverse({6 // d: m for d, m in frame.items()}, n)


def fock_from_eigenvalues(mult: dict[int, int], n: int = 36) -> list[int]:
    """Twisted Fock space built directly from eigenvalue multiplicities of g on the bosons:
    eigenvalue e^{2 pi i j/6} with multiplicity mult[j] gives modes in Z - j/6 (positive part),
    in powers of q^{1/6}. Manifestly a count of states (all coefficients >= 0)."""
    c = [0] * n
    c[0] = 1
    for j, m in mult.items():
        start = 6 - j if j else 6
        for _ in range(m):
            for e in range(start, n, 6):
                for i in range(e, n):
                    c[i] += c[i - e]
    return c


def eigen_multiplicities(frame: dict[int, int]) -> dict[int, int]:
    """Multiplicity of e^{2 pi i j/6} (j = 0..5) for prod (x^d - 1)^{m_d}, d | 6."""
    out = dict.fromkeys(range(6), 0)
    for d, m in frame.items():
        for t in range(d):
            out[(6 // d) * t] += m
    return out


# ----------------------------------------------------- R215 (a): signed-permutation reading


def signed_permutation_charpoly(fixed: int, flips: int, cycles: dict[int, int],
                                neg_cycles: dict[int, int]) -> sp.Expr:
    """Char poly of a signed permutation: fixed points, sign flips, d-cycles, negative d-cycles
    (a d-cycle with an odd number of sign changes, char poly x^d + 1)."""
    p = (X - 1) ** fixed * (X + 1) ** flips
    for d, m in cycles.items():
        p *= (X**d - 1) ** m
    for d, m in neg_cycles.items():
        p *= (X**d + 1) ** m
    return sp.factor(p)


def r197_internal_left_charpoly() -> sp.Expr:
    """Left internal char poly of the 6D model: full char poly divided by the right Phi6^2."""
    from strings4d.rootless_spectrum import model_6d

    full = model_6d()["g"].charpoly(X).as_expr()
    return sp.factor(sp.cancel(full / (X**2 - X + 1) ** 2))


def r197_is_signed_permutation() -> bool:
    """1^{-2} 2^2 3^2 6^2 on the 20 internal bosons is the char poly of a signed permutation:
    2 sign flips, 4 ordinary 3-cycles and 2 negative 3-cycles (order 6)."""
    target = signed_permutation_charpoly(0, 2, {3: 4}, {3: 2})
    return (sp.expand(target - r197_internal_left_charpoly()) == 0
            and sp.expand(target - charpoly_of_frame(internal_frame(6))) == 0)


def left_contains_right(dim: int) -> bool:
    """'Left-right symmetric origin' test: the left internal char poly is divisible by the right
    internal one ((x-1)^{8-D}... here (x - 1)^{6-D} Phi6^2 for the twist (1/6, -1/6, 0...))."""
    left = charpoly_of_frame(internal_frame(dim))
    right = (X - 1) ** (6 - dim) * (X**2 - X + 1) ** 2
    return sp.rem(sp.Poly(left, X), sp.Poly(right, X)).is_zero


# ---------------------------------------------------- R215 (c): traces of gauge automorphisms


@cache
def e8_roots() -> list[tuple[Fraction, ...]]:
    """The 240 roots of E8 in the even coordinate system (D8 roots + spinor weights)."""
    roots = []
    for i, j in itertools.combinations(range(8), 2):
        for si, sj in itertools.product((1, -1), repeat=2):
            v = [F(0)] * 8
            v[i], v[j] = F(si), F(sj)
            roots.append(tuple(v))
    for signs in itertools.product((1, -1), repeat=8):
        if signs.count(-1) % 2 == 0:
            roots.append(tuple(F(s, 2) for s in signs))
    return roots


def shift_trace_on_e8(shift: tuple[Fraction, ...]) -> dict:
    """Tr of the inner automorphism exp(2 pi i v.H) on the 248 currents of E8: 8 (Cartan) plus
    sum over roots of e^{2 pi i v.alpha}; also the number of invariant roots."""
    phases = [sum(a * b for a, b in zip(r, shift, strict=True)) % 1 for r in e8_roots()]
    inv = sum(1 for p in phases if p == 0)
    tr = 8 + sum(complex(np.exp(2j * np.pi * float(p))) for p in phases)
    return {"invariant_roots": inv, "trace": round(tr.real), "imag": abs(tr.imag) < 1e-9}


SHIFT_SO16 = (F(1), *([F(0)] * 7))  # E8 -> SO(16), order 2
SHIFT_E6_SU3 = (F(2, 3), F(1, 3), F(1, 3), *([F(0)] * 5))  # E8 -> E6 x SU(3), order 3


MODEL_TABLE = [
    # name, D, rootless parent (L), Tr(g | internal weight-one currents), H4+, generic gauge,
    # level > 1 forced at a generic point, level > 1 somewhere in moduli space, source
    ("R172 (R170 lattice, E8 roots)", 6, False, 26 - 4, True, "E7 x SU(2) x SU(9) (level 1)",
     False, False, "R172, R173"),
    ("CHL Z6 Leech (R185)", 4, True, 0, True, "U(1)^n", False, True, "R185, R186"),
    ("CHL Z6 Leech (R187)", 6, True, -2, False, "U(1)^n", False, True, "R186, R187"),
    ("R188 / R195", 4, True, 0, True, "U(1)^8", False, True, "R195, R196, R197"),
    ("R197", 6, True, -2, False, "SO(8) level 3", True, True, "R197"),
]


def r190_gauge_traces() -> dict[str, int]:
    """R190 uses left gauge shifts of order 3 (E6 x SU(3)) and 2 (SO(16)) on one E8: their traces
    on that E8 (the other E8 and the Gepner block add more positive currents)."""
    return {"A (order 3)": shift_trace_on_e8(SHIFT_E6_SU3)["trace"],
            "B (order 2)": shift_trace_on_e8(SHIFT_SO16)["trace"]}


# ------------------------------------------------------- R216: decompactification versus H4+


def p_rank(gram: sp.Matrix, p: int) -> int:
    """l_p: the F_p-dimension of the p-torsion of the discriminant group (Smith normal form)."""
    from sympy.matrices.normalforms import smith_normal_form

    snf = smith_normal_form(gram, domain=sp.ZZ)
    return sum(1 for i in range(snf.shape[0]) if int(snf[i, i]) % p == 0)


def long_cycles(frame: dict[int, int]) -> int:
    return sum(m for d, m in frame.items() if d > 1)


def leech_power_table() -> list[dict]:
    """For g = 6A in M24 (on Leech) and its powers g^2 (1^6 3^6), g^3 (1^8 2^8): the cycle data,
    the p-ranks of the fixed lattice, and the two bounds on D - 2."""
    from strings4d.leech import ELEMENT_6A, cycle_shape, fixed_sublattice, gram, leech_basis, power

    b = leech_basis()
    rows = []
    for k in (1, 2, 3):
        el = power(ELEMENT_6A, k)
        fr = cycle_shape(el)
        fix = fixed_sublattice(b, el)
        gm = sp.Matrix(gram(fix))
        ells = {p: p_rank(gm, p) for p in (2, 3)}
        cycles = sum(fr.values())
        rows.append({
            "k": k,
            "frame": fr,
            "cycles": cycles,
            "long": long_cycles(fr),
            "ell": ells,
            "bound_max_D": cycles - max(ells.values()),
            "bound_H4": fr.get(1, 0),
        })
    return rows


def r197_fixed_p_ranks() -> dict[int, int]:
    """p-ranks of the invariant internal lattice of the 6D model (D4(3)): l_2 = 2, l_3 = 4 on
    the same 4 directions; rank 4 = max l_p, so no U splits off (D = 6 is maximal)."""
    from strings4d.lattice_lift import integer_kernel
    from strings4d.rootless_spectrum import model_6d

    m = model_6d()
    k = integer_kernel(m["g"] - sp.eye(m["g"].shape[0]))
    gm = k * m["gram"] * k.T
    return {"rank": gm.shape[0], 2: p_rank(gm, 2), 3: p_rank(gm, 3)}


# ------------------------------------------------- R217: census of left shapes in D = 4


def right_ok(frame: dict[int, int]) -> bool:
    """Vacuum level matching against the right twist (1/6, -1/6, 0) in every sector:
    n_k (E_L - e) in Z for every right ground energy e (k3_narain.right_energies)."""
    from strings4d.k3_narain import right_energies

    return all(
        ((6 // gcd(6, k)) * (vacuum(frame, k) - e)).denominator == 1
        for k in range(1, 6) for e in right_energies(k)
    )


def order_of(frame: dict[int, int]) -> int:
    mult = cyclotomic_multiplicities(frame)
    o = 1
    for n in (2, 3, 6):
        if mult[n] > 0:
            o = o * n // gcd(o, n)
    return o


def d4_census(bound: int = 30, max_trace: int = 1) -> list[dict]:
    """Generalised left shapes 1^a 2^b 3^c 6^e on 24 bosons (sum d m_d = 24) with: nonnegative
    eigenvalue multiplicities, at least 2 fixed directions (the D - 2 = 2 transverse ones),
    order 6 (F with N_R = 6), vacuum level matching with the C-carrying right twist
    (1/6, -1/6, 0) in every sector, and m_1 <= max_trace (H4+ fails in D = 4 iff m_1 < 2)."""
    out = []
    for m6 in range(0, 5):
        for m3 in range(-bound, bound + 1):
            for m2 in range(-bound, bound + 1):
                m1 = 24 - 6 * m6 - 3 * m3 - 2 * m2
                fr = {1: m1, 2: m2, 3: m3, 6: m6}
                mult = cyclotomic_multiplicities(fr)
                if min(mult.values()) < 0 or mult[1] < 2 or order_of(fr) != 6:
                    continue
                if m1 > max_trace or not right_ok(fr):
                    continue
                out.append({
                    "frame": fr,
                    "trace": m1,
                    "internal_trace": m1 - 2,
                    "P1": vacuum(fr) == F(-1, 6),
                    # left ranks of the isotypic parts (internal); right is (2, 0, 0, 4)
                    "blocks": {
                        "Phi1": mult[1] - 2, "Phi2": mult[2], "Phi3": 2 * mult[3],
                        "Phi6": 2 * mult[6]},
                })
    return out


HERMITE_GAMMA_POW = {  # gamma_n^n (exact, known for n <= 8)
    1: F(1), 2: F(4, 3), 3: F(2), 4: F(4), 5: F(8), 6: F(64, 3), 7: F(64), 8: F(256),
}


def hermite_allows_rootless(rank: int, det: int) -> bool | None:
    """Necessary condition for an even positive lattice of this rank and determinant to have
    minimum >= 4: gamma_n^n det >= 4^n. None if rank is outside the known Hermite constants."""
    if rank == 0:
        return True
    if rank not in HERMITE_GAMMA_POW:
        return None
    return HERMITE_GAMMA_POW[rank] * det >= 4**rank


def rigid_feasibility(blocks: dict[str, int]) -> dict:
    """Largest determinants allowed by the glue for the rigid left parts, and whether Hermite
    allows them to be rootless. Glue rules (resultants): Phi2 meets Phi1 (2-group) and Phi6
    (3-group, F3-rank <= Z[zeta6]-rank of Phi6 = Phi6/2 + 2); Phi3 meets Phi1 (3-group, rank <=
    Z[omega]-rank) and Phi6 (2-group, F4-rank <= Z[zeta6]-rank). Phi1 has rank Phi1 + 2."""
    r1, r2, r3, r6 = blocks["Phi1"] + 2, blocks["Phi2"], blocks["Phi3"], blocks["Phi6"] // 2 + 2
    det2 = 2 ** min(r2, r1) * 3 ** min(r2, r6)
    det3 = 3 ** min(r3 // 2, r1) * 4 ** min(r3 // 2, r6)
    return {
        "Phi2": (r2, det2, hermite_allows_rootless(r2, det2)),
        "Phi3": (r3, det3, hermite_allows_rootless(r3, det3)),
    }


# --------------------------------------------- R218: is R188 / R197 at the Gepner E x E' point?


@cache
def isotypic_lattices(model: str) -> dict:
    """Gamma ∩ ker Phi(g) for the rigid part (Phi1 Phi2 Phi3) and for Phi6, with Grams and
    determinants, in the 4D (R188) or 6D (R197) lattice."""
    from strings4d.lattice_lift import integer_kernel
    from strings4d.rootless_six_a import rotation_model
    from strings4d.rootless_spectrum import model_6d

    m = model_6d() if model == "6d" else rotation_model()
    gm, r = m["gram"], m["g"]
    one = sp.eye(r.shape[0])
    k_rigid = integer_kernel((r - one) * (r + one) * (r**2 + r + one))
    k_six = integer_kernel(r**2 - r + one)
    return {
        "gram": gm,
        "g": r,
        "rigid": k_rigid,
        "six": k_six,
        "det_rigid": int((k_rigid * gm * k_rigid.T).det()),
        "det_six": int((k_six * gm * k_six.T).det()),
    }


def no_symmetric_t4_split(model: str) -> bool:
    """A g-compatible split Gamma = Gamma^{4,4} (T^4 with the symmetric rotation) + Gamma^{rest}
    puts Gamma^{4,4} inside the Phi6 part, of full rank, so Gamma ∩ Phi6 would be unimodular.
    It has determinant 1296: no such split, at any point of the moduli space."""
    return isotypic_lattices(model)["det_six"] == 1296


def right_a2_point(model: str = "6d") -> dict:
    """A primitive sublattice N = A2(-1)^2 of Gamma ∩ Phi6 stable under g (60-degree rotation on
    each factor). Choosing the right-moving 4-plane as N ⊗ R gives a point of the moduli space
    where the purely right-moving lattice is A2(-1)^2 and the right momenta fill N* = A2*(-1)^2:
    the right-moving data of the hexagonal E x E' point."""
    from sympy.matrices.normalforms import smith_normal_form

    iso = isotypic_lattices(model)
    gm, r, six = iso["gram"], iso["g"], iso["six"]
    g6 = np.array((six * gm * six.T).tolist(), dtype=np.int64)
    # action of g on the Phi6 lattice in its own basis: six * r = a * six
    a = (six * r) * six.T * (six * six.T).inv()
    assert a * six == six * r
    a = np.array(a.tolist(), dtype=np.int64)
    vs = [np.array(v) for v in itertools.product(range(-1, 2), repeat=g6.shape[0])
          if np.array(v) @ g6 @ np.array(v) == -2]
    for x in vs:
        gx = x @ a
        for y in vs:
            if y @ g6 @ x == 0 and y @ g6 @ gx == 0:
                n_basis = np.array([x, gx, y, y @ a])
                gram_n = n_basis @ g6 @ n_basis.T
                snf = smith_normal_form(sp.Matrix(n_basis.tolist()), domain=sp.ZZ)
                primitive = all(int(snf[i, i]) == 1 for i in range(4))
                gamma_rows = sp.Matrix(n_basis.tolist()) * six
                return {"gram": sp.Matrix(gram_n.tolist()), "primitive": primitive,
                        "rows": gamma_rows}
    return {}


def root_components(gram: sp.Matrix) -> list[tuple[int, int]]:
    """Irreducible components of the root system of a positive-definite even lattice, as
    sorted (number of roots, rank) pairs: (24, 4) is D4, (60, 6) is D6, (240, 8) is E8."""
    from strings4d.leech import lll_gram, short_vectors_exact

    t, red = lll_gram([[F(int(x)) for x in row] for row in gram.tolist()])
    tm = np.array(t, dtype=object)
    gm = np.array(gram.tolist(), dtype=object)
    roots = [np.array(v, dtype=object) @ tm for v in short_vectors_exact(red, 2) if any(v)]
    seen = [False] * len(roots)
    out = []
    for i in range(len(roots)):
        if seen[i]:
            continue
        seen[i] = True
        stack, comp = [i], [i]
        while stack:
            a = stack.pop()
            for j in range(len(roots)):
                if not seen[j] and roots[a] @ gm @ roots[j] != 0:
                    seen[j] = True
                    stack.append(j)
                    comp.append(j)
        out.append((len(comp), sp.Matrix([list(roots[c]) for c in comp]).rank()))
    return sorted(out)


def left_lattice_at_right_a2_point(model: str = "6d") -> sp.Matrix:
    """Gram of Gamma_L = N^perp ∩ Gamma at the right A2(-1)^2 point (rank 20 in 6D)."""
    from strings4d.lattice_lift import integer_kernel

    iso = isotypic_lattices(model)
    rows = right_a2_point(model)["rows"]
    k = integer_kernel((rows * iso["gram"]).T)
    return k * iso["gram"] * k.T


def rigid_root_components(model: str = "6d") -> list[tuple[int, int]]:
    iso = isotypic_lattices(model)
    k = iso["rigid"]
    return root_components(k * iso["gram"] * k.T)


def forced_rank6_phi3_det() -> list[int]:
    """For the P1 candidate 1^{-1} 2^8 3^3 the Phi3 block is rank 6 with det 2^{2a} 3^b,
    a <= 2 (F4-glue to the rank-2 Z[zeta6] right block), b <= 3 (F3-glue to Phi1, Z[omega]-rank 3),
    and minimum >= 4. Hermite (gamma_6^6 = 64/3) leaves only these determinants."""
    return sorted({4**a * 3**b for a in range(3) for b in range(4)
                   if hermite_allows_rootless(6, 4**a * 3**b)})


def tensor_family_fails() -> bool:
    """A2 x M (M rank 3, det(A2 x M) = 27 det(M)^2 = 432, so det M = 4) is rootless only if M
    has minimum >= 2. Hermite-reduced M then has all diagonal entries 2; every such Gram matrix
    of determinant 4 has discriminant Z/4 (it is A3 = D3), so the 2-part of A2 x M is (Z/4)^2,
    not the elementary F4^2 the glue needs."""
    found = 0
    for a, b, c in itertools.product((-1, 0, 1), repeat=3):
        m = sp.Matrix([[2, a, b], [a, 2, c], [b, c, 2]])
        if m.det() != 4 or not all(v > 0 for v in m.eigenvals()):
            continue
        found += 1
        from sympy.matrices.normalforms import smith_normal_form

        snf = smith_normal_form(m, domain=sp.ZZ)
        if sorted(int(snf[i, i]) for i in range(3)) != [1, 1, 4]:
            return False
    return found > 0
