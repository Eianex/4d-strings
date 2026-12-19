"""R205-R209: does "left 6A with a rootless parent + right channel C" select D = 4 without A2?

Backs notes/core-synthesis.md.  Only the primes 2 and 3 (MANDATE section 4).

* R205 (C and the GSO).  On the trio of channel C (a: h = 1/6, b: h = 1/3, a.b != 0, labels
  l = 6h) every field is a chiral primary, h = q/2, so the labels are l = 3q and the label
  symmetry acts on the trio as exp(i pi J_0), a square root of the GSO element J = exp(2 pi i J_0).
  q(a) = 1/3 and q(b) = 2/3 are not integers, so J moves a and b: the trio is never in the
  GSO-projected theory, in any dimension.  What survives is the product a.b (q = 1, h = 1/2,
  label 3: the label symmetry acts on it by -1).  ``gso_fate`` checks this on every graded
  Gepner carrier of c = 6 and c = 9 (none at c = 3).

* R206 (the right twist of the rootless N = 2 model in 6D carries C).  The right twist of the
  R188/R197 model is the rotation (1/6, -1/6) of T^4.  At the Gepner point E x E' (two cubic
  curves (1)^3/J, the hexagonal torus), a symmetry k of (1)^3 with det k = zeta_6^{+-1} is a
  rotation of order 6 with one fixed point (R151).  ``t4_rotation_pairs`` lists the pairs
  (k_1, k_2) with det k_1 = zeta_6, det k_2 = zeta_6^{-1} (total det 1), of order 6 and faithful
  modulo the GSO group <J_1, J_2>, and checks the channel with labels from k (R152's test) in
  the unprojected cover (1)^6.  Adding a third cubic curve with trivial action gives the 4D
  right side (1/6, -1/6, 0) of R188: the channel is the same.

* R207 (D-census).  For D = 3..10: H3 (c_R = 12 - 3(D - 2)/2 in 3Z, c_R >= 3), C in cover form
  (graded Gepner carrier with det 1 and faithful order 6, R166), and the rootless 6A models we
  have (CHL Z_6 in D = 4, 5, 6 with N_R = 1; R188 in D = 4 and R197 in D = 6 with N_R = 6).

* R208 (what selects D = 4).  With a rootless parent, m_1 = Tr(g | weight-1 left currents) = 2 is
  invariant (R186).  The internal left twist has generalised frame 6A with m_1 lowered by D - 2;
  it is a permutation (H4) iff D - 2 <= 2.  Equivalently Tr(g | internal left currents)
  = 2 - (D - 2) >= 0.

* R209 (A2' is not invariant).  The twisted Witten index of the right label symmetry depends on
  the representative: 2 on K3 (6A witness, R150), 1 on T^4 = E x E' with the rotation pair
  (|1 - zeta_6|^2 = 1 on each factor), 0 on the c = 9 theory with a fixed T^2 (R151).

Exact arithmetic throughout (fractions; Q(omega) through strings4d.k3_torus).
"""

from __future__ import annotations

from fractions import Fraction
from functools import cache
from itertools import permutations, product

from strings4d.intrinsic_core import channel, chiral_monomials, gepner_products
from strings4d.intrinsic_core_d6 import carrier_census, labelled_symmetries
from strings4d.k3_torus import (
    THIRD,
    WITNESS_PERM,
    WITNESS_PHASES,
    channel_with_labels,
    det_exponent,
    geometric_eps,
    index,
    lefschetz_torus,
    lg_orbifold_twining,
    perm_power,
)
from strings4d.twistor_k3 import Om

F = Fraction
SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}

# ------------------------------------------------------------------ R205: C and the GSO


def charge(levels, mono) -> Fraction:
    """U(1) charge of the chiral primary prod x_j^{l_j}: q = sum l_j / (k_j + 2) (h = q/2)."""
    return sum((F(x, k + 2) for x, k in zip(mono, levels, strict=True)), F(0))


def weight(levels, mono) -> Fraction:
    return charge(levels, mono) / 2


def gso_fate(levels) -> dict | None:
    """For a carrier with a graded trio (R123 test), the fate of a, b and a.b under the GSO
    projection onto integral charge (J = exp(2 pi i J_0)).  Returns None if there is no trio."""
    ok, wit = channel(levels)
    if not wit:
        return None
    a, b = wit
    ab = tuple(x + y for x, y in zip(a, b, strict=True))
    qa, qb, qab = charge(levels, a), charge(levels, b), charge(levels, ab)
    return {
        "q": (qa, qb, qab),
        "h": (qa / 2, qb / 2, qab / 2),
        # label l = 6h = 3q on a chiral primary: exp(2 pi i l / 6) = exp(i pi q)
        "labels": (6 * weight(levels, a), 6 * weight(levels, b), 6 * weight(levels, ab)),
        "survives": (qa.denominator == 1, qb.denominator == 1, qab.denominator == 1),
    }


def gso_census(central: int) -> dict[tuple[int, ...], dict]:
    """``gso_fate`` on every Gepner product of internal central charge ``central`` with a trio."""
    out = {}
    for lv in gepner_products(central):
        f = gso_fate(lv)
        if f is not None:
            out[lv] = f
    return out


def physical_chiral_weights(levels, bound: Fraction = Fraction(3, 2)) -> set[Fraction]:
    """Weights of the J-invariant (integral-charge) monomial chiral primaries of the cover: the
    untwisted part of the GSO-projected chiral ring.  All lie in (1/2)Z."""
    out = set()
    for twice in range(1, int(2 * bound) * 6 + 1):
        w = F(twice, 12)
        if w > bound:
            break
        for m in chiral_monomials(levels, w):
            if charge(levels, m).denominator == 1:
                out.add(w)
    return out


def label_symmetry_on_trio(levels, d: int) -> bool:
    """For every labelled symmetry of R166 (chi(top) = 0 and the trio), and every trio (a, b)
    it labels with (1, 2): chi acts on a, b as exp(i pi q), and chi^2 acts on them as J.  The
    check is on the phases exp(2 pi i chi(m)/6) against exp(i pi q(m)) and exp(2 pi i q(m))."""
    a_s = list(chiral_monomials(levels, F(1, 6)))
    b_s = list(chiral_monomials(levels, F(1, 3)))
    seen = False
    for chi, _, _, _ in labelled_symmetries(levels, d):
        def lab(m, chi=chi):
            return sum(c * x for c, x in zip(chi, m, strict=True)) % 6
        for a in a_s:
            for b in b_s:
                if lab(a) != 1 or lab(b) != 2:
                    continue
                if not all(x + y <= k for x, y, k in zip(a, b, levels, strict=True)):
                    continue
                seen = True
                for m in (a, b):
                    q = charge(levels, m)
                    if F(lab(m), 6) % 1 != (q / 2) % 1:      # chi = exp(i pi J_0)
                        return False
                    if F(2 * lab(m), 6) % 1 != q % 1:        # chi^2 = J
                        return False
    return seen


# ------------------------------------------------------------------ R206: T^4 = E x E'


def cubic_symmetries():
    """Symmetries k = (sigma, n) of (1)^3, sigma in S_3, n in Z_3^3, one per class modulo J."""
    out = []
    for p in permutations(range(3)):
        for n in product(range(3), repeat=3):
            if n[0] != 0 and n == (n[0],) * 3:
                continue
            out.append((p, n))
    return out


def _combine(ks):
    """Block-diagonal symmetry of (1)^{3r} from symmetries of r cubic factors."""
    perm, ph = [], []
    for i, (p, n) in enumerate(ks):
        perm += [3 * i + x for x in p]
        ph += list(n)
    return tuple(perm), tuple(ph)


def _in_gso(perm, phases, blocks: int) -> bool:
    """Is (perm, phases) in <J_1, ..., J_r> (trivial perm, phases constant on each cubic block)?"""
    if tuple(perm) != tuple(range(len(perm))):
        return False
    return all(len(set(phases[3 * i:3 * i + 3])) == 1 for i in range(blocks))


def order_mod_blocks(perm, phases, blocks: int) -> int:
    """Order of the symmetry on the GSO-projected product of ``blocks`` cubic curves."""
    for k in range(1, 37):
        p, n = perm_power(perm, phases, k)
        if _in_gso(p, n, blocks):
            return k
    raise ValueError


def t4_rotation_pairs():
    """Pairs (k1, k2) with det k1 = zeta_6, det k2 = zeta_6^{-1} (each a rotation of order 6 of a
    hexagonal torus with one fixed point): yields (k1, k2, order, faithful, channel)."""
    rot = {F(1, 6): [], F(5, 6): []}
    for k in cubic_symmetries():
        t = det_exponent(*k)
        if t in rot:
            rot[t].append(k)
    for k1 in rot[F(1, 6)]:
        for k2 in rot[F(5, 6)]:
            perm, ph = _combine([k1, k2])
            n = order_mod_blocks(perm, ph, 2)
            faithful = n == 6 and not any(_in_gso(*perm_power(perm, ph, e), 2) for e in (2, 3))
            yield k1, k2, n, faithful, channel_with_labels(perm, ph)


def t4_summary() -> dict[str, int]:
    tot = faithful = chan = 0
    for _, _, n, f, c in t4_rotation_pairs():
        tot += 1
        if n == 6 and f:
            faithful += 1
            chan += c
    return {"pairs": tot, "faithful_order6": faithful, "with_channel": chan}


def first_t4_carrier():
    for k1, k2, n, f, c in t4_rotation_pairs():
        if n == 6 and f and c:
            return k1, k2
    return None


def four_d_right(k1, k2):
    """4D right side of R188: E x E' x E'' with (k1, k2, 1).  Returns (det exponent, channel)."""
    perm, ph = _combine([k1, k2, ((0, 1, 2), (0, 0, 0))])
    return det_exponent(perm, ph), channel_with_labels(perm, ph)


# ------------------------------------------------------------------ R207: the D-census


def right_central(dim: int) -> Fraction:
    return 12 - F(3, 2) * (dim - 2)


def h3(dim: int) -> bool:
    c = right_central(dim)
    return c.denominator == 1 and c % 3 == 0 and c >= 3


# rootless-parent 6A models in this repository: (D, name, right label order N_R)
ROOTLESS_MODELS = [
    (4, "CHL Z6 (R185)", 1), (5, "CHL Z6 (R187)", 1), (6, "CHL Z6 (R187)", 1),
    (4, "R188/R195", 6), (6, "R197", 6),
]


@cache
def _census(central: int) -> dict:
    return carrier_census(central)


def d_census() -> list[dict]:
    rows = []
    for dim in range(3, 11):
        c = right_central(dim)
        row = {"D": dim, "c_R": c, "H3": h3(dim)}
        if h3(dim):
            cen = _census(int(c))
            row["gepner_C"] = len(cen["channel"])
            row["gepner_C_det_faithful"] = len(cen["faithful"])
        else:
            row["gepner_C"] = row["gepner_C_det_faithful"] = None
        row["H4"] = dim - 2 <= SIX_A[1]
        row["models"] = [m for d, m, _ in ROOTLESS_MODELS if d == dim]
        row["models_with_NR6"] = [m for d, m, n in ROOTLESS_MODELS if d == dim and n % 6 == 0]
        rows.append(row)
    return rows


def c_selected_dimensions() -> list[int]:
    """D with H3, a Gepner cover carrying C with det 1 and faithful order 6, and a rootless 6A
    model whose right label order is divisible by 6."""
    return [r["D"] for r in d_census()
            if r["H3"] and r["gepner_C_det_faithful"] and r["models_with_NR6"]]


# ------------------------------------------------------------------ R208: H4 as positivity


def internal_left_frame(dim: int) -> dict[int, int]:
    out = dict(SIX_A)
    out[1] -= dim - 2
    return {d: m for d, m in out.items() if m}


def internal_left_trace(dim: int) -> int:
    """Tr(g | internal left currents) = m_1 - (D - 2) (only 1-cycles contribute to the trace)."""
    return SIX_A[1] - (dim - 2)


def h4_dimensions(dims=range(3, 11)) -> list[int]:
    return [d for d in dims if all(m >= 0 for m in internal_left_frame(d).values())]


# ------------------------------------------------------------------ R209: A2' representatives


def _lg_index(perm, phases) -> int:
    val = index(lg_orbifold_twining(perm, phases, THIRD, geometric_eps(phases))).get(F(0), Om())
    if len(perm) == 6:  # K3: the natural lift eps = 1 (R150)
        val = index(lg_orbifold_twining(perm, phases, THIRD)).get(F(0), Om())
    z = val.norm()  # rational integer squared for a rational value
    r = int(round(float(z) ** 0.5))
    assert r * r == z and val == Om(r)
    return r


def a2prime_readings(k1, k2) -> dict[str, int]:
    """Twisted Witten index phi_g(tau, 0) of the right label symmetry on three representatives,
    from the LG orbifold formula (R150, R151): K3 = (1)^6/J with the 6A witness; T^4 = E x E'
    with (k1, k2) (the genus factorises); T^4 x T^2 with g trivial on the third curve."""
    e1, e2 = _lg_index(*k1), _lg_index(*k2)
    e0 = _lg_index((0, 1, 2), (0, 0, 0))
    return {"K3_6A": _lg_index(WITNESS_PERM, WITNESS_PHASES), "T4": e1 * e2, "T4xT2": e1 * e2 * e0,
            "lefschetz_T4": lefschetz_torus(det_exponent(*k1)) * lefschetz_torus(det_exponent(*k2))}
