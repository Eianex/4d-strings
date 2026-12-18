"""R303-R308: is there a natural condition that makes the right twist one plane per C-weight?

Author: opus-5.5-high (2026-12-16). Note: notes/core-10.md. Only the primes 2 and 3.

Setting.  The right internal side is n hexagonal tori E_1 x ... x E_n at the Gepner point,
E_j = (1)^3 / J_j (three cubic minimal models x_{j1}, x_{j2}, x_{j3}; R151, R206), so that
D = 10 - 2n.  A symmetry k_j of the cover (1)^3 is (perm, phases), x_i -> omega^{n_i} x_{perm i};
det k_j = e^{2 pi i t_j} is its eigenvalue on dz_j = x_{j1} x_{j2} x_{j3}, i.e. t_j is the
rotation angle of plane j in the complex structure in which the chiral fields are holomorphic.
A right twist is a tuple (k_1, ..., k_n); its plane spectrum is t = (t_1, ..., t_n).

Conditions compared (R303-R306):

* C    channel C in the cover (R152/R206): a of weight 1/6 (one x) with eigenvalue zeta_6, b of
       weight 1/3 (x x') with eigenvalue zeta_6^2, a.b != 0.
* SUSY sum t_j = 0 mod 1 (det = 1 on the spectral-flow operator) and the number of 4D (or D-dim)
       supercharges kept, counted on the 8_s weights for the best spinor lift.
* T    ("trio = tangent", candidate (c)): the multiset {e^{2 pi i t_j}} equals the label
       spectrum of the trio {zeta_6^1, zeta_6^2, zeta_6^3} (a, b, a.b).
* L    ("one plane per member", candidate (a)): a lies in the cover of one plane i, b in the cover
       of another plane j != i, and each transforms like its own plane: label(a) = 6 t_i,
       label(b) = 6 t_j.  Then a.b != 0 automatically (disjoint variables).
* L0   the weak form of (a): a inside one plane, b inside one plane (labels 1 and 2 only).

The census is reduced by componentwise conjugation (all conditions are invariant under
conjugation by block-diagonal symmetries of the cover, which preserve weights, the chiral ring
and the plane of each variable).  Counts are multiplied back by the class sizes.

R307 checks, on the 18 explicit Z6-II models of R302, whether the right-moving Gepner point is
reachable inside the equivariant moduli: each right block (B6: angle 1/6, B3: 1/3, B2: 1/2) must
contain a negative-definite rank-2 sublattice isometric to A2(-1) (for B3 and B6 a vector of norm
-2 suffices: span(v, g v) is then A2(-1)).  R306 also uses the Z6-I level-matching census (the
same 23 left shapes as R251).  R308: T / L are logically independent of A2 / H4+.

Exact arithmetic throughout (fractions, integers; Q(omega) through strings4d.twistor_k3).
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache

import numpy as np

from strings4d.core_h4 import order_of, vacuum
from strings4d.core_nine import (
    REALIZED,
    assemble,
    frame_from_mults,
    right_energies,
)
from strings4d.core_synthesis import _combine, _in_gso, cubic_symmetries
from strings4d.k3_torus import (
    _eig_labels_degree,
    _product_nonzero,
    channel_with_labels,
    det_exponent,
    perm_power,
)

F = Fraction
TRIO_LABELS = (1, 2, 3)  # 6 x weight of a, b, a.b
TRIO_ANGLES = (F(1, 6), F(1, 3), F(1, 2))
Z6I = (F(1, 6), F(1, 6), F(2, 3))
Z6II = (F(1, 6), F(1, 3), F(1, 2))
T4 = (F(1, 6), F(5, 6), F(0))

# ------------------------------------------------------------------ group of one cubic curve


def compose(a, b):
    """First a, then b (perm_power's convention: x_i -> w^{n_i} x_{p_i})."""
    (p, n), (q, m) = a, b
    return (tuple(q[p[i]] for i in range(3)), tuple((n[i] + m[p[i]]) % 3 for i in range(3)))


def inverse(a):
    p, n = a
    pi = [0] * 3
    ni = [0] * 3
    for i in range(3):
        pi[p[i]] = i
        ni[p[i]] = (-n[i]) % 3
    return tuple(pi), tuple(ni)


@cache
def curve_classes() -> dict[Fraction, list[tuple[tuple, int]]]:
    """Conjugacy classes of cubic_symmetries() under the full group S3 x| Z3^3 (162 elements),
    grouped by the plane angle t = det exponent: {t: [(representative, class size), ...]}."""
    elems = [(tuple(p), tuple(n)) for p, n in cubic_symmetries()]
    group = [(tuple(p), tuple(n)) for p in itertools.permutations(range(3))
             for n in itertools.product(range(3), repeat=3)]
    seen, out = set(), {}
    for k in elems:
        if k in seen:
            continue
        cls = {compose(compose(inverse(s), k), s) for s in group}
        seen |= cls
        out.setdefault(det_exponent(*k), []).append((k, len(cls)))
    return out


# ------------------------------------------------------------------ the conditions


def _labels_in_curve(k, deg: int) -> dict[int, list[dict]]:
    return _eig_labels_degree(k[0], k[1], deg)


def localized_channel(ks, mode: str) -> bool:
    """a inside the cover of plane i, b inside plane j.  mode 'L0': any i, j; 'L1': i != j;
    'L': i != j and each transforms like its own plane, label(a) = 6 t_i, label(b) = 6 t_j."""
    strict = mode == "L"
    for i, ki in enumerate(ks):
        ti = det_exponent(*ki)
        if strict and 6 * ti != 1:
            continue
        a_vecs = _labels_in_curve(ki, 1).get(1, [])
        if not a_vecs:
            continue
        for j, kj in enumerate(ks):
            if mode != "L0" and j == i:
                continue
            if strict and 6 * det_exponent(*kj) != 2:
                continue
            b_vecs = _labels_in_curve(kj, 2).get(2, [])
            if not b_vecs:
                continue
            if j != i:
                return True
            if any(_product_nonzero(u, w) for u in a_vecs for w in b_vecs):
                return True
    return False


def order_faithful(ks) -> tuple[int, bool]:
    perm, ph = _combine(ks)
    n = len(ks)
    for k in range(1, 37):
        if _in_gso(*perm_power(perm, ph, k), n):
            break
    faithful = k == 6 and not any(_in_gso(*perm_power(perm, ph, e), n) for e in (2, 3))
    return k, faithful


def supercharges(t) -> int:
    """Real supercharges (out of 16) kept by the plane rotation t on the 8_s of the light-cone
    SO(8), D = 10 - 2n: weights s in {+-1/2}^4 with an even number of minus signs and
    s.(0,..,t) in Z, maximised over the spinor lifts t_j -> t_j - 1.  2 per invariant weight."""
    best = 0
    n = len(t)
    for shift in itertools.product((0, 1), repeat=n):
        w = [F(0)] * (4 - n) + [F(x) - s for x, s in zip(t, shift, strict=True)]
        cnt = 0
        for s in itertools.product((F(1, 2), F(-1, 2)), repeat=4):
            if sum(1 for x in s if x < 0) % 2:
                continue
            if sum(a * b for a, b in zip(s, w, strict=True)).denominator == 1:
                cnt += 1
        best = max(best, cnt)
    return 2 * best


def trio_tangent(t) -> bool:
    """T: the plane spectrum is exactly the trio's label spectrum {1/6, 1/3, 1/2}."""
    return sorted(F(x) % 1 for x in t) == sorted(TRIO_ANGLES)


def angle_classes(n: int) -> list[tuple[Fraction, ...]]:
    """Plane spectra (sorted multisets in (1/6)Z/Z) of n planes with sum t = 0 mod 1 (spectral
    flow conserved) and order exactly 6."""
    out = set()
    for t in itertools.combinations_with_replacement([F(i, 6) for i in range(6)], n):
        if sum(t) % 1:
            continue
        den = 1
        for x in t:
            den = np.lcm(den, x.denominator)
        if den == 6:
            out.add(t)
    return sorted(out)


def spectrum_census(t) -> dict:
    """For the plane spectrum t (one angle per cubic curve, in order), weighted counts of tuples
    (k_1, .., k_n) with det k_j = e^{2 pi i t_j}: faithful order 6, and among those C, L0, L."""
    classes = curve_classes()
    tot = faithful = c = l0 = l1 = l_strict = 0
    for combo in itertools.product(*[classes.get(F(x) % 1, []) for x in t]):
        ks = [k for k, _ in combo]
        w = 1
        for _, size in combo:
            w *= size
        tot += w
        n, f = order_faithful(ks)
        if not (n == 6 and f):
            continue
        faithful += w
        perm, ph = _combine(ks)
        if channel_with_labels(perm, ph):
            c += w
        if localized_channel(ks, "L0"):
            l0 += w
        if localized_channel(ks, "L1"):
            l1 += w
        if localized_channel(ks, "L"):
            l_strict += w
    return {"tuples": tot, "faithful": faithful, "C": c, "L0": l0, "L1": l1, "L": l_strict,
            "Q": supercharges(t), "T": trio_tangent(t)}


@cache
def full_census() -> dict[int, dict[tuple, dict]]:
    """{D: {plane spectrum: spectrum_census}} for n = 1, 2, 3 planes (D = 8, 6, 4)."""
    return {10 - 2 * n: {t: spectrum_census(t) for t in angle_classes(n)} for n in (1, 2, 3)}


def selected_dimensions(cond: str) -> list[int]:
    """Dimensions D in {4, 6, 8} that have an order-6 right twist with C, SUSY (Q > 0) and cond
    ('C', 'N1' = exactly 4 supercharges, 'T', 'L0', 'L1', 'L')."""
    out = []
    for dim, rows in full_census().items():
        for r in rows.values():
            if not (r["C"] and r["Q"]):
                continue
            ok = {"C": True, "N1": r["Q"] == 4, "T": r["T"] and r["C"] > 0,
                  "L0": r["L0"] > 0, "L1": r["L1"] > 0, "L": r["L"] > 0}[cond]
            if ok:
                out.append(dim)
                break
    return sorted(out)


def first_l_witness():
    """A Z6-II triple realising L, with a and b written out."""
    classes = curve_classes()
    for combo in itertools.product(*[classes[F(x)] for x in Z6II]):
        ks = [k for k, _ in combo]
        n, f = order_faithful(ks)
        if n == 6 and f and localized_channel(ks, "L"):
            a = _labels_in_curve(ks[0], 1)[1][0]
            b = _labels_in_curve(ks[1], 2)[2][0]
            return ks, a, b
    return None


# ------------------------------------------------------------------ R305: GSO fate of L


def gso_charges_of_localized_trio() -> dict[str, tuple[int, ...]]:
    """Charges under (J_1, J_2, J_3) (J_j multiplies every x_{j.} by omega), as exponents mod 3,
    of the L witness a (plane 1), b (plane 2), a.b and the plane fermions
    psi_j = x_{j1} x_{j2} x_{j3}.  Torus GSO: all three trivial; diagonal J: the sum trivial."""
    _, a, b = first_l_witness()

    def charge(plane: int, monos) -> tuple[int, ...]:
        degs = {len(m) for m in monos}
        assert len(degs) == 1
        out = [0, 0, 0]
        out[plane] = degs.pop() % 3
        return tuple(out)

    ca, cb = charge(0, a), charge(1, b)
    return {"a": ca, "b": cb, "ab": tuple((x + y) % 3 for x, y in zip(ca, cb, strict=True)),
            "psi1": (0, 0, 0), "psi2": (0, 0, 0), "psi3": (0, 0, 0)}


def survives(charges: tuple[int, ...], gso: str) -> bool:
    if gso == "torus":
        return all(c % 3 == 0 for c in charges)
    return sum(charges) % 3 == 0


# ------------------------------------------------------------------ R307: Gepner point on R302


def _short_vectors(gram: np.ndarray, coeff: int = 1) -> dict[int, list[np.ndarray]]:
    """Vectors with coefficients in [-coeff, coeff] of a small lattice, by norm (|norm| <= 8)."""
    out: dict[int, list[np.ndarray]] = {}
    r = gram.shape[0]
    for c in itertools.product(range(-coeff, coeff + 1), repeat=r):
        v = np.array(c, dtype=np.int64)
        nn = int(v @ gram @ v)
        if abs(nn) <= 8:
            out.setdefault(nn, []).append(v)
    return out


def _block_candidates(gram: np.ndarray, sizes: list[int], target: int, cap: int = 4000):
    """Vectors of norm ``target`` that are sums of short vectors of at most two atoms."""
    offs = np.cumsum([0, *sizes[:-1]])
    per = []
    for o, s in zip(offs, sizes, strict=True):
        sub = gram[o:o + s, o:o + s]
        sv = _short_vectors(sub, 1 if s > 4 else 2)
        per.append((o, s, sv))
    out = []
    for a in range(len(per)):
        for b in range(a, len(per)):
            oa, sa, sva = per[a]
            ob, sb, svb = per[b]
            for na, la in sva.items():
                if a == b:
                    if na != target:
                        continue
                    for v in la:
                        w = np.zeros(gram.shape[0], dtype=np.int64)
                        w[oa:oa + sa] = v
                        out.append(w)
                    continue
                nb = target - na
                if nb not in svb or na == 0 or nb == 0:
                    continue
                for v in la[:40]:
                    for u in svb[nb][:40]:
                        w = np.zeros(gram.shape[0], dtype=np.int64)
                        w[oa:oa + sa] = v
                        w[ob:ob + sb] = u
                        out.append(w)
                        if len(out) >= cap:
                            return out
    return out


def norms_divisible_by_4(gram: np.ndarray) -> bool:
    """Certificate that a block has no vector of norm -2: even off-diagonal entries and
    diagonal entries divisible by 4 make every norm divisible by 4 (the block is L(2))."""
    return bool((gram % 2 == 0).all() and (np.diag(gram) % 4 == 0).all())


def gepner_plane(block: str, names: tuple[str, ...]) -> bool:
    """Does the right block (B6, B3 or B2 of a Z6-II model) contain an A2(-1) spanning its right
    plane?  B3, B6: a vector of norm -2.  B2 (g = -1): two norm -2 vectors with product -1."""
    from strings4d.core_nine import atom

    if not names:
        return False
    sizes = [atom(n)[0].shape[0] for n in names]
    bl = assemble({block: names})[block][0]
    gram = np.array(bl.tolist(), dtype=np.int64)
    cands = _block_candidates(gram, sizes, -2)
    if block in ("B3", "B6"):
        return bool(cands)
    for i, u in enumerate(cands):
        gu = gram @ u
        for v in cands[i + 1:]:
            if int(gu @ v) in (-1, 1):
                return True
    return False


def r302_gepner_table() -> dict[tuple, dict[str, str]]:
    """For every explicit Z6-II model of R302 (D = 4), per right plane (B6: angle 1/6, B3: 1/3,
    B2: 1/2): 'yes' (an A2(-1) found), 'no' (certificate: all norms divisible by 4), or
    'unknown' (not found, no certificate)."""
    out = {}
    for key, choice in REALIZED[("Z6II", 4)].items():
        row = {}
        for b in ("B6", "B3", "B2"):
            names = tuple(choice.get(b, ()))
            if gepner_plane(b, names):
                row[b] = "yes"
                continue
            gram = np.array(assemble({b: names})[b][0].tolist(), dtype=np.int64)
            row[b] = "no" if norms_divisible_by_4(gram) else "unknown"
        out[key] = row
    return out


# ------------------------------------------------------------------ R308: Z6-I level matching


def level_matching_census(v, dim: int = 4) -> list[tuple[int, int, int, int]]:
    """Left shapes (a1, a2, a3, a6) of order 6, a1 >= D - 2, level matching against the right
    rotation v in all sectors (as core_nine.census, for any three-plane v)."""
    from math import gcd

    tab = {k: right_energies(v, k) for k in range(1, 6)}
    out = []
    for a6 in range(13):
        for a3 in range(13):
            for a2 in range(25):
                a1 = 24 - a2 - 2 * a3 - 2 * a6
                if a1 < dim - 2:
                    continue
                fr = frame_from_mults(a1, a2, a3, a6)
                if order_of(fr) != 6:
                    continue
                if all(((6 // gcd(6, k)) * (vacuum(fr, k) - e)).denominator == 1
                       for k in range(1, 6) for e in tab[k]):
                    out.append((a1, a2, a3, a6))
    return out
