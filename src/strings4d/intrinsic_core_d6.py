"""R165-R168: the D = 6 branch of the intrinsic-4D chain without F (astra's #130, continued).

The chain of notes/intrinsic-core-status.md (R134) gives D = 4 from P1 + C + F + A3 on W. Without F
(fidelity: no twisted sector is trivial on the left) the branch D = 6 stays open (R130-R132). Here
we pin it down:

* left (R165): permutations of the 24 left bosons with P1 and m_1 >= 4 (A3 on W allows D = 6
  iff D - 2 = 4 <= m_1).  With the label order N_R = 6 and no F, the full twist has order
  lcm(N_L, 6) and every such shape has left-untwisted sectors.  "P1 for the whole twist"
  (twisted vacuum -1/lcm(N_L, N_R)) leaves only 6A: it is F in disguise (``p1_total_census``).
* right (R166): D = 6 means internal c_R = 6.  Spectral-flow GSO at c = 6 gives a weight-1 current
  (h = c/6 = 1), hence small N = 4 at level 1: the internal theory is K3 or T^4.  The six A-type
  Gepner carriers of R123/R132 are all K3 (Witten index 24 by Vafa's orbifold formula).  The
  condition S of R132 (label of the top monomial = 0) is weaker than preserving the right-moving
  spectral-flow operator, which transforms with det g (the holomorphic 2-form): S means det^2 = 1.
  With det g = 1, two carriers ((1,1,2,10), (1,1,4,4)) lose every labelling; with the label
  symmetry also faithful of order 6 on the GSO-projected theory (g^2, g^3 not in the GSO group
  <J>), only (1,10,10) and (4,4,4) remain, and there g acts on the 24 RR ground states with frame
  shape 6A = 1^2 2^2 3^2 6^2 (twining Witten indices 2, 6, 8, 6, 2, 24).
* R167 (principles): the twisted index of the label symmetry on the right K3 is 2, so A2'
  (D - 2 = twisted index, R143/R147) gives D = 4, not 6.  F cannot be weakened to one prime:
  1^8 2^8 (Z_3 part trivial on the left) and 1^6 3^6 (Z_2 part trivial) both leave D = 6.

Twining index (Vafa 1989; Intriligator-Vafa 1990, as used in R149): for the Landau-Ginzburg
orbifold of sum x_j^{K_j} by J = (e^{2 pi i/K_j}) and a diagonal phase symmetry g,

    Tr_RR(g) = (1/|J|) sum_{a, b} prod_{j : J^a and J^b g fix x_j} (1 - K_j).

Validated on Nikulin/Mukai symplectic automorphisms (quartic and sextic double plane): traces 8,
6, 4, 2 for orders 2, 3, 4, 6.  Exact integers.  Only the primes 2 and 3 (MANDATE section 4).
"""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction
from itertools import product
from math import lcm

from strings4d.frame_shapes import Shape, fixed_points, order, twisted_vacuum
from strings4d.intrinsic_core import (
    channel,
    chiral_monomials,
    first_level_massless,
    gepner_products,
    shapes,
)
from strings4d.intrinsic_core3 import top_element

LABEL_ORDER = 6

# ------------------------------------------------------------------ R165: left side


def d6_left_shapes() -> list[dict[int, int]]:
    """2,3-smooth permutations of the 24 left bosons with P1 (own order) that allow D = 6 under
    A3 on W, i.e. D - 2 = 4 <= m_1."""
    return [s for s in shapes() if first_level_massless(s) and fixed_points(s) >= 4]


def left_untwisted_sectors(shape: Shape, n_right: int = LABEL_ORDER) -> list[int]:
    """Sectors g^k, 0 < k < lcm(N_L, N_R), with g_L^k = 1 but g^k != 1 (F fails iff non-empty)."""
    n_l = order(shape)
    n = lcm(n_l, n_right)
    return [k for k in range(1, n) if k % n_l == 0]


def p1_total(shape: Shape, n_right: int = LABEL_ORDER) -> bool:
    """P1 for the whole twist: left twisted vacuum = -1/N with N = lcm(N_L, N_R), the order of g."""
    return twisted_vacuum(shape) == Fraction(-1, lcm(order(shape), n_right))


def p1_total_census(n_right: int = LABEL_ORDER) -> list[dict[int, int]]:
    return [s for s in shapes() if p1_total(s, n_right)]


# ------------------------------------------------------------------ R166: right side (K3)


def lg_exponents(levels: Sequence[int], d: int) -> list[int]:
    """K_j = k_j + 2, completed with trivial factors x^2 (k = 0) until sum 1/K_j = (n - d)/2 is an
    integer (the Calabi-Yau condition; d = c/3)."""
    ks = [k + 2 for k in levels]
    while True:
        s = sum(Fraction(1, x) for x in ks)
        assert s == Fraction(len(ks) - d, 2)
        if s.denominator == 1:
            return ks
        ks.append(2)


def twining_index(ks: Sequence[int], phases: Sequence[Fraction]) -> int:
    """Tr over the RR ground states of the LG orbifold by J of the phase symmetry g (mod 1)."""
    h = lcm(*ks)
    total = 0
    for a in range(h):
        for b in range(h):
            term = 1
            for kj, p in zip(ks, phases, strict=True):
                if Fraction(a, kj) % 1 == 0 and (Fraction(b, kj) + p) % 1 == 0:
                    term *= 1 - kj
            total += term
    assert total % h == 0
    return total // h


def _mobius(n: int) -> int:
    r, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            r = -r
        p += 1
    return -r if m > 1 else r


def frame_from_traces(traces: Sequence[int]) -> dict[int, int] | None:
    """Frame shape prod d^{m_d} from Tr(g^k), k = 1..N (Mobius inversion d m_d = sum mu Tr)."""
    n = len(traces)
    out: dict[int, int] = {}
    for d in range(1, n + 1):
        if n % d:
            continue
        s = sum(_mobius(d // e) * traces[e - 1] for e in range(1, d + 1) if d % e == 0)
        if s % d:
            return None
        if s:
            out[d] = s // d
    return out


def in_gso_group(ks: Sequence[int], phases: Sequence[Fraction]) -> bool:
    """Is the phase symmetry a power of J (so it acts trivially on the GSO-projected theory)?"""
    return any(all((Fraction(m, kj) - p) % 1 == 0 for kj, p in zip(ks, phases, strict=True))
               for m in range(lcm(*ks)))


def labelled_symmetries(levels: Sequence[int], d: int):
    """Yield (chi, phases, det_one, faithful) for every Z_6 phase character chi of the product with
    the channel (a: 1/6, label 1; b: 1/3, label 2; a.b != 0) and chi(top) = 0 (condition S of
    R132); phases include the free signs on trivial x^2 factors."""
    ks = lg_exponents(levels, d)
    nw = len(ks) - len(levels)
    allowed = [[c for c in range(6) if (k + 2) * c % 6 == 0] for k in levels]
    a_s = list(chiral_monomials(levels, Fraction(1, 6)))
    b_s = list(chiral_monomials(levels, Fraction(1, 3)))
    top = top_element(levels)
    for chi in product(*allowed):
        def lab(m, chi=chi):
            return sum(c * x for c, x in zip(chi, m, strict=True)) % 6
        if lab(top):
            continue
        if not any(lab(a) == 1 and lab(b) == 2
                   and all(x + y <= k for x, y, k in zip(a, b, levels, strict=True))
                   for a in a_s for b in b_s):
            continue
        for ws in product((Fraction(0), Fraction(1, 2)), repeat=nw):
            ph = [Fraction(c, 6) for c in chi] + list(ws)
            det_one = sum(ph) % 1 == 0
            faithful = not any(in_gso_group(ks, [(e * p) % 1 for p in ph]) for e in (2, 3))
            yield chi, ph, det_one, faithful


def carrier_census(central: int) -> dict[str, list[tuple[int, ...]]]:
    """Gepner carriers of the weak channel split by: S (chi(top) = 0), det (det g = 1: preserves
    the right-moving spectral-flow operator), faithful (and g of order 6 on the GSO theory)."""
    d = central // 3
    out: dict[str, list[tuple[int, ...]]] = {"channel": [], "S": [], "det": [], "faithful": []}
    for lv in gepner_products(central):
        if not channel(lv)[1]:
            continue
        out["channel"].append(lv)
        flags = {"S": False, "det": False, "faithful": False}
        for _, _, det_one, faithful in labelled_symmetries(lv, d):
            flags["S"] = True
            if det_one:
                flags["det"] = True
                if faithful:
                    flags["faithful"] = True
                    break
        for k, v in flags.items():
            if v:
                out[k].append(lv)
    return out


def twining_frames(levels: Sequence[int], d: int = 2) -> set[tuple[bool, bool, tuple]]:
    """{(det_one, faithful, frame shape on the RR ground states)} over the labelled symmetries."""
    ks = lg_exponents(levels, d)
    out = set()
    for _, ph, det_one, faithful in labelled_symmetries(levels, d):
        tr = [twining_index(ks, [(k * p) % 1 for p in ph]) for k in range(1, 7)]
        fr = frame_from_traces(tr)
        out.add((det_one, faithful, tuple(sorted(fr.items())) if fr is not None else None))
    return out


def spectral_flow_weight(central: Fraction) -> Fraction:
    """h of the spectral-flow operator U (charge c/3): h = c/6.  At c = 6 it is 1: a current."""
    return Fraction(central) / 6


# ------------------------------------------------------------------ R167: principles


def a2prime_dimension(levels: Sequence[int], d: int = 2) -> set[int]:
    """D = 2 + Tr_RR(g) (A2' of R143/R147 applied to the right K3) over the det-one faithful
    labelled symmetries."""
    ks = lg_exponents(levels, d)
    return {2 + twining_index(ks, ph)
            for _, ph, det_one, faithful in labelled_symmetries(levels, d) if det_one and faithful}


def one_prime_fidelity_survivors() -> dict[str, list[dict[int, int]]]:
    """Left P1 shapes allowing D = 6 whose order is divisible by 2 (resp. 3): F weakened to one
    prime of the label order 6."""
    sh = d6_left_shapes()
    return {"2": [s for s in sh if order(s) % 2 == 0], "3": [s for s in sh if order(s) % 3 == 0]}
