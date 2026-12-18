"""Front B-42: colour plus a second non-abelian line in N(D4^6), and the colour-triality lock.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-42.md (R2040-R2045). Issue #606.
Continues front_b39 (R1980-R1987: the line rule, the D4^6 model with SU(3) x SU(3)).

1. Census (R2040). The code group of N(D4^6) (permutations of the six D4's times diagram
   automorphisms preserving the hexacode glue) has 2160 = |3.S6| elements. Those with a 2-cycle
   whose monodromy is triality (the index-6 colour source of R1981) have shapes 1^2 2^2 (90, the
   R1983 model), 2 4 (180, never 6A: the 4-cycle of triality gives Phi12) and 1 2 3 (360). The
   1 2 3 elements are triality on the 2-cycle and the outer involution (so(7) = B3 fixed) on the
   3-cycle and on the fixed D4: frame exactly 6A with no Weyl factor, the only element combining
   colour with a second index-6 source (short roots of B3 in a 3-cycle, SU(2)'s). All 360 have 10
   rootless A2(2) planes, det I = 432 (9) and 108 (1): D_1 = 6 and 12, never 3.
2. The D_1 = 6 model (R2042). w = the 1 2 3 element, a det I = 432 plane (H1): SU(3) x SU(2) x
   SU(2) x U(1)^2, N = 1, no tachyons, one anomalous U(1) of universal Green-Schwarz form, net
   families 6 x [(3, 2, 1) + (3, 1, 2)], both doublets colour triplets of the same chirality.
3. Colour-triality lock (R2043). With colour on a line, every state of sector k has colour
   triality -k mod 3 (both helicities). The theta sector (fixed-point families) has one helicity
   only, so in one helicity basis the families are triplets and the antiquarks of the Standard
   Model (u^c, d^c, opposite triality) can only come from the theta^2 / theta^4 sectors.

Coordinates as in front_b39 (Niemeier root coordinates, row vectors, x -> x w).
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_b37 as f37
from strings4d import front_b39 as f39

HALF = Fr(1, 2)

# the canonical 1 2 3 element: component 0 fixed, 1 <-> 2, 3 -> 4 -> 5 -> 3
B3_SIGMA = (0, 2, 1, 4, 5, 3)
B3_DIAGRAMS = ((0, 1, 3, 2), (3, 1, 2, 0), (2, 1, 0, 3), (3, 1, 2, 0), (0, 1, 3, 2), (2, 1, 0, 3))


# ---------------------------------------------------------------- R2040: the census

def monodromy_orders(sig, diagrams) -> tuple[tuple[int, int], ...]:
    """Sorted (cycle length, order of the cycle's diagram monodromy) over the cycles of sig."""
    out = []
    for cyc in f37.cycles(list(sig)):
        mu = f39.monodromy(sig, diagrams, cyc)
        out.append((len(cyc), next(k for k in range(1, 7)
                                   if np.array_equal(np.linalg.matrix_power(mu, k), np.eye(4)))))
    return tuple(sorted(out))


def has_triality_two_cycle(sig, diagrams) -> bool:
    return (2, 3) in monodromy_orders(sig, diagrams)


def b3_element() -> sp.Matrix:
    """The canonical 1 2 3 element: the pure code automorphism (component i -> sigma(i) through the
    diagram automorphism B3_DIAGRAMS[i], no Weyl factor). Its frame is 6A (R2040)."""
    w = sp.zeros(24, 24)
    for i, j in enumerate(B3_SIGMA):
        w[4 * i:4 * i + 4, 4 * j:4 * j + 4] = sp.Matrix(f39.perm_matrix(B3_DIAGRAMS[i]).tolist())
    return w


def b3_planes() -> tuple[int, Counter, dict]:
    return f37.a2_2_planes("D4^6", b3_element())


def b3_model(det_i: int = 432, index: int = 0):
    from strings4d.niemeier_completion import GluedModelNiemeier
    w = b3_element()
    u, v = b3_planes()[2][det_i][index]
    return GluedModelNiemeier("D4^6", u, v, w)


def gauge_content(surv: Counter) -> Counter:
    """Counter(c^2 -> number of surviving gauge roots) from front_b39.survival."""
    out = Counter()
    for (ln, c2, ok), n in surv.items():
        if ok:
            out[c2] += n // ln
    return out


# ---------------------------------------------------------------- R2042: the D_1 = 6 model

def gs_coefficient(ferm: Counter, gram: sp.Matrix):
    """lambda with sum n q_i q_j q_k = lambda (L_i G_jk + L_j G_ik + L_k G_ij), L_i = sum n q_i
    (universal Green-Schwarz form, one anomalous U(1) along G^-1 L); None if no such lambda."""
    from strings4d import front_a3 as fa
    cub, lin = fa.anomaly_tensors(ferm)
    n = gram.rows
    lv = [sp.Rational(lin.get(i, 0)) for i in range(n)]
    lam = None
    for i, j, k in itertools.combinations_with_replacement(range(n), 3):
        c = sp.Rational(cub.get((i, j, k), 0))
        gs = lv[i] * gram[j, k] + lv[j] * gram[i, k] + lv[k] * gram[i, j]
        if gs == 0:
            if c != 0:
                return None
            continue
        if lam is None:
            lam = c / gs
        elif c != lam * gs:
            return None
    return lam


def _dot(gi, p, q):
    return (sp.Matrix([[sp.Rational(x) for x in p]]) * gi
            * sp.Matrix([sp.Rational(x) for x in q]))[0]


def colour_simple_roots(roots, gram: sp.Matrix):
    """Two simple roots (a1, a2) of an A2 among the roots (a1 + a2 a root)."""
    gi = gram.inv()
    rs = [tuple(r) for r in roots]
    for a1, a2 in itertools.permutations(rs, 2):
        s = tuple(x + y for x, y in zip(a1, a2, strict=True))
        if s in rs and _dot(gi, a1, a1) == _dot(gi, a2, a2) == _dot(gi, s, s):
            return a1, a2
    return None


def dynkin(q, roots, gram) -> tuple:
    gi = gram.inv()
    return tuple(2 * _dot(gi, q, r) / _dot(gi, r, r) for r in roots)


def triality(q, simple, gram) -> int:
    """Colour triality (l1 + 2 l2) mod 3 of a charge, l_i its Dynkin labels."""
    l1, l2 = dynkin(q, simple, gram)
    return int((l1 + 2 * l2) % 3)


def triality_by_sector(spec: dict, simple, gram) -> dict[int, Counter]:
    """{sector k: Counter((helicity, colour triality) -> number of massless Weyl fermions)}."""
    out: dict = defaultdict(Counter)
    for k, st in spec.items():
        for (ch, r, _), n in st.items():
            if r[0] in (HALF, -HALF):
                out[k][(r[0], triality(ch, simple, gram))] += n
    return dict(out)


def su2_factors(roots, gram) -> list[tuple]:
    """Positive roots of the A1 factors: roots orthogonal to all others but their negative."""
    gi = gram.inv()
    rs = [tuple(r) for r in roots]
    out = []
    for r in rs:
        if any(x for x in r if x) and next(x for x in r if x) > 0 and all(
                _dot(gi, r, s) == 0 for s in rs if s not in (r, tuple(-x for x in r))):
            out.append(r)
    return out


__all__ = ["B3_DIAGRAMS", "B3_SIGMA", "b3_element", "b3_model", "b3_planes",
           "colour_simple_roots", "dynkin", "gauge_content", "gs_coefficient",
           "has_triality_two_cycle", "monodromy_orders", "su2_factors", "triality",
           "triality_by_sector"]
