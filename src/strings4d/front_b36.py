"""Front B-36: Z6-II nets exactly D_1 for every lattice (the norm ladder), and the gauge bound.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-36.md (R1800-R1804). Issue #606.
Continues front_b35 (R1760-R1764: Z6-I with D_1 = 3 nets -6 for every lattice).

The converse of R1763 needs no lattice arithmetic. Two facts decide it:

1. Fixed planes (right-moving side only). In the Z6-II twist v = (1/6, 1/3, 1/2) every non-trivial
   proper power fixes a plane: g^2 fixes the 1/2-plane, g^3 the 1/3-plane. So on the massless
   right-moving states of every sector, g^2 and g^3 act with the same phases on both fermion
   helicities (the flip of the helicity and of the fixed-plane H-momentum is a bijection that keeps
   the phase). A g-orbit of momenta of length > 1 has stabiliser g^2, g^3 or 1, so it gives
   vector-like matter. Chirality only comes from g-fixed momenta. In Z6-I, v = (1/6, 1/6, 1/3),
   g^2 = (1/3, 1/3, 2/3) fixes nothing, and the length-2 orbits {-q + y, -q - y} of the theta^2
   sector are chiral: that is where the -9 of R1763 lives.
2. The norm ladder. The right twist fixes no vector, so the g-fixed momenta are purely left and lie
   in I (x) R: the charge of a g-fixed state IS its momentum. Masslessness then fixes its norm by
   the sector: p^2 = -2 E_k - 2 N with E_k the 6A left vacuum (-1, -1/6, -1/3, -1/2 for
   k = 0, 1, 2, 3) and N a multiple of 1/ord(w^k). For p != 0: p^2 = 2, 1/3, 2/3, 1. The family
   norm 1/3 appears only in the 1/6 sector pair.

Hence in Z6-II the net index of a family charge q is D_1 ([q in C] - [-q in C]), C the 1/6-sector
charges in I* + h: D_1 when h has order 3 or 6 modulo I*, 0 (non-chiral coset) otherwise. No
assumption on N, on w beyond its 6A shape, on the plane or on 2- and 3-adic classes.

Gauge bound (R1803): a massless vector of I-charge c maps a family charge q (q^2 = 1/3) to another
one only if q.c = -c^2/2, and Cauchy-Schwarz gives c^2 <= 4/3 with equality only for c = -2q,
which lands in I* - h: impossible in a chiral coset. Roots with Cartan in I (c^2 = 2) never act.
"""

from __future__ import annotations

import math
from collections import Counter
from fractions import Fraction as Fr

import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import z6ii_chirality as zc

HALF = Fr(1, 2)
SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}                 # cycle shape 1^2 2^2 3^2 6^2
TWISTS = {"Z6-II": tuple(Fr(x) for x in fa.Z6II_V), "Z6-I": tuple(Fr(x) for x in f25.Z6I_V)}


# ---------------------------------------------------------------- 1. the right-moving lemma

def right_states(v, k: int) -> list[tuple[Fr, ...]]:
    """Massless right-moving H-momenta r = q + k v of the theta^k sector for the twist v (helicity
    first), from z6ii_chirality.right_massless_states."""
    old = zc.TWIST_V
    zc.TWIST_V = tuple(sp.Rational(x.numerator, x.denominator) for x in v)
    try:
        st = zc.right_massless_states(k)
    finally:
        zc.TWIST_V = old
    return [tuple(Fr(int(x.p), int(x.q)) for x in s) for s in st]


def stabiliser_phases(v, k: int, d: int) -> Counter:
    """Counter over the R states (fermions) of the theta^k sector of (phase of g^d mod 1,
    helicity); g^d acts on a right-moving state r by exp(2 pi i d r.v) (times a helicity-blind
    factor)."""
    out = Counter()
    for r in right_states(v, k):
        if abs(r[0]) == HALF:
            out[((d * sum(a * b for a, b in zip(r, v, strict=True))) % 1, r[0])] += 1
    return out


def helicity_blind(v, k: int, d: int) -> bool:
    """g^d has the same phases on both helicities in the theta^k sector: orbits with stabiliser
    g^d give vector-like matter."""
    c = stabiliser_phases(v, k, d)
    return all(c[(p, h)] == c[(p, -h)] for p, h in c)


def orbit_stabilisers(k: int) -> tuple[int, ...]:
    """Possible stabilisers g^d (d | 6) of a non-fixed momentum orbit in the theta^k sector: the
    momenta are g^k-fixed, so d divides gcd(6, k) (k = 0: any proper divisor of 6, d < 6 means
    orbit length d, stabiliser g^d)."""
    g = math.gcd(6, k)
    return tuple(d for d in (2, 3, 6) if g % d == 0)


def chirality_only_from_fixed_momenta(v) -> bool:
    """Every orbit of length > 1, in every sector, is vector-like for the twist v."""
    return all(helicity_blind(v, k, d) for k in range(6) for d in orbit_stabilisers(k))


def chiral_stabilisers(v) -> list[tuple[int, int]]:
    """(sector k, d) pairs where an orbit of length d with stabiliser g^d may be chiral."""
    return [(k, d) for k in range(6) for d in orbit_stabilisers(k) if not helicity_blind(v, k, d)]


# ---------------------------------------------------------------- 2. the norm ladder

def ladder(k: int, cycles=None) -> set[Fr]:
    """Norms p^2 = -2 E_k - 2 N >= 0 of a g-fixed (charge = momentum) massless state of the
    theta^k sector: E_k the left vacuum of the 6A^k twist, N in (1/ord(w^k)) Z_{>=0}."""
    cycles = SIX_A if cycles is None else cycles
    e = Fr(str(zc.left_vacuum(cycles, k)))
    order = 6 // math.gcd(6, k) if k % 6 else 1
    out, n = set(), Fr(0)
    while -2 * e - 2 * n >= 0:
        out.add(-2 * e - 2 * n)
        n += Fr(1, order)
    return out


def family_sectors() -> list[int]:
    """Sectors whose ladder contains the family norm 1/3."""
    return [k for k in range(6) if Fr(1, 3) in ladder(k)]


def z6ii_net(order_h: int, d1: int) -> int:
    """Net index per family charge in Z6-II: D_1 when -q is not in I* + h (order 3 or 6)."""
    return d1 if order_h in (3, 6) else 0


def shift_order(m, a) -> int:
    """Order of h = a . b / 6 modulo I*."""
    _, g1 = zc.invariant_basis(m, 1)
    h = sp.Matrix([list(a)]) * g1 / 6
    return next(n for n in (1, 2, 3, 6) if all((n * x).is_integer for x in h))


# ---------------------------------------------------------------- engine read-out

def _gram_inv(orb) -> sp.Matrix:
    return sp.Matrix(orb.I.G.tolist()).inv()


def _norm(gi: sp.Matrix, c) -> Fr:
    v = sp.Matrix([list(c)])
    x = (v * gi * v.T)[0]
    return Fr(int(x.p), int(x.q))


def chiral_norms(orb, spec: dict) -> dict[tuple, Counter]:
    """{sector pair: Counter(norm of the charges q with non-zero net index in that pair)}.
    Charges are in the engine's coordinates q_i = p . b_i (b a basis of I with Gram G), so
    p^2 = q G^{-1} q^T."""
    gi = _gram_inv(orb)
    idx = f25.index_by_pair(spec)
    out = {p: Counter() for p in f25.PAIRS}
    for q, row in idx.items():
        for p in f25.PAIRS:
            if row[p]:
                out[p][_norm(gi, q)] += 1
    return out


def gauge_action(orb, spec: dict) -> dict:
    """Untwisted massless vectors with non-zero I-charge c: their norms, and how many (family q,
    root c) pairs map q to another family charge q + c."""
    gi = _gram_inv(orb)
    roots = [ch for (ch, _), n in fa.gauge_bosons({0: spec[0]})[0].items() if any(ch)]
    neutral = sum(n for (ch, pl2), n in fa.gauge_bosons({0: spec[0]})[0].items() if not any(ch))
    fam = {ch for (ch, r, _), n in spec[1].items() if r[0] == -HALF}
    moves = sum(1 for q in fam for c in roots
                if tuple(x + y for x, y in zip(q, c, strict=True)) in fam)
    return {"roots": len(roots), "neutral": neutral, "families": len(fam),
            "root_norms": Counter(_norm(gi, c) for c in roots), "moves": moves}


__all__ = ["TWISTS", "chiral_norms", "chiral_stabilisers", "chirality_only_from_fixed_momenta",
           "family_sectors", "gauge_action", "helicity_blind", "ladder", "orbit_stabilisers",
           "right_states", "shift_order", "stabiliser_phases", "z6ii_net"]
