"""core-56 (R910-R916): is the Spin(32)/Z2 Z6-II model P47 inside the 6A framework that gives D = 4?

Author: opus-5.5-high (2026-12-17), task #130. Note: notes/core-56.md. Only the primes 2 and 3.

Background. The D = 4 theorem (R134, notes/intrinsic-core-status.md) is a statement about an
order-6 twist g of the 24 transverse LEFT-moving bosons of a heterotic string in light cone (the 2
transverse spacetime bosons + the 22 internal ones, which in a heterotic compactification are the
6 left geometric bosons of T6 and the 16 bosons of the gauge lattice). Its conclusion is the
generalised frame shape 1^2 2^2 3^2 6^2 (6A) with m_1 = 2 = D - 2. The right-movers only enter
through the selection C (the 1/6 + 1/3 channel, i.e. the Z6-II angles (1/6, 1/3, -1/2)).
So the gauge lattice is NOT fixed by the argument (any even self-dual Gamma^{22,6} is allowed; it
is unique up to isometry, so "E8 x E8 versus Spin(32)/Z2" is only a choice of moduli point), but
the ACTION of the twist on the gauge bosons is constrained: together with the 2 external and the 6
left geometric bosons it must have shape 6A.

What this module computes.

1. Frame-shape arithmetic (`Shape`): products/quotients, eigenvalue counts (a1, a2, a3, a6) and the
   oscillator vacuum E_k(shape) = -(1/24) sum_d m_d gcd(d, k)^2 / d of the theta^k sector.
2. The canonical left frame of a symmetric Z6-II shift orbifold: external 1^2, left geometric
   Z6-II rotation (on 6 real bosons: 1^-2 2^1 6^1), gauge 1^16 (a shift acts trivially on the
   Cartan) -> 1^16 2^1 6^1 on 24, not 6A (R910).
3. The frame-independent invariant: the lowest left energy of every theta^k sector,
   E_L(theta^k) = -1 + delta_k + min over fixed-point classes of h(V_g), with h(x) = min over the
   gauge lattice of (1/2)(P + x)^2. Any frame (lattice isometry Phi + shift b) has
   E_L >= E_k(shape of Phi), with equality iff the twisted momentum coset contains 0. So a 6A
   realisation needs E_L(theta^k) >= (-1/6, -1/3, -1/2) and P1 needs E_L(theta) = -1/6 (R911).
4. Weyl re-framing of the gauge twist (R912): exp(2 pi i V.H) is conjugate in Spin(32)/Z2 to an
   element normalising another Cartan subalgebra, acting there by w in W(D16) (signed
   permutations, even number of sign changes). In the vector representation a positive d-cycle
   with fixed-torus phase theta has exponents theta + j/d (j = 0..d-1); a negative 1-cycle gives
   the real eigenvalues {+1, -1}, a negative 3-cycle {+1, -1, w, w^2, -w, -w^2}; an even number
   of negative cycles pairs them into planes with exponents 0 and 1/2. The class of a shift is its
   multiset of folded residues + two parities (core_fifty.canonical_shift); the central Z2 of the
   vector representation (V -> V + e_1) is a different lift of the same w and is also allowed.
   `reachable_shapes(V)` lists every gauge Cartan shape (order | 6) of a Weyl element whose lift
   is conjugate to exp(2 pi i V.H).
5. Total left shapes (R913): external 1^2 x left geometric frame x gauge frame. At generic T6
   moduli the geometric frame is the rotation itself (u(1)^6 currents, no re-framing). At an
   su(3)^3 enhanced point (A2 lattices at the self-dual point) each plane can be re-framed inside
   Aut(su(3)): plane 1 (60 degree rotation, outer) and plane 3 (-1, outer) by any element of
   Aut(A2) \\ W(A2) (Cartan shapes Phi6, -1, or a non-Weyl reflection 2^1); plane 2 (Coxeter,
   inner) by the identity (a shift) or the Coxeter element. This list is a SUPERSET of what is
   really conjugate (it is permissive), so "no 6A total shape" is a robust negative result.
"""

from __future__ import annotations

import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path

from strings4d import core_fifty as c50
from strings4d import core_fortyseven as c47

Fr = Fraction
HALF = Fr(1, 2)
ROOT = Path(__file__).resolve().parents[2]
SCAN = ROOT / "tests" / "data" / "core50_scan.json"
TWIST = (Fr(1, 6), Fr(1, 3), Fr(-1, 2))      # Z6-II, v = (1, 2, -3)/6
DIVS = (1, 2, 3, 6)


# ------------------------------------------------------------------ frame shapes

class Shape:
    """Generalised frame shape prod d^{m_d}, d | 6 (exponents may be negative)."""

    def __init__(self, m: dict | None = None):
        self.m = {d: int((m or {}).get(d, 0)) for d in DIVS}

    def __mul__(self, o: Shape) -> Shape:
        return Shape({d: self.m[d] + o.m[d] for d in DIVS})

    def __truediv__(self, o: Shape) -> Shape:
        return Shape({d: self.m[d] - o.m[d] for d in DIVS})

    def __eq__(self, o) -> bool:
        return isinstance(o, Shape) and self.m == o.m

    def __hash__(self):
        return hash(tuple(self.m[d] for d in DIVS))

    def dim(self) -> int:
        return sum(d * self.m[d] for d in DIVS)

    def eig(self) -> tuple[int, int, int, int]:
        """(a1, a2, a3, a6): number of eigenvalues 1, -1, pairs omega, pairs zeta6."""
        m1, m2, m3, m6 = (self.m[d] for d in DIVS)
        return (m1 + m2 + m3 + m6, m2 + m6, m3 + m6, m6)

    @staticmethod
    def from_eig(a1: int, a2: int, a3: int, a6: int) -> Shape:
        return Shape({6: a6, 3: a3 - a6, 2: a2 - a6, 1: a1 - a2 - a3 + a6})

    def valid(self) -> bool:
        """A genuine eigenvalue multiset (all a_i >= 0)."""
        return all(a >= 0 for a in self.eig())

    def vacuum(self, k: int = 1) -> Fr:
        """Oscillator vacuum of the g^k-twisted sector, -(1/24) sum m_d gcd(d,k)^2 / d."""
        return -Fr(1, 24) * sum(Fr(self.m[d] * math.gcd(d, k) ** 2, d) for d in DIVS)

    def __repr__(self) -> str:
        sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
        parts = [f"{d}{str(self.m[d]).translate(sup)}" for d in DIVS if self.m[d]]
        return "".join(parts) if parts else "1⁰"


SIXA = Shape({1: 2, 2: 2, 3: 2, 6: 2})
BALANCED = Shape({1: 7, 2: -5, 3: -5, 6: 7})
EXTERNAL = Shape({1: 2})
# Cartan shapes (2 real dimensions) of one A2 plane
PHI6 = Shape.from_eig(0, 0, 0, 1)        # rotation by 60 degrees: 1 2^-1 3^-1 6
PHI3 = Shape.from_eig(0, 0, 1, 0)        # Coxeter element (120 degrees): 1^-1 3
MINUS1 = Shape.from_eig(0, 2, 0, 0)      # -1: 1^-2 2^2
REFL = Shape.from_eig(1, 1, 0, 0)        # eigenvalues (1, -1): 2
IDENT = Shape.from_eig(2, 0, 0, 0)       # 1^2
GEOM_Z6II = PHI6 * PHI3 * MINUS1         # 1^-2 2 6 on the 6 left geometric bosons


def z6ii_left_canonical() -> Shape:
    """External x Z6-II geometric x gauge 1^16: the canonical left frame of a shift orbifold."""
    return EXTERNAL * GEOM_Z6II * Shape({1: 16})


def gauge_target(total: Shape = SIXA, geom: Shape = GEOM_Z6II) -> Shape:
    """Gauge (16-dimensional) shape needed so that external x geom x gauge = total."""
    return total / (EXTERNAL * geom)


# ------------------------------------------------------------------ twisted ground energies

def _min_dn(x) -> Fr:
    """min over P in D_n of (1/2)|P + x|^2 (P integer, sum P even), exact."""
    tot, par, extra = Fr(0), 0, []
    for t in x:
        a = math.floor(-t)
        p0, p1 = sorted((a, a + 1), key=lambda p: ((p + t) ** 2, p))
        tot += (p0 + t) ** 2
        par += p0
        extra.append((p1 + t) ** 2 - (p0 + t) ** 2)
    if par % 2:
        tot += min(extra)
    return tot / 2


def h_min(x, lattice: str = "spin32") -> Fr:
    """Lowest twisted gauge weight min_{P in Gamma16} (1/2)(P + x)^2 (D16+ or E8 + E8)."""
    x = tuple(Fr(t) for t in x)
    out, i = Fr(0), 0
    for b in c47.c46.LATTICES[lattice]:
        part = x[i:i + b]
        i += b
        out += min(_min_dn(part), _min_dn(tuple(t + HALF for t in part)))
    return out


def delta(k: int) -> Fr:
    """Geometric zero-point shift of theta^k: (1/2) sum eta (1 - eta), eta = frac(k v_i)."""
    out = Fr(0)
    for v in TWIST:
        e = (k * v) % 1
        out += e * (1 - e)
    return out / 2


def sector_weights(model: c47.Model, k: int) -> list[Fr]:
    """h(V_g) of every fixed-point class of the theta^k sector."""
    return [h_min(c["Vg"], model.lattice) for c in model.classes(k)]


def left_energy(model: c47.Model, k: int) -> Fr:
    """Lowest left energy L0 - 1 of the theta^k sector (no oscillator, zero torus momentum)."""
    return -1 + delta(k) + min(sector_weights(model, k))


def sixa_bounds() -> dict[int, Fr]:
    """E_k(6A) for k = 1, 2, 3: the lowest left energy any 6A frame allows."""
    return {k: SIXA.vacuum(k) for k in (1, 2, 3)}


# ------------------------------------------------------------------ Weyl re-framing (R912)

def _fold(a: int) -> int:
    a %= 12
    return min(a, 12 - a)


@cache
def cycle_types(max_dim: int = 16) -> list[dict]:
    """Signed-cycle types of W(D16) of order | 6 with their Cartan shape: counts of positive
    cycles n1, n2, n3, n6 and negative cycles k1, k3 (k1 + k3 even)."""
    out = []
    for n2, n3, n6, k1, k3 in itertools.product(range(9), range(6), range(3), range(17),
                                                range(6)):
        used = 2 * n2 + 3 * n3 + 6 * n6 + k1 + 3 * k3
        if used > max_dim or (k1 + k3) % 2:
            continue
        n1 = max_dim - used
        shape = Shape({1: n1 - k1, 2: n2 + k1, 3: n3 - k3, 6: n6 + k3})
        out.append({"n1": n1, "n2": n2, "n3": n3, "n6": n6, "k1": k1, "k3": k3,
                    "shape": shape})
    return out


def _blocks(d: int) -> list[tuple[int, ...]]:
    """Distinct exponent progressions theta + 12 j / d (units 1/12) of a positive d-cycle."""
    return [tuple((t + 12 * j // d) % 12 for j in range(d)) for t in range(12 // d)]


def _neg_entries(k1: int, k3: int) -> list[int]:
    """Exponents (units 1/12) of k1 negative 1-cycles and k3 negative 3-cycles."""
    n = k1 + k3
    return [0] * (n // 2) + [6] * (n // 2) + [4, 2] * k3


def _units(V) -> list[int] | None:
    a = [Fr(x) * 12 for x in V]
    if any(t.denominator != 1 for t in a):
        return None
    return [int(t) for t in a]


def type_reaches(V, t: dict) -> bool:
    """Is exp(2 pi i V.H) conjugate (Spin(32)/Z2) to a lift of a Weyl element of type t?"""
    key = c50.canonical_shift(V)
    a = _units(V)
    if a is None:
        return False
    targets = [Counter(_fold(x) for x in a), Counter(_fold(x + 6) for x in a)]
    fixed = _neg_entries(t["k1"], t["k3"])
    choices = [list(itertools.combinations_with_replacement(_blocks(d), t[f"n{d}"]))
               for d in (2, 3, 6)]
    seen = set()
    for combo in itertools.product(*choices):
        core = list(fixed) + [x for part in combo for blk in part for x in blk]
        fc = Counter(_fold(x) for x in core)
        sig = tuple(sorted(fc.items()))
        if sig in seen:
            continue
        seen.add(sig)
        for tg in targets:
            rest = tg - fc
            if sum(rest.values()) != t["n1"] or any(fc[r] > tg[r] for r in fc):
                continue
            rest_list = sorted(rest.elements())
            for flip, plus in itertools.product((0, 1), (0, 1)):
                rl = list(rest_list)
                if flip:
                    if not rl:
                        continue
                    rl[-1] = -rl[-1]
                b = core + rl
                if plus:
                    b[0] += 12
                W = tuple(Fr(x, 12) for x in b)
                if not c47.in_lattice(c47.scal(6, W)):
                    continue
                if c50.canonical_shift(W) == key:
                    return True
    return False


def reachable_shapes(V) -> set[Shape]:
    """Every gauge Cartan shape (order | 6) realisable for the class of V."""
    return {t["shape"] for t in cycle_types() if type_reaches(V, t)}


def shape_reaches(V, shape: Shape) -> bool:
    return any(type_reaches(V, t) for t in cycle_types() if t["shape"] == shape)


# ------------------------------------------------------------------ total left shapes (R913)

PLANE_OPTIONS = {
    "generic": ([PHI6], [PHI3], [MINUS1]),
    "su3^3": ([PHI6, MINUS1, REFL], [PHI3, IDENT], [MINUS1, REFL]),
}


def geometric_frames(point: str = "su3^3") -> set[Shape]:
    p1, p2, p3 = PLANE_OPTIONS[point]
    return {a * b * c for a in p1 for b in p2 for c in p3}


def total_left_shapes(V, point: str = "su3^3", gauge: set[Shape] | None = None) -> set[Shape]:
    """External x geometric frame x reachable gauge frame, over the allowed geometric frames."""
    g = reachable_shapes(V) if gauge is None else gauge
    return {EXTERNAL * geo * gs for geo in geometric_frames(point) for gs in g}


def sixa_gauge_targets(point: str = "su3^3", total: Shape = SIXA) -> set[Shape]:
    """Gauge shapes that would complete 6A (or another total) for some geometric frame."""
    return {gauge_target(total, geo) for geo in geometric_frames(point)
            if gauge_target(total, geo).valid()}


# ------------------------------------------------------------------ models

def scan_models() -> list[dict]:
    """The 53 three-family hits of core-50 with their name (P47 / P50a / P50b)."""
    d = json.loads(SCAN.read_text())
    counts = d["fingerprints"]
    names = {}
    for fp, n in counts.items():
        names[fp] = "P47" if n == 46 else ("P50a" if n == 6 else "P50b")
    out = []
    for hit in d["hits"]:
        m = c47.Model(*(tuple(Fr(t) for t in hit[k]) for k in ("V", "W", "W5", "W6")))
        out.append({"name": names[hit["fingerprint_sha256"]], "model": m})
    return out


def p47() -> c47.Model:
    return c47.Model(c47.V47, c47.ZERO16, c47.W5_47, c47.W6_47)


def model_report(model: c47.Model) -> dict:
    """Invariant energies, local gauge shifts and their reachable 6A completions."""
    rep = {"E_L": {k: left_energy(model, k) for k in (1, 2, 3)},
           "h": {k: sorted(set(sector_weights(model, k))) for k in (1, 2, 3)}}
    locals_ = sorted({c["Vh"] for c in model.classes(1)})
    targets = sixa_gauge_targets("su3^3")
    rep["n_local_shifts"] = len(locals_)
    rep["local_6a_generic"] = [shape_reaches(v, gauge_target()) for v in locals_]
    rep["local_6a_su3"] = [any(shape_reaches(v, s) for s in targets) for v in locals_]
    return rep


def shift_class_census() -> dict:
    """R914: over the 75 Spin(32)/Z2 Z6-II shift classes, which pass the invariant energy
    test, which are 6A frames at generic T6 moduli, which at an su(3)^3 point."""
    classes = c50.shift_classes()
    g6a = gauge_target()
    su3 = sixa_gauge_targets("su3^3")
    bounds = sixa_bounds()
    rows = []
    for c in classes:
        V = c["V"]
        hs = {k: h_min(tuple(k * x for x in V)) for k in (1, 2, 3)}
        E = {k: -1 + delta(k) + hs[k] for k in (1, 2, 3)}
        rows.append({"canon": c["canon"], "V": V, "E": E,
                     "energy_ok": all(E[k] >= bounds[k] for k in (1, 2, 3)),
                     "p1": E[1] == bounds[1],
                     "sixa_generic": shape_reaches(V, g6a),
                     "sixa_su3": any(shape_reaches(V, s) for s in su3)})
    return {"n": len(rows), "rows": rows}
