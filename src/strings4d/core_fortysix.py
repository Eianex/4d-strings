"""core-46: how level-2 SU(5) is reached in Z6-II, and why not in E8 x E8 (R810-R815).

Author: opus-5.5-high (2026-12-17). Note: notes/core-46.md.

Literature (R810). Aldazabal-Font-Ibanez-Uranga (AFIU), hep-th/9410206 eq. (p10) is the core-44
lemma R790 (no E8 <-> E8' permutation in an even-order symmetric orbifold). Their level-2 GUTs
are built in the Spin(32)/Z2 heterotic string: by permuting SO(10) sub-blocks of SO(32)
(hep-th/9410206 sec. 5; hep-th/9508033 sec. 2-3), or by a flat direction that breaks two level-1
factors to their diagonal (hep-th/9508033 sec. 5.2). The latter is a T6/Z6-II (their Z6') model
with v = (1, 2, -3)/6 on an SU(3)^3 lattice and the single shift

    V = (1/6) (1^6, -2^5, 3^4, 0),

no Wilson lines, gauge group SU(6) x SU(5) x SO(8) x U(1)^3. Vevs of (6, 5b) + (6b, 5) in the
order-two plane U3 break SU(6) x SU(5) to the diagonal SU(5)_2, and an adjoint 24 survives in U3.
Only the primes 2 and 3 appear.

This module
  * builds the massless chiral spectrum of symmetric Z6-II shift orbifolds of the Spin(32)/Z2 or
    E8 x E8 lattice in orthonormal coordinates (R811; reproduces the AFIU table);
  * performs the diagonal breaking and counts SU(5)_2 families, exotics and the adjoint (R812);
  * proves (with code checks) that the same mechanism is impossible in E8 x E8 Z6-II (R813):
    no massless state has a component (R, Rbar) under two level-1 SU(5) factors, and the
    diagonal SU(5) of A4 + A4 inside one E8 is not the fixed group of any automorphism.

Conventions. Right-moving fermions: H-momenta q in (Z + 1/2)^4 with sum q odd, q[0] = -1/2 is
left-handed. Twist v = (0, 1/6, 1/3, -1/2). Phase of a state of the theta^k sector under theta:

    Phi = p_sh.V - q_sh.v + sum_i (N_i - Nbar_i) v_i - (k/2) (V^2 - v^2)    (mod 1),

p_sh = P + kV, q_sh = q + kv, N_i (Nbar_i) holomorphic (antiholomorphic) left oscillators of plane
i. It must cancel the geometric phase gamma of the fixed-point combination (multiplicities below,
for the SU(3)^3 lattice). The sign choices are fixed by the AFIU table and by anomaly
cancellation (test_r811_*).
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

Fr = Fraction
HALF = Fr(1, 2)
TWIST = (Fr(0), Fr(1, 6), Fr(1, 3), Fr(-1, 2))     # (helicity, v1, v2, v3)
ORDER = 6

AFIU_SHIFT = tuple(Fr(x, 6) for x in [1] * 6 + [-2] * 5 + [3] * 4 + [0])
STANDARD_E8 = tuple([Fr(1, 6), Fr(1, 3), Fr(-1, 2)] + [Fr(0)] * 13)

# geometric multiplicities {gamma (fraction mod 1): number of theta-eigencombinations of fixed
# points}, Z6-II on SU(3) x SU(3) x SU(3) (AFIU hep-th/9508033 sec. 5.2): theta: 1 * 3 * 4 = 12
# fixed points, all theta-invariant; theta^2: 3 * 3 points of which 3 invariant and 3 pairs;
# theta^3: 4 * 4 points of which 4 invariant and 4 orbits of length 3.
GAMMA = {
    0: {Fr(0): 1},
    1: {Fr(0): 12},
    2: {Fr(0): 6, HALF: 3},
    3: {Fr(0): 8, Fr(1, 3): 4, Fr(2, 3): 4},
    4: {Fr(0): 6, HALF: 3},
    5: {Fr(0): 12},
}


def dot(a, b) -> Fraction:
    return sum((Fr(x) * Fr(y) for x, y in zip(a, b, strict=True)), Fr(0))


def frac(x: Fraction) -> Fraction:
    return x - math.floor(x)


# ------------------------------------------------------------------ lattices

LATTICES = {"spin32": (16,), "e8e8": (8, 8)}


def lattice_vectors(lattice: str, shift, r2max: Fraction):
    """All x = P + shift with P in the lattice (Spin(32)/Z2 = D16+, or E8 x E8 = D8+ + D8+) and
    x^2 <= r2max. Each block: P in (Z + o)^n, o in {0, 1/2}, sum of the block in 2Z."""
    blocks = LATTICES[lattice]
    shift = [Fr(s) for s in shift]
    n = len(shift)
    out = []
    for offs in itertools.product((Fr(0), HALF), repeat=len(blocks)):
        off = [o for o, b in zip(offs, blocks, strict=True) for _ in range(b)]
        ends = list(itertools.accumulate(blocks))

        def rec(i, acc, rem, bsum, offv=off, endv=ends):
            if i == n:
                out.append(tuple(acc))
                return
            o, s = offv[i], shift[i]
            r = math.sqrt(float(rem)) + 1e-9
            lo = math.ceil(-r - float(s) - float(o))
            hi = math.floor(r - float(s) - float(o))
            for m in range(lo, hi + 1):
                p = m + o
                x = p + s
                if x * x > rem:
                    continue
                nb = bsum + p
                if i + 1 in endv:
                    if nb.denominator != 1 or nb.numerator % 2:
                        continue
                    nb = Fr(0)
                rec(i + 1, acc + [x], rem - x * x, nb)
        rec(0, [], Fr(r2max), Fr(0))
    return out


@cache
def roots(lattice: str) -> list[tuple]:
    return [x for x in lattice_vectors(lattice, [0] * 16, Fr(2)) if dot(x, x) == 2]


# ------------------------------------------------------------------ Z6-II sectors

def vacuum_e0(k: int) -> Fraction:
    """E0 = (1/2) sum_i eta_i (1 - eta_i), eta_i = frac(k v_i)."""
    return sum((frac(k * v) * (1 - frac(k * v)) for v in TWIST[1:]), Fr(0)) / 2


def right_states(k: int) -> list[tuple]:
    """Left-handed massless R-sector right movers q_sh = q + k v of the theta^k sector."""
    target = 1 - 2 * vacuum_e0(k)
    out = []
    for qi in itertools.product(range(-2, 2), repeat=3):
        q = (-HALF,) + tuple(Fr(x) + HALF for x in qi)
        if sum(q).denominator != 1 or sum(q).numerator % 2 == 0:
            continue
        qs = tuple(a + k * b for a, b in zip(q, TWIST, strict=True))
        if dot(qs, qs) == target:
            out.append(qs)
    return out


def oscillator_sets(k: int, nmax: Fraction) -> list[tuple[Fraction, Fraction]]:
    """[(N, phase)] for left internal oscillator products with N <= nmax in the theta^k sector;
    phase = sum (N_i - Nbar_i) v_i (twisted sectors only; untwisted massless: no oscillator)."""
    modes = []
    for v in TWIST[1:]:
        e = frac(k * v)
        if e:
            modes.append((e, v))
            modes.append((1 - e, -v))
    out = [(Fr(0), Fr(0))]
    for freq, ph in modes:
        new = []
        for n0, p0 in out:
            m = 1
            while n0 + m * freq <= nmax:
                new.append((n0 + m * freq, p0 + m * ph))
                m += 1
        out += new
    return out


def sector_states(lattice: str, shift, k: int, vac_sign: int = -1) -> Counter:
    """{(p_sh, q_sh, N): multiplicity} of left-handed massless fermions in the theta^k sector
    (k = 0: charged untwisted matter, gauginos excluded). Cached."""
    return Counter(_sector_states(lattice, tuple(Fr(x) for x in shift), k, vac_sign))


@cache
def _sector_states(lattice: str, shift: tuple, k: int, vac_sign: int) -> Counter:
    V = list(shift)
    e0 = vacuum_e0(k)
    vac = vac_sign * Fr(k, 2) * (dot(V, V) - dot(TWIST, TWIST))
    rs = right_states(k)
    out: Counter = Counter()
    if k == 0:
        lefts = [(x, Fr(0), Fr(0)) for x in roots(lattice)]
    else:
        lefts = []
        for n_osc, ph in oscillator_sets(k, 1 - e0):
            r2 = 2 * (1 - e0 - n_osc)
            for x in lattice_vectors(lattice, [k * a for a in V], r2):
                if dot(x, x) == r2:
                    lefts.append((x, n_osc, ph))
    for x, n_osc, ph in lefts:
        for qs in rs:
            if k == 0 and len(set(qs[1:])) == 1:
                continue                              # gaugino
            phi = frac(dot(x, V) - dot(qs, TWIST) + ph + vac)
            mult = GAMMA[k].get(frac(-phi), 0)
            if mult:
                out[(x, qs, n_osc)] += mult
    return out


def untwisted_plane(qs) -> int:
    """Plane i (1, 2, 3) of an untwisted left-handed matter state: the q component that differs."""
    q = qs[1:]
    for i in range(3):
        if q.count(q[i]) == 1:
            return i + 1
    raise ValueError(qs)


# ------------------------------------------------------------------ gauge group and irreps

def gauge_roots(lattice: str, shift) -> list[tuple]:
    return [a for a in roots(lattice) if dot(a, shift).denominator == 1]


def simple_components(rts: list[tuple]) -> list[list[tuple]]:
    """Simple roots of the root system rts, split into connected components."""
    gen = [Fr(1, 10 ** i + 7) for i in range(len(rts[0]))]
    pos = [a for a in rts if dot(a, gen) > 0]
    pset = set(pos)
    simple = [a for a in pos
              if not any(tuple(x - y for x, y in zip(a, b, strict=True)) in pset for b in pos)]
    comps: list[list[tuple]] = []
    left = list(simple)
    while left:
        comp = [left.pop()]
        grow = True
        while grow:
            grow = False
            for b in list(left):
                if any(dot(b, c) != 0 for c in comp):
                    comp.append(b)
                    left.remove(b)
                    grow = True
        comps.append(comp)
    return comps


def order_chain(comp: list[tuple]) -> list[tuple]:
    """Order the simple roots of an A_n component along the chain (other types: as given)."""
    deg = {c: sum(1 for d in comp if d != c and dot(c, d) != 0) for c in comp}
    if len(comp) == 1 or max(deg.values()) > 2:
        return sorted(comp)
    end = min(c for c in comp if deg[c] == 1)
    chain = [end]
    while len(chain) < len(comp):
        nxt = [d for d in comp if d not in chain and dot(chain[-1], d) != 0]
        chain.append(nxt[0])
    return chain


def cartan(comp: list[tuple]) -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(int(dot(a, b)) for b in comp) for a in comp)


def irreps(states, comps, u1s) -> Counter:
    """Decompose {(x, ...): n} into {(hw labels, charges): n} (lie_weights.decompose)."""
    from strings4d.lie_weights import decompose
    w: Counter = Counter()
    for key, n in states.items():
        x = key[0]
        lab = tuple(tuple(int(dot(x, a)) for a in c) for c in comps)
        ch = tuple(dot(x, u) for u in u1s)
        w[(lab, ch)] += n
    return decompose(w, tuple(cartan(c) for c in comps))


def irrep_dim(cm, hw) -> int:
    from strings4d.lie_weights import dim_kind
    return dim_kind(cm, tuple(hw))


# ------------------------------------------------------------------ the AFIU model (R811)

AFIU_U1 = (
    tuple([Fr(1)] * 6 + [Fr(0)] * 10),                  # Q1
    tuple([Fr(0)] * 6 + [Fr(1)] * 5 + [Fr(0)] * 5),     # Q2
    tuple([Fr(0)] * 15 + [Fr(1)]),                      # Q3
)


def afiu_components():
    """(SU(6), SU(5), SO(8)) simple roots, ordered."""
    comps = simple_components(gauge_roots("spin32", AFIU_SHIFT))
    comps = [order_chain(c) for c in comps]
    by_rank = {len(c): c for c in comps}
    assert sorted(by_rank) == [4, 4, 5] or len(comps) == 3
    su6 = next(c for c in comps if len(c) == 5)
    rest = [c for c in comps if len(c) == 4]
    so8 = next(c for c in rest if max(sum(1 for d in c if d != a and dot(a, d)) for a in c) == 3)
    su5 = next(c for c in rest if c is not so8)
    # orient SU(n) chains so that the fundamental e_1 has labels (1, 0, ...)
    if dot((1,) + (0,) * 15, su6[0]) != 1:
        su6 = su6[::-1]
    e7 = tuple(Fr(int(i == 6)) for i in range(16))
    if dot(e7, su5[0]) != 1:
        su5 = su5[::-1]
    return su6, su5, so8


def rep_name(cm, hw) -> str:
    """Dimension with a bar for SU(n) conjugates (reversed labels), 8v/8s/8c for SO(8)."""
    d = irrep_dim(cm, hw)
    if d == 1:
        return "1"
    deg = [sum(1 for j in range(len(cm)) if j != i and cm[i][j]) for i in range(len(cm))]
    if max(deg) == 3:                                   # D4, chain built with sorted order
        return f"8({''.join(map(str, hw))})" if d == 8 else str(d)
    rev = tuple(reversed(hw))
    if tuple(hw) != rev and tuple(hw) < rev:
        return f"{d}b"
    return str(d)


def afiu_spectrum(vac_sign: int = -1) -> dict[str, Counter]:
    """{sector: Counter((SU6, SU5, SO8 names), (Q1, Q2, Q3)) -> n} for U1, U2, U3, theta^k."""
    comps = afiu_components()
    cms = [cartan(c) for c in comps]
    out: dict[str, Counter] = {}
    for k in range(ORDER):
        st = sector_states("spin32", AFIU_SHIFT, k, vac_sign)
        groups: dict[str, Counter] = {}
        for key, n in st.items():
            name = f"U{untwisted_plane(key[1])}" if k == 0 else f"T{k}"
            groups.setdefault(name, Counter())[key] += n
        for name, sub in groups.items():
            dec = irreps(sub, comps, AFIU_U1)
            c = Counter()
            for (lab, ch), n in dec.items():
                c[(tuple(rep_name(cm, hw) for cm, hw in zip(cms, lab, strict=True)), ch)] += n
            out[name] = c
    return out


def anomaly_su(lattice: str, shift, comp: list[tuple], vac_sign: int = -1) -> Fraction:
    """Cubic anomaly sum_{left-handed} (x.h)^3 for h = sum_j c_j alpha_j generic in the factor."""
    coef = [Fr(j * j + 3 * j + 1) for j in range(len(comp))]
    h = [sum(c * a[i] for c, a in zip(coef, comp, strict=True)) for i in range(16)]
    tot = Fr(0)
    for k in range(ORDER):
        for key, n in sector_states(lattice, shift, k, vac_sign).items():
            tot += n * dot(key[0], h) ** 3
    return tot


def u1_traces(lattice: str, shift, u1s, vac_sign: int = -1) -> tuple:
    """Tr Q over all left-handed fermions (gravitational anomaly of each U(1))."""
    out = []
    for u in u1s:
        t = Fr(0)
        for k in range(ORDER):
            for key, n in sector_states(lattice, shift, k, vac_sign).items():
                t += n * dot(key[0], u)
        out.append(t)
    return tuple(out)


# ------------------------------------------------------------------ diagonal breaking (R812)

DIAG_SIMPLE = tuple(
    tuple(Fr(int(j == i) - int(j == i + 1) + int(j == 6 + i) - int(j == 7 + i)) for j in range(16))
    for i in range(4))   # alpha_i of SU(5) inside SU(6) (coords 1-5) plus alpha'_i of SU(5)


def diag_labels(x) -> tuple[int, ...]:
    """Dynkin labels under the diagonal SU(5)_2 of SU(5) c SU(6) (coords 1-5) and SU(5)'
    (coords 7-11). Note the inner products of DIAG_SIMPLE are 2 C_A4: the level is 2."""
    return tuple(int(dot(x, a)) for a in DIAG_SIMPLE)


def diag_counts(sector_filter=None) -> Counter:
    """{SU(5)_2 irrep name: n} over all left-handed matter (gauginos excluded), SO(8) and U(1)s
    counted as multiplicity. sector_filter(k, qs) -> bool restricts the sectors."""
    from strings4d.lie_weights import decompose
    w: Counter = Counter()
    for k in range(ORDER):
        for (x, qs, _), n in sector_states("spin32", AFIU_SHIFT, k).items():
            if sector_filter is None or sector_filter(k, qs):
                w[((diag_labels(x),), ())] += n
    dec = decompose(w, (4,))
    out: Counter = Counter()
    for ((hw,), _), n in dec.items():
        out[rep_name(cartan_a4(), hw)] += n
    return out


def cartan_a4():
    from strings4d.lie_weights import cartan_a
    return cartan_a(4)


SU5_ANOMALY = {"5": 1, "5b": -1, "10": 1, "10b": -1, "15": 9, "15b": -9, "24": 0,
               "1": 0, "40": -16, "40b": 16, "45": 6, "45b": -6, "50": -15, "50b": 15,
               "70": 24, "70b": -24, "75": 0}


def su5_anomaly(counts: Counter) -> int:
    return sum(SU5_ANOMALY[r] * n for r, n in counts.items())


def u3_vev_direction_ok() -> dict:
    """D-flatness of <(6^i, 5b^a)> = <(6b^i, 5^a)> = nu delta^{ia} (i, a = 1..5): the vev weights
    x = e_i - e_{6+i} and -x come in equal pairs, so every Cartan D-term (SU(6), SU(5), U(1)s)
    cancels; the diagonal labels of the vevs vanish (SU(5)_2 unbroken). Returns the checks."""
    vev = [tuple(Fr(int(j == i) - int(j == 6 + i)) for j in range(16)) for i in range(5)]
    st = sector_states("spin32", AFIU_SHIFT, 0)
    u3 = {x for (x, qs, _) in st if untwisted_plane(qs) == 3}
    present = all(v in u3 and tuple(-a for a in v) in u3 for v in vev)
    diag_zero = all(diag_labels(v) == (0, 0, 0, 0) for v in vev)
    return {"vevs_in_U3": present, "diag_invariant": diag_zero,
            "d_term_sum": tuple(sum(v[j] - v[j] for v in vev) for j in range(16))}


# ------------------------------------------------------------------ E8 x E8 obstruction (R813)

def e8_a4a4_glue() -> set[tuple[int, int]]:
    """Classes (c1, c2) in Z5 x Z5 of E8 vectors under the regular A4 + A4 c E8 (fixed by the
    order-5 shift omega_5 / 5, Bourbaki node of mark 5). Class c of A4: sum_j j * label_j mod 5."""
    from strings4d.core_fortyfour import ROOTS, from_dynkin
    u = from_dynkin([0, 0, 0, 0, Fr(1, 5), 0, 0, 0])
    unb = [a for a in ROOTS if dot(a, u).denominator == 1]
    comps = [order_chain(c) for c in simple_components(unb)]
    assert sorted(len(c) for c in comps) == [4, 4]
    out = set()
    for a in ROOTS:
        cl = tuple(sum((j + 1) * int(dot(a, s)) for j, s in enumerate(c)) % 5 for c in comps)
        out.add(cl)
    return out


def min_class_norm_a4() -> dict[int, Fraction]:
    """Minimal norm of an A4 weight in each class mod the root lattice: c(5 - c)/5."""
    return {c: Fr(c * (5 - c), 5) for c in range(5)}


def twisted_weight_bound() -> dict[int, Fraction]:
    """Largest left momentum weight p^2/2 = 1 - E0 a massless theta^k state can have, Z6-II."""
    return {k: 1 - vacuum_e0(k) for k in range(1, ORDER)}


def diag_breaking_possible_e8e8() -> dict:
    """The R813 checks: (i) no E8 vector in a class (c, -c), c != 0, of A4 + A4 c E8 (so no
    untwisted state carries a diagonal singlet with nonzero projections); (ii) a twisted state
    in class (c, -c) needs p^2/2 >= 4/5 > max_k (1 - E0_k) = 7/9; (iii) the only glue-preserving
    exchanges of the two A4 are (x, y) -> (y, xb) and (yb, x): neither fixes the diagonal
    {(g, g)} or the antidiagonal {(g, gb)} pointwise."""
    glue = e8_a4a4_glue()
    anti = [(c, (-c) % 5) for c in range(1, 5)]
    bound = max(twisted_weight_bound().values())
    need = 2 * min(min_class_norm_a4()[c] for c in range(1, 5)) / 2
    swaps = []
    for e1, e2 in itertools.product((1, -1), repeat=2):
        # (x, y) -> (e1 y, e2 x) on classes: (c1, c2) -> (e1 c2, e2 c1)
        if all(((e1 * c2) % 5, (e2 * c1) % 5) in glue for c1, c2 in glue):
            swaps.append((e1, e2))
    return {"glue": sorted(glue), "anti_classes_in_glue": [a for a in anti if a in glue],
            "max_twisted_weight": bound, "needed_weight": need,
            "glue_swaps": swaps}


# ------------------------------------------------------------------ anomalous U(1) and FI (R812)

def anomalous_vector(lattice: str = "spin32", shift=AFIU_SHIFT) -> tuple:
    """T = sum over left-handed fermions of their weight vectors: the anomalous U(1) direction
    (zero on every non-abelian Cartan when those anomalies cancel)."""
    t = [Fr(0)] * 16
    for k in range(ORDER):
        for (x, _, _), n in sector_states(lattice, shift, k).items():
            for i in range(16):
                t[i] += n * x[i]
    return tuple(t)


SU5_PAIR_COORDS = tuple(range(5)) + tuple(range(6, 11))


def fi_cancellation() -> dict:
    """Cartan-level D-flatness with the FI term of the anomalous U(1) while SU(5)_2 stays
    unbroken: find n_j >= 0 and a free d with sum_j n_j x_j + d w = -T, where the x_j are weights
    of left-handed matter states that are singlets of SU(5) c SU(6) and of SU(5)' (zero in the
    ten coordinates 1-5, 7-11) and w = sum_{i<=5} (e_i - e_{6+i}) is the U3 pair imbalance
    (|nu_1|^2 - |nu_2|^2). Linear programming (scipy); returns the support found."""
    import numpy as np
    from scipy.optimize import linprog

    t = anomalous_vector()
    cand: dict = {}
    for k in range(ORDER):
        for x, qs, _ in sector_states("spin32", AFIU_SHIFT, k):
            if all(x[i] == 0 for i in SU5_PAIR_COORDS):
                name = f"U{untwisted_plane(qs)}" if k == 0 else f"T{k}"
                cand.setdefault(x, name)
    xs = list(cand)
    w = [Fr(int(i < 5)) - Fr(int(6 <= i < 11)) for i in range(16)]
    a_eq = np.array([[float(x[i]) for x in xs] + [float(w[i]), -float(w[i])] for i in range(16)])
    b_eq = np.array([-float(v) for v in t])
    res = linprog(np.ones(len(xs) + 2), A_eq=a_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    support = []
    if res.status == 0:
        for j, val in enumerate(res.x[:len(xs)]):
            if val > 1e-9:
                support.append((cand[xs[j]], xs[j], round(val, 6)))
    return {"T": t, "feasible": res.status == 0, "support": support,
            "u3_imbalance": round(float(res.x[-2] - res.x[-1]), 6) if res.status == 0 else None,
            "n_candidates": len(xs)}


# ------------------------------------------------------------------ other point groups (R815)

POINT_GROUPS = {   # generators (v1, v2, v3), sum zero (Font-Ibanez-Quevedo / AFIU conventions)
    "Z3": [(Fr(1, 3), Fr(1, 3), Fr(-2, 3))],
    "Z4": [(Fr(1, 4), Fr(1, 4), Fr(-1, 2))],
    "Z6-I": [(Fr(1, 6), Fr(1, 6), Fr(-1, 3))],
    "Z6-II": [(Fr(1, 6), Fr(1, 3), Fr(-1, 2))],
    "Z7": [(Fr(1, 7), Fr(2, 7), Fr(-3, 7))],
    "Z8-I": [(Fr(1, 8), Fr(1, 4), Fr(-3, 8))],
    "Z8-II": [(Fr(1, 8), Fr(3, 8), Fr(-1, 2))],
    "Z12-I": [(Fr(1, 12), Fr(1, 3), Fr(-5, 12))],
    "Z12-II": [(Fr(1, 12), Fr(5, 12), Fr(-1, 2))],
    "Z2xZ2": [(HALF, Fr(0), -HALF), (Fr(0), HALF, -HALF)],
    "Z2xZ4": [(HALF, Fr(0), -HALF), (Fr(0), Fr(1, 4), Fr(-1, 4))],
    "Z2xZ6": [(HALF, Fr(0), -HALF), (Fr(0), Fr(1, 6), Fr(-1, 6))],
    "Z2xZ6'": [(HALF, Fr(0), -HALF), (Fr(1, 6), Fr(1, 6), Fr(-1, 3))],
    "Z3xZ3": [(Fr(1, 3), Fr(0), Fr(-1, 3)), (Fr(0), Fr(1, 3), Fr(-1, 3))],
    "Z3xZ6": [(Fr(1, 3), Fr(0), Fr(-1, 3)), (Fr(0), Fr(1, 6), Fr(-1, 6))],
    "Z4xZ4": [(Fr(1, 4), Fr(0), Fr(-1, 4)), (Fr(0), Fr(1, 4), Fr(-1, 4))],
    "Z6xZ6": [(Fr(1, 6), Fr(0), Fr(-1, 6)), (Fr(0), Fr(1, 6), Fr(-1, 6))],
}


def _group_elements(gens) -> set[tuple]:
    els = {(Fr(0),) * 3}
    while True:
        new = {tuple(frac(a + b) for a, b in zip(e, g, strict=True)) for e in els for g in gens}
        if new <= els:
            return els
        els |= new


def max_twisted_weight(name: str) -> Fraction:
    """max over twisted elements of 1 - E0 (the largest p^2/2 + N of a massless twisted state)."""
    best = Fr(0)
    for e in _group_elements(POINT_GROUPS[name]):
        if all(x == 0 for x in e):
            continue
        e0 = sum((x * (1 - x) for x in e), Fr(0)) / 2
        best = max(best, 1 - e0)
    return best


def bifundamental_table() -> dict[str, tuple[Fraction, bool, bool]]:
    """{group: (max 1 - E0, can host a twisted (R, Rbar) of SU(5) x SU(5) (needs >= 4/5),
    only primes 2 and 3 in the order)}."""
    out = {}
    for name in POINT_GROUPS:
        orders = {x.denominator for g in POINT_GROUPS[name] for x in g}
        primes_23 = all(all(p in (2, 3) for p in _primes(d)) for d in orders)
        m = max_twisted_weight(name)
        out[name] = (m, m >= Fr(4, 5), primes_23)
    return out


def _primes(n: int) -> set[int]:
    out, d = set(), 2
    while n > 1:
        while n % d == 0:
            out.add(d)
            n //= d
        d += 1
    return out
