"""Front B-25: the net family count of every sector, from the exact modular engine.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-25.md (R1450-). Issue #606.
Checks front-b-22 (R1443: in the D_1 = 3 Z6-I models the theta^2 sector over-cancels, net
3 - 9 = -6) without its projection hypothesis, and tests the two criteria of R1445 apart.

Method. A glued model (front_b19.GeneralGluedModel, niemeier_completion.GluedModelNiemeier) and a
shift coset a (z6ii_chirality.shift_cosets) give the input of the exact SL(2, Z) engine
front_a3.Orbifold: Grams of Gamma, the integer action of g = (w, theta_R), the g-fixed shift h and
the eigen-angles. The engine builds every Z(a, b) from the untwisted traces by T and S, projects
each sector with (1/6) sum_b Z(a, b) and asserts that every massless multiplicity is a non-negative
integer. Nothing about the theta^2 or theta^3 sectors is assumed.

Net index. For an I-charge q, chi(q) = #(helicity -1/2, charge q) - #(helicity +1/2, charge q),
summed over all sectors: the number of left-handed minus right-handed Weyl fermions of charge q
(each Weyl particle counted once, its CPT partner has charge -q). We report it per CPT-closed
sector pair (0), (1, 5), (2, 4), (3).

Z6-II on a plane with roots. With K = A2 the right lattice is E6 (R1441) and its Z6-II class is
A5 x A1 (det'(1 - theta) = 12). Then D_1^2 = 1296 * 12 / det K', 3 det K' = det N^w i^2, so
    D_1 = 6 D_L / i,   i in {1, 3},
and D_1 = 3 is impossible (it would need D_L = i / 2).
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction as Fr

import sympy as sp

from strings4d import front_a3 as fa
from strings4d import z6ii_chirality as zc

HALF = Fr(1, 2)
Z6I_ANGLES = (Fr(1, 6), Fr(1, 6), Fr(1, 3))
Z6I_V = (Fr(0), Fr(1, 6), Fr(1, 6), Fr(-1, 3))
TWISTS = {"Z6-I": (Z6I_ANGLES, Z6I_V), "Z6-II": (fa.Z6II_ANGLES, fa.Z6II_V)}
PAIRS = ((0,), (1, 5), (2, 4), (3,))


def orbifold(m, a, kind: str) -> fa.Orbifold:
    """The exact-engine orbifold of a glued model m (coords, form = diag(left, -gn), gram,
    action_in_basis) with the shift h = a . b / 6 (b = basis of I = Gamma^g) and the right twist
    `kind` (Z6-I or Z6-II). The 22 internal left directions carry the 6A angles."""
    co, form = m.coords, m.form
    d = co.cols - m.gn.rows
    fl = sp.diag(form[:d, :d], sp.zeros(m.gn.rows, m.gn.rows))
    fr = sp.diag(sp.zeros(d, d), -form[d:, d:])
    b1, _ = zc.invariant_basis(m, 1)
    hamb = sp.Matrix([list(a)]) * b1 / 6
    h = hamb * form * co.T * m.gram.inv()
    assert (h * co - hamb).is_zero_matrix
    ang, v = TWISTS[kind]
    return fa.Orbifold(6, co * fl * co.T, co * fr * co.T, m.action_in_basis(1), list(h),
                       fa.LEECH_LEFT_ANGLES, ang, v, name=f"{kind} shift {tuple(a)}")


def index_by_pair(spec: dict) -> dict[tuple, Counter]:
    """{charge q: Counter(pair -> #(h = -1/2, q) - #(h = +1/2, q))} over the sector pairs."""
    out: dict = defaultdict(Counter)
    for pair in PAIRS:
        for k in pair:
            for (ch, r, _), n in spec[k].items():
                if r[0] == -HALF:
                    out[ch][pair] += n
                elif r[0] == HALF:
                    out[ch][pair] -= n
    return out


def family_charges(spec: dict) -> list[tuple]:
    """Charges of the 1/6-sector fermions (sector 1) whose opposite charge does not occur there."""
    ch = {c for (c, r, _), n in spec[1].items() if r[0].denominator == 2 and n}
    return sorted(c for c in ch if tuple(-x for x in c) not in ch)


def family_profile(spec: dict) -> Counter:
    """Counter over the unpaired family charges of (per-pair contributions..., total net)."""
    idx = index_by_pair(spec)
    out = Counter()
    for q in family_charges(spec):
        row = tuple(idx[q][p] for p in PAIRS)
        out[(*row, sum(row))] += 1
    return out


def anomaly_free(spec: dict) -> bool:
    """Every U(1)^6 cubic and mixed-gravitational anomaly of the massless spectrum cancels."""
    cub, lin = fa.anomaly_tensors(fa.weyl_fermions(spec))
    return not cub and not lin


def chiral_shifts(m) -> dict[tuple, tuple]:
    """Shift cosets with an unpaired 1/6-sector charge (front_b22 counter, sector 1 only)."""
    out = {}
    for key, a in zc.shift_cosets(m).items():
        ch = zc.g_sector_charges(m, a)
        s = set(ch)
        if any(tuple(-t for t in c) not in s for c in ch):
            out[key] = a
    return out


def model_report(m, kind: str, shifts=None) -> dict:
    """{shift key: (family profile, anomaly free, per-sector state totals)} for every chiral
    shift coset (or the given {key: a})."""
    out = {}
    for key, a in (shifts if shifts is not None else chiral_shifts(m)).items():
        spec = fa.spectrum(orbifold(m, a, kind))
        out[key] = (family_profile(spec), anomaly_free(spec),
                    tuple(sum(s.values()) for s in spec.values()))
    return out


# ================================================================ models

def z6_model_on_a2(name: str, blocks, host: int, kind: str):
    """Z6-I or Z6-II model on N(name) with K = the fixed A2 of the host component (front_b22
    census element) and right lattice E6 with the class C3C6C6 (Z6-I) or A5xA1 (Z6-II)."""
    from strings4d import front_b22 as f22
    from strings4d import niemeier_e6 as ne
    from strings4d.front_b19 import GeneralGluedModel
    from strings4d.niemeier_glue import niemeier
    h = f22.Hit(name, host, (), tuple(tuple(tuple(int(x) for x in r)
                                            for r in sp.Matrix(b).tolist()) for b in blocks),
                0, 0, 0, 0)
    basis, form = niemeier(name)
    u, v = f22.hit_plane(h)
    theta = ne.weyl_class("C3C6C6" if kind == "Z6-I" else "A5xA1")
    return GeneralGluedModel(basis, form, f22.hit_element(h), u, v, ne.E6_CARTAN, theta)


def e6_4_blocks() -> dict[str, tuple]:
    """front-b-22's two kinds of D_1 = 3 Z6-I elements on N(E6^4): VI (D_L = i = 3), VII
    (D_L = i = 1); host component 0."""
    from strings4d import front_b22 as f22
    from strings4d import niemeier_e6 as ne
    ha, hb = f22.e6_host_class((4, 0, 1, 0)), f22.e6_host_class((2, 0, 2, 0))
    d4, a3 = ne.weyl_class("D4"), ne.weyl_class("3A2")
    return {"VI": (ha, d4, d4, a3), "VII": (hb, d4, d4, hb)}


def d4_6_model():
    """front-a-7's (6A | Z6-II) model on N(D4^6), plane class det K' = 1728, D_1 = 3 (R1501)."""
    from strings4d import front_a7 as a7
    from strings4d.niemeier_completion import GluedModelNiemeier
    ku, kw = a7.d4_6_plane()
    return GluedModelNiemeier("D4^6", ku, kw, a7.d4_6_element())


def d1_z6ii_on_a2(d_l: int, i: int) -> Fr:
    """D_1 = 6 D_L / i for Z6-II with K = A2 (right det' 12 instead of 3)."""
    return Fr(6 * d_l, i)


def green_schwarz(orb: fa.Orbifold, spec: dict) -> tuple[bool, Fr | None]:
    """Universal Green-Schwarz form of the U(1)^6 anomalies, with charges q_i = p . b_i on the
    basis b of I (Gram G): C_ijk = sum n q_i q_j q_k = alpha (t_i G_jk + t_j G_ik + t_k G_ij) and
    T_i = sum n q_i = beta t_i, over left-handed Weyl fermions. Returns (the form holds,
    beta / alpha) (ratio None if anomaly free)."""
    import itertools
    ferm = Counter()
    for st in spec.values():
        for (ch, r, _), n in st.items():
            if r[0] == -HALF:
                ferm[ch] += n
    g = sp.Matrix(orb.I.G.tolist())
    r = g.rows
    lin = sp.Matrix([[sum(n * Fr(q[i]) for q, n in ferm.items()) for i in range(r)]])
    cub = {}
    for i, j, k in itertools.combinations_with_replacement(range(r), 3):
        cub[(i, j, k)] = sum(n * Fr(q[i]) * Fr(q[j]) * Fr(q[k]) for q, n in ferm.items())
    if lin.is_zero_matrix and not any(cub.values()):
        return True, None
    s = sp.symbols(f"s0:{r}")                                 # s = alpha t
    eqs = [sp.Rational(cub[(i, j, k)]) - (s[i] * g[j, k] + s[j] * g[i, k] + s[k] * g[i, j])
           for (i, j, k) in cub]
    sol = sp.solve(eqs, s, dict=True)
    if not sol:
        return False, None
    sv = sp.Matrix([[sol[0][x] for x in s]])
    if sv.is_zero_matrix:
        return lin.is_zero_matrix, None
    j = next(i for i in range(r) if sv[i] != 0)
    ratio = lin[j] / sv[j]
    ok = (lin - ratio * sv).is_zero_matrix
    return ok, Fr(int(sp.Rational(ratio).p), int(sp.Rational(ratio).q))


def e6_4_from_labels(labels) -> tuple:
    """Blocks of a front_b22 census element of N(E6^4) with host 0, from its class labels
    ('E6[m1, m2, m3, m6]')."""
    from strings4d import front_b22 as f22
    out = []
    for j, lab in enumerate(labels):
        cs = [c for c in f22.component_classes("E", 6, j == 0) if c.label == lab]
        out.append(sp.Matrix(cs[0].matrix))
    return tuple(out)


# A Z6-I element of N(E6^4) with D_L = 2, i = 1, D_1 = 6 (census hit, front_b22): its first
# chiral coset has net 6 - 9 = -3 per family charge, i.e. three net families with no 1/2 angle.
VIII = ("E6[4, 0, 1, 0]", "E6[2, 2, 0, 1]", "E6[0, 2, 1, 1]", "E6[2, 0, 2, 0]")
