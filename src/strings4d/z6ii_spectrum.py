"""Full massless fermion spectrum of the chiral Niemeier 6A + Z6-II models, as 4D multiplets.

Author: opus-5.5-high (2026-12-07). Note: notes/z6ii-multiplets.md. Builds on
strings4d.z6ii_anomaly (traces Tr g^y on the twisted sectors from the modular transformation of
Z(0, 1)) and strings4d.niemeier_a1.

strings4d.z6ii_anomaly only needs the *net* helicity per charge, so it never needs Tr 1 on the
twisted sectors g^2 and g^3 (those traces are non-coprime and are not in the SL(2, Z) orbit of
Z(0, 1)). Here the fibre dimension dim(q) = Tr 1 on the massless states of charge q is built
directly from the lattice, so that every state is counted, vector-like ones included:

    dim(q) = D_k * #{p in (Gamma^{g^k})* + k h : p_R = 0, p^2/2 = -E_L(k), charge(p) = q}
           + D_k * (#oscillators of frequency -E_L(k))   if p = 0 is in (Gamma^{g^k})* + k h,

with D_k the Narain-Sarmadi-Vafa degeneracy (strings4d.leech_plane.nsv_degeneracy). Massless
R-sector states need p_R = 0 (the R ground energy is zero). The number of g-invariant states per
(charge q, right H-momentum r) of the g^-k sector is then

    k = 1:  n = (1/6) sum_{y=0..5} Tr g^y            (all six traces are coprime)
    k = 2:  n = (dim + Tr g) / 2                      (g^2 = 1 on massless g^2 states)
    k = 3:  n = (2 dim + sum_{y=1,2,4,5} Tr g^y) / 6  (g^3 = 1 on massless g^3 states),

and n must be a non-negative integer for every (q, r): a strong check on dim, D_k and the traces.

The 4D reading: the unbroken non-abelian group is SU(2)^s at levels d (the d-cycles of A1
components orthogonal to F with d h.alpha in Z, notes/z6ii-full-anomaly.md A5). The Cartan of the
SU(2) of a d-cycle c is p.beta_c / 2 with beta_c = sum_{i in c} 4 e_i (so the doublet has
2 T3 = p.beta = ±1). Weights are decomposed into SU(2)^s irreps by peeling highest weights.
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict

import numpy as np
import sympy as sp

from strings4d.leech import ELEMENT_6A, _int_row_reduce, power
from strings4d.leech_plane import nsv_degeneracy
from strings4d.z6ii_anomaly import (
    HALF,
    r_states_untwisted,
    sector_traces,
)
from strings4d.z6ii_chirality import (
    LEFT_VACUUM,
    TWIST_V,
    invariant_basis,
    shifted_vectors,
)

Fr = sp.Rational


def oscillators(k: int, freq) -> int:
    """Number of left oscillators of frequency freq in the g^k sector: the multiplicity of the
    eigenvalue exp(2 pi i freq) of 6A^k on R^24."""
    perm = power(ELEMENT_6A, k)
    seen, n = set(), 0
    for i in range(24):
        if i in seen:
            continue
        c, j = [i], perm[i]
        while j != i:
            c.append(j)
            j = perm[j]
        seen |= set(c)
        if (freq * len(c)).is_integer:
            n += 1
    return n


def twisted_momenta(m, a, k: int) -> list[tuple[tuple, bool, object]]:
    """[(charge q, g-fixed?, p^2)] for the momenta p in (Gamma^{g^k})* - k h with p_R = 0 (the
    g^-k sector) that can be massless: p^2/2 = -E_L(k) with no oscillator, or p = 0 with one
    oscillator of frequency -E_L(k) (p = 0 is there only if k h lies in the dual lattice; the
    other oscillator frequencies, 1/3 and 2/3 or 1/2, leave no other option).
    q = (p.b_i) in the basis b of I = Gamma^g."""
    b1, _ = invariant_basis(m, 1)
    h = -k * sp.Matrix([a]) * b1 / 6
    bk, gk = invariant_basis(m, k)
    dual = gk.inv() * bk
    right = dual[:, 24:]
    den = sp.ilcm(*[sp.Rational(x).q for x in right])
    ri = np.array([[int(x * den) for x in row] for row in right.tolist()], dtype=object)
    _, u, r = _int_row_reduce(ri)
    left = sp.Matrix(u[r:]) * dual                  # (Gamma^{g^k})* ∩ (R^24 ⊕ 0)
    gl = left * m.form * left.T
    c0 = (h * m.form * left.T) * gl.inv()
    assert (c0 * left - h).is_zero_matrix, "shift not in the left dual lattice span"
    target = -2 * LEFT_VACUUM[k]
    out = []
    for c, nn in shifted_vectors(gl, c0, target):
        if nn != target:
            continue
        p = c * left
        q = tuple(sp.nsimplify(x) for x in b1 * m.form * p.T)
        out.append((q, (p * m.action(1) - p).is_zero_matrix, nn))
    if all(x.is_integer for x in c0):   # p = 0 lies in the shifted lattice (short_vectors skips 0)
        out.append((tuple([sp.Integer(0)] * 6), True, sp.Integer(0)))
    return out


def fibre_dims(m, a, k: int) -> dict[tuple, int]:
    """{q: dim} on the massless g^-k states (see module doc)."""
    d2 = nsv_degeneracy(m, k)
    dk = sp.sqrt(d2)
    assert dk.is_integer, d2
    dims: dict = defaultdict(int)
    for q, _, nn in twisted_momenta(m, a, k):
        dims[q] += int(dk) * (1 if nn else oscillators(k, -LEFT_VACUUM[k]))
    return dict(dims)


def twisted_counts(m, a, k: int) -> dict[tuple, int]:
    """{(q, r): number of g-invariant spacetime fermions} in the g^-k sector, r the right
    H-momentum (r[0] = helicity). Asserts integrality and non-negativity."""
    ys = range(6) if k == 1 else ((1,) if k == 2 else (1, 2, 4, 5))
    tr = sector_traces(m, a, -k, ys)
    dims = fibre_dims(m, a, k) if k > 1 else {}
    keys = set().union(*tr.values())
    rs = {r for _, r in keys}
    if k > 1:
        keys |= {(q, r) for q in dims for r in rs}
    out = {}
    for key in keys:
        q, r = key
        if r[0].denominator != 2:
            continue
        t = {y: tr[y].get(key, 0) for y in ys}
        if k == 1:
            n = sum(t.values()) / 6
        elif k == 2:
            n = (dims.get(q, 0) + t[1]) / 2
        else:
            n = (2 * dims.get(q, 0) + sum(t.values())) / 6
        assert abs(n.imag if isinstance(n, complex) else 0) < 1e-7, (key, n)
        nr = complex(n).real
        assert abs(nr - round(nr)) < 1e-7 and round(nr) >= 0, (k, key, n)
        if round(nr):
            out[key] = round(nr)
    return out


def untwisted_counts(m, a, roots) -> dict[tuple, int]:
    """{(q, r): count} for the charged untwisted fermions (strand roots, as in
    strings4d.z6ii_anomaly.untwisted_net, which this reproduces as a net helicity)."""
    from fractions import Fraction

    b1, _ = invariant_basis(m, 1)
    h = sp.Matrix([a]) * b1 / 6
    v = [Fraction(int(t.p), int(t.q)) for t in TWIST_V]
    counts: dict = defaultdict(int)
    for alpha, d in roots:
        al = sp.Matrix([list(alpha) + [0] * 6])
        q = tuple(b1 * m.form * al.T)
        phi = (h * m.form * al.T)[0]
        phi = Fraction(int(phi.p), int(phi.q))
        for r in r_states_untwisted():
            rv = sum(x * y for x, y in zip(r, v, strict=True))
            if (d * (rv - phi)).denominator == 1:
                counts[q, r] += Fraction(1, d)  # one invariant state per orbit of d roots
    assert all(n.denominator == 1 for n in counts.values())
    return {k: int(n) for k, n in counts.items()}


# ------------------------------------------------------------------ 4D quantum numbers

def unbroken_su2(m, a) -> list[tuple[int, sp.Matrix]]:
    """[(level d, x-vector)] for the unbroken SU(2)'s: 2 T3 = q . x = p . beta_c."""
    from strings4d.niemeier_a1 import cycles

    b1, g1 = invariant_basis(m, 1)
    h = sp.Matrix([a]) * b1 / 6
    out = []
    for c in cycles():
        beta = [4 if i in c else 0 for i in range(24)]
        if (m.ku * sp.Matrix(beta))[0] or (m.kw * sp.Matrix(beta))[0]:
            continue
        al = sp.Matrix([[4 if j == c[0] else 0 for j in range(24)] + [0] * 6])
        if (len(c) * (h * m.form * al.T)[0]).is_integer:
            bv = sp.Matrix([beta + [0] * 6])
            out.append((len(c), g1.inv() * (b1 * m.form * bv.T)))
    return out


def decompose(weights: Counter) -> dict[tuple, int]:
    """Virtual SU(2)^s character {weight (2 T3 per factor): mult} -> {dims of irrep: mult}."""
    wts = Counter({k: v for k, v in weights.items() if v})
    out = {}
    while wts:
        dom = [w for w in wts if all(x >= 0 for x in w)]
        assert dom, wts
        hw = max(dom, key=lambda w: (sum(w), w))
        n = wts[hw]
        out[tuple(x + 1 for x in hw)] = n
        for w in itertools.product(*[range(-x, x + 1, 2) for x in hw]):
            wts[w] -= n
            if not wts[w]:
                del wts[w]
    return out


def multiplets(counts: dict, su2, u1s) -> dict[tuple, dict]:
    """{(U(1) charges): {(SU(2) dims, helicity): mult}} from {(q, r): count}."""
    grp: dict = defaultdict(lambda: defaultdict(Counter))
    for (q, r), n in counts.items():
        qv = sp.Matrix([q])
        w = tuple(int((qv * x)[0]) for _, x in su2)
        u = tuple((qv * x)[0] for x in u1s)
        grp[u][r[0]][w] += n
    out = {}
    for u, byh in grp.items():
        out[u] = {}
        for hel, wts in byh.items():
            for dims, n in decompose(wts).items():
                out[u][dims, hel] = n
    return out


def doublet_parity(sectors: dict[int, dict], su2) -> list[int]:
    """Number of left-handed Weyl doublets mod 2 for each SU(2): sum of 2 l(R) = sum 2 T3^2 over
    all left-handed fermions. sectors = {0: untwisted, k: g^-k counts (k = 1, 2, 3)}. The
    left-handed fermions are the helicity +1/2 states of g^0, g^-3 (self-conjugate) and of
    g^-1, g^-2, plus those of g^1, g^2, which are the CPT images of the helicity -1/2 states of
    g^-1, g^-2 (q -> -q, and 2 T3^2 is even in q)."""
    res = []
    for _, x in su2:
        s = sp.Integer(0)
        for k, counts in sectors.items():
            for (q, r), n in counts.items():
                if r[0] == HALF or (k in (1, 2) and r[0] == -HALF):
                    t = (sp.Matrix([q]) * x)[0]
                    s += n * t * t / 2
        assert s.is_integer, s
        res.append(int(s) % 2)
    return res


def chiral_multiplets(sectors: dict[int, dict], su2, u1s) -> dict[int, Counter]:
    """{k: Counter{(SU(2) dims, U(1) charges): number of left-handed Weyl fermions}} for the
    sectors g^0, g^±1, g^±2, g^3 (k = 0..3). In g^-1, g^-2 the helicity -1/2 states are the CPT
    images of left-handed fermions of g^1, g^2 with opposite charges; both are included under k.
    Neutral untwisted states (Cartan gauginos, moduli) are not in `sectors` and are not listed."""
    out = {}
    for k, counts in sectors.items():
        lh: dict = {}
        for (q, r), n in counts.items():
            if r[0] == HALF:
                lh[q, r] = lh.get((q, r), 0) + n
            elif k in (1, 2):
                qq = tuple(-x for x in q)
                rr = tuple(-x for x in r)
                lh[qq, rr] = lh.get((qq, rr), 0) + n
        c: Counter = Counter()
        for u, d in multiplets(lh, su2, u1s).items():
            for (dims, _), n in d.items():
                c[dims, u] += n
        out[k] = c
    return out


def left_handed(sectors: dict[int, dict]) -> Counter:
    """{q: number of left-handed Weyl fermions of charge q} over all sectors (see
    doublet_parity for the CPT bookkeeping)."""
    lh: Counter = Counter()
    for k, counts in sectors.items():
        for (q, r), n in counts.items():
            if r[0] == HALF:
                lh[q] += n
            elif k in (1, 2):
                lh[tuple(-x for x in q)] += n
    return lh


def fi_singlet_direction(sectors: dict[int, dict], su2, xa, g1, keep=()):
    """A D-flat direction made only of SU(2)-singlet left-handed fields that absorbs the
    Fayet-Iliopoulos term of U(1)_A (Q_A = q . xa).

    D_A = sum Q_A |phi|^2 + xi with xi proportional to Tr Q_A, so we need weights w_i = |phi_i|^2
    >= 0 with sum_i w_i q_i = -sign(Tr Q_A) G xa (up to scale): then every U(1) generator
    orthogonal to Q_A has zero D-term, and D_A can be set to zero by the overall scale. The SU(2)
    D-terms vanish because only singlets are used. Found by a linear program (vertex solution,
    minimal support) and certified exactly (unique positive solution on the support).
    `keep` lists U(1) directions x that must stay unbroken: only fields with q . x = 0 are used.
    The linear program is degenerate, so without `keep` the vertex found may depend on the solver
    version.
    Returns (Tr Q_A, {q: exact weight} or None)."""
    from scipy.optimize import linprog

    lh = left_handed(sectors)
    tr = sum(n * (sp.Matrix([q]) * xa)[0] for q, n in lh.items())
    sing = [q for q, n in lh.items() if n > 0 and any(q)
            and all((sp.Matrix([q]) * x)[0] == 0 for _, x in su2)
            and all((sp.Matrix([q]) * x)[0] == 0 for x in keep)]
    target = -sp.sign(tr) * (g1 * xa)
    a = np.array([[float(q[j]) for q in sing] for j in range(6)])
    b = np.array([float(x) for x in target])
    res = linprog(np.ones(len(sing)), A_eq=a, b_eq=b, bounds=(0, None), method="highs")
    if res.status != 0:
        return tr, None
    sup = [i for i, w in enumerate(res.x) if w > 1e-9]
    mat = sp.Matrix([list(sing[i]) for i in sup]).T
    sol, params = mat.gauss_jordan_solve(target)
    assert not params, "a vertex solution is unique on its support"
    assert all(x > 0 for x in sol)
    return tr, {sing[i]: sol[n] for n, i in enumerate(sup)}
