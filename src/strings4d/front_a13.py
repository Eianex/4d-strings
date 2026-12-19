"""Front A-13: the decisive test of model B (N(A5^4 D4), k_Y = 3): supersymmetric flat vacua whose
own vevs break the leftover R symmetry, so that the R-protected vector-like pairs get masses at the
vev scale.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-13.md (R1190-...). Issue #605.
Builds on front_a10 (R1170-R1176: MILP D-flat scan, exact all-orders couplings) and front_a11
(R1180-R1186: R protection, LatticeOrders, the global 2/9 <-> 8/9 swap of the ground phases).

1. When the vevs break R (r_breaking). The vacuum keeps an R symmetry iff some element
   exp(2 pi i alpha.H) g^beta rho (alpha real, beta in Z6) fixes every vev: alpha.w_i + beta s_i / 6
   + r_i in Z for all vevs i. By duality this fails iff an integer vector m (any signs) has
   sum m_i w_i = 0, sum m_i s_i = 0 mod 6 and sum m_i r_i != 0 mod 1: a gauge-invariant Laurent
   monomial of vevs, allowed by the sectors, with nonzero R phase. One Smith normal form
   (front_a11.LatticeOrders.particular with target phase 1/3).

   Such an m must have mixed signs in a flat vacuum: a non-negative one is a holomorphic invariant
   M whose power M or M^2 has phase 2/3 and sector 0, a superpotential term of vevs only, so the
   F-terms fail (generic coefficients). So R breaking needs a pointed cone with a nonzero gauge
   kernel, which a vertex of the D-flat polytope never has (its vev weights are independent).

2. The candidate vacua (unions). With the FI term, the D-flat supports with a pointed cone are
   faces of the polytope {n >= 0, sum n_i w_i = -t_A}, and every face is the union of the supports
   of its vertices. The union of two D-flat supports is D-flat (sum of the two points), and its
   gauge kernel contains n_1 - n_2 (mixed signs). Every all-orders F-term of a component is an
   F-term of the union, so both components must be F-flat. The scan (union_scan): unions of two
   flat components (front_a10's MILP supports with the SU(6)-breaking 20, and sampled vertices of
   the polytope) through the off-diagonal D-terms (OffDiag: colourable / a single contribution for
   some root, not D-flat / open, several contributions that might cancel), R broken by the vevs,
   then exact all-orders F-flatness with the R rule by TermFinder (one small integer programme per
   field after LP and Smith screens; any kernel dimension).

3. The tests of the encargo, per R-broken flat vacuum (blocks): holomorphic all-orders mass
   matrices (R rule) of every vector-like block (u, Q, d, e, doublets); (a) every conjugate of
   the u, Q, d and e blocks massive, with the order of the lightest pair (tropical singular value,
   front_a10.tropical_orders); the doublet block must keep at least one Higgs pair; extra U(1)s
   left (extra_u1); then (b) top Yukawa order and (c) down and lepton ranks with the genuinely
   light fields (numeric null spaces, random O(1) coefficients, fixed seed: yukawa_orders).
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_a8 as f8
from strings4d import front_a10 as fa
from strings4d import front_a11 as f11

T20 = 307
"""State index (front_a8.model_b()) of the SU(6)-breaking 20 that every front A-10 vacuum holds."""

R_BROKEN_R1160 = (
    (128, 172, 206, 220, 272, 274, 279, 307, 330, 346, 347, 349, 381, 395, 400, 402),
    (128, 173, 205, 208, 217, 220, 272, 274, 279, 307, 328, 341, 347, 349, 377, 384, 395, 403),
    (128, 173, 208, 217, 272, 274, 279, 307, 328, 347, 349, 384, 395, 403),
    (128, 173, 208, 217, 272, 274, 307, 328, 343, 347, 349, 384, 395, 403),
    (128, 173, 208, 217, 272, 274, 307, 328, 329, 343, 346, 347, 349, 384, 395, 403),
    (128, 175, 206, 217, 272, 274, 307, 330, 342, 346, 349, 396, 404, 409),
)
"""The six flat vacua whose vevs break R found with the R1160 phases (R1190): unions of two flat
components (scripts/front_a13_scan.py with seeds 1-4). The 2nd and 5th have 'open' off-diagonal
D-terms (several contributions per root; D-flatness not decided)."""

R_BROKEN_SWAP = (
    (30, 100, 128, 175, 205, 218, 272, 307, 328, 342, 382, 384, 395, 407, 410),
    (128, 172, 206, 220, 272, 274, 307, 330, 346, 347, 349, 381, 395, 400, 402),
    (30, 100, 111, 128, 175, 205, 218, 272, 307, 328, 342, 382, 384, 395, 407, 410),
    (30, 100, 128, 175, 205, 218, 272, 279, 307, 328, 342, 382, 384, 395, 407, 410),
    (128, 172, 206, 220, 272, 274, 279, 307, 330, 346, 347, 349, 381, 395, 400, 402),
)
"""The five flat vacua whose vevs break R with the swapped phases (R1191): two MILP supports and
three unions; the last one is also R_BROKEN_R1160[0]."""

BLOCKS = ("u", "Q", "d", "e", "D")
"""Vector-like blocks: u = (3, 1, 2/3), Q = (3, 2, 1/6), d = (3, 1, 1/3), e = (1, 1, 1),
D = (1, 2, 1/2) doublets (L and H_d against H_u)."""


# ======================================================================= 1. R breaking

def r_breaking(vevs, states, phases) -> tuple | None:
    """An integer m (any signs) with sum m_i w_i = 0, sectors adding to 0 mod 6 and R phases
    adding to 1/3 mod 1 (a witness that the vevs break every R symmetry), or None if some
    combination of rho with gauge and sector rotations fixes every vev."""
    lat = f11.LatticeOrders(list(vevs), states, phases)
    m = lat.particular((), Fr(1, 3))
    return None if m is None else tuple(m)


def holds_r(m, vevs, states, phases) -> bool:
    """Check a witness: gauge invariant, sector 0 mod 6, R phase != 0."""
    for c in range(28):
        if sum(x * states[i][1][c] for x, i in zip(m, vevs, strict=True)):
            return False
    if sum(x * states[i][0] for x, i in zip(m, vevs, strict=True)) % 6:
        return False
    return sum(x * phases[i] for x, i in zip(m, vevs, strict=True)) % 1 != 0


def pointed(vevs, states) -> bool:
    """No non-negative vev monomial is gauge invariant (linear programme)."""
    from scipy.optimize import linprog
    a = np.array([[float(x) for x in states[i][1]] for i in vevs]).T
    r = linprog(-np.ones(len(vevs)), A_eq=a, b_eq=np.zeros(28), bounds=[(0, 1)] * len(vevs),
                method="highs")
    return not (r.status == 0 and -r.fun > 1e-9)


def gauge_kernel_dim(vevs, states) -> int:
    return len(vevs) - sp.Matrix([list(states[i][1]) for i in vevs]).rank()


def first_f_term(comp, states, phases, r_rule: bool = True):
    """The first dangerous all-orders term (vevs)^m X found, or None (F-flat)."""
    for j in range(len(states)):
        t = fa.terms((j,), comp, states, phases, r_rule)
        if t:
            return j, t[0]
    return None


class TermFinder:
    """Existence of an all-orders term (fixed fields) x (vevs)^m, m >= 0 integer, by one small
    integer programme (gauge equalities, sector = 6 t, 3 x phase - 2 = 3 u with t, u integers):
    fast for any kernel dimension (the Completer enumerates every solution, which explodes for
    unions with large kernels). A rational LP and the integer (any sign) solvability by Smith
    normal form screen out most targets first. `timeouts` counts programmes stopped by the time
    limit without an answer: a flatness claim needs timeouts == 0 (checked in the note's runs)."""

    def __init__(self, vevs, states, phases):
        self.v = list(vevs)
        self.st, self.ph = states, phases
        den = 1
        for i in self.v:
            for x in states[i][1]:
                den = den * x.denominator // math.gcd(den, x.denominator)
        self.den = den
        self.w = np.array([[float(x * den) for x in states[i][1]] for i in self.v]).T
        self.lat = f11.LatticeOrders(self.v, states, phases)
        self.timeouts = 0

    def exists(self, fixed, r_rule: bool = True, phi_w=f8.PHI_W):
        """An m (tuple) or None."""
        from scipy.optimize import Bounds, LinearConstraint, linprog, milp
        st, ph = self.st, self.ph
        if any(ph[i] is None for i in fixed):
            return None
        tgt = [-sum(st[i][1][c] for i in fixed) * self.den for c in range(28)]
        if any(Fr(x).denominator != 1 for x in tgt):
            return None
        b = np.array([float(x) for x in tgt])
        n = len(self.v)
        r = linprog(np.zeros(n), A_eq=self.w, b_eq=b, bounds=[(0, None)] * n, method="highs")
        if r.status != 0:
            return None
        targets = (phi_w,) if r_rule else (Fr(0), Fr(1, 3), Fr(2, 3))
        if all(self.lat.particular(tuple(fixed), t) is None for t in targets):
            return None                         # no integer solution of any sign
        sec = np.array([float(st[i][0]) for i in self.v])
        rph = np.array([float(3 * ph[i]) for i in self.v])
        s0 = sum(st[i][0] for i in fixed)
        r0 = int(3 * sum(ph[i] for i in fixed))
        nv = n + 2
        a = np.zeros((30, nv))
        a[:28, :n] = self.w
        a[28, :n] = sec
        a[28, n] = -6.0
        a[29, :n] = rph
        a[29, n + 1] = -3.0
        lo = np.r_[b, -s0, int(3 * phi_w) - r0]
        hi = lo.copy()
        rows = 30 if r_rule else 29
        cons = LinearConstraint(a[:rows], lo[:rows], hi[:rows])
        lb = np.r_[np.zeros(n), -np.inf, -np.inf]
        res = milp(np.r_[np.ones(n), 0.0, 0.0], constraints=cons, integrality=np.ones(nv),
                   bounds=Bounds(lb, np.full(nv, np.inf)), options={"time_limit": 30})
        if res.x is None:
            if res.status == 1:
                self.timeouts += 1
            return None
        m = tuple(int(round(x)) for x in res.x[:n])
        return m if self._check(fixed, m, r_rule, phi_w) else None

    def _check(self, fixed, m, r_rule, phi_w) -> bool:
        st, ph = self.st, self.ph
        idx = list(fixed)
        for c in range(28):
            if sum(st[i][1][c] for i in idx) + sum(x * st[i][1][c] for x, i in
                                                    zip(m, self.v, strict=True)):
                return False
        if (sum(st[i][0] for i in idx) + sum(x * st[i][0] for x, i in zip(m, self.v,
                                                                           strict=True))) % 6:
            return False
        tot = sum(ph[i] for i in idx) + sum(x * ph[i] for x, i in zip(m, self.v, strict=True))
        return (not r_rule) or tot % 1 == phi_w

    def order(self, fixed, r_rule: bool = True):
        """Lowest order (number of fields) of an all-orders term, or None: the integer
        programme minimises sum m."""
        m = self.exists(tuple(fixed), r_rule)
        return None if m is None else len(fixed) + sum(m)

    def first_f_term(self, r_rule: bool = True):
        """(X, m) for the first chiral state X with a term X (vevs)^m, or None (F-flat to all
        orders)."""
        for j in range(len(self.st)):
            m = self.exists((j,), r_rule)
            if m is not None:
                return j, m
        return None


# ======================================================================= 2. vertices and unions

def polytope_vertices(states, s, n_obj: int = 4000, seed: int = 1, pool=None) -> list:
    """Supports of vertices of {n >= 0 on the neutral singlets, sum n_i w_i = -t_A} found as
    optima of random positive objectives (fixed seed)."""
    from scipy.optimize import linprog
    pool = list(pool) if pool is not None else f8.neutral_singlets(states, s)
    ta = f8.anomalous_direction(states, s)
    w = np.array([[float(x) for x in states[i][1]] for i in pool]).T
    b = -np.array([float(x) for x in ta])
    rng = np.random.default_rng(seed)
    found = set()
    for _ in range(n_obj):
        r = linprog(rng.random(len(pool)) + 0.05, A_eq=w, b_eq=b, bounds=[(0, None)] * len(pool),
                    method="highs")
        if r.status == 0:
            found.add(tuple(sorted(pool[j] for j in range(len(pool)) if r.x[j] > 1e-7)))
    return sorted(found)


def component_status(sup, states, s, phases, roots, r_rule: bool = True) -> str:
    """'flat' (exact D-flat point, off-diagonal colourable, pointed, F-flat to all orders),
    else the first failure: 'no D-flat point', 'off-diagonal', 'unbounded', 'not F-flat'."""
    ta = f8.anomalous_direction(states, s)
    if f8.d_flat_point(list(sup), states, ta) is None:
        return "no D-flat point"
    if not fa.offdiag_colourable(sup, states, roots):
        return "off-diagonal"
    if not pointed(sup, states):
        return "unbounded"
    if TermFinder(sup, states, phases).first_f_term(r_rule) is not None:
        return "not F-flat"
    return "flat"


def offdiag_class(vevs, states, roots) -> str:
    """'colourable' (front_a10.offdiag_colourable: every off-diagonal D-term vanishes), 'single'
    (some root alpha is reached by exactly one pair of vev components of one multiplet, both of
    multiplicity one: D_alpha = phi*_(w+alpha) phi_w != 0, not D-flat) or 'open' (every such
    D_alpha has two or more contributions, or copies are involved: they might cancel with
    suitable phases; not decided here)."""
    if fa.offdiag_colourable(vevs, states, roots):
        return "colourable"
    rs = {tuple(r) for r in roots} | {tuple(-x for x in r) for r in roots}
    mult = Counter((a, w, tuple(r)) for a, w, r in states)
    by_root: dict = {}
    unsure = False
    for i, j in itertools.combinations(vevs, 2):
        (a, w, r), (b, x, q) = states[i], states[j]
        if a != b or tuple(r) != tuple(q):
            continue
        d = tuple(p - y for p, y in zip(w, x, strict=True))
        if d in rs:
            if mult[(a, w, tuple(r))] > 1 or mult[(b, x, tuple(q))] > 1:
                unsure = True
            key = max(d, tuple(-y for y in d))
            by_root[key] = by_root.get(key, 0) + 1
    if not unsure and any(n == 1 for n in by_root.values()):
        return "single"
    return "open"


class OffDiag:
    """offdiag_class, fast for many unions of the same pool: the root-separated pairs of
    components (same sector and r_f, weights differing by a root) are listed once; a union with
    none is colourable, one with only multiplicity-one pairs is 'single' or 'open' by counting
    pairs per root, and only unions with copies fall back to front_a10.offdiag_colourable."""

    def __init__(self, pool, states, roots):
        self.st, self.roots = states, roots
        rs = {tuple(r) for r in roots} | {tuple(-x for x in r) for r in roots}
        mult = Counter((a, w, tuple(r)) for a, w, r in states)
        self.pairs = []
        for i, j in itertools.combinations(sorted(pool), 2):
            (a, w, r), (b, x, q) = states[i], states[j]
            if a != b or tuple(r) != tuple(q):
                continue
            d = tuple(p - y for p, y in zip(w, x, strict=True))
            if d in rs:
                copy = mult[(a, w, tuple(r))] > 1 or mult[(b, x, tuple(q))] > 1
                self.pairs.append((i, j, max(d, tuple(-y for y in d)), copy))

    def __call__(self, vevs) -> str:
        u = set(vevs)
        inside = [(k, c) for i, j, k, c in self.pairs if i in u and j in u]
        if not inside:
            return "colourable"
        copies = any(c for _, c in inside)
        if copies and fa.offdiag_colourable(tuple(sorted(u)), self.st, self.roots):
            return "colourable"
        cnt = Counter(k for k, _ in inside)
        if not copies and any(n == 1 for n in cnt.values()):
            return "single"
        return "open"


def union_scan(bases, partners, states, s, phases, roots, r_rule: bool = True,
               log=None, offdiag=None) -> dict:
    """Every union A | B (A in bases, B in partners, distinct, neither inside the other) of flat
    components, through the filters in order: off-diagonal D-terms (offdiag_class; 'single'
    dropped, 'colourable' and 'open' kept apart), R broken by the vevs (r_breaking), exact
    all-orders F-flatness with the R rule (TermFinder, any kernel dimension, pointed or not).
    Returns {'counts': Counter of (off-diagonal class, outcome), 'flat_r_broken': [(union,
    class, witness m)], 'r_broken': [(union, class, first F-term)], 'n_unions'}."""
    offdiag = offdiag if offdiag is not None else OffDiag(f8.neutral_singlets(states, s), states,
                                                          roots)
    seen = set()
    cnt = Counter()
    good = []
    broken = []
    for a in bases:
        for b in partners:
            u = tuple(sorted(set(a) | set(b)))
            if u == tuple(a) or u == tuple(b) or u in seen:
                continue
            seen.add(u)
            oc = offdiag(u)
            if oc == "single":
                cnt[(oc, "-")] += 1
                continue
            m = r_breaking(u, states, phases)
            if m is None:
                cnt[(oc, "R unbroken")] += 1
                continue
            ft = TermFinder(u, states, phases).first_f_term(r_rule)
            if ft is not None:
                cnt[(oc, "R broken, not F-flat")] += 1
                broken.append((u, oc, ft))
                continue
            cnt[(oc, "R broken, flat")] += 1
            good.append((u, oc, m))
            if log:
                log(u, oc, m)
    return {"counts": cnt, "flat_r_broken": good, "r_broken": broken, "n_unions": len(seen)}


# ======================================================================= 3. the tests (a)-(c)

def weight_rank(states) -> int:
    """Rank of the span of all state weights (22 for model B: the 28 Cartesian coordinates carry
    6 directions no state is charged under)."""
    return sp.Matrix([list(w) for _, w, _ in states]).rank()


def extra_u1(vevs, states, rank_all: int | None = None) -> int:
    """Unbroken abelian factors besides hypercharge, inside the span of the weights:
    rank_all - rank(vev weights) - rank of the unbroken non-abelian roots (SM and hidden) - 1
    (2 for V_B, as in R1181)."""
    from strings4d import front_a6 as f6
    t, d = f6.MODEL_B
    facs = f6.gauge_factors(f8.PLANE, f6.a5_of(t), d)
    roots = [r for rs in facs.values() for r in rs
             if all(f8.dot(r, states[i][1]) == 0 for i in vevs)]
    rk_v = sp.Matrix([list(states[i][1]) for i in vevs]).rank() if vevs else 0
    rk_r = sp.Matrix([list(r) for r in roots]).rank() if roots else 0
    rank_all = rank_all if rank_all is not None else weight_rank(states)
    return rank_all - rk_v - rk_r - 1


def block_rows_cols(va, name: str) -> tuple[list, list]:
    comp = va.comps["D_h"] if name == "D" else va.comps[name]
    rows = fa.comp_states(va.st, va.ph, fa.LABELS[name], comp)
    cbar = (tuple(-x for x in comp[0]), -comp[1])
    cols = fa.comp_states(va.st, va.ph, fa.LABELS[fa.CONJ[name]], cbar)
    return rows, cols


def block_report(va, name: str, tf: TermFinder) -> dict:
    """Holomorphic all-orders mass block of one vector-like class (R rule): rows, cols, generic
    rank, light rows / cols (rows - rank, cols - rank) and the order of the lightest massive pair
    (tropical singular value number `rank`)."""
    rows, cols = block_rows_cols(va, name)
    pat = {}
    for i in rows:
        for j in cols:
            o = tf.order((i, j))
            if o is not None:
                pat[(i, j)] = o
    rk = len(fa.max_matching(pat, rows, cols))
    worst = None
    if rk:
        orders = fa.tropical_orders(pat, rows, cols, kmax=rk)
        worst = max(orders)
    return {"rows": len(rows), "cols": len(cols), "rank": rk, "light_rows": len(rows) - rk,
            "light_cols": len(cols) - rk, "worst_order": worst, "pattern": pat}


class _Va:
    """The bookkeeping of front_a10.VacuumAnalysis (components of each SM class) without its
    Completer (unions can have large kernels or a non-pointed cone)."""

    def __init__(self, vevs, states, phases):
        self.v, self.st, self.ph = list(vevs), states, phases
        lab_q = fa.LABELS["Q"]
        q0 = next(i for i in range(len(states))
                  if phases[i] is not None and f8.sm_label(states[i][1]) == lab_q)
        col, iso = f8.sm_component(states[q0][1])
        self.comps = {"Q": (col, iso), "u": (tuple(-x for x in col), 0),
                      "d": (tuple(-x for x in col), 0), "D_h": ((Fr(0),) * 3, -iso),
                      "Dbar_h": ((Fr(0),) * 3, -iso), "D_l": ((Fr(0),) * 3, iso),
                      "e": ((Fr(0),) * 3, 0)}


class TFSector(f11.Sector):
    """front_a11.Sector with the holomorphic orders from a TermFinder."""

    def __init__(self, vevs, states, phases, tf: TermFinder | None = None):
        self.va = _Va(vevs, states, phases)
        self.lat = f11.LatticeOrders(vevs, states, phases)
        self.st, self.ph = states, phases
        self.tf = tf if tf is not None else TermFinder(vevs, states, phases)
        self._hol: dict = {}
        self._gm: dict = {}

    def hol(self, fixed):
        key = tuple(fixed)
        if key not in self._hol:
            self._hol[key] = self.tf.order(key)
        return self._hol[key]


def passes_a(rep: dict, n_max: int) -> bool:
    """(a): every u, Q, d, e conjugate massive at order <= n_max, and a Higgs pair left."""
    for name in ("u", "Q", "d", "e"):
        b = rep[name]
        if b["light_cols"] or (b["rank"] and b["worst_order"] > n_max):
            return False
    return rep["D"]["light_cols"] >= 1


def mass_scale(order: int, eps: float, m_s: float = 2.0e17) -> float:
    """Mass of a pair with an order-n mass term (n fields including the pair): eps^(n-2) M_s."""
    return eps ** (order - 2) * m_s


def null_right(m, tol):
    """Orthonormal basis of {y : m y = 0} (light fields on the column side)."""
    return f11.null_left(m.T, tol)


def yukawa_orders(vevs, states, phases, eps: float = 0.1, seed: int = 1, dps: int = 60,
                  sec=None) -> dict:
    """Family orders (order = log_eps(singular value) + 3) of the up, down and lepton Yukawas
    between the genuinely light fields (numeric null spaces of the holomorphic mass matrices,
    random O(1) coefficients, fixed seed). H_u = each light Dbar direction in turn (the best one is
    kept); H_d = a random combination of the light D directions, L = the orthogonal complement in
    the light D space (H_d is fixed by the mu term, not computed here: a generic choice gives the
    largest ranks, so this is the favourable case)."""
    import mpmath as mp
    mp.mp.dps = dps
    rng = np.random.default_rng(seed)
    sec = sec if sec is not None else TFSector(vevs, states, phases)
    st, ph = states, phases
    c = sec.va.comps
    tol = mp.mpf(10) ** (-(dps // 2))
    light = {}
    for name in ("Q", "u", "d", "e"):
        rows, cols = sec.block(name, c[name])
        m = f11.mass_matrix(sec, rows, cols, eps, 0.0, rng, dps)
        light[name] = (rows, f11.null_left(m, tol))
    drows, dcols = sec.block("D", c["D_h"])
    mu = f11.mass_matrix(sec, drows, dcols, eps, 0.0, rng, dps)
    dl = f11.null_left(mu, tol)
    hu_l = null_right(mu, tol)
    hu_idx = [fa.iso_partner(j, st, ph) for j in dcols]
    qr, qv = light["Q"]
    ur, uv = light["u"]
    dr, dv = light["d"]
    er, ev = light["e"]
    cut = 40.0

    def orders(y, k=3):
        return [o + 3 if o < cut else None for o in f11.singular_orders(y, eps, k)]

    out = {"light": {"Q": len(qv), "u": len(uv), "d": len(dv), "e": len(ev), "D": len(dl),
                     "Dbar": len(hu_l)}}
    best_u = None
    for hv in hu_l:
        h = [hv[i] for i in range(len(dcols))]
        yu = f11.effective_yukawa(sec, qv, qr, uv, ur, h, hu_idx, eps, rng)
        o = orders(yu)
        if best_u is None or fa.score(o) < fa.score(best_u):
            best_u = o
    out["u"] = best_u
    if dl:
        coef = f11._rand(rng, (len(dl),))
        hd = sum((mp.mpc(coef[k]) * dl[k] for k in range(len(dl))), mp.matrix(len(drows), 1))
        hd = hd / mp.norm(hd)
        hdv = [hd[i] for i in range(len(drows))]
        yd = f11.effective_yukawa(sec, qv, qr, dv, dr, hdv, drows, eps, rng)
        out["d"] = orders(yd)
        # L = light D directions orthogonal to H_d
        basis = [hd]
        lvec = []
        for v in dl:
            w = v.copy()
            for b in basis:
                w = w - b * (b.H * w)[0]
            if mp.norm(w) > mp.mpf(10) ** -10:
                w = w / mp.norm(w)
                basis.append(w)
                lvec.append(w)
        partner = {i: fa.iso_partner(i, st, ph) for i in drows}
        ye = f11.effective_yukawa(sec, lvec, drows, ev, er, hdv, drows, eps, rng,
                                  antisym=partner)
        out["e"] = orders(ye, min(3, len(lvec), len(ev))) if lvec and ev else [None] * 3
    else:
        out["d"] = out["e"] = [None] * 3
    return out


def evaluate(vevs, states, phases, n_max: int = 4, yukawas: bool = True,
             rank_all: int | None = None) -> dict:
    """The tests (a)-(c) of one flat vacuum (holomorphic, all orders, R rule)."""
    tf = TermFinder(vevs, states, phases)
    va = _Va(vevs, states, phases)
    rep = {name: block_report(va, name, tf) for name in BLOCKS}
    rep["extra_u1"] = extra_u1(vevs, states, rank_all)
    rep["a"] = passes_a(rep, n_max)
    if yukawas:
        y = yukawa_orders(vevs, states, phases, sec=TFSector(vevs, states, phases, tf))
        rep["yuk"] = y
        rep["b"] = y["u"] is not None and y["u"][0] is not None and y["u"][0] <= 3
        rep["c"] = all(x is not None for x in y["d"]) and all(x is not None for x in y["e"])
    return rep


# ======================================================================= 4. swapped phases

def swapped_phases(states, phases) -> tuple:
    """The R1180 blind direction: 2/9 <-> 8/9 exchanged in sectors 2, 4 and 5 together."""
    cl = f11.glue_classes(states, phases)
    return f11.phases_with_shifts(phases, cl, {**f11.SWAP_24, **f11.SWAP_5})


def lattice_bound_scan(vevs_list, states, phases) -> Counter:
    """For each vacuum: is R broken by the vevs (a lattice property: no flatness needed)?"""
    return Counter(r_breaking(v, states, phases) is not None for v in vevs_list)

