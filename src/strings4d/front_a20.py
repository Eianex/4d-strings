"""Front A-20: one reusable Standard-Model breaking filter (D-flat cone + cubic F-flatness) and
its application to every three-family reading found so far.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-20.md (R1900-...). Issue #605.

Setting as in front_a16 / front_a18: N a Niemeier lattice, w a 6A-shaped Weyl element, F an
A2(2) plane, L = N ∩ F^perp (22 dimensions), Z6-II on the right, exact engine
``front_a16.exact_model`` for the full chiral spectrum (every chiral superfield, not only the
net index), ``front_a18.chiral_fields`` for (sector k, bosonic H-momenta q_b, left weight x).

The filter (R1900). A *reading* fixes the Standard-Model roots: colour (two simple roots) and
SU(2)_L (one root b), and the *visible* simple factors (the ones that contain them). The SM is
reached iff vevs of chiral superfields

1. sit on components that are singlets of H = SU(3)_C x SU(2)_L (and have Y = 0);
2. are D-flat at the Cartan level: sum_i n_i x_i = lam u_A with n_i >= 0 (u_A the anomalous
   U(1), FI term of either sign). Projected on the commutant C of H inside the visible factors,
   where u_A has no component, this is "0 lies in the cone of the C-charges of the support"
   (front_a18.cone_contains_zero; R1553, R1780, R1826 are special cases);
3. break every root of the visible factors that is not a root of H (a root is unbroken iff it is
   orthogonal to every vev weight);
4. are F-flat at cubic order (stringent form): no two vevs (equal or different) appear in one
   cubic superpotential term phi_i phi_j phi_l allowed by the selection rules (left weights add
   to 0, sectors to 0 mod 6, q_b to (1, 1, 1)). This contains "the breaking invariant is itself
   a term of W" (R1825): if phi_i phi_j phi_l is in W with all three in the support, F_l != 0.

``breaking_filter`` solves 1-4 as one MILP. Without a hypercharge it is a *necessary* test that
no choice of Y can rescue (stage A). With a hypercharge family Y = y0 + N t (t free, the
directions left open by the Standard-Model pattern of the net spectrum) it adds Y = 0 on the
support with Y solved together with the vevs (stage B, big-M constraints).

The selection rules are necessary conditions: an allowed coupling may still vanish, so a
"fails with F" verdict assumes generic non-zero couplings (stated in every record).
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

import numpy as np

from strings4d import front_a14 as a14
from strings4d import front_a16 as F
from strings4d import front_a18 as G

SCALE = F.SCALE


# ================================================================ models


@dataclass
class Model:
    """The pieces the filter needs from one lift of one engine."""
    key: str
    e: object
    a: tuple
    s: object                     # shift-frame spectrum (net index, roots)
    grp: F.Group
    fields: list                  # [(sector, q_b, x)] every chiral superfield
    u_a: np.ndarray | None        # anomalous U(1) direction (None if anomaly-free)


def build(key: str, e, a) -> Model:
    a = tuple(int(t) for t in a)
    s = e.spectrum(a)
    grp = F.Group.of(e, s.roots)
    m = F.exact_model(e, a)
    an = F.anomalies(a14.total_net(s), grp, s.roots)
    u_a = None if an["gs"] is None else an["gs"]["u_A"]
    return Model(key, e, a, s, grp, G.chiral_fields(m), u_a)


SO10B_ELEMENT = (("A2", "A2", "A2"), ("A1", "A5"), ("D4",))


def model(key: str, lift: int = 0) -> Model:
    """key in E8^3/a, E8^3/b, D10E7^2/a (D_1 = 3, front_a16 chiral lifts), SO10 (R1545,
    D_1 = 36, N(E8^3) 4A2 | D4 | D4), SO10b (R1545, D_1 = 6, N(E8^3) 3A2 | A1+A5 | D4) or E6
    (R1545, D_1 = 12, N(E8^3) A2+D4 | A2+D4 | 2A2)."""
    from strings4d import front_a15 as a15
    if key == "SO10":
        e, _ge, a = a15.gut_engine(a15.SO10_ELEMENT, 12, ("D5", 1))
        return build(key, e, a)
    if key == "SO10b":
        e, _ge, a = a15.gut_engine(SO10B_ELEMENT, 432, ("D5", 1))
        return build(key, e, a)
    if key == "E6":
        e, _ge, a = a15.gut_engine(a15.E6_ELEMENT, 108, ("E6", 1))
        return build(key, e, a)
    e = F.engine(key)
    return build(key, e, F.chiral_lifts(e, lift + 1)[lift])


# ================================================================ readings


@dataclass
class Reading:
    colour: tuple                 # (a1, a2) simple roots of SU(3)_C
    b: np.ndarray                 # root of SU(2)_L
    visible: list                 # indices of the simple factors containing them

    def h_roots(self) -> np.ndarray:
        a1, a2 = self.colour
        return np.array([a1, a2, a1 + a2, self.b])


def factor_of(md: Model, r: np.ndarray) -> int:
    hit = [i for i, (_t, _s, pr) in enumerate(md.grp.factors) if np.linalg.norm(pr @ r) > 1e-9]
    assert len(hit) == 1
    return hit[0]


def reading(md: Model, a1, a2, b) -> Reading:
    vis = sorted({factor_of(md, a1), factor_of(md, a2), factor_of(md, b)})
    return Reading((np.asarray(a1, float), np.asarray(a2, float)), np.asarray(b, float), vis)


def gut_reading(md: Model, idx: int) -> Reading:
    """Colour and SU(2)_L inside the simple factor idx (A_n, n >= 4; D_n, n >= 5; E6): colour =
    two adjacent simple roots, SU(2)_L = a simple root orthogonal to both, all inside one A4
    (SU(5)) sub-chain found among the roots of the factor. Every A2 + A1 inside a common A4 is
    Weyl-equivalent within these factors, so one reading per factor covers them all."""
    typ, simp, pr = md.grp.factors[idx]
    roots = np.array([r for r in md.s.roots if np.linalg.norm(pr @ r - r) < 1e-9])
    # chain a1 - a2 - (gap root) - b: find a1, a2, c, b with a_i.a_(i+1) = -1, others 0
    for a1 in roots:
        for a2 in roots:
            if abs(a1 @ a2 + 1) > 1e-9:
                continue
            for c in roots:
                if abs(a2 @ c + 1) > 1e-9 or abs(a1 @ c) > 1e-9:
                    continue
                for b in roots:
                    if abs(c @ b + 1) < 1e-9 and abs(a1 @ b) < 1e-9 and abs(a2 @ b) < 1e-9:
                        return Reading((a1, a2), b, [idx])
    raise ValueError("no A4 chain")


# ================================================================ the filter


def h_singlets(md: Model, rd: Reading) -> list[int]:
    """Indices of chiral-superfield weights that are singlets of SU(3)_C x SU(2)_L: orthogonal to
    the H roots and with no x + alpha (alpha an H root) in the same (sector, q_b) multiplet."""
    hr = rd.h_roots()
    keys = {(k, qb, G._key(x)) for k, qb, x in md.fields}
    out = []
    for i, (k, qb, x) in enumerate(md.fields):
        if np.any(np.abs(hr @ x) > 1e-9):
            continue
        if any((k, qb, G._key(x + s * r)) in keys for r in hr for s in (1, -1)):
            continue
        out.append(i)
    return out


def roots_to_break(md: Model, rd: Reading) -> np.ndarray:
    """Positive representatives of the roots of the visible factors that are not roots of H."""
    hp = a14._span_projector(rd.h_roots())
    out = []
    for r in md.s.roots:
        f = factor_of(md, r)
        if f not in rd.visible or np.linalg.norm(hp @ r - r) < 1e-9:
            continue
        if any(np.allclose(r, -q) for q in out):
            continue
        out.append(r)
    return np.array(out)


@dataclass
class FilterResult:
    feasible: bool
    support: list                 # field indices with a vev
    n: np.ndarray                 # their |v|^2 weights
    lam: float                    # FI coefficient
    y: np.ndarray | None          # the hypercharge used (stage B)
    candidates: int
    bad_pairs: int


def breaking_filter(md: Model, rd: Reading, f_flat: bool = True, yfam=None, sign: int = 0,
                    time_limit: float = 120.0, max_support: int | None = None,
                    exclude_sectors: tuple = (), keep=None) -> FilterResult:
    """One MILP for conditions 1-4 of the module docstring. yfam = (y0, N) adds a hypercharge
    Y = y0 + N t with t free and Y.x = 0 on the support (big-M); otherwise Y is left free
    (stage A, a necessary test for every Y). sign = +1/-1 fixes the sign of the FI coefficient,
    0 lets it free. exclude_sectors drops the vev candidates of those sectors; keep (a predicate
    on a field (k, q_b, x)) keeps only the candidates it accepts. Minimises the support size."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    cand = [i for i in h_singlets(md, rd) if md.fields[i][0] not in exclude_sectors
            and (keep is None or keep(md.fields[i]))]
    if yfam is not None and yfam[1].shape[1] == 0:          # Y fixed: prefilter
        cand = [i for i in cand if abs(md.fields[i][2] @ yfam[0]) < 1e-9]
    nc = len(cand)
    xs = np.array([md.fields[i][2] for i in cand]) if nc else np.zeros((0, 22))
    brk = roots_to_break(md, rd)
    cover = {tuple(np.abs(xs @ r) > 1e-9) for r in brk}
    if nc == 0 or any(not any(c) for c in cover):
        return FilterResult(False, [], np.zeros(0), 0.0, None, nc, 0)
    nt = 0 if yfam is None else yfam[1].shape[1]
    nv = 2 * nc + 1 + nt                     # n, z, lam, t
    cons = []
    u_a = np.zeros(xs.shape[1]) if md.u_a is None else md.u_a
    aeq = np.zeros((xs.shape[1], nv))
    aeq[:, :nc], aeq[:, 2 * nc] = xs.T, -u_a
    cons.append(LinearConstraint(aeq, 0, 0))
    link = np.zeros((nc, nv))
    link[:, :nc], link[:, nc:2 * nc] = np.eye(nc), -np.eye(nc)
    cons.append(LinearConstraint(link, -np.inf, 0))                     # n <= z
    link2 = np.zeros((nc, nv))
    link2[:, :nc], link2[:, nc:2 * nc] = -np.eye(nc), 1e-2 * np.eye(nc)
    cons.append(LinearConstraint(link2, -np.inf, 0))                    # z => n >= 1e-2
    for c in cover:
        r = np.zeros(nv)
        r[nc:2 * nc] = c
        cons.append(LinearConstraint(r.reshape(1, -1), 1, np.inf))
    bad = G.bad_pairs(md, cand) if f_flat else set()
    pos = {c: j for j, c in enumerate(cand)}
    for i, j in bad:
        r = np.zeros(nv)
        r[nc + pos[i]] += 1
        r[nc + pos[j]] += 1
        cons.append(LinearConstraint(r.reshape(1, -1), -np.inf, 1))      # i == j: z_i = 0
    if max_support is not None:
        r = np.zeros(nv)
        r[nc:2 * nc] = 1
        cons.append(LinearConstraint(r.reshape(1, -1), -np.inf, max_support))
    if nt:
        y0, nn = yfam
        big = 50.0
        v0 = xs @ y0
        vt = xs @ nn                                                     # nc x nt
        for j in range(nc):                                              # |v0 + vt t| <= M(1-z)
            r = np.zeros(nv)
            r[nc + j] = big
            r[2 * nc + 1:] = vt[j]
            cons.append(LinearConstraint(r.reshape(1, -1), -np.inf, big - v0[j]))
            r2 = np.zeros(nv)
            r2[nc + j] = big
            r2[2 * nc + 1:] = -vt[j]
            cons.append(LinearConstraint(r2.reshape(1, -1), -np.inf, big + v0[j]))
    c = np.zeros(nv)
    c[nc:2 * nc] = 1
    lo = np.r_[np.zeros(2 * nc), -1e3 if sign <= 0 else 0.0, -10 * np.ones(nt)]
    hi = np.r_[np.ones(2 * nc), 1e3 if sign >= 0 else 0.0, 10 * np.ones(nt)]
    integ = np.r_[np.zeros(nc), np.ones(nc), 0, np.zeros(nt)]
    res = milp(c, constraints=cons, bounds=Bounds(lo, hi), integrality=integ,
               options={"time_limit": time_limit})
    if res.x is None or res.status not in (0,):
        return FilterResult(False, [], np.zeros(0), 0.0, None, nc, len(bad))
    z = res.x[nc:2 * nc] > 0.5
    sup = [cand[j] for j in range(nc) if z[j]]
    y = None
    if nt:
        y = yfam[0] + yfam[1] @ res.x[2 * nc + 1:]
    elif yfam is not None:
        y = yfam[0]
    return FilterResult(True, sup, res.x[:nc][z], float(res.x[2 * nc]), y, nc, len(bad))


def check_support(md: Model, rd: Reading, sup: list, y=None) -> dict:
    """Independent check of a support: unbroken roots inside the visible factors (must be the H
    roots), cubic F-terms among the support, Y on the support, and the D-flat LP on it alone."""
    from scipy.optimize import linprog
    xs = np.array([md.fields[i][2] for i in sup])
    hp = a14._span_projector(rd.h_roots())
    vis_unbroken = [r for r in md.s.roots if factor_of(md, r) in rd.visible
                    and np.all(np.abs(xs @ r) < 1e-9)]
    extra = [r for r in vis_unbroken if np.linalg.norm(hp @ r - r) > 1e-9]
    ft = [(i, j) for a, i in enumerate(sup) for j in sup[a:]
          if any(G.cubic_allowed(md.fields[i], md.fields[j], f) for f in md.fields
                 if np.linalg.norm(md.fields[i][2] + md.fields[j][2] + f[2]) < 1e-9)]
    u_a = np.zeros(xs.shape[1]) if md.u_a is None else md.u_a
    a_eq = np.hstack([xs.T, -u_a.reshape(-1, 1)])
    r = linprog(np.zeros(len(sup) + 1), A_eq=a_eq, b_eq=np.zeros(xs.shape[1]),
                bounds=[(1e-2, None)] * len(sup) + [(None, None)], method="highs")
    return {"vis_unbroken": len(vis_unbroken), "extra_unbroken": len(extra), "f_terms": ft,
            "d_flat": r.status == 0,
            "y_on_support": None if y is None else float(np.max(np.abs(xs @ y)))}


# ================================================================ hypercharge families


def hypercharge_space(md: Model, rd: Reading, touch_hidden: bool = False) -> np.ndarray:
    """Orthonormal columns spanning the hypercharges worth trying: the commutant C of H inside
    the Cartan of the visible factors, plus the projections of every visible-charged chiral
    superfield on the U(1) directions (and on the hidden Cartans if touch_hidden). Components
    outside this span change Y only on fields that are blind to the visible factors (SM
    singlets), so dropping them loses no Standard-Model solution and no breaking vev."""
    vis = np.vstack([md.grp.factors[i][1] for i in rd.visible])
    cvis = a14._span_projector(vis) @ (np.eye(vis.shape[1]) - a14._span_projector(rd.h_roots()))
    vpr = a14._span_projector(vis)
    hid = [md.grp.factors[i][2] for i in range(len(md.grp.factors)) if i not in rd.visible]
    out = md.grp.u1.T @ md.grp.u1 + (sum(hid) if (touch_hidden and hid) else 0)
    w = [out @ x for _k, _q, x in md.fields if np.linalg.norm(vpr @ x) > 1e-9]
    cols = np.hstack([a14._span_basis(cvis), np.array(w).T])
    return _orth(cols)


def _orth(cols: np.ndarray) -> np.ndarray:
    u, sv, _ = np.linalg.svd(cols, full_matrices=False)
    return u[:, sv > 1e-9]


def _charge_tree(items: list, dim: int, cap: int = 20000) -> list[tuple]:
    """Leaves (rows, c) of the tree that assigns each item (row r, allowed values) one allowed
    value of r.c, solving the linear system as it goes (front_a14.hypercharge_search)."""
    leaves: list = []

    def fit(rows, rhs):
        am = np.array(rows)
        c = np.linalg.lstsq(am, np.array(rhs), rcond=None)[0]
        return c if np.allclose(am @ c, rhs, atol=1e-9) else None

    def ok(r, c, al):
        return min(abs(float(r @ c) - w) for w in al) < 1e-9

    def dfs(i, rows, rhs, c, rank):
        if c is None or len(leaves) > cap:
            return
        if i == len(items) or rank == dim:
            if all(ok(r, c, al) for _g, r, al in items[i:]):
                leaves.append((rows, c))
            return
        _g, r, al = items[i]
        nr = (np.linalg.matrix_rank(np.vstack(rows + [r]), tol=1e-9) if rows
              else int(np.linalg.norm(r) > 1e-9))
        if nr == rank:
            if ok(r, c, al):
                dfs(i + 1, rows, rhs, c, rank)
            return
        for w in al:
            dfs(i + 1, rows + [r], rhs + [w], fit(rows + [r], rhs + [w]), rank + 1)

    dfs(0, [], [], np.zeros(dim), 0)
    if len(leaves) > cap:
        raise RuntimeError("charge tree larger than cap: the leaf list would be truncated")
    return leaves


def hypercharges(md: Model, rd: Reading, touch_hidden: bool = False) -> list[dict]:
    """Every Y in hypercharge_space under which each net chiral multiplet has a Standard-Model
    charge or one of the usual vector-like exotic charges: (3,2) 1/6 or -5/6, (3,1) 2/3, -1/3
    or 1/6 (conjugates opposite), colourless doublets +-1/2 or 0, colourless singlets 0, +-1/2,
    +-1 (colour orientation tq = 1 and 2; front_a14.hypercharge_search's tree, extended). Each
    leaf is the affine family {y0 + N t}; 'families' flags the leaves whose y0 gives exactly
    three families. Returns [{'y0', 'N', 'kY', 'families', 'tq'}]."""
    bas = hypercharge_space(md, rd, touch_hidden)
    net = a14.total_net(md.s)
    a1, a2 = rd.colour
    xs = [np.array(k, dtype=float) / SCALE for k in sorted(net)]
    out, seen = [], set()
    for tq in (1, 2):
        items = []
        for x in xs:
            t = int(round(float(x @ (a1 + 2 * a2)))) % 3
            d = abs(int(round(float(x @ rd.b)))) == 1
            sg = 1 if t == tq else -1
            if t:
                al = tuple(sg * v for v in ((1 / 6, -5 / 6) if d else (2 / 3, -1 / 3, 1 / 6)))
            else:
                al = (0.5, -0.5, 0.0) if d else (0.0, 1.0, -1.0, 0.5, -0.5)
            items.append(((0 if d else 1) if t else (2 if d else 3), x @ bas, al))
        items.sort(key=lambda it: it[0])
        for rows, c in _charge_tree(items, bas.shape[1]):
            y0 = bas @ c
            key = tuple(np.round(y0, 6))
            if key in seen:
                continue
            seen.add(key)
            m = np.vstack([np.array(rows).reshape(-1, bas.shape[1]), np.zeros((1, bas.shape[1]))])
            _u, sv, vt = np.linalg.svd(m)
            rank = int((sv > 1e-9).sum())
            out.append({"y0": y0, "N": bas @ vt[rank:].T, "tq": tq,
                        "kY": float(2 * y0 @ y0), "families": families_ok(md, rd, y0)})
    return out


def families_ok(md: Model, rd: Reading, y: np.ndarray) -> bool:
    """Exactly three net SM families and no chiral exotic anywhere (singlets with Y != 0
    included) under y (front_a18.sm_net with the reading's colour and SU(2)_L)."""
    net = a14.total_net(md.s)
    return any(G.sm_net(net, y, rd, t) == G.FAMILIES for t in (1, 2))


def colourless_fractional(md: Model, rd: Reading, y: np.ndarray) -> int:
    """Colourless chiral superfields (full spectrum) with non-integer Q = T3 + Y."""
    allst = Counter()
    for _k, _q, x in md.fields:
        allst[tuple(np.rint(x * SCALE).astype(int))] += 1
    cpr = a14._span_projector(np.array(rd.colour))
    return F.fractional_colourless(allst, y, cpr, rd.b, [])[0]


# ================================================================ R1901: the hypercharge leak lemma


def stuck_roots(md: Model, rd: Reading, y: np.ndarray) -> int:
    """Number of root pairs of the visible factors outside H that lie in span(H roots, Y).
    Lemma (R1901): a vev on a weight x with x orthogonal to the H roots and to Y (an H-singlet
    with Y = 0) is orthogonal to that whole span, so these roots survive every such vev. With no
    adjoint (no weight-0 components), they can never be broken: the reading is dead for this Y.
    If Y has a component outside the Cartan of the visible factors (U(1)s or hidden factors), the
    span contains no visible root outside H and the count is 0 ("Y must leak")."""
    hy = a14._span_projector(np.vstack([rd.h_roots(), y]))
    return sum(1 for r in roots_to_break(md, rd) if np.linalg.norm(hy @ r - r) < 1e-9)


def leak(md: Model, rd: Reading, y: np.ndarray) -> float:
    """2 |Y - P_vis Y|^2: the part of k_Y = 2|Y|^2 carried outside the visible factors."""
    vis = np.vstack([md.grp.factors[i][1] for i in rd.visible])
    out = y - a14._span_projector(vis) @ y
    return float(2 * out @ out)


# ================================================================ R1905: cubic Yukawas of a reading


SM_TYPES = {"Q": ("3", "2", 1 / 6), "uc": ("3b", "1", -2 / 3), "dc": ("3b", "1", 1 / 3),
            "L": ("1", "2", -1 / 2), "ec": ("1", "1", 1.0), "Hu": ("1", "2", 1 / 2)}


def sm_multiplets(md: Model, rd: Reading, y: np.ndarray) -> dict:
    """{SM type: [(sector, [field indices of one H-multiplet])]} over the full spectrum, colour
    orientation fixed by the (3,2) with Y = 1/6. H_d has the quantum numbers of L."""
    a1, a2 = rd.colour
    hp = a14._span_projector(rd.h_roots())

    def lab(x, tq):
        t = int(round(float(x @ (a1 + 2 * a2)))) % 3
        d = abs(int(round(float(x @ rd.b)))) == 1
        return ({tq: "3", 3 - tq: "3b", 0: "1"}[t], "2" if d else "1",
                round(float(x @ y) * 36) / 36)
    tq = next(t for t in (1, 2) if any(lab(x, t) == ("3", "2", 1 / 6) for _k, _q, x in md.fields))
    groups: dict = {}
    for i, (k, qb, x) in enumerate(md.fields):
        groups.setdefault((k, qb, G._key(x - hp @ x)), []).append(i)
    out: dict = {t: [] for t in SM_TYPES}
    for (k, _qb, _x), idx in groups.items():
        lb = lab(md.fields[idx[0]][2], tq)
        for t, v in SM_TYPES.items():
            if lb == (v[0], v[1], round(v[2] * 36) / 36):
                out[t].append((k, idx))
    return out


def cubic_yukawa_terms(md: Model, mult: dict, a: str, b: str, c: str) -> list[tuple]:
    """[(i, j, l)] multiplet indices of types a, b, c with an allowed cubic coupling."""
    out = []
    for i, (_ka, ia) in enumerate(mult[a]):
        for j, (_kb, ib) in enumerate(mult[b]):
            for m, (_kc, ic) in enumerate(mult[c]):
                if any(G.cubic_allowed(md.fields[p], md.fields[q], md.fields[r])
                       for p in ia for q in ib for r in ic
                       if np.linalg.norm(md.fields[p][2] + md.fields[q][2]
                                         + md.fields[r][2]) < 1e-9):
                    out.append((i, j, m))
    return out


# ================================================================ R1900: the survey of one reading


GUT_TYPES = ("A4", "A5", "A6", "A7", "A8", "D5", "D6", "D7", "E6")


def readings(md: Model, trinification: bool = False) -> dict:
    """{name: Reading}: one GUT reading per factor of GUT type (colour and SU(2)_L inside it)
    and, with trinification, every ordered pair (colour A2, weak A2) of the same lattice block
    (front_a17's readings, SU(2)_L = first simple root of the weak factor)."""
    out = {}
    fac = md.grp.factors
    for i, (typ, _s, _p) in enumerate(fac):
        if typ in GUT_TYPES:
            out[f"{typ}#{i}"] = gut_reading(md, i)
    if trinification:
        for ci, (tc, sc, _) in enumerate(fac):
            for wi, (tw, sw, _) in enumerate(fac):
                if (ci != wi and tc == tw == "A2"
                        and F.block_of(md.e, sc) == F.block_of(md.e, sw)):
                    out[f"A2#{ci}xA2#{wi}"] = reading(md, sc[0], sc[1], sw[0])
    return out


def survey(md: Model, rd: Reading) -> dict:
    """Stage A (no hypercharge; D only and D + cubic F) and, for every three-family
    hypercharge, k_Y, stuck roots (R1901), the leak, fractional colourless states and stage B
    (D only, D + F; minimal support size or None)."""
    def size(r):
        return len(r.support) if r.feasible else None
    out = {"A_D": size(breaking_filter(md, rd, f_flat=False)),
           "A_DF": size(breaking_filter(md, rd, f_flat=True)), "Y": []}
    for h in hypercharges(md, rd):
        if not h["families"]:
            continue
        yf = (h["y0"], h["N"])
        rd_ = breaking_filter(md, rd, f_flat=False, yfam=yf)
        rf = breaking_filter(md, rd, f_flat=True, yfam=yf)
        out["Y"].append({"kY": round(h["kY"] * 6) / 6, "stuck": stuck_roots(md, rd, h["y0"]),
                         "leak": round(leak(md, rd, h["y0"]) * 6) / 6,
                         "frac": colourless_fractional(md, rd, h["y0"]),
                         "B_D": size(rd_), "B_DF": size(rf),
                         "families_after": rf.feasible and families_ok(md, rd, rf.y),
                         "support_sectors": sorted(md.fields[i][0] for i in rf.support),
                         "y": rf.y if rf.feasible else h["y0"]})
    return out


# ================================================================ R1908: invariants versus W


def visible_cubic_invariants(md: Model, idx: list[int]) -> Counter:
    """{(sorted sectors, allowed in W, all three q_b equal): number} over the gauge-invariant
    cubic monomials (left weights adding to 0) of distinct chiral-superfield weights charged
    under the factors idx (weights with equal (sector, q_b, x) counted once). In every model
    computed, such a monomial is a W-term exactly when its fields are not all in one plane
    (R1908)."""
    prs = [md.grp.factors[i][2] for i in idx]
    uniq: dict = {}
    for i, (k, qb, x) in enumerate(md.fields):
        if any(np.linalg.norm(p @ x) > 1e-9 for p in prs):
            uniq.setdefault((k, qb, G._key(x)), i)
    ids = list(uniq.values())
    by: dict = {}
    for i in ids:
        by.setdefault(G._key(md.fields[i][2]), []).append(i)
    out: Counter = Counter()
    for a, i in enumerate(ids):
        for j in ids[a:]:
            for m in by.get(G._key(-md.fields[i][2] - md.fields[j][2]), []):
                if m < j:
                    continue
                f = (md.fields[i], md.fields[j], md.fields[m])
                out[(tuple(sorted(t[0] for t in f)), G.cubic_allowed(*f),
                     f[0][1] == f[1][1] == f[2][1])] += 1
    return out
