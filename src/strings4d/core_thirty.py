"""R600-: exact floor of k_Y with true signed indices (core-30, debate #529 task 2).

Author: opus-5.5-high (2026-12-16). Note: notes/core-30.md. Only the primes 2 and 3.

Problem. At a frozen point (spectrum of chiral weight states, gauge algebra g0) a hypercharge is
a Cartan direction c that commutes with colour su(3) and weak su(2)_L (alpha . c = 0 for their
roots) and, by default, is orthogonal to the anomalous U(1) (Tr Y = t_A . c = 0). Its
normalisation is k_Y = c^T M c (M: invariant form, roots of length 2, so that the SU(5)
hypercharge has k_Y = 5/3). The true signed SM index (R501) of a multiplet type X (Q, u^c, d^c,
L, e^c with charge y_X) is

    n_X(c) = #{colour x su(2)_L multiplets of type X with charge y_X}
             - #{multiplets of the conjugate type with charge -y_X}.

We want  floor_f = inf { k_Y(c) : n_X(c) >= f for all five X }  exactly, with no caps.

Reduction to flats (exact). Write E(c) for the set of multiplet equalities "charge = SM value"
(positive ones and conjugate ones) that hold at c. The index at c depends only on E(c). For a
set S of equalities let A_S be the affine set where they hold and cl(S) the equalities that hold
on all of A_S. Generic points of A_S satisfy exactly cl(S), and inf_{A_S} k = price(S) =
min_{A_S} k (a convex quadratic). So floor_f = min { price(S) : S = cl(S), index(S) >= f }.

Branch and bound (complete). Start from the fixed constraints (commutation, Tr Y = 0). At a node
with equality set S:
  * prune if price(S) >= incumbent (price only grows with S, R580);
  * if index(cl S) < f for some type X: every valid flat T containing cl(S) has a positive
    equality of type X outside cl(S) (it needs n_X >= f, and cl(S) already contains all the
    conjugate equalities of T that lie in cl(S)). Branch on each such candidate a_1, ..., a_m
    (sorted by price); in branch a_i the earlier a_j (j < i) are excluded from later
    branching (the valid flats containing one of them were covered by branch a_j);
  * optional charge quantisation (light-charge condition): every listed state must have
    Q_em + triality/3 integer; while some listed state has a charge that is not fixed on A_S,
    branch on its integer values (finitely many below the incumbent); a fixed charge that is not
    allowed prunes the node;
  * otherwise S is a valid flat: record price(S).

Search arithmetic: floating point with an orthonormal update (dimension <= 21); a node is pruned
only if its price exceeds the incumbent by more than PRUNE_TOL (so a better flat could be missed
only if two prices differed by less than 1e-9). The best flat is then recomputed in exact
rational arithmetic (price, index, quantisation), and its minimiser is tested for genericity
(whether the infimum is attained).

Points (frozen spectra already in the repo):
  * "E7": the E7 point of the balanced Z6-II form 1^7 2^-5 3^-5 6^7 (core-26/28), charge rows
    in a rational basis of the Cartan, metric K (core_twentyeight_e7.json);
  * core_twenty-format points: Z6-I su(4)_1 point (core-22/25), Z6-II Pati-Salam points c52,
    c33, c48 (core-27): weights in f-coordinates, charge = w . c with c = G^-1 y, metric
    M = 2 fgram. Colour = an A2 inside the su(4) factor, su(2)_L = a level-1 su(2) factor.
"""

from __future__ import annotations

import itertools
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

F = Fraction
HERE = Path(__file__).parent
PRUNE_TOL = 1e-9
EPS = 1e-10
QUANT_CAP = 40    # quantised searches look for k_Y below this (reported if nothing is found)

# SM types: (colour hw (p, q), su(2) hw label, Y). The conjugate type has colour (q, p) and -Y.
SM = {"Q": ((1, 0), 1, F(1, 6)), "u": ((0, 1), 0, F(-2, 3)), "d": ((0, 1), 0, F(1, 3)),
      "L": ((0, 0), 1, F(-1, 2)), "e": ((0, 0), 0, F(1))}
TYPES = tuple(SM)


# ------------------------------------------------------------------------------ exact algebra


def _q(x) -> F:
    return x if isinstance(x, F) else F(str(x))


def nullspace(rows: list, n: int) -> list:
    """Rational basis (list of column vectors) of {x in Q^n : r . x = 0 for r in rows}."""
    if not rows:
        return [[F(int(i == j)) for i in range(n)] for j in range(n)]
    m = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in rows])
    out = []
    for v in m.nullspace():
        den = sp.ilcm(*[sp.fraction(x)[1] for x in v])
        out.append([F(str(x * den)) for x in v])
    return out


def _dot(a, b) -> F:
    return sum((x * y for x, y in zip(a, b, strict=True)), F(0))


def exact_price(rows: list, vals: list, metric: list) -> tuple:
    """min x^T M x subject to rows . x = vals, exactly: (price, x) or (None, None)."""
    n = len(metric)
    if not rows:
        return F(0), [F(0)] * n
    mi = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in metric]).inv()
    a = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in rows])
    q = sp.Matrix([sp.Rational(str(v)) for v in vals])
    h = a * mi * a.T
    # a solution of h l = q (h is psd; consistent iff some x exists)
    try:
        sol, params = h.gauss_jordan_solve(q)
    except ValueError:
        return None, None
    sol = sol.subs({p: 0 for p in params})
    x = mi * a.T * sol
    if a * x != q:
        return None, None
    pr = (x.T * sp.Matrix([[sp.Rational(str(v)) for v in r] for r in metric]) * x)[0, 0]
    return F(str(pr)), [F(str(v)) for v in x]


# ------------------------------------------------------------------------------- the points


@dataclass
class Point:
    """A frozen point reduced to the hypercharge problem.

    rows: x-space charge rows of the colour x su(2)_L multiplets; mults: their kind
    ((p, q), n) and multiplicity; metric: k = x^T metric x; fixed: rows that must vanish (Tr Y);
    quant: indices of multiplets (with their (p, q), n) whose electric charge must be allowed."""

    name: str
    metric: list
    mults: list = field(default_factory=list)   # [(hw (p, q), n, row (tuple of F), count)]
    fixed: list = field(default_factory=list)   # rows r with r . x = 0
    quant: list = field(default_factory=list)   # indices into mults (hidden singlets)
    info: dict = field(default_factory=dict)


def _peel(groups: dict) -> list:
    """groups: key -> Counter of ((p, q), n) colour x su(2) labels. Returns [(key, hw, count)]."""
    from strings4d import core_twentytwo as c22

    out = c22._su3_hw_peel(groups)
    return [(k, (p, q), n, m) for ((p, q), n, k), m in out.items()]


def _reduce(name: str, weights: list, metric_c: list, roots: list, ta: tuple,
            hidden_ok: list, tr_zero: bool, info: dict) -> Point:
    """weights: [(row in c-coords, (p, q), n, sector key)]; x-space = null(roots)."""
    n = len(metric_c)
    basis = nullspace(roots, n)                    # columns b_j: c = sum x_j b_j
    d = len(basis)
    mx = [[sum((basis[i][a] * metric_c[a][b] * basis[j][b] for a in range(n) for b in range(n)
                if basis[i][a] and basis[j][b]), F(0)) for j in range(d)] for i in range(d)]

    def red(w):
        return tuple(_dot(w, b) for b in basis)

    groups: dict = defaultdict(Counter)
    hid: dict = {}
    for (w, pq, nl, key), ok in zip(weights, hidden_ok, strict=True):
        r = red(w)
        groups[(key, r)][(pq, nl)] += 1
        hid[(key, r)] = hid.get((key, r), True) and ok
    pt = Point(name, mx, info=dict(info, dim=d))
    merged: Counter = Counter()
    hmerged: dict = {}
    for (key, r), hw, nl, m in _peel(groups):
        merged[(hw, nl, r)] += m
        hmerged[(hw, nl, r)] = hmerged.get((hw, nl, r), True) and hid[(key, r)]
    for i, ((hw, nl, r), m) in enumerate(sorted(merged.items())):
        pt.mults.append((hw, nl, r, m))
        if hmerged[(hw, nl, r)]:
            pt.quant.append(i)
    if tr_zero:
        t = red(ta)
        if any(t):
            pt.fixed.append(t)
    return pt


def e7_point(tr_zero: bool = True) -> Point:
    """The E7 point of core-28 (frozen spectrum core_twentyeight_e7.json)."""
    from strings4d import core_twentyeight as c28

    raw = json.loads(c28.DATA.read_text())
    d = c28.data()
    kq = [[F(x) for x in row] for row in raw["kform"]]
    roots = [[F(x) for x in a] for f in (c28.COLOUR, c28.SU2L) for a in raw["roots"][f]]
    hidden = [f for f in range(len(raw["roots"])) if f not in (c28.COLOUR, c28.SU2L)]
    ws, ok = [], []
    for i, lab in enumerate(d["labels"]):
        col, su2 = lab[c28.COLOUR], lab[c28.SU2L]
        ws.append((d["Rq"][i], tuple(col), su2[0], (int(d["sector"][i]), int(d["plane"][i]))))
        ok.append(all(all(x == 0 for x in lab[f]) for f in hidden))   # minuscule irreps only
    ta = tuple(sum((r[j] for r in d["Rq"]), F(0)) for j in range(21))
    return _reduce("E7", ws, kq, roots, ta, ok, tr_zero,
                   {"source": "core_twentyeight_e7.json", "states": len(ws)})


CT_POINTS = {
    # name: (json file, su(4) factor, su(2)_L factor)
    "su4-Z6I": ("core_twentytwo_point_e7.json", 1, 2),
    "c52": ("core_twentyseven_point_ps.json", 0, 2),
    "c33": ("core_twentyseven_point_ps2.json", 0, 1),
    "c48": ("core_twentyseven_point_ps3.json", 2, 1),
}


def ct_point(name: str, tr_zero: bool = True, su2l: int | None = None,
             a3_index: int = 0, su4: int | None = None) -> Point:
    """A core_twenty-format frozen point: colour = the a3_index-th A2 of roots inside the su(4)
    factor, su(2)_L = factor su2l (default: the one of core-25/27)."""
    from strings4d import core_twenty as ct
    from strings4d import core_twentytwo as c22

    fn, i4, il = CT_POINTS[name]
    il = il if su2l is None else su2l
    i4 = i4 if su4 is None else su4
    c22.use_point(HERE / fn)
    if hasattr(c22.su3_embeddings, "cache_clear"):
        c22.su3_embeddings.cache_clear()
    pb = ct.point_b()
    fr = ct.factor_roots()
    g = [[F(str(x)) for x in row] for row in pb["fgram"].tolist()]
    metric = [[2 * x for x in row] for row in g]
    a3 = [s for s in c22.su3_embeddings() if s[2] == i4][a3_index]
    a, b = a3[0][0], a3[1][0]
    al = pb["factors"][il]["simple"][0]
    colour_roots = {r for r in fr[i4] if ct.ip(r, a) or ct.ip(r, b) or r in (a, b)}
    hidden_roots = [r for f, rs in enumerate(fr) if f != il for r in rs
                    if ct.ip(r, a) == 0 and ct.ip(r, b) == 0 and r not in colour_roots]
    ws, ok = [], []
    present = {(s[0], s[1], s[2]) for s in pb["states"]}
    for w, t, rb in pb["states"]:
        p = int(2 * ct.ip(w, a) / ct.ip(a, a))
        q = int(2 * ct.ip(w, b) / ct.ip(b, b))
        nl = int(2 * ct.ip(w, al) / ct.ip(al, al))
        ws.append((w, (p, q), nl, (t, rb)))
        # hidden singlet: orthogonal to every hidden root and no neighbour at w +- alpha
        sing = all(ct.ip(w, r) == 0 for r in hidden_roots) and not any(
            (tuple(x + y for x, y in zip(w, r, strict=True)), t, rb) in present
            for r in hidden_roots)
        ok.append(sing)
    roots = [list(a), list(b), list(al)]
    ta = tuple(sum((s[0][j] for s in pb["states"]), F(0)) for j in range(len(g)))
    tag = name if (su4, su2l) == (None, None) else f"{name}[{i4},{il}]"
    return _reduce(tag, ws, metric, roots, ta, ok, tr_zero,
                   {"source": fn, "states": len(ws), "su4": i4, "su2L": il,
                    "a3_index": a3_index,
                    "factors": [f["type"] for f in pb["factors"]]})


def conjugate(pt: Point) -> Point:
    """Same point read CP-conjugated (colour labels swapped): families of the other chirality."""
    q = Point(pt.name + "*", pt.metric, fixed=pt.fixed, quant=list(pt.quant),
              info=dict(pt.info, conjugated=True))
    q.mults = [((hw[1], hw[0]), nl, tuple(-x for x in r), m) for hw, nl, r, m in pt.mults]
    return q


# ------------------------------------------------------------------------- the search tables


def candidates(pt: Point) -> dict:
    """For each SM type: positive equalities [(mult index, value)] and conjugate ones."""
    pos: dict = {t: [] for t in TYPES}
    neg: dict = {t: [] for t in TYPES}
    for i, (hw, nl, _, _) in enumerate(pt.mults):
        for t, (col, n, y) in SM.items():
            if nl != n:
                continue
            if hw == col:
                pos[t].append((i, y))
            if hw == (col[1], col[0]):
                neg[t].append((i, -y))
    return {"pos": pos, "neg": neg}


def allowed_charge(hw: tuple, nl: int) -> tuple:
    """Y values allowed by charge quantisation: Q_em + triality/3 in Z for every state, i.e.
    Y + nl/2 + (p + 2q)/3 in Z. Returns (offset, 1): allowed Y = offset + integer."""
    p, q = hw
    off = -(F(nl, 2) + F(p + 2 * q, 3))
    return off - math.floor(off), 1


class _State:
    """Orthonormal (in the metric) update of the min-norm point of an affine set."""

    def __init__(self, chol_inv: np.ndarray):
        self.li = chol_inv
        self.e: list = []
        self.z = np.zeros(chol_inv.shape[0])
        self.price = 0.0

    def copy(self) -> _State:
        s = _State.__new__(_State)
        s.li, s.e, s.z, s.price = self.li, list(self.e), self.z.copy(), self.price
        return s

    def residual(self, v: np.ndarray) -> np.ndarray:
        r = v.copy()
        for e in self.e:
            r -= (e @ r) * e
        for e in self.e:     # re-orthogonalise once
            r -= (e @ r) * e
        return r

    def trial(self, v: np.ndarray, q: float) -> float | None:
        """Price after adding v . z = q (None if inconsistent)."""
        r = self.residual(v)
        nr = float(r @ r)
        gap = q - float(v @ self.z)
        if nr <= EPS * max(1.0, float(v @ v)):
            return self.price if abs(gap) < 1e-7 else None
        return self.price + gap * gap / nr

    def add(self, v: np.ndarray, q: float) -> bool:
        r = self.residual(v)
        nr = float(r @ r)
        gap = q - float(v @ self.z)
        if nr <= EPS * max(1.0, float(v @ v)):
            return abs(gap) < 1e-7
        e = r / math.sqrt(nr)
        self.z = self.z + (gap / math.sqrt(nr)) * e
        self.e.append(e)
        self.price += gap * gap / nr
        return True

    def fixed_value(self, v: np.ndarray) -> float | None:
        r = self.residual(v)
        if float(r @ r) <= EPS * max(1.0, float(v @ v)):
            return float(v @ self.z)
        return None


class _ExactState:
    """Same update in exact rational arithmetic, in the dual picture: rows v act by
    h(u, v) = u . M^-1 v; the minimiser is x = M^-1 w, w = sum lambda_k e_k (e_k orthogonal
    under h); price = x^T M x."""

    def __init__(self, n: int):
        self.e: list = []        # (e, M^-1 e, h(e, e))
        self.w_dual = [F(0)] * n  # M^-1 w = the minimiser x
        self.price = F(0)

    def copy(self) -> _ExactState:
        s = _ExactState.__new__(_ExactState)
        s.e, s.w_dual, s.price = list(self.e), list(self.w_dual), self.price
        return s

    def _res(self, v):
        r, rd = list(v[0]), list(v[1])
        for e, ed, ne in self.e:
            c = _dot(r, ed) / ne
            if c:
                r = [a - c * b for a, b in zip(r, e, strict=True)]
                rd = [a - c * b for a, b in zip(rd, ed, strict=True)]
        return r, rd, _dot(r, rd)

    def trial(self, v, q):
        _, _, nr = self._res(v)
        gap = F(q) - _dot(v[0], self.w_dual)
        if nr == 0:
            return self.price if gap == 0 else None
        return self.price + gap * gap / nr

    def add(self, v, q) -> bool:
        r, rd, nr = self._res(v)
        gap = F(q) - _dot(v[0], self.w_dual)
        if nr == 0:
            return gap == 0
        lam = gap / nr
        self.w_dual = [a + lam * b for a, b in zip(self.w_dual, rd, strict=True)]
        self.e.append((r, rd, nr))
        self.price += gap * gap / nr
        return True

    def fixed_value(self, v):
        _, _, nr = self._res(v)
        return _dot(v[0], self.w_dual) if nr == 0 else None


def floor(pt: Point, families: int = 3, quant: str | None = None, ub: float = math.inf,
          max_nodes: int | None = None, exact: bool = False, need: tuple = TYPES,
          extra: tuple = ()) -> dict:
    """Exact minimum of k_Y over flats with all five true indices >= families.

    quant: None (no charge condition), "leptons" (hidden-singlet colour singlets: Q_em in Z) or
    "all" (hidden singlets, colour triplets included: Q_em + triality/3 in Z).
    need: the SM types whose index must reach `families` (default all five; a subset gives the
    price of fitting only those types, the "budget" language of R582).
    extra: equalities (multiplet index, value) imposed from the start (used by quant_floor).
    The direct quantised search branches on charge values and is slow at the E7 point; use
    quant_floor there."""
    cand = candidates(pt)
    if exact:
        mi = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in pt.metric]).inv()
        mif = [[F(str(mi[i, j])) for j in range(mi.cols)] for i in range(mi.rows)]

        def dual(r):
            r = list(r)
            return (r, [_dot(row, r) for row in mif])

        vecs = [dual(r) for _, _, r, _ in pt.mults]
        root = _ExactState(len(pt.metric))
        for r in pt.fixed:
            assert root.add(dual(r), 0)
        ok = all(root.add(vecs[i], F(y)) for i, y in extra)
        tol, num = 0, F

        def eq(a, b):
            return a == b

        def isint(v):
            return v.denominator == 1
    else:
        m = np.array([[float(x) for x in r] for r in pt.metric])
        li = np.linalg.inv(np.linalg.cholesky(m))
        vecs = np.array([[float(x) for x in r] for _, _, r, _ in pt.mults]) @ li.T
        root = _State(li)
        for r in pt.fixed:
            assert root.add(np.array([float(x) for x in r]) @ li.T, 0.0)
        ok = all(root.add(vecs[i], float(y)) for i, y in extra)
        tol, num = PRUNE_TOL, float

        def eq(a, b):
            return abs(a - b) < 1e-7

        def isint(v):
            return abs(v - round(v)) < 1e-7
    qlist = []
    if quant:
        for i in pt.quant:
            hw, nl, _, _ = pt.mults[i]
            if quant == "leptons" and hw != (0, 0):
                continue
            qlist.append(i)
    if quant and ub == math.inf:
        ub = QUANT_CAP
    best = {"price": ub, "S": None}
    stats = Counter()

    def index(st: _State) -> dict:
        out = {}
        for t in TYPES:
            n = 0
            for i, y in cand["pos"][t]:
                v = st.fixed_value(vecs[i])
                if v is not None and eq(v, num(y)):
                    n += pt.mults[i][3]
            for i, y in cand["neg"][t]:
                v = st.fixed_value(vecs[i])
                if v is not None and eq(v, num(y)):
                    n -= pt.mults[i][3]
            out[t] = n
        return out

    def rec(st: _State, S: tuple, excl: frozenset) -> None:
        stats["nodes"] += 1
        if max_nodes and stats["nodes"] > max_nodes:
            raise RuntimeError("node cap")
        if st.price > best["price"] - tol or (exact and st.price >= best["price"]):
            stats["pruned"] += 1
            return
        idx = index(st)
        short = [t for t in need if idx[t] < families]
        if qlist:
            # every fixed listed charge must be allowed; every free one costs at least the
            # cheaper of its two nearest allowed values (a lower bound for the whole subtree)
            worst = None
            for i in qlist:
                hw, nl, _, _ = pt.mults[i]
                off, _ = allowed_charge(hw, nl)
                v = st.fixed_value(vecs[i])
                if v is not None:
                    if not isint(v - num(off)):
                        stats["quant_pruned"] += 1
                        return
                    continue
                c0 = float(_dot(vecs[i][0], st.w_dual)) if exact else float(vecs[i] @ st.z)
                base = math.floor(c0 - float(off))
                lb = min(st.trial(vecs[i], num(off + k)) for k in (base, base + 1))
                if lb > best["price"] - tol or (exact and lb >= best["price"]):
                    stats["quant_pruned"] += 1
                    return
                if worst is None or lb > worst[0]:
                    worst = (lb, i, off, base)
            if worst is not None and not short:
                _, i, off, base = worst
                # allowed values below the incumbent (finite: the price is convex in the
                # value and the incumbent is finite in quantised searches), cheapest first
                vals = []
                for step in (-1, 1):
                    k = base if step < 0 else base + 1
                    while True:
                        p = st.trial(vecs[i], num(off + k))
                        if p is None or p > best["price"] - tol:
                            break
                        vals.append((p, off + k))
                        k += step
                for p, y in sorted(vals):
                    if p > best["price"] - tol:
                        break
                    s2 = st.copy()
                    s2.add(vecs[i], num(y))
                    rec(s2, S + ((i, y),), excl)
                return
        if short:
            opts = {}
            for t in short:
                lst = []
                for i, y in cand["pos"][t]:
                    if (i, y) in excl:
                        continue
                    if st.fixed_value(vecs[i]) is not None:
                        continue    # fixed already (either at y, counted, or elsewhere)
                    p = st.trial(vecs[i], num(y))
                    if p is not None and p <= best["price"] - tol:
                        lst.append((p, i, y))
                opts[t] = sorted(lst)
            t = min(short, key=lambda x: len(opts[x]))
            done = set()
            for p, i, y in opts[t]:
                if p > best["price"] - tol:
                    break
                s2 = st.copy()
                s2.add(vecs[i], num(y))
                rec(s2, S + ((i, y),), excl | done)
                done.add((i, y))
            return
        stats["leaves"] += 1
        if st.price < best["price"] - tol:
            best["price"], best["S"] = st.price, S
            best["index"] = idx

    if ok:
        rec(root, tuple(extra), frozenset())
    out = {"point": pt.name, "families": families, "quant": quant, "nodes": stats["nodes"],
           "leaves": stats["leaves"], "search": best["price"], "S": best["S"],
           "exact_search": exact}
    if best["S"] is not None:
        out.update(verify(pt, best["S"], quant, families))
        out["attained"] = all(out["index_at_minimiser"][t] >= families for t in need)
    return out


def verify(pt: Point, S: tuple, quant: str | None = None, families: int = 3) -> dict:
    """Exact price, minimiser, closure index, quantisation and genericity of a flat S."""
    rows = [list(r) for r in pt.fixed] + [list(pt.mults[i][2]) for i, _ in S]
    vals = [F(0)] * len(pt.fixed) + [F(y) for _, y in S]
    pr, x = exact_price(rows, vals, pt.metric)
    if pr is None:
        return {"exact": None}
    a = sp.Matrix([[sp.Rational(str(v)) for v in r] for r in rows])
    rk = a.rank()

    def forced(r):
        return sp.Matrix.vstack(a, sp.Matrix([[sp.Rational(str(v)) for v in r]])).rank() == rk

    cand = candidates(pt)
    idx, idx_at_min = {}, {}
    for t in TYPES:
        n = n0 = 0
        for sgn, key in ((1, "pos"), (-1, "neg")):
            for i, y in cand[key][t]:
                r = pt.mults[i][2]
                at = _dot(r, x) == y
                if at:
                    n0 += sgn * pt.mults[i][3]
                    if forced(r):
                        n += sgn * pt.mults[i][3]
        idx[t], idx_at_min[t] = n, n0
    qok = None
    if quant:
        qok = True
        for i in pt.quant:
            hw, nl, r, _ = pt.mults[i]
            if quant == "leptons" and hw != (0, 0):
                continue
            off, _ = allowed_charge(hw, nl)
            if not forced(r) or (_dot(r, x) - off).denominator != 1:
                qok = False
    return {"exact": pr, "index": idx, "index_at_minimiser": idx_at_min,
            "attained": min(idx_at_min.values()) >= families, "quant_ok": qok, "x": x}


def light_charges(pt: Point, x: list) -> Counter:
    """Charges of the colour-singlet hidden-singlet multiplets at x: Counter of (n, Y)."""
    out = Counter()
    for i in pt.quant:
        hw, nl, r, m = pt.mults[i]
        if hw == (0, 0):
            out[(nl, _dot(r, x))] += m
    return out


def run_all(points: tuple = ("E7",), fams: tuple = (1, 2, 3), quants: tuple = (None,),
            both: bool = True) -> list:
    """Floors for every point, orientation, family number and quantisation option."""
    out = []
    for name in points:
        pt = e7_point() if name == "E7" else ct_point(name)
        for p in ((pt, conjugate(pt)) if both else (pt,)):
            for f, qu in itertools.product(fams, quants):
                r = floor(p, f, qu)
                out.append(r)
    return out


def anatomy(pt: Point, families: int = 3) -> dict:
    """Floors when only some SM types must reach `families` (float search, exact value of the
    best flat): every single type and every pair. The joint floor minus the largest partial
    floor measures the price of fitting the types together."""
    out = {}
    for k in (1, 2):
        for need in itertools.combinations(TYPES, k):
            r = floor(pt, families, need=need)
            out[need] = r.get("exact")
    return out


def sub_prices(pt: Point, S: tuple) -> dict:
    """Exact price of the equalities of the optimal flat S restricted to each SM type (with the
    fixed rows), as in R582."""
    out = {}
    for t, (col, n, y) in SM.items():
        sub = tuple((i, v) for i, v in S if pt.mults[i][0] == col and pt.mults[i][1] == n
                    and v == y)
        rows = [list(r) for r in pt.fixed] + [list(pt.mults[i][2]) for i, _ in sub]
        vals = [F(0)] * len(pt.fixed) + [F(v) for _, v in sub]
        out[t] = exact_price(rows, vals, pt.metric)[0]
    return out


def quant_floor(pt: Point, families: int = 3, quant: str = "leptons", cap: float = 12.0,
                log: list | None = None) -> dict:
    """Floor with charge quantisation by lattice enumeration (exact reduction).

    The listed (hidden-singlet) multiplets have charge rows spanning a subspace W; pick a basis
    b_1..b_r of them. Quantisation fixes their charges q_j in off_j + Z, and then every listed
    charge (all rows lie in W) and Tr Y. The minimum of k_Y with given q is q^T H^-1 q
    (H = Gram of the b_j in the dual metric), and the total price is at least that. So: enumerate
    the q with q^T H^-1 q below the incumbent (Fincke-Pohst), keep those whose listed charges are
    all allowed (and Tr Y = 0, vev charges 0, when those rows lie in W), and for each run the
    flat search with the b_j fixed. Complete below `cap`."""
    ql = [i for i in pt.quant if quant == "all" or pt.mults[i][0] == (0, 0)]
    rows = [list(pt.mults[i][2]) for i in ql]
    basis: list = []
    for k in range(len(rows)):
        if sp.Matrix([rows[j] for j in basis + [k]]).rank() > len(basis):
            basis.append(k)
    bm = sp.Matrix([[sp.Rational(str(x)) for x in rows[k]] for k in basis])
    # coefficients: every listed row and the Tr row as combinations of the basis rows
    allrows = rows + [list(r) for r in pt.fixed]
    coef = []
    for r in allrows:
        try:
            sol = bm.T.gauss_jordan_solve(sp.Matrix([sp.Rational(str(x)) for x in r]))[0]
        except ValueError:      # a fixed row (Tr Y, a vev) outside W: left to the flat search
            coef.append(None)
            continue
        coef.append([F(str(v)) for v in sol])
    n = len(basis)
    offs = [allowed_charge(*pt.mults[ql[k]][:2])[0] for k in basis]
    roffs = [allowed_charge(*pt.mults[i][:2])[0] for i in ql]
    mi = np.linalg.inv(np.array([[float(x) for x in r] for r in pt.metric]))
    bf = np.array([[float(x) for x in rows[k]] for k in basis])
    qf = np.linalg.inv(bf @ mi @ bf.T)
    rt = np.linalg.cholesky(qf).T
    best = {"price": cap, "S": None, "lattice": 0, "admissible": 0}

    def admissible(q):
        for k, cf in enumerate(coef):
            if cf is None:
                continue
            v = sum((a * b for a, b in zip(cf, q, strict=True)), F(0))
            if k < len(rows):
                if (v - roffs[k]).denominator != 1:
                    return False
            elif v != 0:
                return False
        return True

    def leaf(q):
        best["lattice"] += 1
        if not admissible(q):
            return
        best["admissible"] += 1
        ex = tuple((ql[basis[j]], q[j]) for j in range(n))
        r = floor(pt, families, None, ub=best["price"], extra=ex)
        if log is not None:
            log.append((tuple(q), r.get("exact")))
        if r["S"] is not None and r["exact"] < best["price"]:
            best["price"], best["S"], best["result"] = r["exact"], r["S"], r

    def enum(j, q, partial):
        if j < 0:
            leaf(list(q))
            return
        s = sum(rt[j, k] * float(q[k]) for k in range(j + 1, n))
        rem = float(best["price"]) + 1e-9 - partial
        if rem < 0:
            return
        rad = math.sqrt(rem) / abs(rt[j, j])
        c0 = -s / rt[j, j]
        lo = math.ceil(c0 - rad - float(offs[j]))
        hi = math.floor(c0 + rad - float(offs[j]))
        # cheapest first
        for z in sorted(range(lo, hi + 1), key=lambda z: abs(float(offs[j]) + z - c0)):
            q[j] = offs[j] + z
            t = rt[j, j] * float(q[j]) + s
            enum(j - 1, q, partial + t * t)
        q[j] = F(0)

    enum(n - 1, [F(0)] * n, 0.0)
    out = {"point": pt.name, "families": families, "quant": quant, "cap": cap,
           "rank": n, "lattice_points": best["lattice"], "admissible": best["admissible"],
           "S": best["S"]}
    if best["S"] is not None:
        out.update(verify(pt, best["S"], quant, families))
    return out


# ------------------------------------------------------- D4 + E7 + E8 point (trinification)

TRI_SPECTRUM = HERE.parents[1] / "tests" / "data" / "core_trinification.json"
TRI_DATA = HERE.parents[1] / "tests" / "data" / "core30_trinification.json"


def build_trinification_data() -> dict:
    """The chi-free spectrum of the D4 + E7 + E8 point (core_trinification, ~10 min) together with
    the invariant form (roots of length 2) and the simple roots of g0, all in the rational weight
    basis of core_trinification.real_weights. The frozen core_trinification.json has no metric,
    and a rerun numbers (and conjugates) the three su(3) factors differently, so the metric has to
    come with its own copy of the spectrum (same code, same content up to that relabelling)."""
    from strings4d import core_trinification as tri
    from strings4d import core_twentysix as c26

    tri.levels()          # registers the point's root data (spectrum() needs it first)
    sp_ = tri.spectrum()
    m = sp_["m"]
    w = np.array([mu for s in sp_["cw"] for mu in sp_["cw"][s]], dtype=complex)
    rows: list[int] = []
    for i in range(len(w)):
        if np.linalg.matrix_rank(w[rows + [i]], tol=1e-6) > len(rows):
            rows.append(i)
    binv = np.linalg.inv(w[rows])
    cart = m.ct.gauge_algebra(tri.K)["cartan"]
    bf = c26.invariant_form(m, tri.K)
    g = np.array([[bf(cart[:, i], cart[:, j]) for j in range(cart.shape[1])]
                  for i in range(cart.shape[1])])
    kf = 2 * binv.T @ g @ binv

    def fr(x, d=100000):
        f = F(float(np.real(x))).limit_denominator(d)
        assert abs(float(f) - np.real(x)) < 1e-8 and abs(np.imag(x)) < 1e-8
        return str(f)

    out = tri.to_data(sp_)
    out["labels"] = [[list(x) for x in lb] for lb in out["labels"]]
    out["factors"] = [list(f) for f in out["factors"]]
    out["kform"] = [[fr(x) for x in row] for row in kf]
    out["roots"] = [[[fr(x) for x in (np.array(a) @ binv)] for a in f["simple"]]
                    for f in m.g0_factors(tri.K)["factors"]]
    out["basis_rows"] = rows
    return out


def tri_point(vacuum: bool = False, tr_zero: bool = True, colour: int = 2,
              weak: tuple = (3, 0)) -> Point:
    """The D4 + E7 + E8 point (core-trinification) from core30_trinification.json: colour = the
    su(3) factor `colour`, su(2)_L = the A1 of simple root weak[1] inside the su(3) factor
    weak[0]. In this file the factors are 0: su(6), 1-3: su(3), 4-5: su(2); factor 1 carries the
    six (3, 1, 1), and factors 2 and 3 are the pair with room for three quark doublets (the
    "su(3) 1 and 3" of core-trinification). With vacuum=True, Y must vanish on the three vevs of
    the su(3)^3-keeping FI vacuum (R562: three su(2)_1 doublets, weights 24, 12, 12)."""
    raw = json.loads(TRI_DATA.read_text())
    kq = [[F(x) for x in r] for r in raw["kform"]]
    labs = [tuple(tuple(x) for x in lb) for lb in raw["labels"]]
    qs = [tuple(F(x, 12) for x in r) for r in raw["q12"]]
    wf, wa = weak
    roots = [[F(x) for x in a] for a in raw["roots"][colour]]
    roots.append([F(x) for x in raw["roots"][wf][wa]])
    hidden = [f for f in range(len(raw["factors"])) if f not in (colour, wf)]
    sect = {"untwisted": 0, "theta": 1, "theta2": 2, "theta3": 3, "theta4": 4}
    ws, ok = [], []
    for lb, qq, s in zip(labs, qs, raw["sectors"], strict=True):
        ws.append((qq, tuple(lb[colour]), lb[wf][wa], sect.get(s, s)))
        ok.append(all(not any(lb[f]) for f in hidden))
    ta = tuple(sum((r[j] for r in qs), F(0)) for j in range(len(qs[0])))
    info = {"source": TRI_DATA.name, "states": len(ws), "colour": colour, "weak": weak,
            "vacuum": vacuum}
    tag = f"D4E7E8[{colour},{wf}]" + ("-vac" if vacuum else "")
    pt = _reduce(tag, ws, kq, roots, ta, ok, tr_zero, info)
    if vacuum:
        from strings4d import core_trinification as tri

        q = np.array(raw["q12"], dtype=float) / 12
        s3 = tuple(raw["su3"])
        fi = tri.fi_lp(q, [all(not any(lb[f]) for f in s3) for lb in labs])
        assert fi["feasible"] and len(fi["support"]) == 3
        basis = nullspace(roots, len(kq))
        for i in fi["support"]:
            r = tuple(_dot(qs[i], bv) for bv in basis)
            if any(r):
                pt.fixed.append(r)
        pt.info["vevs"] = fi["support"]
    return pt
