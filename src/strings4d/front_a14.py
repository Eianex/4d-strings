"""Front A-14: what fixes the orientation of colour in the 1/6 sector, and how a full family is
shared between sectors.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-14.md (R1530-...). Issue #605.

Setting as in front_a9 / front_a12: N a Niemeier lattice, w a 6A-shaped Weyl element, F an
A2(2) plane of N^w, L = N ∩ F^perp, Z6-II on the right, shift frame theta = exp(2 pi i V.p).
A 1/6-sector state is a vector x of the coset C = L* - V; it is massless when x^2 = 2, and
every such x counts +1 (its negative, in -C, is the CPT image).

The colour orientation (R1530-R1532). Fix an unbroken SU(3) with simple roots a1, a2 (in L,
a.V integer), P its plane, M = L ∩ P^perp. For x in C let t(x) = x.(a1 + 2 a2) mod 3 be its
triality (1 for a 3, 2 for a 3bar) and x_perp its projection on P^perp. Then

* the triality of x is a function of x_perp: C splits into three classes C_t whose perp
  parts Lambda_t are cosets of one sublattice of M* (``triality_classes``);
* if the SU(3) roots split off L orthogonally (L = A2 + M), the A2 part of x can always be
  moved to 0 and the ground states of C are colour singlets (``su3_is_glued``);
* reality lemma (``reality_witness``): if u is an isometry of P^perp that preserves M and acts
  trivially on M~/M (for instance an element of the Weyl group W(M) of the roots of L
  orthogonal to the SU(3)) with delta = u V_perp + V_perp in M*, then sigma = -u maps Lambda_t
  onto Lambda_{c - t}, c = tau(delta) - 2 s, where s = t(V) and tau(delta) = 3 delta.gamma mod 3
  for a glue vector gamma of L of triality 1. The fixed class is g = 2 c mod 3. If g != 0 the
  other non-zero class -g has the same norms as the singlet class 0, so its states are 2/3
  heavier than singlets of the same perp part: no 3bar (for g = 1) can be a ground state, and
  no massless one exists as long as the coset has no vector of norm 4/3.

The sector split (R1533-...): ``sector_content`` gives the net chiral content of every sector
of a shift-frame engine under one SU(3) and the SU(2)s, with U(1) charges for a hypercharge
search.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from strings4d import front_a9 as a9
from strings4d.front_a3 import _short_shifted

SCALE = a9.SCALE
GRID = 1296                                  # rounding grid for projected vectors (1/1296)
MINUS_ONE = {"E8", "E7", "A1"} | {f"D{n}" for n in range(4, 25, 2)}   # -1 in the Weyl group


def _key(v: np.ndarray) -> tuple:
    return tuple(int(t) for t in np.rint(np.asarray(v) * GRID))


# ================================================================ the coset and its classes


def coset_vectors(e: a9.ShiftEngine, a, bound: float, k: int = 1, mult: int = -1) -> np.ndarray:
    """All vectors of the sector-k coset (P_k + mult V; k = 1: C = L* - V) with norm <= bound,
    in label coordinates (float)."""
    q, g, gi, qgl = e.pre[k]
    h = a9._f(e.v_root(tuple(a)))[0] @ e.h_map
    y = mult * (h @ qgl.T) @ gi
    pts = _short_shifted(g, y, bound + 1e-6)
    if not pts:
        return np.zeros((0, e.amb.shape[1]))
    z = np.array(pts, dtype=float) + y
    return z @ q @ e.amb


def v_label(e: a9.ShiftEngine, a) -> np.ndarray:
    return e.vk_o + np.asarray(a, dtype=float) @ e.kb_o / 6


def lattice_basis(e: a9.ShiftEngine, k: int) -> np.ndarray:
    """Basis of P_k in label coordinates (k = 0: L, k = 1: L*)."""
    q = e.pre[k][0]
    return q @ e.amb


def _plane(a1, a2):
    p = np.array([a1, a2], dtype=float)
    return p, p.T @ np.linalg.inv(p @ p.T) @ p


def triality(x: np.ndarray, a1, a2) -> np.ndarray:
    return np.rint(np.asarray(x) @ (np.asarray(a1) + 2 * np.asarray(a2))).astype(int) % 3


def triality_classes(x: np.ndarray, a1, a2, perp_bound: float) -> list[set]:
    """For the coset vectors x (enough of them: every class member with perp norm <=
    perp_bound must have a representative in x), the sets Lambda_t (t = 0, 1, 2) of perp
    parts with norm <= perp_bound, as rounded keys. Also checks that the triality is a
    function of the perp part."""
    _, pr = _plane(a1, a2)
    perp = x - x @ pr
    t = triality(x, a1, a2)
    out = [set(), set(), set()]
    seen: dict = {}
    for u, tt in zip(perp, t, strict=True):
        k = _key(u)
        assert seen.setdefault(k, tt) == tt
        if u @ u <= perp_bound + 1e-9:
            out[tt].add(k)
    return out


def class_series(classes: list[set], cut: float) -> list[tuple]:
    """Per class: sorted ((36 |u|^2, count)) for |u|^2 <= cut."""
    out = []
    for s in classes:
        c = Counter()
        for k in s:
            u = np.array(k, dtype=float) / GRID
            n = float(u @ u)
            if n <= cut + 1e-9:
                c[round(36 * n)] += 1
        out.append(tuple(sorted(c.items())))
    return out


def class_minima(classes: list[set]) -> list[int | None]:
    """36 x (minimal |u|^2) per class (None if empty within the bound)."""
    out = []
    for s in classes:
        if not s:
            out.append(None)
            continue
        out.append(min(round(36 * float(np.dot(k, k)) / GRID**2) for k in s))
    return out


def su3_is_glued(lb: np.ndarray, a1, a2) -> bool:
    """True when the SU(3) is glued to its commutant in L (some vector of L has triality != 0).
    If not, L = A2 + M and every ground state of C is a colour singlet."""
    return bool(np.any(triality(lb, a1, a2) != 0))


# ================================================================ the reality lemma


def _simple(rs: np.ndarray) -> np.ndarray:
    """Simple roots of a simply-laced root system for a fixed generic functional (the result is a
    basis; which basis is irrelevant for the orbit computations below)."""
    z = np.linspace(1.0, 2.0, rs.shape[1]) + np.arange(rs.shape[1]) * 1e-3
    z = z + 0.123 * np.sin(np.arange(rs.shape[1]) * 1.7)
    pos = rs[rs @ z > 0]
    ks = {_key(p) for p in pos}
    return np.array([r for r in pos if not any(_key(r - p) in ks for p in pos)])


def _orbit_maps(v: np.ndarray, simple: np.ndarray, dim: int, limit: int = 60000) -> dict:
    """{key(w v): word} over the Weyl group orbit of v, where word is the tuple of simple
    reflections (applied right to left) of one w with w v = that point (``_word_matrix``)."""
    seen = {_key(v): ()}
    front = [(v, ())]
    while front:
        nf = []
        for x, word in front:
            for i, r in enumerate(simple):
                y = x - (x @ r) * r
                k = _key(y)
                if k not in seen:
                    seen[k] = (i,) + word
                    nf.append((y, (i,) + word))
        front = nf
        if len(seen) > limit:
            raise ValueError("orbit too large")
    return seen


def _word_matrix(word: tuple, simple: np.ndarray, dim: int) -> np.ndarray:
    m = np.eye(dim)
    for i in reversed(word):
        r = simple[i]
        m = (np.eye(dim) - np.outer(r, r)) @ m
    return m


def _span_basis(rows: np.ndarray) -> np.ndarray:
    """Orthonormal basis (columns) of the span of the rows (SVD; rows may be dependent)."""
    u, sv, _ = np.linalg.svd(np.asarray(rows, float).T, full_matrices=False)
    return u[:, :int((sv > 1e-9 * sv[0]).sum())]


def _span_projector(rows: np.ndarray) -> np.ndarray:
    b = _span_basis(rows)
    return b @ b.T


def _integral(m: np.ndarray, atol: float = 1e-6) -> bool:
    return bool(np.allclose(m, np.rint(m), atol=atol))


def commutant_lattice(e: a9.ShiftEngine, a1, a2) -> np.ndarray:
    """Basis of M = L ∩ P^perp (label coordinates), by LLL on the embedding [N A | I]."""
    lb = lattice_basis(e, 0)
    amat = np.rint(lb @ np.array([a1, a2]).T).astype(int)
    n = len(lb)
    big = 10**6
    rows = [[big * int(amat[i, 0]), big * int(amat[i, 1])] + [int(i == j) for j in range(n)]
            for i in range(n)]
    red = DomainMatrix(rows, (n, n + 2), ZZ).lll().to_Matrix()
    ker = [list(red.row(i))[2:] for i in range(n) if red[i, 0] == 0 and red[i, 1] == 0]
    return np.array(ker, dtype=float) @ lb


def reality_witness(e: a9.ShiftEngine, a, a1, a2, roots_all: np.ndarray | None = None,
                    signs: bool = True, orbit_limit: int = 60000) -> dict | None:
    """Search an isometry u of P^perp for the reality lemma: on each simple component Q_c of the
    roots of L orthogonal to the SU(3), u is an element of W(Q_c) (all of them, up to the class
    of delta_c mod Q_c, when the orbit of V_c has at most orbit_limit points; else -1, which must
    then lie in W(Q_c)) or, if signs and -1 is not in W(Q_c), of -W(Q_c); +-1 on the rootless
    part of P^perp. Conditions checked:
    u M = M, u gamma - gamma in M (trivial on the glue), delta = u V_perp + V_perp in M*.
    Returns {'u', 'delta', 'tau', 's', 'c', 'g', 'kinds'} or None."""
    roots_all = e.roots if roots_all is None else roots_all
    a1, a2 = np.asarray(a1, float), np.asarray(a2, float)
    dim = roots_all.shape[1]
    _, pr = _plane(a1, a2)
    v = v_label(e, a)
    vp = v - pr @ v
    s = int(round(float(v @ (a1 + 2 * a2)))) % 3
    lb = lattice_basis(e, 0)
    ls = lattice_basis(e, 1)
    tri = triality(lb, a1, a2)
    if not np.any(tri):
        return None
    # a vector of L with triality 1
    gamma = lb[int(np.nonzero(tri == 1)[0][0])] if np.any(tri == 1) else -lb[int(
        np.nonzero(tri == 2)[0][0])]
    gp = gamma - pr @ gamma
    mb = commutant_lattice(e, a1, a2)
    rp = roots_all[(np.abs(roots_all @ a1) < 1e-9) & (np.abs(roots_all @ a2) < 1e-9)]
    comps = a9.components(rp) if len(rp) else []
    per, prs = [], []
    for c in comps:
        p = _span_projector(c)
        prs.append(p)
        typ = a9.component_type(c)
        vc = p @ vp
        simple = _simple(c)
        try:
            orb = _orbit_maps(vc, simple, dim, limit=orbit_limit)
        except ValueError:
            if typ not in MINUS_ONE:
                return None
            per.append([(typ, -p)])                  # -1 in W: delta_c = 0
            continue
        opts, res = [], set()
        for sign in ((1, -1) if signs and typ not in MINUS_ONE else (1,)):
            for k, word in orb.items():
                d = sign * np.array(k, dtype=float) / GRID + vc
                if not _integral(c @ d):
                    continue
                coords = np.linalg.lstsq(simple.T, d, rcond=None)[0]
                rk_ = (sign, _key(np.round(coords % 1.0, 5) % 1.0))
                if rk_ in res:
                    continue
                res.add(rk_)
                m = _word_matrix(word, simple, dim)
                opts.append((typ if sign > 0 else "-" + typ, sign * (m @ p)))
        if not opts:
            return None
        per.append(opts)
    rest = np.eye(dim) - pr - (sum(prs) if prs else 0)
    for combo, rs in itertools.product(itertools.product(*per), (1, -1)):
        u = (sum(m for _, m in combo) if combo else 0) + rs * rest
        delta = u @ vp + vp
        if not _integral((mb @ u.T) @ ls.T):          # u M ⊂ L (and ⊥ P): u M ⊂ M
            continue
        if not _integral((u @ gp - gp) @ ls.T):       # trivial on the glue class
            continue
        tau = None
        for kk, w in enumerate((np.zeros(dim), a1 / 3 * 2 + a2 / 3, a1 / 3 + 2 * a2 / 3)):
            if _integral((delta + w) @ ls.T):            # delta + (A2* part) in L*
                tau = kk
                break
        if tau is None:
            continue
        t_d = int(round(3 * float(delta @ gp))) % 3
        c_ = (t_d - 2 * s) % 3
        return {"u": u, "delta": delta, "tau": t_d, "s": s, "c": c_, "g": (2 * c_) % 3,
                "kinds": tuple(k for k, _ in combo)}
    return None


def check_isometry(u: np.ndarray, classes: list[set], c: int, a1, a2) -> bool:
    """sigma = -u (identity on P) maps Lambda_t into Lambda_{c - t} for every listed vector."""
    for t, s in enumerate(classes):
        tgt = classes[(c - t) % 3]
        for k in s:
            if _key(-u @ (np.array(k, dtype=float) / GRID)) not in tgt:
                return False
    return True


def orientation_profile(e: a9.ShiftEngine, a, bound: float = 3.4,
                        spectrum: a9.Spectrum | None = None, witness: bool = True) -> list[dict]:
    """For every unbroken SU(3) of the lift a: its net 1/6-sector content, the class minima
    (36 |x_perp|^2), the empirically lowest class, the reality witness (g, c) and whether
    sigma = -u is an isometry of the computed class sets."""
    s = spectrum or e.spectrum(tuple(a), sectors=((1, -1),))
    x = coset_vectors(e, a, bound)
    pb = bound - 2.0 / 3.0
    out = []
    for a1, a2 in a9.a2_subsystems(s.roots):
        cl = triality_classes(x, a1, a2, pb - 1e-9)
        mins = class_minima(cl)
        content = a9.su3_content(s.net[1], a1, a2)
        rec = {"content": dict(content), "minima": mins}
        if witness:
            w = reality_witness(e, a, a1, a2)
            rec["g"] = None if w is None else w["g"]
            rec["iso"] = None if w is None else check_isometry(w["u"], cl, w["c"], a1, a2)
        out.append(rec)
    return out


# ================================================================ R1533-: families across sectors


def total_net(s: a9.Spectrum) -> Counter:
    """Net chiral index over all sectors together: {label: n > 0} after removing every CPT pair
    (x in one sector against -x in any sector)."""
    acc: Counter = Counter()
    for n in s.net.values():
        acc.update(n)
    return Counter({x: m - acc.get(tuple(-t for t in x), 0) for x, m in acc.items()
                    if m > acc.get(tuple(-t for t in x), 0)})


def simple_factors(roots: np.ndarray) -> list[tuple[str, np.ndarray]]:
    """[(type, simple roots in chain order for A_n)] of the unbroken group."""
    out = []
    for c in a9.components(roots):
        typ = a9.component_type(c)
        simp = _simple(c)
        if typ.startswith("A") and len(simp) > 1:
            ip = np.rint(simp @ simp.T).astype(int)
            n = len(simp)
            order = [next(i for i in range(n) if (ip[i] != 0).sum() <= 2)]
            while len(order) < n:
                order.append(next(j for j in range(n) if j not in order
                                  and ip[order[-1], j] == -1))
            simp = simp[order]
        out.append((typ, simp))
    return out


def factor_class(x: np.ndarray, typ: str, simp: np.ndarray) -> int:
    """N-ality of the weight x under an A_{N-1} factor (sum_k k (x.alpha_k) mod N); 0 if not A."""
    if not typ.startswith("A"):
        return 0
    n = len(simp) + 1
    return int(round(float(x @ simp.T @ np.arange(1, n)))) % n


def sm_table(net: Counter, colour: tuple, su2: np.ndarray) -> Counter:
    """Net multiplets under SU(3)_colour (simple roots (a1, a2)) x SU(2) (root b), from the
    states of `net`: keys ('3' | '3b' | '1', 'd' (doublet) | 's' (SU(2) singlet) | 't'
    (triplet)). Doublets are counted by their x.b = +1 member, triplets by x.b = +2, singlets
    by x.b = 0 minus the triplet zero weights; colour multiplets by their trialities (octet
    weights count as singlets here, as in front_a9.su3_content they are rare)."""
    a1, a2 = colour
    raw: Counter = Counter()
    for lab, m in net.items():
        x = np.array(lab, dtype=float) / SCALE
        t = int(round(float(x @ (a1 + 2 * a2)))) % 3
        xb = int(round(float(x @ su2)))
        raw[({1: "3", 2: "3b", 0: "1"}[t], xb)] += m
    out: Counter = Counter()
    for c in ("3", "3b", "1"):
        k = 3 if c != "1" else 1
        assert raw[(c, 1)] == raw[(c, -1)] and raw[(c, 2)] == raw[(c, -2)]
        out[(c, "d")] = raw[(c, 1)] // k
        out[(c, "t")] = raw[(c, 2)] // k
        out[(c, "s")] = (raw[(c, 0)] - raw[(c, 2)]) // k
    return +out


def _multiplet_reps(x: np.ndarray, mask: np.ndarray, proj: np.ndarray) -> list[np.ndarray]:
    """One state per SU(3) x SU(2) multiplet (states with the same part orthogonal to the
    colour and SU(2) roots), in a canonical order (sorted keys)."""
    seen: dict = {}
    for v in x[mask]:
        seen.setdefault(_key(v - proj @ v), v)
    return [seen[k] for k in sorted(seen)]


def hypercharge_search(e: a9.ShiftEngine, s: a9.Spectrum, colour: tuple, su2: np.ndarray,
                       max_solutions: int = 10000) -> dict:
    """All hypercharges Y = y.p (y in L ⊗ R) commuting with SU(3)_colour x SU(2) under which
    the net chiral spectrum has the Standard-Model pattern: every (3,2) has Y = 1/6, every
    (3,1) Y in {-1/3, 2/3}, every (3bar,1) Y in {-2/3, 1/3}, every colourless doublet
    Y = +-1/2 (orientation: the (3,2) defines the triplet). Returns {'counts': multiplets
    (Q, D, Ubar, doublets), 'solutions': [{'kY': 2 y^2, 'anom': (Tr Y, Tr Y^3, A_33Y, A_22Y),
    'y': y, 'charges': Counter over all net states of (colour, su2, Y)}]}."""
    net = total_net(s)
    a1, a2 = (np.asarray(c, float) for c in colour)
    b = np.asarray(su2, float)
    lb = lattice_basis(e, 0)
    bas = _span_basis(lb)
    keys = sorted(net)
    x = np.array([np.array(k, dtype=float) / SCALE for k in keys])
    mult = np.array([net[k] for k in keys])
    t = triality(x, a1, a2)
    xb = np.rint(x @ b).astype(int)
    tq = 1 if np.any((t == 1) & (np.abs(xb) == 1)) else 2
    p = np.array([a1, a2, b])
    proj = p.T @ np.linalg.pinv(p @ p.T) @ p
    q = _multiplet_reps(x, (t == tq) & (xb == 1), proj)
    d = _multiplet_reps(x, (t == tq) & (xb == 0), proj)
    u = _multiplet_reps(x, (t == 3 - tq) & (xb == 0), proj)
    lh = _multiplet_reps(x, (t == 0) & (xb == 1), proj)

    base = [a1, a2, b] + q
    rhs0 = [0.0, 0.0, 0.0] + [1 / 6] * len(q)
    items = [(r, (-2 / 3, 1 / 3)) for r in u] + [(r, (-1 / 3, 2 / 3)) for r in d] + [
        (r, (-0.5, 0.5)) for r in lh]
    sols = []

    def fit(rows, rhs):
        am = np.array(rows) @ bas
        c = np.linalg.lstsq(am, np.array(rhs), rcond=None)[0]
        return (bas @ c) if np.allclose(am @ c, rhs, atol=1e-9) else None

    def dfs(i, rows, rhs, y):
        if y is None:
            return
        if len(sols) >= max_solutions:
            return
        if i == len(items):
            sols.append(y)
            return
        r, allowed = items[i]
        am = np.array(rows) @ bas
        rk = np.linalg.matrix_rank(am)
        if np.linalg.matrix_rank(np.vstack([am, r @ bas])) == rk:     # value already fixed
            val = float(r @ y)
            if min(abs(val - w) for w in allowed) < 1e-9:
                dfs(i + 1, rows, rhs, y)
            return
        for w in allowed:
            dfs(i + 1, rows + [r], rhs + [w], fit(rows + [r], rhs + [w]))

    dfs(0, base, rhs0, fit(base, rhs0))
    out = []
    for y in sols:
        yv = x @ y
        col, dbl = t != 0, np.abs(xb) == 1
        anom = tuple(round(float(z), 6) + 0.0 for z in (
            (mult * yv).sum(), (mult * yv**3).sum(), (mult * yv)[col].sum(),
            (mult * yv)[dbl].sum()))
        ch = Counter()
        for tt, bb, yy, m in zip(t, xb, yv, mult, strict=True):
            if bb < 0:
                continue
            lab = ({tq: "3", 3 - tq: "3b", 0: "1"}[tt], "2" if bb == 1 else
                   ("3" if bb == 2 else "1"), Fr(float(yy)).limit_denominator(72))
            ch[lab] += m
        out.append({"kY": Fr(float(2 * y @ y)).limit_denominator(1000), "anom": anom, "y": y,
                    "charges": ch})
    return {"counts": (len(q), len(d), len(u), len(lh)), "solutions": out}


def sm_net_families(charges: Counter) -> dict:
    """Net Standard-Model multiplets from hypercharge_search charges (colour multiplets counted
    once; doublets are listed by their x.b = +1 member only)."""

    def n(c, w, y):
        dim = 3 if c != "1" else 1                  # doublets: only the x.b = +1 member kept
        return Fr(charges.get((c, w, y), 0), dim)
    half, third, sixth = Fr(1, 2), Fr(1, 3), Fr(1, 6)
    return {"Q": n("3", "2", sixth) - n("3b", "2", -sixth),
            "uc": n("3b", "1", -2 * third) - n("3", "1", 2 * third),
            "dc": n("3b", "1", third) - n("3", "1", -third),
            "L": n("1", "2", -half) - n("1", "2", half),
            "ec": Fr(int(charges.get(("1", "1", Fr(1)), 0) - charges.get(("1", "1", Fr(-1)), 0)))}
