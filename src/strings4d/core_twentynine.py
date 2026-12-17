"""R590-: 6A x Z6-II beyond core-27 -- the two-family point c48, so(10) at level one, the other
Pati-Salam points and the Pati-Salam -> Standard Model D-obstruction.

Author: opus-5.5-high (2026-12-16). Note: notes/core-29.md. Only the primes 2 and 3.

Builds on core_twentyseven (R540-R546): the same census, class labels and frames. The class
labels c0..c109 are the 110 root-system classes of R541 sorted by number of points (descending);
`CLASS_REPS` holds one representative right plane per class used here (block coordinates of
B6, B3, B2, as core_twentyseven.plane_rows).
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction

import numpy as np

from strings4d import core_twentyseven as c27

F = Fraction

# One representative right plane (B6 line, B3 line, B2 plane) per class, from the rebuilt R541
# census (signature classes in their order of appearance; the first triple of each class).
CLASS_REPS: dict[str, tuple] = {
    "c19": (((-2, -2, -2, -1, -1, -1), (0, -2, -1, -2, 0, -1)),
            ((-2, -1, -1, -1, 0, 0, -1, -1, 0, 0), (1, -1, 1, 0, 0, 0, 0, 1, 0, 0)),
            ((-1, -1, -1, -2, -1, -1), (-1, -1, -1, -1, -1, -1))),
    "c26": (((-2, -1, -2, -1, -1, -1), (-1, -2, -1, -2, 0, -1)),
            ((-2, -1, -1, -1, 0, 0, -1, -1, 0, 0), (1, -1, 1, 0, 0, 0, 0, 1, 0, 0)),
            ((-1, -1, -1, -2, -1, -1), (-1, -1, -1, -1, -1, -1))),
    "c27": (((-2, -2, -1, -1, -1, -1), (0, -2, 0, -1, 0, -1)),
            ((-2, -1, -1, -1, 0, 0, -1, -1, 0, 0), (1, -1, 1, 0, 0, 0, 0, 1, 0, 0)),
            ((-1, -1, -1, -2, -1, -1), (-1, -1, -1, -1, -1, -1))),
    "c48": (((-1, -2, 0, 0, 0, 0), (1, -1, 0, 0, 0, 0)),
            ((-2, -1, -1, -1, -1, -1, 0, 0, 0, 0), (1, -1, 1, 0, 1, 0, 0, 0, 0, 0)),
            ((-1, -1, -1, -2, -1, -1), (-1, -1, 0, -1, -1, -1))),
    "c49": (((-1, -2, 0, 0, 0, 0), (1, -1, 0, 0, 0, 0)),
            ((-2, -2, -1, -1, -1, -1, 0, 0, 0, 0), (2, 0, 1, 0, 1, 0, 0, 0, 0, 0)),
            ((-1, -1, -1, -2, -1, -1), (-1, -1, 0, -1, -1, -1))),
    "c51": (((-2, -1, -2, -1, -1, -1), (-1, -2, -1, -2, 0, -1)),
            ((-2, -1, 0, 0, -1, -1, 0, 0, 0, 0), (1, -1, 0, 0, 1, 0, 0, 0, 0, 0)),
            ((-1, -1, -1, -2, -1, -1), (-1, -1, -1, -1, -1, -1))),
    "c90": (((-2, -1, -2, -1, -1, -1), (-1, -2, -1, -2, 0, -1)),
            ((-2, -2, 0, 0, 0, 0, 0, 0, -1, -1), (2, 0, 0, 0, 0, 0, 0, 0, 0, 1)),
            ((-1, 0, 0, -2, 0, 0), (-1, 0, 0, -1, 0, 0))),
    "c93": (((-2, -2, -2, -1, -1, -1), (0, -2, -1, -2, 0, -1)),
            ((-2, -2, 0, 0, 0, 0, 0, 0, -1, -1), (2, 0, 0, 0, 0, 0, 0, 0, 0, 1)),
            ((-1, 0, 0, -2, 0, 0), (-1, 0, 0, -1, 0, 0))),
    "c96": (((-2, -1, -1, -1, -1, -1), (-1, -2, 0, -1, 0, -1)),
            ((-2, -2, 0, 0, 0, 0, 0, 0, -1, -1), (2, 0, 0, 0, 0, 0, 0, 0, 0, 1)),
            ((-1, 0, 0, -2, 0, 0), (-1, 0, 0, -1, 0, 0))),
    "c99": (((-2, -2, -1, -1, -1, -1), (0, -2, 0, -1, 0, -1)),
            ((-2, -2, 0, 0, 0, 0, 0, 0, -1, -1), (2, 0, 0, 0, 0, 0, 0, 0, 0, 1)),
            ((-1, 0, 0, -2, 0, 0), (-1, 0, 0, -1, 0, 0))),
    "c107": (((-1, -2, 0, 0, 0, 0), (1, -1, 0, 0, 0, 0)),
             ((-2, -2, 0, 0, 0, 0, 0, 0, -1, -1), (2, 0, 0, 0, 0, 0, 0, 0, 0, 1)),
             ((-1, 0, 0, -2, 0, 0), (-1, 0, 0, -1, 0, 0))),
}

SO10_CLASSES = ("c90", "c93", "c96", "c99", "c107")  # the five classes with so(10)_1 (582 points)

C49_DATA = c27.GEPNER_DATA.with_name("core_twentynine_point_c49.json")  # frame (0, 6)
C49_PS = (0, 2, 4)  # su(4), su(2)_L, su(2)_R factors of the frozen c49 point (all level 1)
C49_VACUUM = (65, 82, 93, 103, 157, 180)  # an all-orders flat, Pati-Salam preserving vacuum


def register(label: str) -> str:
    """Register the representative of a class as the Z6-II point 'II-<label>'."""
    return c27.register(f"II-{label}", *CLASS_REPS[label])


def census_labels() -> list:
    """The R541 census rebuilt: 110 classes (root system, det, points, first signature triple),
    sorted by points (descending) -> labels c0..c109. About 10 min (775 root systems)."""
    l6, l3, p2 = c27.rotation_lines("B6"), c27.rotation_lines("B3"), c27.b2_planes()
    sig = [list(c27.signature_classes(b, tuple(x)).values())
           for b, x in (("B6", l6), ("B3", l3), ("B2", p2))]
    cls: dict = {}
    for i, j, k in itertools.product(*(range(len(s)) for s in sig)):
        rt = c27.root_type(sig[0][i][0], sig[1][j][0], sig[2][k][0])
        w = len(sig[0][i]) * len(sig[1][j]) * len(sig[2][k])
        if rt not in cls:
            cls[rt] = [0, (sig[0][i][0], sig[1][j][0], sig[2][k][0])]
        cls[rt][0] += w
    return [(rt, w, rep) for rt, (w, rep) in sorted(cls.items(), key=lambda kv: -kv[1][0])]


# -------------------------------------------------------------- net content: so(10) and PS


def so10_index(ns: dict) -> list:
    """Net number of 16s of every so(10) factor (core_twentytwo.net_semisimple): n16 =
    N(16) - N(16b), the other factors summed by dimension. Rows (i10, level, n16, other net
    so(10) irreps by dimension)."""
    from strings4d import core_twentytwo as c22
    from strings4d.core_seventeen import character

    types, levels, facs = ns["types"], ns["levels"], ns["facs"]
    out = []
    for i10 in [i for i, t in enumerate(types) if t == "so(10)"]:
        ck, nm = facs[i10][0], facs[i10][1]
        spinors = [lab for lab in itertools.product(range(2), repeat=5)
                   if sum(lab) == 1 and sum(character(ck, nm, lab).values()) == 16]
        s16 = spinors[0]
        s16b = c22._conj_hw(ck, nm, s16)
        n16, other = 0, Counter()
        for (dims, lab), m in ns["net"].items():
            rest = math.prod(d for i, d in enumerate(dims) if i != i10)
            if lab[i10] == s16:
                n16 += m * rest
            elif lab[i10] == s16b:
                n16 -= m * rest
            elif dims[i10] > 1:
                other[dims[i10]] += m * rest
        out.append((i10, levels[i10], n16, dict(other)))
    return out


def best_ps(ns: dict) -> tuple:
    """Largest min(n_L, n_R) over c27.ps_index rows (any su(4), su(2)_L, su(2)_R, orientation)
    and the rows reaching it."""
    rows = c27.ps_index(ns)
    best = max((min(r[5], r[6]) for r in rows), default=0)
    return best, [r for r in rows if min(r[5], r[6]) == best and best > 0]


# ------------------------------------------- vacua: exhaustive branch search for all-orders flat


def branch_flat_search(cands: list, budget: int = 20000, dmax: int = 9) -> dict:
    """Exhaustive search (at the loaded point) for D-flat weight-state vacua over `cands` that
    are F-flat to all orders by the selection rules of core_twenty (Z6, H-momentum, gauge) with
    the LP degree bound of core_twentyfive.all_orders_lp.

    Branch and bound on the pool of allowed states: take an LP vertex of the D-flat cone; if two
    of its states conflict (weights differ by a root), every admissible vacuum misses one of
    them -> two branches; if it has a rule-passing F source below the all-orders degree, every
    all-orders-flat vacuum misses one of the source's states -> one branch per state. A pool
    with no D-flat vertex is closed. With the stack exhausted the search is complete: `found`
    lists every LP vertex that is flat to all orders, `unproven` those whose bound exceeds dmax
    or whose cone is not pointed."""
    from strings4d import core_twentyfive as c25

    c = c27._ct()
    stack, seen = [frozenset()], set()
    found, unproven, nodes = [], [], 0
    while stack and nodes < budget:
        rem = stack.pop()
        if rem in seen:
            continue
        seen.add(rem)
        nodes += 1
        pool = [i for i in cands if i not in rem]
        s_ = c.lp_vertex(pool, 0)
        if s_ is None:
            continue
        bad = c.conflicts(s_)
        if bad:
            a, b = bad[0]
            stack += [rem | {a}, rem | {b}]
            continue
        lp = c25.all_orders_lp(s_)
        deg = lp["degree"] if lp["pointed"] else dmax
        src = c.f_sources(s_, min(deg, dmax))
        if src:
            _, _, ms = src[0]
            stack += [rem | {s_[x]} for x in sorted(set(ms))]
        elif lp["pointed"] and deg <= dmax:
            found.append((tuple(s_), deg))
        else:
            unproven.append((tuple(s_), lp))
    return {"complete": not stack, "nodes": nodes, "found": sorted(set(found)),
            "unproven": unproven}


# -------------------------------------------------------- the PS -> SM D-obstruction, in general


def bl_obstruction(vec: dict) -> dict:
    """At the loaded point and embedding vec: B - L charges of all SM-singlet weight states
    (copies counted). U(1)_{B-L} lies in the Cartan of su(4), orthogonal to the central t_A, so
    its D-term has no Fayet-Iliopoulos part: a D-flat vev (any superposition, by the torus case
    of Kempf-Ness / Luna-Richardson on the SM-singlet subspace) can switch on a B - L != 0 state
    only if SM singlets of both signs of B - L exist."""
    c = c27._ct()
    cl = c.classes()
    ch = Counter()
    for i in c27.sm_singlets(vec):
        q = c.ip(cl[i][0][0], vec["BL"])
        if q:
            ch[q] += cl[i][1]
    pos = sum(m for q, m in ch.items() if q > 0)
    neg = sum(m for q, m in ch.items() if q < 0)
    return {"charges": dict(ch), "obstructed": not (pos and neg),
            "bl_orthogonal_to_tA": c.ip(vec["BL"], c.anomalous()["t_A"]) == 0}


def d_energy_with_nu(vec: dict, x0: float, nu: int | None = None) -> float:
    """Minimum over |phi_i|^2 = x_i >= 0 of SM-singlet weight states (the vevs that keep the
    Standard Model) of the Cartan D-term energy |sum x_i mu_i + t_A|^2 (lattice metric, units
    g^2/2 = 1) with the B - L charged SM-singlet state nu forced to x_nu >= x0. Zero only if a
    D-flat SM-preserving vacuum contains nu (a non-supersymmetric vev costs this energy)."""
    from scipy.optimize import lsq_linear

    c = c27._ct()
    cl = c.classes()
    if nu is None:
        nu = next(i for i in c27.sm_singlets(vec) if c.ip(cl[i][0][0], vec["BL"]))
    gi = c._gi_float()
    pool = c27.sm_singlets(vec)
    mus = np.array([[float(x) for x in cl[i][0][0]] for i in pool]).T
    ta = np.array([float(x) for x in c.anomalous()["t_A"]])
    lw = np.linalg.cholesky(gi + 1e-15 * np.eye(len(gi))).T
    a, b = lw @ mus, -(lw @ ta)
    lo = np.zeros(len(pool))
    lo[pool.index(nu)] = x0
    r = lsq_linear(a, b, bounds=(lo, np.inf), method="bvls")
    return float(np.sum((a @ r.x - b) ** 2))


# ------------------------------------------- exhaustive k-family search over all hypercharges


def _sol_implies(sol, q, t) -> bool:
    y0, null = sol
    if any(sum((a * b for a, b in zip(q, v, strict=True)), F(0)) for v in null):
        return False
    return sum((a * b for a, b in zip(q, y0, strict=True)), F(0)) == t


def _min_quadratic(sol, gram: np.ndarray) -> float:
    """min of y^T gram y over the affine space sol = (y0, null) (floats)."""
    y0 = np.array([float(x) for x in sol[0]])
    if not sol[1]:
        return float(y0 @ gram @ y0)
    n = np.array([[float(x) for x in v] for v in sol[1]]).T
    c = -np.linalg.solve(n.T @ gram @ n, n.T @ gram @ y0)
    y = y0 + n @ c
    return float(y @ gram @ y)


def k_family_search(net: Counter, k: int = 3, seconds: float | None = None,
                    all_leaves: bool = False, zgram: np.ndarray | None = None,
                    ky_max: float | None = None) -> dict:
    """Is there a hypercharge Y (any vector in the commutant, core_twentytwo.sm_net charges)
    with min(n_Q, n_u, n_d, n_L, n_e) >= k for the true signed index of R501
    (core_twentyfive.signed_counts: R_Y minus Rbar_{-Y}), either su(3) orientation?

    Complete branch and bound: at a node (affine space A of Y) the counts at a generic point of
    A are those of the equations A implies; if a field is short, any good Y in A satisfies one
    more positive class equation of that field that A does not imply -> one branch each.
    Pruned by the upper bound (implied classes + positive consistent classes) < k. With
    all_leaves the search goes on and returns every leaf (affine space with >= k families at
    its generic point) in 'leaves'. With zgram (Gram matrix of the commutant basis) and ky_max,
    nodes whose minimum of k_Y = 2 |Y|^2 exceeds ky_max are pruned (adding equations only
    raises the minimum): then 'found' False means no Y with >= k families and k_Y <= ky_max.
    Affine spaces already visited are skipped (canonical reduced form)."""
    import time

    from strings4d import core_twentyfive as c25
    from strings4d import core_twentytwo as c22

    dim = len(next(iter(net))[2]) if net else 0
    deadline = None if seconds is None else time.monotonic() + seconds
    stats = {"nodes": 0, "complete": True, "leaves": []}
    visited: set = set()
    rng = np.random.default_rng(0)

    for flip in (False, True):
        tg = c22._targets(flip)
        cls = {f: [(q, m) for (a, b, q), m in net.items() if a == l3 and b == n]
               + [(tuple(-x for x in q), -m) for (a, b, q), m in net.items()
                  if a == (l3[1], l3[0]) and b == n]
               for f, (l3, n, _) in tg.items()}

        def rec(eqs, seen, tg=tg, cls=cls, flip=flip):
            if deadline is not None and time.monotonic() > deadline:
                stats["complete"] = False
                return None
            stats["nodes"] += 1
            sol = c22._solve(eqs, dim)
            if sol is None:
                return None
            key = (flip, tuple(sol[0]), tuple(map(tuple, sol[1])))
            if key in visited:
                return None
            visited.add(key)
            if ky_max is not None and 2 * _min_quadratic(sol, zgram) > ky_max + 1e-9:
                return None
            short = None
            for f, (_, _, t) in tg.items():
                imp = sum(m for q, m in cls[f] if _sol_implies(sol, q, t))
                if imp >= k:
                    continue
                ub = imp + sum(m for q, m in cls[f] if m > 0 and not _sol_implies(sol, q, t)
                               and c22._solve(eqs + [(q, t)], dim) is not None)
                if ub < k:
                    return None
                if short is None or ub < short[1]:
                    short = (f, ub)
            if short is None:
                y0, null = sol
                c = [F(int(x)) for x in rng.integers(-997, 997, size=len(null))]
                y = tuple(y0[i] + sum((cj * v[i] for cj, v in zip(c, null, strict=True)), F(0))
                          for i in range(dim))
                res = {"y": y, "flip": flip, "counts": c25.signed_counts(net, tg, y),
                       "eqs": eqs}
                if all_leaves:
                    stats["leaves"].append(res)
                    return None
                return res
            f = short[0]
            t = tg[f][2]
            for q, m in cls[f]:
                if m > 0 and (q, t) not in seen and not _sol_implies(sol, q, t):
                    r = rec(eqs + [(q, t)], seen | {(q, t)})
                    if r is not None:
                        return r
            return None

        r = rec([], frozenset())
        if r is not None:
            return {"found": True, **r, **stats}
    return {"found": bool(stats["leaves"]), **stats}


def sm_family_landscape(k: int = 3, seconds: float = 60.0) -> list:
    """At the loaded point: every regular (su(3), su(2)_L) embedding of core_twentytwo (roots
    and two-factor diagonals) with family_bound >= k, and the result of k_family_search."""
    from strings4d import core_twentytwo as c22

    out = []
    for s3 in c22.su3_embeddings():
        for s2 in c22.su2_embeddings(s3):
            net = c22.sm_net(s3, s2)["net"]
            b = c22.family_bound(net)
            if b < k:
                continue
            r = k_family_search(net, k, seconds)
            out.append({"su3": s3, "su2": s2, "bound": b, **r})
    return out


def min_ky(z: list, eqs: list) -> dict:
    """Minimise k_Y = 2 |Y|^2 (lattice metric) over Y = sum y_i z_i on the affine space eqs
    (core_twentytwo._solve): exact (Fractions). Returns y, Y (lattice vector) and k_Y."""
    import sympy as sp

    from strings4d import core_twentytwo as c22

    c = c27._ct()
    dim = len(z)
    y0, null = c22._solve(eqs, dim)
    g = sp.Matrix(dim, dim, lambda i, j: sp.Rational(str(c.ip(z[i], z[j]))))
    y0m = sp.Matrix([sp.Rational(str(x)) for x in y0])
    if null:
        nm = sp.Matrix([[sp.Rational(str(x)) for x in v] for v in null]).T
        a = nm.T * g * nm
        b = nm.T * g * y0m
        y = y0m - nm * a.solve(b)
    else:
        y = y0m
    yy = tuple(F(str(x)) for x in y)
    yv = tuple(sum((yy[i] * F(z[i][j]) for i in range(dim)), F(0)) for j in range(len(z[0])))
    return {"y": yy, "Y": yv, "k_Y": 2 * c.ip(yv, yv)}


def sm_index_general(su3: tuple, su2: tuple, yv: tuple) -> dict:
    """core_twentyseven.sm_index for any regular or diagonal embedding: su3 = (roots a, roots b,
    factor) as core_twentytwo.su3_embeddings, su2 = tuple of mutually orthogonal roots (a
    diagonal su(2)_L), Y the lattice vector. Grouped by Y only (true signed index under
    su(3) x su(2) x u(1)_Y): counts, families, other net irreps."""
    from strings4d import core_twentytwo as c22

    c = c27._ct()

    def lab(w, rs):
        return int(sum((2 * c.ip(w, r) / c.ip(r, r) for r in rs), F(0)))

    a3, b3 = su3[0], su3[1]
    groups: dict = {}
    for w, mlt in c.fermion_weights().items():
        groups.setdefault((c.ip(w, yv),), Counter())[((lab(w, a3), lab(w, b3)), lab(w, su2))] \
            += mlt
    net = Counter()
    for ((p, q), n, (y,)), mlt in c22._su3_hw_peel(groups).items():
        k = ((p, q), n + 1, y)
        cj = ((q, p), n + 1, -y)
        if cj != k:
            net[k] += mlt
            net[cj] -= mlt
    counts = {f: net[v] for f, v in c27.SM_FAMILY.items()}
    fam = max(min(counts.values()), min(-x for x in counts.values()))
    other = {k: v for k, v in (+net).items() if k not in c27.SM_FAMILY.values()
             and (k[0][::-1], k[1], -k[2]) not in c27.SM_FAMILY.values()}
    return {"counts": counts, "families": fam, "other": other}


# --------------------------------------------- Yukawas at a vacuum, for any PS -> SM embedding

_W3 = {(1, 0), (-1, 1), (0, -1)}
_W3B = {(0, 1), (1, -1), (-1, 0)}
SM_TYPES = {"Q": ("3", 2, F(1, 6)), "u": ("3b", 1, F(-2, 3)), "d": ("3b", 1, F(1, 3)),
            "L": ("1", 2, F(-1, 2)), "e": ("1", 1, F(1)), "Hu": ("1", 2, F(1, 2)),
            "Hd": ("1", 2, F(-1, 2))}
YUKAWAS = {"up": ("Q", "u", "Hu"), "down": ("Q", "d", "Hd"), "lepton": ("L", "e", "Hd")}


def sm_types(w, vec: dict, conj: bool = False) -> list:
    """Family / Higgs field types a weight can belong to under the embedding vec (colour from
    the su(3) Dynkin labels, 2 T3_L = +-1 for a doublet). conj: read the state CP-conjugated
    (when the family comes out as the antifamily in the frame labels)."""
    c = c27._ct()
    a, b = vec["su3"]
    p = int(2 * c.ip(w, a) / c.ip(a, a))
    q = int(2 * c.ip(w, b) / c.ip(b, b))
    al = vec["su2L"]
    t2 = int(2 * c.ip(w, al) / c.ip(al, al))
    y = c.ip(w, vec["Y"])
    if conj:
        p, q, t2, y = q, p, -t2, -y
    col = "3" if (p, q) in _W3 else "3b" if (p, q) in _W3B else "1" if (p, q) == (0, 0) else None
    d = 2 if abs(t2) == 1 else 1 if t2 == 0 else None
    return [k for k, (cc, dd, yy) in SM_TYPES.items() if (cc, dd, yy) == (col, d, y)]


def yukawas(vec: dict, S: tuple, nmax: int = 4, conj: bool = False) -> dict:
    """core_twentyfive.yukawas for the embedding vec at the loaded point: f1 f2 H prod phi^n
    (0 <= n <= nmax, vevs S) with weights summing to zero, the Z6 rule and (n = 0) H-momentum.
    Per coupling: lowest degree, number of weight triples, the sectors (t of f1, f2, H) and the
    weight-class triples at that degree."""
    from strings4d import core_twentyfive as c25

    c = c27._ct()
    st = c25.weight_states()
    typ = [sm_types(s[0], vec, conj) for s in st]
    mono = c25.VevMonomials(S, max(nmax, 1))
    out = {}
    for name, (a, b, h) in YUKAWAS.items():
        ia = [i for i, t in enumerate(typ) if a in t]
        ib = [i for i, t in enumerate(typ) if b in t]
        by_w: dict = {}
        for k in (i for i, t in enumerate(typ) if h in t):
            by_w.setdefault(st[k][0], []).append(k)
        found = []
        for i in ia:
            for j in ib:
                wij = tuple(x + y for x, y in zip(st[i][0], st[j][0], strict=True))
                for k in by_w.get(tuple(-x for x in wij), []):
                    if c.rules_ok([st[i][1:3], st[j][1:3], st[k][1:3]]):
                        found.append((3, i, j, k))
                for v in mono.by_sum:
                    tgt = tuple(-x - F(y, mono.den) for x, y in zip(wij, v, strict=True))
                    for k in by_w.get(tgt, []):
                        wsum = tuple(x + y for x, y in zip(wij, st[k][0], strict=True))
                        n = mono.find(tuple(-x for x in wsum),
                                      [st[i][1:3], st[j][1:3], st[k][1:3]])
                        if n is not None and n <= nmax:
                            found.append((3 + n, i, j, k))
        found = sorted(set(found))
        deg = found[0][0] if found else None
        out[name] = {"degree": deg, "n_found": len(found),
                     "sectors": sorted({(st[i][1], st[j][1], st[k][1]) for d, i, j, k in found
                                        if d == deg}),
                     "classes": sorted({(st[i][3], st[j][3], st[k][3]) for d, i, j, k in found
                                        if d == deg})}
    return out
