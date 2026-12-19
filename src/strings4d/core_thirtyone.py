"""R610-: exact (all-orders) selection rules at the two-family point c49, the three-family c48
candidate with a diagonal su(2)_L, and Pati-Salam -> SM breaking without supersymmetry.

Author: opus-5.5-high (2026-12-16). Note: notes/core-31.md. Only the primes 2 and 3.

Builds on core_twentynine (R590-R596) and core_twenty (selection rules: gauge = weights add to
zero, Z6 = twists add to 0 mod 6, H-momentum (1, 1, 1) for cubics only). The rules are necessary
conditions; coefficients are not computed.

Key remark: a D-flat LP vertex has linearly independent vev weights (a basic solution), so for a
target weight T the equation sum n_i mu_i = T has at most one solution n. A term psi prod phi^n
(or a Yukawa f1 f2 H prod phi^n) then exists at *some* order iff that unique n is a non-negative
integer vector passing Z6 (and H-momentum if it is a cubic). This decides F-flatness and Yukawas
to all orders exactly, with no degree cut-off. For vevs on superpositions (dependent weights)
the same question is an integer program (`semigroup_degree`).
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction

import numpy as np

from strings4d import core_twentynine as c29
from strings4d import core_twentyseven as c27

F = Fraction


# --------------------------------------------------------------------------- exact algebra


def _solve_unique(cols: list, target: tuple) -> tuple | None:
    """Exact solution n of sum_i n_i cols[i] = target for linearly independent cols (Fractions),
    or None if target is not in their span."""
    k, d = len(cols), len(target)
    # augmented system: rows = coordinates
    m = [[F(cols[i][r]) for i in range(k)] + [F(target[r])] for r in range(d)]
    piv, row = [], 0
    for col in range(k):
        p = next((r for r in range(row, d) if m[r][col] != 0), None)
        if p is None:
            raise ValueError("dependent columns")
        m[row], m[p] = m[p], m[row]
        inv = 1 / m[row][col]
        m[row] = [x * inv for x in m[row]]
        for r in range(d):
            if r != row and m[r][col] != 0:
                f = m[r][col]
                m[r] = [a - f * b for a, b in zip(m[r], m[row], strict=True)]
        piv.append(col)
        row += 1
    if any(m[r][k] != 0 for r in range(row, d)):
        return None
    return tuple(m[i][k] for i in range(k))


def _parts(idx: list) -> list:
    cl = c27._ct().classes()
    return [cl[i][0][1:] for i in idx]


def _rules(fixed: list, S: list, n: tuple) -> bool:
    """Z6 (and H-momentum for a cubic) for fixed parts (t, r_B) times prod phi_i^{n_i}."""
    c = c27._ct()
    parts = list(fixed)
    for p, k in zip(_parts(S), n, strict=True):
        parts += [p] * int(k)
    return c.rules_ok(parts)


def exponents(S: list, target: tuple, fixed: list) -> tuple | None:
    """The unique exponents n >= 0 (integers) with sum n_i mu_i = target over the vevs S
    (independent weights) passing the rules with the fixed parts; None if there is none."""
    cl = c27._ct().classes()
    n = _solve_unique([cl[i][0][0] for i in S], target)
    if n is None or any(x < 0 or x.denominator != 1 for x in n):
        return None
    n = tuple(int(x) for x in n)
    return n if _rules(fixed, S, n) else None


def f_sources_exact(S: list) -> list:
    """All F sources at the weight vevs S, to all orders: psi prod phi^n with n >= 2 (psi any
    state without vev, other copies of vev classes included), gauge + Z6 (+ H for cubics).
    Pure prod phi^n are impossible (independent weights). [(degree, psi, n)] sorted."""
    c = c27._ct()
    cl = c.classes()
    sset = set(S)
    out = []
    for j, ((w, t, rb), mult) in enumerate(cl):
        if j in sset and mult == 1:
            continue
        n = exponents(S, tuple(-x for x in w), [(t, rb)])
        if n is not None and sum(n) >= 2:
            out.append((sum(n) + 1, j, n))
    return sorted(out)


def branch_flat_exact(cands: list, budget: int = 50000) -> dict:
    """core_twentynine.branch_flat_search with the exact all-orders F test: no degree cut-off,
    so no 'unproven' leaves. Complete when the stack empties: 'found' is every LP vertex (seed
    0 costs) of a sub-pool that is D-flat, conflict-free and F-flat to all orders."""
    c = c27._ct()
    stack, seen = [frozenset()], set()
    found, nodes = set(), 0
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
        src = f_sources_exact(s_)
        if src:
            _, _, n = src[0]
            stack += [rem | {s_[x]} for x, k in enumerate(n) if k]
        else:
            found.add(tuple(s_))
    return {"complete": not stack, "nodes": nodes, "found": sorted(found)}


# -------------------------------------------------------------------------------- Yukawas


def yukawa_exact(vec: dict, S: list, conj: bool = False) -> dict:
    """All-orders Yukawas f1 f2 H prod phi^n at the weight vevs S (independent weights), every
    weight triple of the right SM types (core_twentynine.sm_types). Per coupling: the lowest
    degree (3 + sum n) and the list of (degree, class triple, n)."""
    from strings4d import core_twentyfive as c25

    st = c25.weight_states()
    typ = [c29.sm_types(s[0], vec, conj) for s in st]
    out = {}
    for name, (a, b, h) in c29.YUKAWAS.items():
        ia = [i for i, t in enumerate(typ) if a in t]
        ib = [i for i, t in enumerate(typ) if b in t]
        ih = [i for i, t in enumerate(typ) if h in t]
        found = set()
        for i in ia:
            for j in ib:
                for k in ih:
                    tgt = tuple(-(x + y + z) for x, y, z in
                                zip(st[i][0], st[j][0], st[k][0], strict=True))
                    n = exponents(S, tgt, [st[i][1:3], st[j][1:3], st[k][1:3]])
                    if n is not None:
                        found.add((3 + sum(n), (st[i][3], st[j][3], st[k][3]), n))
        found = sorted(found)
        out[name] = {"degree": found[0][0] if found else None, "terms": found}
    return out


def semigroup_degree(pool: list, target: tuple, fixed: list, dmax: int = 40,
                     need_cubic_h: bool = True, with_n: bool = False, dmin: int = 1):
    """Lowest n = sum n_i >= 0 with sum n_i mu_i = target (n_i >= 0 integers over the weight
    classes in pool, dependent weights allowed), sum of twists = 0 mod 6, n <= dmax: an integer
    program (scipy milp; with_n: also the exponents). n = 0 needs target = 0 and the cubic H
    rule on the fixed parts. dmin: lowest n allowed (3 for pure vev monomials; then a cubic is
    accepted without its H test: conservative). Returns None if infeasible."""
    from scipy.optimize import Bounds, LinearConstraint, milp

    c = c27._ct()
    cl = c.classes()
    if dmin <= 1 and all(x == 0 for x in target) and c.rules_ok(list(fixed)):
        return (0, (0,) * len(pool)) if with_n else 0
    den = c._den([s[0] for s, _ in cl])
    a = np.array([[int(cl[i][0][0][r] * den) for i in pool] for r in range(len(target))],
                 dtype=float)
    b = np.array([float(x * den) for x in target])
    if any((x * den).denominator != 1 for x in target):
        return None
    t0 = sum(t for t, _ in fixed)
    tw = np.array([float(cl[i][0][1]) for i in pool])
    k = len(pool)
    # variables: n_0..n_{k-1}, m (integer): sum t_i n_i + t0 = 6 m
    aa = np.zeros((a.shape[0] + 2, k + 1))
    aa[: a.shape[0], :k] = a
    aa[a.shape[0], :k] = tw
    aa[a.shape[0], k] = -6
    aa[a.shape[0] + 1, :k] = 1
    lo = np.concatenate([b, [-t0, max(dmin, 1)]])
    hi = np.concatenate([b, [-t0, dmax]])
    cost = np.concatenate([np.ones(k), [0]])
    res = milp(cost, constraints=LinearConstraint(aa, lo, hi), integrality=np.ones(k + 1),
               bounds=Bounds(np.concatenate([np.zeros(k), [-1e6]]),
                             np.concatenate([np.full(k, dmax), [1e6]])))
    if res.status != 0:
        return None
    if with_n:
        return int(round(res.fun)), tuple(int(round(x)) for x in res.x[:k])
    return int(round(res.fun))


def yukawa_any_vacuum(vec: dict, pool: list, conj: bool = False, dmax: int = 40) -> dict:
    """Yukawas f1 f2 H prod phi^n with phi in any weight class of pool (e.g. every SM singlet
    with B - L = 0: any SM-preserving vacuum, superpositions included, since a monomial in
    superposed vevs expands into weight monomials of these classes). Lowest n per coupling and
    per class triple (integer program; D- and F-flatness not imposed: a necessary condition)."""
    from strings4d import core_twentyfive as c25

    c = c27._ct()
    cl = c.classes()
    st = c25.weight_states()
    typ = {}
    for s in st:
        typ.setdefault(s[3], c29.sm_types(s[0], vec, conj))
    out = {}
    for name, (a, b, h) in c29.YUKAWAS.items():
        ia = [i for i, t in typ.items() if a in t]
        ib = [i for i, t in typ.items() if b in t]
        ih = [i for i, t in typ.items() if h in t]
        terms = []
        for i in ia:
            for j in ib:
                for k in ih:
                    ws = [cl[x][0][0] for x in (i, j, k)]
                    tgt = tuple(-(x + y + z) for x, y, z in zip(*ws, strict=True))
                    d = semigroup_degree(pool, tgt, [cl[x][0][1:] for x in (i, j, k)], dmax)
                    if d is not None:
                        terms.append((3 + d, (i, j, k)))
        terms.sort()
        out[name] = {"degree": terms[0][0] if terms else None, "terms": terms}
    return out


def counts_by_type(vec: dict, conj: bool = False) -> Counter:
    """Number of weight states of each SM family / Higgs type at the loaded point."""
    from strings4d import core_twentyfive as c25

    out = Counter()
    for s in c25.weight_states():
        for t in c29.sm_types(s[0], vec, conj):
            out[t] += 1
    return out


def bl_zero_sm_singlets(vec: dict) -> list:
    c = c27._ct()
    cl = c.classes()
    return [i for i in c27.sm_singlets(vec) if c.ip(cl[i][0][0], vec["BL"]) == 0]


def mass_hierarchy(degree: int, vev: float = 0.1) -> float:
    """Effective Yukawa ~ (vev / M)^(degree - 3) for a coupling of the given degree."""
    return vev ** (degree - 3) if degree is not None else math.nan


# ------------------------------------------- c48 with a diagonal su(2)_L: vacua and charges

C48_DIAG = (4, 7)  # the two level-1 su(2) factors whose diagonal is su(2)_L (R591)


def c48_diag_embedding(factors: tuple = C48_DIAG) -> dict:
    """At the loaded c48 point (core_twentyseven.PS3_DATA): su(3)_c in the su(4)_1 (factor 2),
    su(2)_L the diagonal of the su(2) factors listed (simple roots; (4, 7) is R591), and the
    least-k_Y hypercharge with three families (complete branch and bound + exact k_Y minimum,
    k_Y <= 5/3). Also T3_R (factor 6) and B - L = 2 (Y - T3_R)."""
    from strings4d import core_twentytwo as c22

    c = c27._ct()
    pb = c.point_b()
    s3 = [s for s in c22.su3_embeddings() if s[2] == 2][0]
    s2 = tuple(pb["factors"][i]["simple"][0] for i in factors)
    r0 = c22.sm_net(s3, s2)
    z = r0["commutant"]
    g = np.array([[float(c.ip(a, b)) for b in z] for a in z])
    r = c29.k_family_search(r0["net"], 3, 300, zgram=g, ky_max=5 / 3 + 1e-9)
    mk = c29.min_ky(z, r["eqs"])
    a6 = pb["factors"][6]["simple"][0]
    t3r = tuple(x / c.ip(a6, a6) for x in a6)
    yv = mk["Y"]
    bl = tuple(2 * (y - t) for y, t in zip(yv, t3r, strict=True))
    level = sum(2 / c.ip(a, a) for a in s2)
    return {"s3": s3, "su3": (s3[0][0], s3[1][0]), "su2": s2, "factors": tuple(factors),
            "Y": yv, "k_Y": mk["k_Y"], "k_2": level, "T3R": t3r, "BL": bl,
            "index": c29.sm_index_general(s3, s2, yv)}


def mixed_charges(i: int, j: int) -> int:
    """Number of weight states charged under both g0 factors i and j (a vev that breaks
    SU(2)_i x SU(2)_j to its diagonal needs such a state)."""
    c = c27._ct()
    fr = c.factor_roots()
    return sum(m for (w, _, _), m in c.classes()
               if any(c.ip(w, r) for r in fr[i]) and any(c.ip(w, r) for r in fr[j]))


def _lab(w, r) -> int:
    c = c27._ct()
    return int(2 * c.ip(w, r) / c.ip(r, r))


def _colour_roots(emb: dict) -> list:
    a, b = emb["su3"]
    ab = tuple(x + y for x, y in zip(a, b, strict=True))
    return [r for x in (a, b, ab) for r in (x, tuple(-y for y in x))]


def _no_neighbour(i: int, roots: list) -> bool:
    c = c27._ct()
    cl = c.classes()
    present = {s for s, _ in cl}
    (w, t, rb), _ = cl[i]
    return all(c.ip(w, r) == 0 for r in roots) and not any(
        (tuple(x + y for x, y in zip(w, r, strict=True)), t, rb) in present for r in roots)


def c48_items(emb: dict, keep_ps: bool = False) -> dict:
    """Vev candidates for SU(3) x SU(2)_diag x U(1)_Y-preserving vacua at c48 (Y = 0): weight
    states that are singlets of colour and of every su(2) factor in the diagonal ('single'),
    and, for each pair of those factors, the diagonal-singlet superpositions w(+,-) - w(-,+)
    of their (2, 2) bidoublets ('bidoublet': a pair of classes; its D-term weight is the mean).
    keep_ps: also singlets of su(4) and su(2)_R (Pati-Salam x SU(2)_diag kept)."""
    c = c27._ct()
    cl = c.classes()
    fr = c.factor_roots()
    croots = _colour_roots(emb)
    extra = list(fr[2]) + list(fr[6]) if keep_ps else []
    diag = [r for f in emb["factors"] for r in fr[f]]
    single = [i for i in range(len(cl)) if c.ip(cl[i][0][0], emb["Y"]) == 0
              and _no_neighbour(i, croots + diag + extra)]
    idx = {s: i for i, (s, _) in enumerate(cl)}
    bid = []
    for (fa, a), (fb, b) in itertools.combinations(zip(emb["factors"], emb["su2"],
                                                       strict=True), 2):
        others = [r for f in emb["factors"] if f not in (fa, fb) for r in fr[f]]
        for i, ((w, t, rb), _) in enumerate(cl):
            if c.ip(w, emb["Y"]) or (_lab(w, a), _lab(w, b)) != (1, -1):
                continue
            if not _no_neighbour(i, croots + extra + others):
                continue
            w2 = tuple(x - y + z for x, y, z in zip(w, a, b, strict=True))
            j = idx.get((w2, t, rb))
            wpp = tuple(x + z for x, z in zip(w, b, strict=True))
            wmm = tuple(x - y for x, y in zip(w, a, strict=True))
            if j is not None and (wpp, t, rb) in idx and (wmm, t, rb) in idx:
                bid.append(((fa, fb), (i, j)))
    return {"single": single, "bidoublet": bid}


def _item_weight(item: tuple) -> tuple:
    cl = c27._ct().classes()
    ws = [cl[i][0][0] for i in item]
    return tuple(sum(v, F(0)) / len(ws) for v in zip(*ws, strict=True))


def lp_vertex_items(items: list, forced: list, seed: int = 0) -> list | None:
    """A vertex of {x >= 0 : sum x_I mu_I = -t_A, sum_{I in g} x_I >= 1 for each group g of
    forced} over items (an item is a tuple of classes whose vev is an equal-norm superposition;
    mu_I is their mean)."""
    from scipy.optimize import linprog

    c = c27._ct()
    a = np.array([[float(x) for x in _item_weight(it)] for it in items]).T
    b = -np.array([float(x) for x in c.anomalous()["t_A"]])
    groups = [set(g) for g in forced if g]
    kw = {}
    if groups:
        kw = {"A_ub": -np.array([[1.0 if it in g else 0.0 for it in items] for g in groups]),
              "b_ub": [-1.0] * len(groups)}
    rng = np.random.default_rng(seed)
    lp = linprog(rng.random(len(items)), A_eq=a, b_eq=b, bounds=[(0, None)] * len(items),
                 method="highs", **kw)
    if lp.status != 0:
        return None
    return [items[i] for i in range(len(items)) if lp.x[i] > 1e-9]


def f_sources_pool(S: list, first: bool = False) -> list:
    """F sources (gauge, Z6, cubic H) at vevs on the weight classes S (superposition members
    included). Independent weights: exact unique exponents; dependent: integer program (up to
    degree 40). first: stop at the first source found."""
    c = c27._ct()
    cl = c.classes()
    import sympy as sp

    rk = sp.Matrix([[sp.Rational(str(x)) for x in cl[i][0][0]] for i in S]).rank()
    if rk == len(S):
        return f_sources_exact(S)[:1] if first else f_sources_exact(S)
    sset = set(S)
    out = []
    S = list(S)
    zero = (F(0),) * len(cl[0][0][0])

    def cubic(target, fixed):
        """Exact cubic-order test (H-momentum included): two or three vev factors."""
        nf = 3 - len(fixed)
        for ms in itertools.combinations_with_replacement(range(len(S)), nf):
            ws = [cl[S[x]][0][0] for x in ms]
            if tuple(sum(v, F(0)) for v in zip(*ws, strict=True)) == target and c.rules_ok(
                    list(fixed) + [cl[S[x]][0][1:] for x in ms]):
                return tuple(ms.count(x) for x in range(len(S)))
        return None

    n3 = cubic(zero, [])
    r = (3, n3) if n3 else semigroup_degree(S, zero, [], 40, with_n=True, dmin=4)
    if r is not None:
        out.append((r[0], None, r[1]))
        if first:
            return out
    for j, ((w, t, rb), mult) in enumerate(cl):
        if j in sset and mult == 1:
            continue
        tgt = tuple(-x for x in w)
        n2 = cubic(tgt, [(t, rb)])
        r = (2, n2) if n2 else semigroup_degree(S, tgt, [(t, rb)], 40, with_n=True, dmin=3)
        if r is not None:
            out.append((r[0] + 1, j, r[1]))
            if first:
                return out
    return sorted(out, key=lambda x: (x[0], x[1] is not None))


def branch_flat_items(items: list, forced: list, budget: int = 20000) -> dict:
    """branch_flat_exact over items (weight states and bidoublet superpositions) with at least
    one item of every group in forced (a list of lists) in every vacuum. Conflicts: two vev
    classes of one (t, r_B) whose weights differ by a root (members of one item excepted).
    Branch on the items that meet the support of the first F source."""
    c = c27._ct()
    cl = c.classes()
    roots = set(c.point_b()["roots"])
    stack, seen = [frozenset()], set()
    found, nodes = set(), 0
    while stack and nodes < budget:
        rem = stack.pop()
        if rem in seen:
            continue
        seen.add(rem)
        nodes += 1
        pool = [it for it in items if it not in rem]
        fpool = [[it for it in g if it not in rem] for g in forced]
        if any(not g for g in fpool):
            continue
        s_ = lp_vertex_items(pool, fpool, 0)
        if s_ is None:
            continue
        bad = None
        for x, y in itertools.combinations(s_, 2):
            for i in x:
                for j in y:
                    (wi, ti, ri), _ = cl[i]
                    (wj, tj, rj), _ = cl[j]
                    if (ti, ri) == (tj, rj) and tuple(
                            p - q for p, q in zip(wi, wj, strict=True)) in roots:
                        bad = (x, y)
        if bad:
            stack += [rem | {bad[0]}, rem | {bad[1]}]
            continue
        flat = [i for it in s_ for i in it]
        src = f_sources_pool(flat)
        if src:
            _, _, n = src[0]
            if n is None:
                stack += [rem | {it} for it in s_]
            else:
                hit = {flat[x] for x, k in enumerate(n) if k}
                stack += [rem | {it} for it in s_ if hit & set(it)]
        else:
            found.add(tuple(s_))
    return {"complete": not stack, "nodes": nodes, "found": sorted(found)}


def charge_audit(emb: dict) -> dict:
    """Electric charge Q = T3_diag + Y of every weight state at c48 and the colour triality tau.
    Returns the weight-state counts of colour-singlet states with fractional Q, split by
    whether Q = 2 tau / 3 + d_3 / 2 (mod 1) with d_3 the duality of the hidden su(2) factor 3
    (then an unbroken, confining su(2)_3 binds them into integer charges) or not ('free')."""
    c = c27._ct()
    cl = c.classes()
    a, b = emb["su3"]
    a3 = c.point_b()["factors"][3]["simple"][0]
    out = {"confinable": Counter(), "free": Counter()}
    for (w, t, _), m in cl:
        p, q = _lab(w, a), _lab(w, b)
        tau = (p - q) % 3
        t2 = sum(_lab(w, r) for r in emb["su2"])
        y = c.ip(w, emb["Y"])
        qe = F(t2, 2) + y
        if (qe - F(2 * tau, 3)) % 1 == 0:
            continue
        d3 = _lab(w, a3) % 2
        key = ((p, q), t2, y, t)
        if (qe - F(2 * tau, 3) - F(d3, 2)) % 1 == 0:
            out["confinable"][key] += m
        else:
            out["free"][key] += m
    return out


def lp_vertex_must(pool: list, must: list, eps: float = 1e-3, seed: int = 0) -> list | None:
    """A vertex of {x >= 0 : sum x_i mu_i = -t_A, x_m >= eps for m in must} (random cost):
    a D-flat weight vacuum containing every state of must, or None."""
    from scipy.optimize import linprog

    c = c27._ct()
    cl = c.classes()
    a = np.array([[float(x) for x in cl[i][0][0]] for i in pool]).T
    b = -np.array([float(x) for x in c.anomalous()["t_A"]])
    ms = set(must)
    rng = np.random.default_rng(seed)
    lp = linprog(rng.random(len(pool)), A_eq=a, b_eq=b,
                 bounds=[(eps if i in ms else 0, None) for i in pool], method="highs")
    if lp.status != 0:
        return None
    return [pool[i] for i in range(len(pool)) if lp.x[i] > 1e-9 or pool[i] in ms]


def flat_vacuum_with(pool: list, must: list, budget: int = 400) -> dict:
    """Branch search for a D-flat, conflict-free vacuum over pool, F-flat to all orders by the
    rules (exact or integer program), that contains every state of must (e.g. the vevs of an
    effective Yukawa). Returns the first one found, or why none: 'infeasible' (no D-flat point
    with all of must), 'blocked' (every branch hits a conflict or F source inside must)."""
    c = c27._ct()
    stack, seen, nodes = [frozenset()], set(), 0
    reasons = Counter()
    while stack and nodes < budget:
        rem = stack.pop()
        if rem in seen:
            continue
        seen.add(rem)
        nodes += 1
        s_ = lp_vertex_must([i for i in pool if i not in rem], must)
        if s_ is None:
            reasons["infeasible"] += 1
            continue
        bad = [p for p in c.conflicts(s_)]
        if bad:
            free = [x for x in bad[0] if x not in must]
            if not free:
                reasons["conflict_in_must"] += 1
            stack += [rem | {x} for x in free]
            continue
        src = f_sources_pool(s_)
        if not src:
            return {"found": True, "S": tuple(s_), "nodes": nodes}
        _, _, n = src[0]
        hit = set(s_) if n is None else {s_[x] for x, k in enumerate(n) if k}
        free = sorted(hit - set(must))
        if not free:
            reasons["source_in_must"] += 1
        stack += [rem | {x} for x in free]
    return {"found": False, "complete": not stack, "nodes": nodes, "reasons": dict(reasons)}


def greedy_flat_vacuum(pool: list, must: list, seed: int = 0, eps: float = 1e-3) -> dict:
    """Randomised construction of a vacuum containing must: grow a conflict-free set M from
    must, adding pool states (first those of a random D-flat point with must, then the rest in
    random order) while M stays F-flat (f_sources_pool, which is
    exact for independent weights and an integer program up to degree 40 otherwise); then look
    for a D-flat point on M with every state of must switched on. F-flatness by the rules is
    inherited by subsets, so the support of that point is a D- and F-flat vacuum containing
    must. Returns {'found', 'S' (support), 'M' (the flat set)}."""
    c = c27._ct()
    m = list(must)
    if c.conflicts(m) or f_sources_pool(m):
        return {"found": False, "M": tuple(m), "reason": "must not flat"}
    rng = np.random.default_rng(seed)
    first = lp_vertex_must(pool, list(must), eps, seed) or []
    rest = [int(x) for x in rng.permutation([i for i in pool if i not in m])]
    order = [x for x in first if x not in m] + [x for x in rest if x not in first]
    for x in order:
        trial = m + [x]
        if c.conflicts(trial) or f_sources_pool(trial):
            continue
        m = trial
    s_ = lp_vertex_must(m, list(must), eps)
    if s_ is None:
        return {"found": False, "M": tuple(sorted(m)), "reason": "no D-flat point"}
    return {"found": True, "S": tuple(sorted(s_)), "M": tuple(sorted(m))}


# --------------------------------------------- Pati-Salam -> SM without supersymmetry: nu^c


def nu_cubics(vec: dict) -> list:
    """Renormalisable couplings nu^c A B (weights add to zero, Z6, H-momentum) of every SM
    singlet with B - L != 0 (the nu^c directions) at the loaded point. A radiative (one-loop)
    negative mass^2 for nu^c, as for the Higgs in the MSSM, needs such couplings.
    [(nu class, A class, B class, (t_nu, t_A, t_B))]."""
    c = c27._ct()
    cl = c.classes()
    idx = {s[0]: [] for s, _ in cl}
    for i, (s, _) in enumerate(cl):
        idx[s[0]].append(i)
    out = []
    for n in c27.sm_singlets(vec):
        wn, tn, rn = cl[n][0]
        if c.ip(wn, vec["BL"]) == 0:
            continue
        for a, ((wa, ta, ra), _) in enumerate(cl):
            wb = tuple(-x - y for x, y in zip(wn, wa, strict=True))
            for b in idx.get(wb, []):
                if b < a:
                    continue
                tb, rbb = cl[b][0][1:]
                if c.rules_ok([(tn, rn), (ta, ra), (tb, rbb)]):
                    out.append((n, a, b, (tn, ta, tb)))
    return out


def ps_breaking_estimate(mu2: float, g2: float = 0.5, d_coeff: float = 1.25) -> dict:
    """Non-supersymmetric Pati-Salam breaking by a negative mass^2 -mu2 of nu^c, with the
    D-term quartic of R593 (minimum over the other SM singlets: d_coeff x^2 in units
    g^2/2 = 1, x = |nu^c|^2, d_coeff = 5/4 at c52, c33, c48):
        V(x) = -mu2 x + (g^2 / 2) d_coeff x^2  ->  x0 = mu2 / (g^2 d_coeff),
    and the heavy vector mass M_V^2 ~ g^2 x0 (order of magnitude: the W_R / leptoquark mass,
    up to group factors of order one). Units: whatever mu2 is in."""
    x0 = mu2 / (g2 * d_coeff)
    return {"x0": x0, "vev": math.sqrt(x0), "M_V": math.sqrt(g2 * x0),
            "V_min": -mu2 * x0 / 2}


# --------------------------------------------- gauge couplings with any levels (one loop)

B_SM = (41 / 6, -19 / 6, -7.0)  # one-loop b of U(1)_Y (unnormalised), SU(2), SU(3)
B_MSSM = (11.0, 1.0, -3.0)
ALPHA_EM_INV_MZ = 127.95
M_Z = 91.1876
KAPLUNOVSKY = 5.27e17


def levels_running(k_y: float, k_2: float, k_3: float = 1.0, susy: bool = False,
                   m_susy: float = 1.0e3) -> dict:
    """One-loop top-down running with Kac-Moody levels (k_Y, k_2, k_3) at M_string = g * 5.27e17
    GeV (Kaplunovsky; no thresholds): alpha_a^-1(M_string) = k_a / alpha_string. alpha_string
    is fixed by alpha_em(M_Z) = 1/127.95 (bisection); returns sin^2 theta_W(M_Z), alpha_s(M_Z),
    alpha_string^-1, M_string. susy: MSSM b above m_susy, SM below."""
    ks = (k_y, k_2, k_3)

    def at_mz(au):
        ms = math.sqrt(4 * math.pi / au) * KAPLUNOVSKY
        a = [k * au for k in ks]
        mu = ms
        if susy and m_susy < ms:
            a = [x + b / (2 * math.pi) * math.log(mu / m_susy) for x, b in zip(a, B_MSSM,
                                                                              strict=True)]
            mu = m_susy
        return [x + b / (2 * math.pi) * math.log(mu / M_Z) for x, b in zip(a, B_SM,
                                                                          strict=True)], ms

    lo, hi = 0.05, 500.0
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        a, _ = at_mz(mid)
        if a[0] + a[1] > ALPHA_EM_INV_MZ:
            hi = mid
        else:
            lo = mid
    au = math.sqrt(lo * hi)
    a, ms = at_mz(au)
    return {"sin2": a[1] / (a[0] + a[1]), "alpha_s": 1 / a[2] if a[2] > 0 else float("nan"),
            "alpha_u_inv": au, "m_string": ms}


def yukawa_vacuum_milp(pool: list, fields: tuple, max_iter: int = 200, big: float = 1e4,
                       eps: float = 1e-3, dmax: int = 40, cuts: list | None = None) -> dict:
    """Complete search for a vacuum T (subset of pool) that is D-flat with every state of T
    switched on, conflict-free, F-flat by the rules, and contains the vevs of an effective
    Yukawa f1 f2 H prod phi^n (fields = the three weight classes). One mixed-integer program:
    binaries z_i (i in T), D-flat point x (eps z <= x <= big z, sum x mu = -t_A), exponents n
    (n_i <= dmax z_i, sum n mu = -(mu1 + mu2 + mu3), Z6), no conflicting pair. Each T found is
    checked with f_sources_pool; an F source adds the lazy cut sum_{supp} z <= |supp| - 1
    (every T containing the source's support has it). Infeasible = no such vacuum (for these
    rules and dmax). cuts: lazy cuts carried over between calls (lists of pool states)."""
    from scipy.optimize import Bounds, LinearConstraint, milp

    c = c27._ct()
    cl = c.classes()
    den = c._den([s[0] for s, _ in cl])
    k = len(pool)
    dim = len(cl[0][0][0])
    mu = np.array([[float(cl[i][0][0][r]) for i in pool] for r in range(dim)])
    mui = np.round(mu * den)
    ta = np.array([float(x) for x in c.anomalous()["t_A"]])
    tgt = -np.sum([[float(x) for x in cl[f][0][0]] for f in fields], axis=0)
    t0 = sum(cl[f][0][1] for f in fields)
    tw = np.array([float(cl[i][0][1]) for i in pool])
    conf = c.conflicts(list(pool))
    pos = {s: q for q, s in enumerate(pool)}
    cuts = [] if cuts is None else cuts
    cubic_ok = c.rules_ok([cl[f][0][1:] for f in fields])
    # variable layout: z (k), x (k), n (k), m (1)
    nv = 3 * k + 1

    def row(entries):
        r = np.zeros(nv)
        for j, v in entries:
            r[j] += v
        return r

    for it in range(max_iter):
        a, lo, hi = [], [], []
        for d in range(dim):           # D-flat
            a.append(row([(k + q, mu[d, q]) for q in range(k)]))
            lo.append(-ta[d])
            hi.append(-ta[d])
            a.append(row([(2 * k + q, mui[d, q]) for q in range(k)]))
            lo.append(round(tgt[d] * den))
            hi.append(round(tgt[d] * den))
        a.append(row([(2 * k + q, tw[q]) for q in range(k)] + [(3 * k, -6.0)]))
        lo.append(-t0)
        hi.append(-t0)
        for q in range(k):
            a.append(row([(k + q, 1.0), (q, -eps)]))
            lo.append(0.0)
            hi.append(np.inf)
            a.append(row([(k + q, 1.0), (q, -big)]))
            lo.append(-np.inf)
            hi.append(0.0)
            a.append(row([(2 * k + q, 1.0), (q, -float(dmax))]))
            lo.append(-np.inf)
            hi.append(0.0)
        for i, j in conf:
            a.append(row([(pos[i], 1.0), (pos[j], 1.0)]))
            lo.append(-np.inf)
            hi.append(1.0)
        for cut in cuts:
            a.append(row([(pos[i], 1.0) for i in cut]))
            lo.append(-np.inf)
            hi.append(len(cut) - 1.0)
        if not cubic_ok:               # n = 0 would be a cubic failing the H-momentum rule
            a.append(row([(2 * k + q, 1.0) for q in range(k)]))
            lo.append(1.0)
            hi.append(np.inf)
        integ = np.concatenate([np.ones(k), np.zeros(k), np.ones(k), [1]])
        lb = np.concatenate([np.zeros(3 * k), [-1e6]])
        ub = np.concatenate([np.ones(k), np.full(k, big), np.full(k, dmax), [1e6]])
        cost = np.concatenate([np.ones(k), np.zeros(k), np.full(k, 1e-3), [0]])
        res = milp(cost, constraints=LinearConstraint(np.array(a), lo, hi), integrality=integ,
                   bounds=Bounds(lb, ub))
        if res.status != 0:
            return {"found": False, "iterations": it, "cuts": cuts, "status": res.status}
        z = res.x[:k] > 0.5
        T = [pool[q] for q in range(k) if z[q]]
        n = tuple(int(round(v)) for v in res.x[2 * k:3 * k])
        src = f_sources_pool(T, first=True)
        if not src:
            return {"found": True, "T": tuple(T), "degree": 3 + sum(n),
                    "n": {pool[q]: n[q] for q in range(k) if n[q]}, "iterations": it,
                    "cuts": cuts}
        for _, _, ns in src:
            supp = sorted(T) if ns is None else sorted(T[q] for q, e in enumerate(ns) if e)
            if supp not in cuts:
                cuts.append(supp)
    return {"found": None, "iterations": max_iter, "cuts": cuts}


def small_cuts(pool: list) -> list:
    """Lazy cuts for yukawa_vacuum_milp known in advance: every single state and every pair of
    pool states that already has an F source (exact test; such a state or pair can never be
    in a flat vacuum together)."""
    out = []
    bad1 = set()
    for i in pool:
        if f_sources_pool([i]):
            out.append([i])
            bad1.add(i)
    good = [i for i in pool if i not in bad1]
    for i, j in itertools.combinations(good, 2):
        if f_sources_pool([i, j]):
            out.append([i, j])
    return out
