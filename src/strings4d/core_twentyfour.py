"""R480-R484: the landscape of flat vacua that keep su(3)_B x su(2)_7 in the balanced form
1^7 2^-5 3^-5 6^7, their hypercharges and net Standard-Model content, and the running of the
couplings with the string levels k_3 = 2, k_2 = 1, k_Y (R461).

Author: opus-5.5-high (2026-12-16). Note: notes/core-24.md. Only the primes 2 and 3.

Part A (R480): vacuum census. The candidate vev states are the 141 weight-state classes
(charges, t, r_B) of core_eighteen that are singlets of su(3)_B and su(2)_7 (R432 filter).
A D-flat direction with the Fayet-Iliopoulos term is sum_i w_i mu_i = -t_A with w_i > 0; its
minimal supports (vertices of the polytope) are found (i) exhaustively up to 4 vevs (vectorised
normal equations, then exact weights) and (ii) by random-cost LP vertices for larger supports.
F-flatness: core_eighteen.flat_degree up to core_eighteen.all_orders_bound (R389 rules:
gauge invariance, Z6 twist, H-momentum of cubic terms; necessary rules, so "flat" is robust).

Part B (R481-R482): hypercharge and net content per vacuum. Key fact (exact, used throughout):
mass terms pair R with Rbar of the unbroken group, so the *net* content under
su(3)_B x su(2)_7 x Y depends only on Y, not on which fields get mass; and Y . t_A = 0 is automatic
(Y annihilates the vevs and -t_A = sum w_i mu_i). The net number of (3bar, 2) of R432 is an index
(no (3, 2) anywhere), so every such vacuum has exactly ONE net quark doublet: at most one complete
family. For each vacuum the Y-space is the unbroken u(1)^n; with Y(Q) = 1/6 we scan every point
cut out by up to n - 1 target conditions (u^c, d^c on colour-triplet classes, L / H on colourless
su(2)_7 doublets, e^c on colourless singlets) and score the net content.

Part C (R483): running. One- and two-loop gauge running for arbitrary content (general
Machacek-Vaughn formulae for Weyl fermions and complex scalars; supersymmetric Martin-Vaughn
form for chiral superfields), with string boundary conditions k_a alpha_a^-1... i.e.
alpha_a^-1(M_s) = k_a alpha_string^-1, M_s = g_string * 5.27e17 GeV (Kaplunovsky), alpha_string
fixed by alpha_em(M_Z); predictions of sin^2 theta_W(M_Z) and alpha_s(M_Z). Gauge-only two-loop
terms (no u^c, hence no top Yukawa in the net content).

Conventions as core_eighteen / core_twentythree (k_Y = 2 |y|^2, k = 5/3 for SU(5)).
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_eighteen as c18
from strings4d import core_fourteen as c14
from strings4d import core_twentyone as c21
from strings4d import core_twentythree as c23

F = Fraction
BALANCED = c21.BALANCED
SU2_7, SU3_B = c23.SU2_7, c23.SU3_B


# ------------------------------------------------------------- Part A: the vacuum census


@cache
def candidates(key: tuple = BALANCED) -> tuple:
    """Indices (into core_eighteen.classes) of the su(3)_B- and su(2)_7-singlet weight states."""
    cl = c18.classes(key)
    return tuple(i for i in range(len(cl)) if c18.neighbours_ok(i, (SU2_7, SU3_B), key))


def _float_data(key: tuple):
    cl = c18.classes(key)
    cand = candidates(key)
    m = np.array([[float(x) for x in cl[i][0][0]] for i in cand])
    t = np.array([float(x) for x in c18.anomalous(key)["t_A"]])
    return cand, m, t


def small_supports(kmax: int = 4, key: tuple = BALANCED) -> dict:
    """Every support S of at most kmax candidate states with linearly independent weights and
    -t_A = sum w_i mu_i, all w_i > 0 (exhaustive: normal equations on every k-subset, then the
    exact weights of core_eighteen.exact_weights). {k: [S, ...]}."""
    cand, m, t = _float_data(key)
    g, b, tt = m @ m.T, m @ t, t @ t
    n = len(cand)
    out: dict = {}

    def proc(cb):
        gs = g[cb[:, :, None], cb[:, None, :]]
        ok = np.abs(np.linalg.det(gs)) > 1e-9
        cb, gs = cb[ok], gs[ok]
        w = np.linalg.solve(gs, -b[cb][..., None])[..., 0]
        r = np.einsum("ni,nij,nj->n", w, gs, w) + 2 * np.einsum("ni,ni->n", w, b[cb]) + tt
        return cb[(np.abs(r) < 1e-8) & (w.min(axis=1) > 1e-9)]

    for k in range(1, kmax + 1):
        found = []
        for i in range(n):
            rest = list(itertools.combinations(range(i + 1, n), k - 1))
            if not rest:
                continue
            cb = np.concatenate([np.full((len(rest), 1), i, dtype=np.int64),
                                 np.array(rest, dtype=np.int64).reshape(len(rest), k - 1)],
                                axis=1)
            found.extend(tuple(cand[j] for j in row) for row in proc(cb))
        out[k] = [s for s in found if c18.exact_weights(list(s), key) is not None]
    return out


def lp_vertices(seeds: range = range(400), key: tuple = BALANCED) -> Counter:
    """Random-cost LP vertices over the candidates, dropping one state of a conflicting pair
    (same class, weights differing by a root) until none is left. {sorted S: hits}."""
    cand = list(candidates(key))
    found: Counter = Counter()
    for seed in seeds:
        pool = list(cand)
        rng = np.random.default_rng(5000 + seed)
        s = None
        for it in range(80):
            s = c18.lp_vertex(pool, key, seed + 7 * it)
            if s is None:
                break
            bad = c18.conflicts(s, key)
            if not bad:
                break
            drop = bad[rng.integers(len(bad))][rng.integers(2)]
            pool = [i for i in pool if i != drop]
        if s is None or c18.conflicts(s, key):
            continue
        found[tuple(sorted(s))] += 1
    return found


def assess(S: tuple, key: tuple = BALANCED, dcap: int | None = None) -> dict:
    """D-flat weights, conflicts, all-orders bound, F-flat degree (up to the bound or dcap),
    roots kept per factor of g0 and the unbroken algebra."""
    S = list(S)
    fac = c14.g0_structure(key)["factors"]
    u = c18.unbroken(S, key)
    rpf = u["roots_per_factor"]
    bound = c18.all_orders_bound(S, key)["degree"]
    d = bound if dcap is None else min(bound, dcap)
    flat = c18.flat_degree(S, min(3, d), key)  # cheap first pass: cubic sources
    if flat >= min(3, d) and d > 3:
        flat = c18.flat_degree(S, d, key)
    return {"S": tuple(S), "w": c18.exact_weights(S, key), "conflicts": len(c18.conflicts(S, key)),
            "bound": bound, "flat": flat, "all_orders": flat >= bound,
            "roots_per_factor": tuple(rpf),
            "broken": tuple(i for i in range(len(fac)) if rpf[i] == 0),
            "partial": tuple(i for i in range(len(fac)) if 0 < rpf[i] < len(fac[i]["all"])),
            "keeps_colour_weak": rpf[SU2_7] == 2 and rpf[SU3_B] == 6,
            "dim": u["dim"], "u1": u["u1"], "types": tuple(u["types"])}


def census(seeds: range = range(400), key: tuple = BALANCED) -> dict:
    """The R480 landscape: exhaustive supports up to 4 vevs plus LP vertices for `seeds`, each
    assessed (assess). Slow (~1 h on one core: the F-flat degree of the large supports)."""
    sup = {tuple(sorted(s)) for s in small_supports(4, key)[4]}
    sup |= set(lp_vertices(seeds, key))
    rows = [assess(s, key) for s in sorted(sup, key=lambda s: (len(s), s))]
    flat = [r for r in rows if r["all_orders"]]
    return {"supports": len(rows), "by_size": Counter(len(r["S"]) for r in rows),
            "all_orders_flat": [r["S"] for r in flat],
            "groups": Counter(r["roots_per_factor"] for r in flat),
            "failing_degree": Counter(r["flat"] + 1 for r in rows if not r["all_orders"])}


def states_of(S: tuple, key: tuple = BALANCED) -> tuple:
    cl = c18.classes(key)
    return tuple(cl[i][0] for i in S)


# ------------------------------------------------ Part B: hypercharge and net SM content


@cache
def u1_basis(states: tuple, key: tuple = BALANCED) -> sp.Matrix:
    """Null space of the vev rest charges (columns): the unbroken u(1)^n, same basis as
    core_twentythree.light_spectrum."""
    vd = c23.vacuum(states, key)
    vr = sp.Matrix([list(c23.rest(p, vd, key)) for p, _, _ in vd["vevs"]])
    return sp.Matrix.hstack(*vr.nullspace())


@cache
def field_classes(states: tuple, key: tuple = BALANCED) -> tuple:
    """All massless chiral fields of the vacuum (before masses) as
    (su(3)_B labels, su(2)_7 dim, other-factor multiplicity, u(1)^n charges, number)."""
    vd = c23.vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    nm = u1_basis(states, key)
    eaten = Counter(c23.eaten(states, key))
    cnt: Counter = Counter()
    for f in c23.fields(states, key):
        if eaten[f] > 0:
            eaten[f] -= 1
            continue
        d = c23.dims(f[0], vd, key)
        q = tuple(c23._q(x) for x in (sp.Matrix([list(f[1])]) * nm))
        other = math.prod(x for k, x in enumerate(d) if k not in (jb, jw))
        cnt[(f[0][jb], d[jw], q)] += other
    return tuple((lb, w, 1, q, n) for (lb, w, q), n in sorted(cnt.items(), key=str))


SM_NAMES = {((0, 1), 2, F(1, 6)): "Q", ((1, 0), 1, F(-2, 3)): "u^c", ((1, 0), 1, F(1, 3)): "d^c",
            ((0, 0), 2, F(-1, 2)): "L", ((0, 0), 2, F(1, 2)): "H_u", ((0, 0), 1, F(1)): "e^c",
            ((0, 0), 1, F(0)): "N"}


def net_content(yc: tuple, states: tuple, key: tuple = BALANCED) -> Counter:
    """Net N(R) - N(Rbar) under su(3)_B x su(2)_7 x Y (positive entries; SM-named where
    possible). Colourless Y = 0 singlets are dropped (they are their own conjugates)."""
    tot: Counter = Counter()
    for lb, w, _, q, n in field_classes(states, key):
        y = sum((a * b for a, b in zip(yc, q, strict=True)), F(0))
        tot[(lb, w, y)] += n
    net: Counter = Counter()
    for (lb, w, y), m in tot.items():
        net[(lb, w, y)] += m
        net[((lb[1], lb[0]), w, -y)] -= m
    return Counter({SM_NAMES.get(k, k): v for k, v in net.items()
                    if v > 0 and (any(k[0]) or k[2])})


def family_score(net: Counter) -> tuple:
    """(complete families, net u^c, net L, net e^c, net d^c)."""
    g = [net.get(x, 0) for x in ("Q", "u^c", "d^c", "L", "e^c")]
    return (min(g), g[1], g[3], g[4], g[2])


def _solve(rows: list, rhs: list):
    """Exact solution set of rows . x = rhs: (particular solution, null-space basis) or None."""
    m = sp.Matrix(rows)
    try:
        sol, par = m.gauss_jordan_solve(sp.Matrix(rhs))
    except ValueError:
        return None
    ps = list(par)
    x0 = [F(c14._fr(v)) for v in sol.subs({p: 0 for p in ps})]
    nb = [[F(c14._fr(v)) - x0[i] for i, v in enumerate(sol.subs({p: int(p == t) for p in ps}))]
          for t in ps]
    return x0, nb


def _targets(states: tuple, key: tuple) -> list:
    """(charge vector, target Y) hyperplanes: u^c / d^c for the colour-triplet su(2)_7 singlets,
    L for colourless doublets, e^c for colourless singlets."""
    out = set()
    for lb, w, _, q, _ in field_classes(states, key):
        if not any(q):
            continue
        if w == 1 and lb == (1, 0):
            out |= {(q, F(-2, 3)), (q, F(1, 3))}
        elif w == 1 and lb == (0, 1):
            out |= {(q, F(2, 3)), (q, F(-1, 3))}
        elif w == 2 and lb == (0, 0):
            out |= {(q, F(-1, 2)), (q, F(1, 2))}
        elif w == 1 and lb == (0, 0):
            out |= {(q, F(1)), (q, F(-1))}
    return sorted(out, key=str)


def quark_doublet_charge(states: tuple, key: tuple = BALANCED) -> tuple:
    q = [q for lb, w, _, q, _ in field_classes(states, key) if lb == (0, 1) and w == 2]
    assert len(q) == 1, "the (3bar, 2) is a single class"
    return q[0]


def _scores(cls, ys: np.ndarray) -> np.ndarray:
    """Vectorised family_score for many points: ys has shape (classes, points). Returns an
    integer array (points, 5): families, u^c, L, e^c, d^c (net, clipped at 0)."""
    eps = 1e-7

    def count(lb, w, y):
        tot = np.zeros(ys.shape[1])
        for i, (lb2, w2, _, _, n) in enumerate(cls):
            if lb2 == lb and w2 == w:
                tot += n * (np.abs(ys[i] - y) < eps)
        return tot

    q = count((0, 1), 2, 1 / 6) - count((1, 0), 2, -1 / 6)
    uc = count((1, 0), 1, -2 / 3) - count((0, 1), 1, 2 / 3)
    dc = count((1, 0), 1, 1 / 3) - count((0, 1), 1, -1 / 3)
    lep = count((0, 0), 2, -1 / 2) - count((0, 0), 2, 1 / 2)
    ec = count((0, 0), 1, 1.0) - count((0, 0), 1, -1.0)
    g = np.clip(np.stack([q, uc, dc, lep, ec], axis=1), 0, None)
    return np.stack([g.min(axis=1), g[:, 1], g[:, 3], g[:, 4], g[:, 2]], axis=1).astype(int)


@cache
def k_matrix(states: tuple, key: tuple = BALANCED) -> sp.Matrix:
    """Exact quadratic form of k_Y in the u(1)^n coordinates: k_Y(yc) = yc^T K yc."""
    n = u1_basis(states, key).shape[1]
    gm = sp.Matrix(c14._gm(key))
    cols = [sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in
                       y_vector(tuple(int(i == j) for i in range(n)), states, key)])
            for j in range(n)]
    m = sp.Matrix.hstack(*cols)
    return 2 * m.T * gm * m


def _family_min_k(kk: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Batched argmin of x^T K x subject to A x = b (K positive definite)."""
    ki = np.linalg.inv(kk)
    akat = np.einsum("mij,jk,mlk->mil", a, ki, a)
    lam = np.linalg.solve(akat, b[..., None])
    return np.einsum("ij,mkj,mkl->mi", ki, a, lam)


def hypercharge_scan(states: tuple, key: tuple = BALANCED, depth: int | None = None,
                     chunk: int = 100000, seed: int = 0) -> dict:
    """Y = sum yc_k q_k with Y(Q) = 1/6 and k <= depth (default n - 1, all the freedom) target
    conditions from _targets. Each family is evaluated at two points: its k_Y minimum and a
    generic point (extra random rows, fixed seed); at depth n - 1 both are the unique solution.
    Points are scored by family_score (vectorised floats); per score we keep the smallest k_Y.
    The best entries (most families, then u^c, L, e^c, d^c) and the smallest-k entry with at
    least one family are redone exactly. Returns the histogram {score: points}, the minimal k
    per score and the exact entries."""
    q0 = quark_doublet_charge(states, key)
    tg = _targets(states, key)
    n = len(q0)
    depth = n - 1 if depth is None else min(depth, n - 1)
    cls = field_classes(states, key)
    qm = np.array([[float(x) for x in q] for _, _, _, q, _ in cls])
    kk = np.array(k_matrix(states, key).tolist(), dtype=float)
    tr = np.array([[float(x) for x in q] for q, _ in tg]).reshape(len(tg), n)
    ty = np.array([float(y) for _, y in tg])
    rng = np.random.default_rng(seed)
    rnd_rows, rnd_rhs = rng.normal(size=(n, n)), rng.normal(size=n)
    hist: Counter = Counter()
    kmin: dict = {}
    for k in range(depth + 1):
        extra = n - 1 - k
        combs = itertools.combinations(range(len(tg)), k)
        while True:
            block = list(itertools.islice(combs, chunk))
            if not block:
                break
            idx = np.array(block, dtype=np.int64).reshape(len(block), k)
            m = len(block)
            a = np.zeros((m, k + 1, n))
            b = np.zeros((m, k + 1))
            a[:, 0, :] = np.array([float(x) for x in q0])
            b[:, 0] = 1 / 6
            if k:
                a[:, 1:, :] = tr[idx]
                b[:, 1:] = ty[idx]
            ok = np.linalg.matrix_rank(a) == k + 1
            if not ok.any():
                continue
            a, b, idx = a[ok], b[ok], idx[ok]
            pts = [(_family_min_k(kk, a, b), 0)]
            if extra:
                a2 = np.concatenate([a, np.broadcast_to(rnd_rows[:extra], (len(a), extra, n))], 1)
                b2 = np.concatenate([b, np.broadcast_to(rnd_rhs[:extra], (len(a), extra))], 1)
                good = np.abs(np.linalg.det(a2)) > 1e-9
                x2 = np.full((len(a), n), np.nan)
                x2[good] = np.linalg.solve(a2[good], b2[good][..., None])[..., 0]
                pts.append((x2, 1))
            for x, mode in pts:
                fin = np.all(np.isfinite(x), axis=1)
                if not fin.any():
                    continue
                xs, ids = x[fin], idx[fin]
                sc = _scores(cls, qm @ xs.T)
                kv = np.einsum("mi,ij,mj->m", xs, kk, xs)
                uniq, inv = np.unique(sc, axis=0, return_inverse=True)
                inv = inv.ravel()
                for u, row in enumerate(map(tuple, uniq)):
                    sel = np.nonzero(inv == u)[0]
                    hist[row] += len(sel)
                    j = sel[np.argmin(kv[sel])]
                    if row not in kmin or kv[j] < kmin[row][0] - 1e-9:
                        kmin[row] = (float(kv[j]), tuple(int(v) for v in ids[j]), mode)
    order = sorted(kmin, reverse=True)
    fam = [s for s in kmin if s[0] >= 1]
    picks = order[:4] + ([min(fam, key=lambda s: kmin[s][0])] if fam else [])
    exact = []
    for sc in dict.fromkeys(picks):
        exact.append(_exact_point(states, key, q0, tg, kmin[sc][1], kmin[sc][2], sc, seed))
    return {"targets": len(tg), "points": sum(hist.values()), "hist": hist,
            "kmin": {s: v[0] for s, v in kmin.items()}, "best": exact}


def _exact_point(states, key, q0, tg, sub, mode, sc, seed) -> dict:
    """Exact Y for a subset of target conditions: the k_Y minimum of the family (mode 0) or a
    generic rational point of it with the float score sc (mode 1)."""
    rows = [list(q0)] + [list(tg[i][0]) for i in sub]
    rhs = [F(1, 6)] + [tg[i][1] for i in sub]
    x0, nb = _solve(rows, rhs)
    if nb and mode == 0:
        kk = k_matrix(states, key)
        y0 = sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in x0])
        bm = sp.Matrix([[sp.Rational(v.numerator, v.denominator) for v in col] for col in nb]).T
        lam = (bm.T * kk * bm).solve(-(bm.T * kk * y0))
        x0 = [F(c14._fr(v)) for v in (y0 + bm * lam)]
    elif nb:
        for trial in itertools.product(range(-3, 4), repeat=len(nb)):
            xt = [a + sum((c * v[i] for c, v in zip(trial, nb, strict=True)), F(0))
                  for i, a in enumerate(x0)]
            if family_score(net_content(tuple(xt), states, key)) == tuple(sc):
                x0 = xt
                break
    yc = tuple(x0)
    net = net_content(yc, states, key)
    return {"score": family_score(net), "float_score": tuple(int(v) for v in sc),
            "conditions": [tg[i] for i in sub], "yc": yc, "k_Y": k_of(yc, states, key),
            "free": len(nb), "net": net, "exotic": exotic_count(net)}


def exotic_count(net: Counter) -> dict:
    """Net states outside the SM names: coloured (beyond the two index-forced sextets) and
    colourless with non-integer electric charge."""
    col, frac = 0, 0
    for k, v in net.items():
        if isinstance(k, str):
            continue
        lb, w, y = k
        if lb in ((2, 0), (0, 2)):
            continue
        if any(lb):
            col += v * w
        elif w == 2:
            frac += v * 2 * ((y + F(1, 2)).denominator != 1)
        else:
            frac += v * (y.denominator != 1)
    return {"coloured": col, "fractional_colourless": frac}


def y_vector(yc: tuple, states: tuple, key: tuple = BALANCED) -> tuple:
    """core_twentythree.y_vector with the u(1) basis of u1_basis (no light-spectrum call)."""
    vd = c23.vacuum(states, key)
    gm = c14._gm(key)
    nm = u1_basis(states, key)
    coef = [c23._q(x) for x in (nm * sp.Matrix([list(yc)]).T)]
    duals = []
    for i in vd["broken"]:
        s = vd["factors"][i]["simple"][0]
        duals.append(tuple(2 * c23._q(x) / c23._dotg(s, s, gm) for x in s))
    duals += [tuple(c23._q(x) for x in row) for row in c14.g0_structure(key)["u1"].tolist()]
    return tuple(sum((cf * d[k] for cf, d in zip(coef, duals, strict=True)), F(0))
                 for k in range(len(gm)))


def k_of(yc: tuple, states: tuple, key: tuple = BALANCED) -> F:
    y = y_vector(yc, states, key)
    return 2 * c23._dotg(y, y, c14._gm(key))


def _unused_min_k_family(x0: list, nb: list, states: tuple, key: tuple) -> tuple:
    """Minimal k_Y over x0 + span(nb) restricted to directions that change no net-content
    charge... simplified: over directions that leave every field's Y unchanged on the classes
    that carry net content; here we minimise over the directions of nb that keep the net
    content (exact R330 quadratic minimisation over the sub-family that preserves it)."""
    net0 = net_content(tuple(x0), states, key)
    keep = []
    for v in nb:
        trial = tuple(a + b for a, b in zip(x0, v, strict=True))
        if net_content(trial, states, key) == net0:
            keep.append(v)
    if not keep:
        return tuple(x0), k_of(tuple(x0), states, key)
    gm = sp.Matrix(c14._gm(key))
    y0 = sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in y_vector(tuple(x0), states,
                                                                              key)])
    cols = []
    for v in keep:
        yv = y_vector(tuple(v), states, key)
        cols.append(sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in yv]))
    bm = sp.Matrix.hstack(*cols)
    lam = (bm.T * gm * bm).solve(-(bm.T * gm * y0))
    yc = tuple(a + sum((F(c14._fr(lam[i])) * v[j] for i, v in enumerate(keep)), F(0))
               for j, a in enumerate(x0))
    if net_content(yc, states, key) != net0:  # the minimum left the net-preserving region
        return tuple(x0), k_of(tuple(x0), states, key)
    return yc, k_of(yc, states, key)
# ------------------------------------------------------------------ Part C: running

M_Z = 91.1876
ALPHA_EM_INV_MZ = 127.951
SIN2_MZ = 0.23121
ALPHA_S_MZ = 0.1180
KAPLUNOVSKY = 5.27e17
_S3 = {1: 0.0, 3: 0.5, 6: 2.5, 8: 3.0}
_C3 = {1: 0.0, 3: 4 / 3, 6: 10 / 3, 8: 3.0}
_CG = np.array([0.0, 2.0, 3.0])


def _s_c(d3: int, d2: int, y) -> tuple:
    """Dynkin indices S_a and Casimirs C_a (a = U(1)_GUT, SU(2), SU(3)) of one multiplet."""
    y2 = 0.6 * float(y) ** 2
    s = np.array([y2 * d3 * d2, d2 * (d2 ** 2 - 1) / 12 * d3, _S3[d3] * d2])
    c = np.array([y2, (d2 ** 2 - 1) / 4, _C3[d3]])
    return s, c


def betas(fermions=(), scalars=(), chiral=()) -> tuple:
    """(b_a, b_ab) for Weyl fermions and complex scalars (Machacek-Vaughn) or, if `chiral` is
    given, for a supersymmetric theory with those chiral superfields (Martin-Vaughn).
    Multiplets: (dim SU(3), dim SU(2), Y, number); U(1) GUT-normalised (alpha_1 = 5/3 alpha_Y).
    Convention: d alpha_a^-1 / d ln mu = -b_a / 2pi - sum_b b_ab alpha_b / 8 pi^2."""
    if chiral:
        b = -3 * _CG.copy()
        bb = np.diag(-6 * _CG ** 2)
        for d3, d2, y, n in chiral:
            s, c = _s_c(d3, d2, y)
            b += n * s
            bb += n * (np.diag(2 * s * _CG) + 4 * np.outer(s, c))
        return b, bb
    b = -11 / 3 * _CG.copy()
    bb = np.diag(-34 / 3 * _CG ** 2)
    for d3, d2, y, n in fermions:
        s, c = _s_c(d3, d2, y)
        b += n * 2 / 3 * s
        bb += n * (np.diag(10 / 3 * s * _CG) + 2 * np.outer(s, c))
    for d3, d2, y, n in scalars:
        s, c = _s_c(d3, d2, y)
        b += n * 1 / 3 * s
        bb += n * (np.diag(2 / 3 * s * _CG) + 4 * np.outer(s, c))
    return b, bb


def sm_content(families: int = 3) -> list:
    return [(3, 2, F(1, 6), families), (3, 1, F(-2, 3), families), (3, 1, F(1, 3), families),
            (1, 2, F(-1, 2), families), (1, 1, F(1), families)]


HIGGS = [(1, 2, F(1, 2), 1)]


def _run(a_inv, t0, t1, b, bb, two_loop, steps: int = 400):
    """RK4 for alpha_a^-1 in t = ln mu (gauge couplings only)."""
    h = (t1 - t0) / steps
    y = np.array(a_inv, dtype=float)

    pole = np.zeros(3, dtype=bool)

    def f(y):
        d = -b / (2 * math.pi)
        if two_loop:
            inv = np.where(pole, 0.0, 1 / np.where(pole, 1.0, y))
            d = d - bb @ inv / (8 * math.pi ** 2)
        return np.where(pole, 0.0, d)
    for _ in range(steps):
        k1 = f(y)
        k2 = f(y + h / 2 * k1)
        k3 = f(y + h / 2 * k2)
        k4 = f(y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        pole |= ~np.isfinite(y) | (y < 1)  # alpha > 1: non-perturbative, frozen
    return np.where(pole, np.nan, y)


def run_to_mz(alpha_str_inv: float, levels: tuple, content: list, susy: bool,
              m_susy: float = 1.0e3, two_loop: bool = True, higgs=HIGGS) -> np.ndarray:
    """alpha_a^-1(M_Z) (a = 1 GUT-normalised, 2, 3) from alpha_a^-1(M_s) = k_a alpha_str^-1
    (k_1 = 3/5 k_Y), M_s = g_str * 5.27e17 GeV. SUSY: chiral superfields `content` (+ gauginos)
    down to m_susy, then the fermions of `content` + `higgs` scalars; no SUSY: fermions +
    `higgs` scalars all the way. Gauge-only two-loop terms."""
    k3, k2, ky = levels
    ms = math.sqrt(4 * math.pi / alpha_str_inv) * KAPLUNOVSKY
    a = np.array([0.6 * ky, k2, k3]) * alpha_str_inv
    t = math.log(ms)
    if susy and m_susy < ms:
        b, bb = betas(chiral=content)
        a = _run(a, t, math.log(m_susy), b, bb, two_loop)
        a = a + _CG / (12 * math.pi)  # DR-bar -> MS-bar
        t = math.log(m_susy)
    b, bb = betas(fermions=content, scalars=higgs)
    return _run(a, t, math.log(M_Z), b, bb, two_loop)


def predict(levels: tuple, content: list, susy: bool, two_loop: bool = True,
            m_susy: float = 1.0e3, higgs=HIGGS) -> dict:
    """alpha_str fixed by alpha_em^-1(M_Z) = 5/3 alpha_1^-1 + alpha_2^-1 (bisection);
    predictions sin^2 theta_W(M_Z), alpha_s(M_Z) and M_s. nan: no perturbative solution."""
    def g(ai):
        a = run_to_mz(ai, levels, content, susy, m_susy, two_loop, higgs)
        return 5 / 3 * a[0] + a[1] - ALPHA_EM_INV_MZ, a

    grid = np.geomspace(400.0, 1.0, 200)
    prev, lo, hi = None, None, None
    for ai in grid:
        v, _ = g(ai)
        if not math.isfinite(v):
            prev = None
            continue
        if prev is not None and (v < 0) != (prev[1] < 0):
            lo, hi = prev[0], ai
            break
        prev = (ai, v)
    if lo is None:
        return {"sin2": float("nan"), "alpha_s": float("nan"), "alpha_str_inv": float("nan"),
                "m_s": float("nan")}
    vlo = g(lo)[0]
    for _ in range(60):
        mid = (lo + hi) / 2
        v, _ = g(mid)
        if math.isfinite(v) and (v < 0) == (vlo < 0):
            lo, vlo = mid, v
        else:
            hi = mid
    _, a = g(lo)
    aem = 5 / 3 * a[0] + a[1]
    return {"sin2": float(a[1] / aem),
            "alpha_s": float(1 / a[2]) if math.isfinite(a[2]) and a[2] > 0 else float("nan"),
            "alpha_str_inv": float(lo), "m_s": math.sqrt(4 * math.pi / lo) * KAPLUNOVSKY}


def r462_net_content() -> list:
    """The R462 net content of the R432 vacuum as (dim SU(3), dim SU(2), Y, number)."""
    return [(3, 2, F(1, 6), 1), (3, 1, F(1, 3), 9), (6, 2, F(-1, 6), 1), (6, 1, F(-1, 3), 1),
            (1, 2, F(1, 2), 1), (1, 1, F(1), 1), (1, 1, F(-1, 2), 16)]


def content_of(yc: tuple, states: tuple | None = None, key: tuple = BALANCED,
               light: bool = True) -> list:
    """(dim SU(3), dim SU(2), Y, number) of the light spectrum (R460 method) of a vacuum, or of
    its net content (light=False), under su(3)_B x su(2)_7 x Y; hidden factors as number."""
    states = states or c21._vacuum_states()
    vd = c23.vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    dim3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (2, 0): 6, (0, 2): 6, (1, 1): 8}
    cnt: Counter = Counter()
    if light:
        for lab, d, y, v in c23.charges_under(yc, states, key):
            cnt[(dim3[lab[jb]], d[jw], y)] += v * math.prod(d) // (d[jb] * d[jw])
    else:
        for k, v in net_content(yc, states, key).items():
            if isinstance(k, str):
                k = next(kk for kk, nm in SM_NAMES.items() if nm == k)
            lb, w, y = k
            cnt[(dim3[lb], w, y)] += v
    return [(d3, d2, y, n) for (d3, d2, y), n in sorted(cnt.items(), key=str)]


def running_table(content: list, levels: tuple) -> dict:
    """predict() for SUSY (M_S = 1 TeV) and no SUSY, one and two loops."""
    out = {}
    for name, susy in (("susy", True), ("nosusy", False)):
        for loops, tl in (("1l", False), ("2l", True)):
            r = predict(levels, content, susy, tl)
            out[f"{name}_{loops}"] = {k: (round(v, 5) if math.isfinite(v) else None)
                                      for k, v in r.items()}
    return out


def needed_levels(content: list, susy: bool, two_loop: bool = True, m_susy: float = 1.0e3,
                  higgs=HIGGS) -> dict:
    """Bottom-up: run the measured alpha_a(M_Z) up with `content` to M_s = g_2(M_s) * 5.27e17 GeV
    (k_2 = 1, fixed point iteration) and return the levels the data ask for there:
    k_3 = alpha_3^-1 / alpha_2^-1 and k_Y = (5/3) alpha_1^-1 / alpha_2^-1 at M_s."""
    aem = 1 / ALPHA_EM_INV_MZ
    a0 = np.array([0.6 * (1 - SIN2_MZ) / aem, SIN2_MZ / aem, 1 / ALPHA_S_MZ])
    ms = 4e17
    a = a0
    for _ in range(30):
        t = math.log(M_Z)
        a = a0.copy()
        if susy and m_susy < ms:
            b, bb = betas(fermions=content, scalars=higgs)
            a = _run(a, t, math.log(m_susy), b, bb, two_loop)
            a = a - _CG / (12 * math.pi)
            t = math.log(m_susy)
            b, bb = betas(chiral=content)
        else:
            b, bb = betas(fermions=content, scalars=higgs)
        a = _run(a, t, math.log(ms), b, bb, two_loop)
        if not np.isfinite(a[1]):
            break
        ms = math.sqrt(4 * math.pi / a[1]) * KAPLUNOVSKY
    return {"m_s": ms, "alpha2_inv": float(a[1]),
            "k3": float(a[2] / a[1]) if np.isfinite(a[2]) else float("nan"),
            "kY": float(5 / 3 * a[0] / a[1]) if np.isfinite(a[0]) else float("nan")}
