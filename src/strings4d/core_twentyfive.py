"""R500-: the su(4)_1 point of 6A x Z6-I (R441/R445) -- light spectrum, Pati-Salam breaking,
Yukawas, running; the su(7)_1 point (R442); a three-family landscape.

Author: opus-5.5-high (2026-12-16). Note: notes/core-25.md. Only the primes 2 and 3.

Input: the frozen spectrum of the su(4)_1 point (core_twentytwo_point_e7.json, frame (0, 2)),
read through core_twenty (use_point). The vacuum of R445 is S = [34, 36, 161] (three full
g0-singlets, weights 24, 12, 24).

Correction to core_twenty.mass_couplings / light_spectrum at this point: they conjugate su(n)
labels by reversing them, which assumes the simple roots are listed along the Dynkin chain. At
the su(4)_1 point the factor's simple roots are not (4 came out "self-conjugate"); here every
conjugation uses core_twentytwo._conj_hw (minus the lowest weight of the character), which does
not depend on the order.

Selection rules (as core_twenty, R389): gauge invariance at weight level, Z6 twist (sector labels
add to 0 mod 6), exact H-momentum (1, 1, 1) for cubics. They are necessary, not complete: they
can allow a term whose coefficient vanishes, never forbid an existing one. So "massive" counts are
upper bounds and "allowed" Yukawas are possibilities.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_twentytwo as c22

F = Fraction
VACUUM_R445 = (34, 36, 161)
# factor order of core_twenty.g0_factors() at this point (checked in tests):
# sp(6)_1, su(4)_1, su(2)_1, su(2)_3, su(2)_1', su(2)_3'


def ct():
    return c22._ct()


SU7_DATA = c22.E7_DATA.with_name("core_twentyfive_point_su7.json")


def load_e7() -> None:
    load_point(c22.E7_DATA)


def load_point(path) -> None:
    """Point core_twenty / core_twentytwo / this module at a frozen spectrum."""
    c22.use_point(path)
    for f in (_facs, _conj_tables, nodes_r445, _y_vectors):
        f.cache_clear()


def ip(x, y) -> F:
    return ct().ip(x, y)


def _neg(v) -> tuple:
    return tuple(-x for x in v)


@cache
def _facs() -> tuple:
    return tuple(ct().g0_factors())


@cache
def _conj_tables() -> tuple:
    return tuple({} for _ in _facs())


def conj(lab: tuple) -> tuple:
    """Conjugate g0 labels, factor by factor (order independent)."""
    out = []
    for f, p, tab in zip(_facs(), lab, _conj_tables(), strict=True):
        if p not in tab:
            tab[p] = c22._conj_hw(f["cartan"], f["norms"], p)
        out.append(tab[p])
    return tuple(out)


def dims(lab: tuple) -> tuple:
    return tuple(ct().dim_of(f, p) for f, p in zip(_facs(), lab, strict=True))


# ------------------------------------------------------------- light spectrum at R445


@cache
def nodes_r445() -> tuple:
    """g0 irreps (labels, centre charges, t, r_B) of every (t, r_B) class, copies listed."""
    return tuple(ct().irreps_by_class())


def mass_edges(S: tuple, dmax: int = 11) -> dict:
    """Mass terms Phi_A Phi_B prod phi^n (n <= dmax - 2) at g0-singlet vevs S, with the correct
    conjugation: {(a, b): lowest degree}."""
    c = ct()
    cl = c.classes()
    cen = list(c.g0_centre())
    nodes = nodes_r445()
    vq = [tuple(ip(cl[i][0][0], z) for z in cen) for i in S]
    vt = [cl[i][0][1:] for i in S]
    combos = []
    for n in range(1, dmax - 1):
        for ms in itertools.combinations_with_replacement(range(len(S)), n):
            combos.append((n, c._vsum([vq[i] for i in ms]), [vt[i] for i in ms]))
    cj = [conj(lab) for lab, _, _, _ in nodes]
    edges = {}
    for a, b in itertools.combinations_with_replacement(range(len(nodes)), 2):
        la, qa, ta, ra = nodes[a]
        lb, qb, tb, rb = nodes[b]
        if cj[a] != lb:
            continue
        need = _neg(tuple(x + y for x, y in zip(qa, qb, strict=True)))
        for n, qs, ts in combos:
            if qs == need and c.rules_ok([(ta, ra), (tb, rb)] + ts):
                edges[(a, b)] = n + 2
                break
    return edges


def light_r445(S: tuple = VACUUM_R445, dmax: int = 11, seed: int = 0) -> dict:
    """Generic rank of the mass matrix per {R, Rbar} block (random coefficients on the allowed
    entries; self-conjugate irreps: symmetric with the Frobenius-Schur sign, no diagonal entry
    for a pseudoreal one). Returns light / massive irreps by dimensions, and the light nodes."""
    c = ct()
    nodes = nodes_r445()
    edges = mass_edges(S, dmax)
    facs = list(_facs())
    sign = []
    for lab, _, _, _ in nodes:
        sign.append(math.prod(c.indicator(f, p) for f, p in zip(facs, lab, strict=True))
                    if conj(lab) == lab else 1)
    rng = np.random.default_rng(seed)
    n = len(nodes)
    m = np.zeros((n, n))
    for (a, b) in edges:
        if a == b:
            if sign[a] == 1:
                m[a, a] = rng.normal()
            continue
        v = rng.normal()
        m[a, b] = v
        m[b, a] = v * (sign[a] if nodes[a][0] == nodes[b][0] else 1)
    blocks: dict = {}
    for i, (lab, _, _, _) in enumerate(nodes):
        blocks.setdefault(min(lab, conj(lab)), []).append(i)
    light, massive, light_nodes = Counter(), Counter(), []
    for key, idx in blocks.items():
        sub = m[np.ix_(idx, idx)]
        r = int(np.linalg.matrix_rank(sub, tol=1e-8))
        d = dims(key)
        if conj(key) == key:
            light[(d, "self")] += len(idx) - r
            massive[(d, "self")] += r
            nl = len(idx) - r
            light_nodes += [(key, None)] * nl
        else:
            assert r % 2 == 0
            nR = sum(1 for i in idx if nodes[i][0] == key)
            light[(d, key)] += nR - r // 2
            light[(dims(conj(key)), conj(key))] += len(idx) - nR - r // 2
            massive[(d, "pairs")] += r // 2
    return {"n_irreps": n, "edges": edges, "light": +light, "massive": +massive,
            "massless_irreps": sum((+light).values()),
            "massless_states": sum(math.prod(d) * k for (d, _), k in (+light).items())}


# ------------------------------------------------------------ hypercharge at the E7 point


@cache
def _y_vectors() -> dict:
    """Weight-space vectors of the SM embedding of R445 (su(2)_L = frozen factor 2, su(2)_R =
    factor 3, su(3) in su(4) with the orientation that gives the family): Y, B - L, T3_R, the
    su(3) coroots, the su(2)_L coroot."""
    c = ct()
    facs = c.point_b()["factors"]
    fr = c.factor_roots()
    i4 = [f["type"] for f in facs].index("su(4)")
    su4 = list(fr[i4])
    a3 = next(s for s in c22.su3_embeddings() if s[2] == i4)
    a_l = facs[2]["simple"][0]
    a_r = facs[3]["simple"][0]
    gi = c.point_b()["gi"]
    span = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in su4]).T
    cons = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in (a3[0][0], a3[1][0])]) * gi * span
    v = span * cons.nullspace()[0]
    bl = tuple(F(str(x)) for x in v)
    fw = c.fermion_weights()
    # normalise B - L to 1/3 on quark weights, -1 on lepton weights of the fundamental
    vals = {ip(w, bl) for w in fw if any(ip(w, a) for a in su4)}
    scale = None
    for x in sorted(vals, key=abs):
        if x:
            for target in (F(1, 3), F(-1)):
                sc = target / x
                if all((ip(w, bl) * sc * 3).denominator == 1 for w in fw):
                    scale = sc
                    break
        if scale:
            break
    bl = tuple(scale * x for x in bl)
    t3r = tuple(x / ip(a_r, a_r) for x in a_r)
    y = tuple(a + b / 2 for a, b in zip(t3r, bl, strict=True))
    return {"Y": y, "BL": bl, "T3R": t3r, "su3": (a3[0][0], a3[1][0]), "su2L": a_l,
            "su2R": a_r, "i4": i4}


def sm_charges(w) -> tuple:
    """SM quantum numbers of a weight in the family convention of R445 (the family comes out as
    the conjugate in the frame labels, so we read every state CP-conjugated): (su(3) Dynkin
    labels, 2 T3_L, Y, B - L, 2 T3_R), with Q = (3, 2)_{1/6} etc. as in the textbook."""
    yv = _y_vectors()
    a, b = yv["su3"]
    p = int(2 * ip(w, a) / ip(a, a))
    q = int(2 * ip(w, b) / ip(b, b))
    al = yv["su2L"]
    ar = yv["su2R"]
    return ((q, p), -int(2 * ip(w, al) / ip(al, al)), -ip(w, yv["Y"]), -ip(w, yv["BL"]),
            -int(2 * ip(w, ar) / ip(ar, ar)))


SM_TYPES = {"Q": ("3", 2, F(1, 6)), "u": ("3b", 1, F(-2, 3)), "d": ("3b", 1, F(1, 3)),
            "L": ("1", 2, F(-1, 2)), "e": ("1", 1, F(1)), "Hu": ("1", 2, F(1, 2)),
            "Hd": ("1", 2, F(-1, 2))}
_W3 = {(1, 0), (-1, 1), (0, -1)}
_W3B = {(0, 1), (1, -1), (-1, 0)}


def sm_index(weights: Counter | None = None) -> dict:
    """Net SM content N(R) - N(Rbar) under su(3)_c x su(2)_L x u(1)_Y alone (every other
    quantum number summed): the five family counts and the other net irreps."""
    fw = ct().fermion_weights() if weights is None else weights
    dec = sm_decompose(Counter(fw))
    net = Counter()
    for (lab, d, y), v in dec.items():
        cj = ((lab[1], lab[0]), d, -y)
        if cj != (lab, d, y):
            net[(lab, d, y)] += v
            net[cj] -= v
    fam = {"Q": ((1, 0), 2, F(1, 6)), "u": ((0, 1), 1, F(-2, 3)), "d": ((0, 1), 1, F(1, 3)),
           "L": ((0, 0), 2, F(-1, 2)), "e": ((0, 0), 1, F(1))}
    counts = {k: net[v] for k, v in fam.items()}
    other = {k: v for k, v in (+net).items() if k not in fam.values()}
    return {"counts": counts, "families": min(counts.values()), "other": other}


# ------------------------------------------------ breaking Pati-Salam to the Standard Model


def sm_root_set() -> list:
    """Roots of su(3)_c x su(2)_L (the R445 embedding)."""
    yv = _y_vectors()
    a, b = yv["su3"]
    ab = tuple(x + y for x, y in zip(a, b, strict=True))
    out = []
    for r in (a, b, ab, yv["su2L"]):
        out += [r, _neg(r)]
    return out


def sm_singlet_states() -> list:
    """Indices of weight classes that are SM singlets: Y = 0, orthogonal to the su(3)_c and
    su(2)_L roots, and no state of the same (t, r_B) class at mu +- alpha."""
    c = ct()
    cl = c.classes()
    present = {s for s, _ in cl}
    roots = sm_root_set()
    yv = _y_vectors()["Y"]
    out = []
    for i, ((w, t, rb), _) in enumerate(cl):
        if ip(w, yv) or any(ip(w, a) for a in roots):
            continue
        if any((tuple(x + y for x, y in zip(w, a, strict=True)), t, rb) in present
               for a in roots):
            continue
        out.append(i)
    return out


def lp_vertex_forced(cands: list, force: list, seed: int = 0) -> list | None:
    """A vertex of {w >= 0 : sum w_i mu_i = -t_A, sum_{force} w_i >= 1} (random cost)."""
    from scipy.optimize import linprog

    c = ct()
    cl = c.classes()
    a = np.array([[float(x) for x in cl[i][0][0]] for i in cands]).T
    b = -np.array([float(x) for x in c.anomalous()["t_A"]])
    fs = set(force)
    aub = -np.array([[1.0 if i in fs else 0.0 for i in cands]])
    rng = np.random.default_rng(seed)
    lp = linprog(rng.random(len(cands)), A_eq=a, b_eq=b, A_ub=aub, b_ub=[-1.0],
                 bounds=[(0, None)] * len(cands), method="highs")
    if lp.status != 0:
        return None
    return [cands[i] for i in range(len(cands)) if lp.x[i] > 1e-9]


def ps_breaking_search(seeds: range = range(40), dmax: int = 6) -> list:
    """D-flat vertices over SM-singlet weight states containing at least one vev with
    B - L != 0 (so su(4) x su(2)_R is broken to su(3) x u(1)_Y); root conflicts dropped one at a
    time. For each: exact weights, flat degree up to dmax, the unbroken algebra."""
    c = ct()
    cl = c.classes()
    cands = sm_singlet_states()
    bl = _y_vectors()["BL"]
    force = [i for i in cands if ip(cl[i][0][0], bl)]
    out, seen = [], set()
    for seed in seeds:
        pool = list(cands)
        rng = np.random.default_rng(2000 + seed)
        S = None
        for _ in range(80):
            S = lp_vertex_forced(pool, [i for i in force if i in pool], seed)
            if S is None:
                break
            bad = c.conflicts(S)
            if not bad:
                break
            drop = bad[rng.integers(len(bad))][rng.integers(2)]
            pool = [i for i in pool if i != drop]
        if S is None or c.conflicts(S) or tuple(S) in seen:
            continue
        seen.add(tuple(S))
        w = c.exact_weights(S)
        if w is None:
            continue
        ub = c.unbroken(S)
        out.append({"S": S, "w": w, "flat": c.flat_degree(S, dmax), "dim": ub["dim"],
                    "types": ub["types"], "u1": ub["u1"],
                    "BL_vevs": [i for i in S if ip(cl[i][0][0], bl)]})
    out.sort(key=lambda r: (-r["flat"], len(r["S"]), -r["dim"]))
    return out


def all_orders_lp(S: list) -> dict:
    """All-orders degree bound for vevs with dependent weights. If no x >= 0, x != 0, has
    sum x_i mu_i = 0 (pointed cone: no gauge-invariant phi^n), every target T = -mu_psi has a
    bounded polytope {x >= 0 : sum x_i mu_i = T}; its LP maximum of sum x_i bounds the degree n
    of psi phi^n. Returns {'pointed', 'degree'} (degree: 1 + the largest n, the psi included)."""
    from scipy.optimize import linprog

    c = ct()
    cl = c.classes()
    a = np.array([[float(x) for x in cl[i][0][0]] for i in S]).T
    k = len(S)
    lp = linprog(-np.ones(k), A_eq=a, b_eq=np.zeros(a.shape[0]), A_ub=np.ones((1, k)),
                 b_ub=[1.0], bounds=[(0, None)] * k, method="highs")
    pointed = lp.status == 0 and -lp.fun < 1e-9
    if not pointed:
        return {"pointed": False, "degree": None}
    best = 0.0
    for (w, _, _), _m in cl:
        b = -np.array([float(x) for x in w])
        lp = linprog(-np.ones(k), A_eq=a, b_eq=b, bounds=[(0, None)] * k, method="highs")
        if lp.status == 0:
            best = max(best, -lp.fun)
    return {"pointed": True, "degree": int(math.floor(best + 1e-9)) + 1}


# ------------------------------------------- weight-level light spectrum at non-singlet vevs

VACUUM_PS = (34, 36, 161, 178, 243)  # R445 singlets + theta^3 (B-L = +1) + theta^2 (B-L = -1)


def weight_states() -> list:
    """All 374 chiral weight states (copies separate): (weight, t, r_B, class index)."""
    out = []
    for i, ((w, t, rb), mlt) in enumerate(ct().classes()):
        out += [(w, t, rb, i)] * mlt
    return out


class VevMonomials:
    """Sums of vev weights over multisets of degree 1..dmax: {sum vector (integers): [multisets]}"""

    def __init__(self, S: tuple, dmax: int):
        c = ct()
        cl = c.classes()
        self.den = c._den([s[0] for s, _ in cl])
        self.S = tuple(S)
        vecs = [tuple(int(x * self.den) for x in cl[i][0][0]) for i in S]
        self.parts = [cl[i][0][1:] for i in S]
        n = len(vecs[0])
        self.by_sum: dict = {}
        layer = {(0,) * n: [()]}
        for _ in range(dmax):
            nxt: dict = {}
            for v, mss in layer.items():
                for ms in mss:
                    for i in range(ms[-1] if ms else 0, len(S)):
                        k2 = tuple(a + b for a, b in zip(v, vecs[i], strict=True))
                        nxt.setdefault(k2, []).append((*ms, i))
            for v, mss in nxt.items():
                self.by_sum.setdefault(v, []).extend(mss)
            layer = nxt

    def find(self, target, fixed: list) -> int | None:
        """Lowest number n >= 1 of vevs with sum = target (Fractions) passing rules_ok together
        with the fixed (t, r_B) parts; None if none."""
        c = ct()
        key = tuple(int(x * self.den) if (x * self.den).denominator == 1 else None
                    for x in target)
        if None in key:
            return None
        for ms in sorted(self.by_sum.get(key, []), key=len):
            if c.rules_ok(list(fixed) + [self.parts[i] for i in ms]):
                return len(ms)
        return None


def mass_degree_lp(S: tuple) -> int:
    """Largest n with sum n_i mu_i = -(mu_a + mu_b) solvable in reals x >= 0 over all pairs of
    weights (pointed cone assumed): an all-orders bound for mass terms at the vevs S."""
    from scipy.optimize import linprog

    c = ct()
    cl = c.classes()
    a = np.array([[float(x) for x in cl[i][0][0]] for i in S]).T
    ws = sorted({s[0] for s, _ in cl})
    sums = {tuple(x + y for x, y in zip(u, v, strict=True)) for u in ws for v in ws}
    proj = a @ np.linalg.pinv(a)
    best = 0.0
    k = len(S)
    for t in sums:
        b = -np.array([float(x) for x in t])
        if np.linalg.norm(proj @ b - b) > 1e-7:
            continue
        lp = linprog(-np.ones(k), A_eq=a, b_eq=b, bounds=[(0, None)] * k, method="highs")
        if lp.status == 0:
            best = max(best, -lp.fun)
    return int(math.floor(best + 1e-9))


def light_weights(S: tuple = VACUUM_PS, nmax: int | None = None, seed: int = 0) -> dict:
    """Weight-level mass matrix at the vevs S: entry (a, b) for Phi_a Phi_b prod phi^n
    (n >= 1, n <= nmax, default the LP bound) passing gauge invariance (weights), Z6 and the
    cubic H-momentum rule; generic symmetric random coefficients. Returns the light weight
    counts per unbroken-Cartan charge sector, total massive states, the edges."""
    c = ct()
    st = weight_states()
    if nmax is None:
        nmax = mass_degree_lp(S)
    mono = VevMonomials(S, max(nmax, 1))
    edges = {}
    by_w: dict = {}
    for i, s in enumerate(st):
        by_w.setdefault(s[0], []).append(i)
    for a, (wa, ta, ra, _) in enumerate(st):
        for v in mono.by_sum:
            tgt = tuple(-x - F(y, mono.den) for x, y in zip(wa, v, strict=True))
            for b in by_w.get(tgt, []):
                if b < a:
                    continue
                n = mono.find(tuple(-x - y for x, y in zip(wa, st[b][0], strict=True)),
                              [(ta, ra), (st[b][1], st[b][2])])
                if n is not None:
                    edges[(a, b)] = n + 2
    rng = np.random.default_rng(seed)
    n = len(st)
    m = np.zeros((n, n))
    for (a, b) in edges:
        v = rng.normal()
        m[a, b] = m[b, a] = v
    rank = int(np.linalg.matrix_rank(m, tol=1e-8))
    # light states per sector: the rank of the rows of one charge vector
    cl = c.classes()
    ub = c.unbroken(list(S))
    cen = c._centre_basis([cl[i][0][0] for i in S], [])
    q = [tuple(ip(s[0], z) for z in cen) for s in st]
    sectors: dict = {}
    for i, qq in enumerate(q):
        sectors.setdefault(qq, []).append(i)
    light = Counter()
    for qq, idx in sectors.items():
        other = sectors.get(_neg(qq), [])
        r = int(np.linalg.matrix_rank(m[np.ix_(idx, other)], tol=1e-8)) if other else 0
        light[st[idx[0]][0]] = len(idx) - r
    return {"edges": edges, "rank": rank, "n": n, "light_by_sector": light, "nmax": nmax,
            "unbroken": ub, "massive_states": rank}


def sm_decompose(counts: Counter) -> Counter:
    """Counter {weight (a representative of its unbroken-Cartan sector): multiplicity} -> SM
    irreps Counter {((p, q), dim su2, Y): mult} (other quantum numbers summed), in the family
    convention of sm_charges."""
    groups: dict = {}
    for w, mlt in counts.items():
        l3, t2, y, _, _ = sm_charges(w)
        groups.setdefault((y,), Counter())[(l3, t2)] += mlt
    out = Counter()
    for ((p, qq), nn, (y,)), mlt in c22._su3_hw_peel(groups).items():
        out[((p, qq), nn + 1, y)] += mlt
    return out


def sm_type(w) -> str | None:
    """Which family / Higgs field a weight state can belong to (colour from its su(3) labels:
    only 1, 3, 3bar occur here; su(2)_L doublet if 2 T3 = +-1)."""
    l3, t2, y, _, _ = sm_charges(w)
    col = "3" if l3 in _W3 else "3b" if l3 in _W3B else "1" if l3 == (0, 0) else None
    d = 2 if abs(t2) == 1 else 1 if t2 == 0 else None
    out = [k for k, (cc, dd, yy) in SM_TYPES.items() if (cc, dd, yy) == (col, d, y)]
    return out


YUKAWAS = {"up": ("Q", "u", "Hu"), "down": ("Q", "d", "Hd"), "lepton": ("L", "e", "Hd")}


def yukawas(S: tuple = VACUUM_PS, nmax: int = 4) -> dict:
    """Allowed Yukawa couplings at the vevs S, weight by weight: f1 f2 H prod phi^n (0 <= n <=
    nmax) with weights adding to zero (so every unbroken charge, colour and T3 included), the Z6
    rule and, for n = 0, the H-momentum rule. In the conjugate (frame) labels the family is
    CP-conjugated, which does not change which products are invariant. Returns, per coupling,
    the lowest degree found and the (sector) triples at that degree."""
    c = ct()
    st = weight_states()
    typ = [sm_type(s[0]) for s in st]
    mono = VevMonomials(S, max(nmax, 1))
    out = {}
    for name, (a, b, h) in YUKAWAS.items():
        ia = [i for i, t in enumerate(typ) if a in t]
        ib = [i for i, t in enumerate(typ) if b in t]
        ih = [i for i, t in enumerate(typ) if h in t]
        found = []
        by_w: dict = {}
        for k in ih:
            by_w.setdefault(st[k][0], []).append(k)
        for i in ia:
            for j in ib:
                wij = tuple(x + y for x, y in zip(st[i][0], st[j][0], strict=True))
                # n = 0
                for k in by_w.get(_neg(wij), []):
                    if c.rules_ok([st[i][1:3], st[j][1:3], st[k][1:3]]):
                        found.append((3, i, j, k))
                for v in mono.by_sum:
                    tgt = tuple(-x - F(y, mono.den) for x, y in zip(wij, v, strict=True))
                    for k in by_w.get(tgt, []):
                        wsum = tuple(x + y for x, y in zip(wij, st[k][0], strict=True))
                        m = mono.find(_neg(wsum), [st[i][1:3], st[j][1:3], st[k][1:3]])
                        if m is not None and m <= nmax:
                            found.append((3 + m, i, j, k))
        found = sorted(set(found))
        deg = found[0][0] if found else None
        out[name] = {"degree": deg, "n_found": len(found),
                     "sectors": sorted({(st[i][1], st[j][1], st[k][1]) for d, i, j, k in found
                                        if d == deg}),
                     "classes": sorted({(st[i][3], st[j][3], st[k][3]) for d, i, j, k in found
                                        if d == deg})}
    return out


# ------------------------------------------------------------------- running (one loop)

T_INDEX = {("su(4)", 1): 0, ("su(4)", 4): F(1, 2), ("su(4)", 6): F(1), ("su(4)", 15): F(4),
           ("su(2)", 1): 0, ("su(2)", 2): F(1, 2), ("su(2)", 3): F(2)}
CASIMIR = {"su(4)": 4, "su(2)": 2, "su(3)": 3}


def ps_betas(light: Counter, susy: bool = True) -> dict:
    """One-loop b of su(4), su(2)_L (factor 2), su(2)_R (factor 3) from light g0 irreps
    (keys (dims, label) as light_r445; dims order sp(6), su(4), su(2)_1, su(2)_3, ...).
    SUSY: b = -3 C + sum T (chiral multiplets); else Weyl fermions only:
    b = -11/3 C + 2/3 sum T. Convention alpha^-1(mu) = alpha^-1(M) + b/(2 pi) ln(M/mu)."""
    out = {}
    for name, pos, typ in (("4", 1, "su(4)"), ("L", 2, "su(2)"), ("R", 3, "su(2)")):
        s = F(0)
        for (d, _), k in light.items():
            rest = math.prod(x for i, x in enumerate(d) if i != pos)
            s += T_INDEX[(typ, d[pos])] * rest * k
        out[name] = (-3 * CASIMIR[typ] + s) if susy else (F(-11, 3) * CASIMIR[typ] + F(2, 3) * s)
    return out


def sm_betas(light: Counter, susy: bool = True, higgs: int = 1) -> dict:
    """One-loop (b_Y, b_2, b_3) (Y unnormalised) from SM irreps {((p, q), dim2, Y): mult}.
    SUSY: chiral multiplets. Else Weyl fermions plus `higgs` complex Higgs doublets (Y = 1/2)."""
    t3 = {(0, 0): 0, (1, 0): F(1, 2), (0, 1): F(1, 2)}
    d3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3}
    by, b2, b3 = F(0), F(0), F(0)
    for (l3, d2, y), k in light.items():
        by += y * y * d3[l3] * d2 * k
        b2 += (F(1, 2) if d2 == 2 else 0) * d3[l3] * k
        b3 += t3[l3] * d2 * k
    if susy:
        return {"Y": by, "2": -6 + b2, "3": -9 + b3}
    hy, h2 = F(1, 4) * 2 * higgs, F(1, 2) * higgs
    return {"Y": F(2, 3) * by + F(1, 3) * hy, "2": F(-22, 3) + F(2, 3) * b2 + F(1, 3) * h2,
            "3": -11 + F(2, 3) * b3}


MSSM_B = {"Y": F(11), "2": F(1), "3": F(-3)}
SM_B = {"Y": F(41, 6), "2": F(-19, 6), "3": F(-7)}


def run_ps(b_ps: dict, segments: list, m_ps: float, k_r: int = 3) -> dict:
    """One loop, top-down. At M_string = g 5.27e17 GeV: alpha_4 = alpha_L = alpha_str,
    alpha_R = alpha_str / k_r. su(4) x su(2)_L x su(2)_R runs with b_ps to m_ps (if below
    M_string), where alpha_Y^-1 = alpha_R^-1 + 2/3 alpha_4^-1, alpha_3 = alpha_4, alpha_2 = alpha_L
    (Y = T3_R + (B - L)/2). Then SM-level segments [(mu_low, b dict), ...] down to M_Z.
    alpha_str fixed by alpha_em(M_Z). Returns sin^2 theta_W(M_Z), alpha_s(M_Z), M_string."""
    from strings4d import gauge_running as G

    def at_mz(au):
        ms = math.sqrt(4 * math.pi / au) * G.KAPLUNOVSKY
        mp = min(m_ps, ms)
        lg = math.log(ms / mp) / (2 * math.pi)
        a4 = au + float(b_ps["4"]) * lg
        al = au + float(b_ps["L"]) * lg
        ar = k_r * au + float(b_ps["R"]) * lg
        a = {"Y": ar + 2 / 3 * a4, "2": al, "3": a4}
        mu = mp
        for low, b in segments:
            lg = math.log(mu / low) / (2 * math.pi)
            a = {k: a[k] + float(b[k]) * lg for k in a}
            mu = low
        return a

    lo, hi = 0.1, 400.0
    f = lambda au: at_mz(au)["Y"] + at_mz(au)["2"] - G.ALPHA_EM_INV_MZ  # noqa: E731
    if f(lo) * f(hi) > 0:
        return {"sin2": float("nan"), "alpha_s": float("nan"), "alpha_str_inv": float("nan"),
                "a3_inv": float("nan")}
    for _ in range(100):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    a = at_mz(lo)
    return {"sin2": a["2"] / (a["Y"] + a["2"]), "a3_inv": a["3"],
            "alpha_s": 1 / a["3"] if a["3"] > 0 else float("nan"), "alpha_str_inv": lo,
            "m_string": math.sqrt(4 * math.pi / lo) * G.KAPLUNOVSKY}


# ------------------------------------------- signed SM counts (correction to core_twentytwo)


def signed_counts(net: Counter, tg: dict, y: tuple) -> dict:
    """The true SM index for the hypercharge y . q: for each family field R_Y,
    sum of net(R, q) over classes with y . q = Y minus sum of net(Rbar, q) over classes with
    y . q = -Y. core_twentytwo._counts keeps only the first sum, an upper bound."""
    out = {}
    for k, (l3, n, t) in tg.items():
        cj = (l3[1], l3[0])
        s = 0
        for (a, b, q), m in net.items():
            if b != n:
                continue
            yq = sum((u * v for u, v in zip(q, y, strict=True)), F(0))
            if a == l3 and yq == t:
                s += m
            if a == cj and yq == -t:
                s -= m
        out[k] = s
    return out


# ------------------------------------------------------------------- the su(7)_1 point


def net_unbroken(S: list, keep_u1: bool = False) -> dict:
    """Net chiral content under the algebra left by the weight vevs S (order-independent
    conjugation): Counter {(dims per factor, labels[, u(1) charges]): N(R) - N(Rbar) > 0}."""
    c = ct()
    cl = c.classes()
    ub = c.unbroken(list(S))
    facs = ub["factors"]
    cen = c._centre_basis([cl[i][0][0] for i in S], ub["roots"]) if keep_u1 else []
    dec = c.decompose(c.fermion_weights(), facs, cen)

    def cj(lab):
        return tuple(c22._conj_hw(f["cartan"], f["norms"], p) for f, p in
                     zip(facs, lab, strict=True))

    net = Counter()
    for (lab, q), k in dec.items():
        key = (cj(lab), _neg(q))
        if key == (lab, q):
            continue
        net[(lab, q)] += k
        net[key] -= k
    out = Counter()
    for (lab, q), k in (+net).items():
        out[(tuple(c.dim_of(f, p) for f, p in zip(facs, lab, strict=True)), lab, q)] += k
    return {"types": [f["type"] for f in facs], "levels": [f["level"] for f in facs],
            "net": out}


# ------------------------------------------------------- R506: the family landscape


def family_landscape(seconds: float = 4.0, depth: int = 1, diagonals: bool = True) -> Counter:
    """At the loaded point: every regular embedding (su(3)_c an A2 inside one g0 factor, su(2)_L
    a root commuting with it, or a diagonal of two), the most SM families found over hypercharges
    orthogonal to t_A with the signed counts of R501 (core_twentytwo.max_families with
    signed_counts, time limit `seconds` per embedding). Counter {(colour factor, su(2) factor or
    'diag', realizable, family bound, families found, search complete): number}."""
    c = ct()
    names = [f["type"] for f in c.point_b()["factors"]]
    fac = {r: i for i, rs in enumerate(c.factor_roots()) for r in rs}
    old = c22._counts
    c22._counts = signed_counts
    try:
        hist = Counter()
        for s3 in c22.su3_embeddings():
            if s3[2] < 0:
                continue
            for s2 in c22.su2_embeddings(s3):
                if len(s2) > 1 and not diagonals:
                    continue
                net = c22.sm_net(s3, s2)["net"]
                b = c22.family_bound(net)
                r = (c22.max_families(net, depth=depth, seconds=seconds) if b
                     else {"k": 0, "complete": True})
                kind = "diag" if len(s2) > 1 else names[fac[s2[0]]]
                real = c22.realizable(s3, s2) if len(s2) > 1 else True
                hist[(names[s3[2]], kind, real, b, r["k"], r["complete"])] += 1
        return hist
    finally:
        c22._counts = old
