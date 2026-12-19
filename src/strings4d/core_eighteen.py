"""R385-R389: cross-check of the balanced form 1^7 2^-5 3^-5 6^7 at its Gepner point (R399),
the Fayet-Iliopoulos term and D/F-flat vacua of 6A x Z6-II and of the balanced form.

Author: opus-5.5-high (2026-12-16). Note: notes/core-18.md. Only the primes 2 and 3.

Part A (R385): an independent count. core_twelve (R317-R319: weight-resolved modular traces of
the *original* twist sigma, the standard lift of g, with B1 momenta only, plus the direct count
of the momenta that become massless at the Gepner point) hard-codes the 6A oscillators. Here a
private copy of the module is set to the left oscillators of the balanced form: on Gamma_L, g has
characteristic polynomial (x - 1)^2 (x + 1)^2 (x^2 + x + 1)^2 (x^2 - x + 1)^7, i.e. one complex
boson twisted by 1/2, two by 1/3, seven by 1/6, and 2 + 2 untwisted real bosons (light cone + B1).
The spectrum of that copy, by (B1 charge, right weight r), is compared state by state with the
B1 projection of the Kac-frame spectrum of core_fourteen (R399).

Part B (R386): the residual Z/3 ambiguity of the shift. Tr sigma'^m = Tr sigma^m on the left
lattice VOA, resolved by the B1 charge, for m = 1, 2 (m = 2: the phase of sigma'^2 on e^p is
(-1)^{q'(p) + q'(p g')} chi(p + p g'), and on I1 this is chi(p)^2, so it sees chi mod 3 on all of
I1). Each of the 12 candidates is tested; the survivors are compared through the invariants.

Part C (R387-R389): the one-loop Fayet-Iliopoulos term xi = g^2 Tr Q_A M_P^2 / (192 pi^2) (Dine,
Seiberg, Witten 1987), with Q_A = mu . t_A / |t_A| in the lattice metric, and D-flat directions
cancelling it: vevs on single weight states of chiral multiplets (no two in one irrep differing
by a root, so no off-diagonal D-term), with sum_phi w_phi mu_phi + lambda t_A = 0 over the whole
Cartan of g0, w > 0, lambda > 0 (exact LP certificate, rigid_census_vacua.positive_weights).
F-flatness "by absence" up to a degree: no superpotential monomial psi phi^n or phi^n allowed by
(1) g0 gauge invariance (weights add to zero), (2) the Z6 twist (sector labels add to 0 mod 6),
(3) for cubic terms the exact right-moving H-momentum rule sum r_B = (1, 1, 1). Rules (1)-(2)
alone are applied at degree >= 4: fewer rules allow more terms, so this F-flatness is
conservative (it survives any further selection rule). The unbroken group is the stabiliser of
the vev weights (roots orthogonal to every vev weight; Cartan directions orthogonal to them).

Conventions as core_fourteen: lattice vectors are rows in Gamma coordinates; left-handed
fermions have r_0 = -1/2; the scalar of a chiral multiplet has r_B = r[1:] + (1/2, 1/2, 1/2).
"""

from __future__ import annotations

import importlib.util
import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_fourteen as c14
from strings4d import core_twelve as ct

F = Fraction
KEY = ct.KEY
BALANCED = (7, -5, -5, 7)
HALF = F(1, 2)
# left complex bosons of g on Gamma_L (twist angles) and untwisted real left bosons
LEFT_DATA = {KEY: ([F(1, 2)] * 2 + [F(1, 3)] * 4 + [F(1, 6)] * 2, 8),
             BALANCED: ([F(1, 2)] * 1 + [F(1, 3)] * 2 + [F(1, 6)] * 7, 4)}


# ----------------------------------------------- Part A: core_twelve with other oscillators


@cache
def instance(key: tuple = BALANCED):
    """A private copy of core_twelve with the left oscillators of the shape `key`."""
    spec = importlib.util.find_spec("strings4d.core_twelve")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    bosons, nlf = LEFT_DATA[key]
    mod.LEFT_BOSONS = list(bosons)
    mod.NLF = nlf
    return mod


def left_charpoly(key: tuple = BALANCED):
    """Characteristic polynomial of g on Gamma_L (Gepner point): it fixes LEFT_DATA."""
    mb = ct.model_basis(key)
    kl = ct.gepner_roots(key)["basis"]
    gm, g = mb["gram"], mb["g"]
    a = (kl * g * gm * kl.T) * (kl * gm * kl.T).inv()
    return sp.factor(a.charpoly(sp.Symbol("x")).as_expr())


def r319_resolved(k: int, key: tuple = BALANCED) -> Counter:
    """Original-frame spectrum of sector k by (B1 charge, r): generic-point traces (R317 method)
    plus the Gepner-point extras (R319 method), from the private core_twelve copy."""
    mod = instance(key)
    out: Counter = Counter()
    for (xs, r), v in mod.invariant_states(k, key).items():
        out[(mod.charge_vector(xs, key), r)] += v
    if k in (2, 3, 4):
        for (xs, r), v in mod.gepner_twisted_extra(k, key).items():
            out[(mod.charge_vector(xs, key), r)] += v
    return Counter({x: v for x, v in out.items() if v})


def cross_check(k: int, key: tuple = BALANCED) -> dict:
    """Kac frame (core_fourteen) against original frame (this copy of core_twelve), sector k."""
    a = c14.b1_resolved(k, key)
    b = r319_resolved(k, key)
    lh = sum(-v for (q, r), v in a.items() if r[0] == -HALF)
    return {"equal": a == b, "terms": len(a), "left_handed": lh,
            "diff": {x: a.get(x, 0) - b.get(x, 0) for x in set(a) | set(b)
                     if a.get(x, 0) != b.get(x, 0)}}


# ------------------------------------------------- Part B: the Z/3 ambiguity of the shift


def shift_of(chi: tuple, key: tuple = BALANCED) -> sp.Matrix:
    """The shift s (Gamma coordinates, in span I1) with e(s.v_i) = e(chi_i / 6)."""
    i1 = c14.fixed_lattice(key)
    return sp.Matrix([list(chi)]) / 6 * i1["gram"].inv() * i1["basis"]


def _fixed_left(mat: sp.Matrix, key: tuple) -> sp.Matrix:
    """Gamma_L ∩ ker(mat - 1), rows in Gamma coordinates."""
    gm = sp.Matrix(ct.model_basis(key)["gram"].tolist())
    n = gm.shape[0]
    return _kernel_rows((gm * ct.gepner_planes(key).T).row_join(mat - sp.eye(n)))


def _kernel_rows(m: sp.Matrix) -> sp.Matrix:
    from strings4d.lattice_lift import integer_kernel

    return integer_kernel(m)


def twining_power(m: int, chi: tuple | None = None, key: tuple = BALANCED,
                  order: int = 1) -> dict:
    """Tr sigma'^m = Tr sigma^m on the left lattice VOA, resolved by the B1 charge, to q^order:
        Theta'_m(q, y) prod_n det(1 - q^n g^m_L) = Theta_m(q, y) prod_n det(1 - q^n g'^m_L),
    Theta'_m over Gamma_L ∩ ker(g'^m - 1) with the phase of sigma'^m = (hat g' e(s.p))^m on
    e^p, (-1)^{sum_j q'(p g'^j)} e(s . sum_j p g'^j), and Theta_m over Gamma_L ∩ ker(g^m - 1)
    with (-1)^{sum_j q(p g^j)} (standard lifts). chi defaults to the stored shift."""
    from strings4d.lattice_lift import StandardLift
    from strings4d.rootless_spectrum import e

    chi = tuple(chi or c14.character(key))
    mb = ct.model_basis(key)
    kf = c14.kac_frame(key)
    gm = sp.Matrix(mb["gram"].tolist())
    gmo = np.array(gm.tolist(), dtype=object)
    g = sp.Matrix(mb["g"].tolist())
    gp = sp.Matrix(kf["gp"].tolist())
    b1 = sp.Matrix(kf["b1"].tolist())
    gb = b1 * gm * b1.T
    proj = gm * b1.T * gb.inv()
    kl = _kernel_rows(gm * ct.gepner_planes(key).T)
    sg = gm * shift_of(chi, key).T
    lp_, lo_ = StandardLift(gp, gm), StandardLift(g, gm)
    gpi = np.array(gp.tolist(), dtype=np.int64)
    gi = np.array(g.tolist(), dtype=np.int64)

    proj_o = np.array([[c14._fr(x) for x in row] for row in proj.tolist()], dtype=object)
    sg_o = np.array([c14._fr(x) for x in sg], dtype=object)

    def b1key(p):
        return tuple(np.array(list(p), dtype=object) @ proj_o)

    def orbit(p, a):
        v = np.array([int(x) for x in p], dtype=np.int64)
        out = []
        for _ in range(m):
            out.append(v)
            v = v @ a
        return out

    def w_kac(p):
        orb = orbit(p, gpi)
        sgn = (-1) ** (sum(lp_.q(v) for v in orb) % 2)
        tot = np.array([int(x) for x in sum(orb)], dtype=object)
        return b1key(p), sgn * e(F(tot @ sg_o) % 1)

    def w_orig(p):
        sgn = (-1) ** (sum(lo_.q(v) for v in orbit(p, gi)) % 2)
        return b1key(p), float(sgn)

    lk = _fixed_left(gp**m, key)
    lo = _fixed_left(g**m, key)
    lhs = c14._theta_coeffs(lk * gm * lk.T, lk, gmo, order, w_kac)
    rhs = c14._theta_coeffs(lo * gm * lo.T, lo, gmo, order, w_orig)
    num = c14._det_series(g**m, kl, gm, order)
    den = c14._det_series(gp**m, kl, gm, order)

    def mul(d, ser):
        out: dict = {}
        for (h, k), v in d.items():
            for j, c in enumerate(ser):
                if c and h + j <= order:
                    out[(h + j, k)] = out.get((h + j, k), 0) + v * c
        return out

    a, b = mul(lhs, num), mul(rhs, den)
    keys = set(a) | set(b)
    return {"max_error": max(abs(a.get(k, 0) - b.get(k, 0)) for k in keys),
            "terms": len(keys), "nonzero": sum(1 for k in keys if abs(b.get(k, 0)) > 1e-9),
            "ranks": (lk.shape[0], lo.shape[0])}


# ------------------------------------------- Part C: Fayet-Iliopoulos term and flat vacua


@cache
def cartan_basis(key: tuple = KEY) -> np.ndarray:
    """Rows: (basis of I1) . G, so that mu -> mu . G . v_i are integer-scaled Cartan charges."""
    i1 = c14.fixed_lattice(key)
    gm = sp.Matrix(c14._gm(key))
    return np.array((i1["basis"] * gm).tolist(), dtype=object)


def charges(mu, key: tuple = KEY) -> tuple:
    """Cartan charges of a g0 weight: (mu . v_i) on the basis v_i of I1 (exact)."""
    return tuple(F(x) for x in np.array(mu, dtype=object) @ cartan_basis(key).T)


@cache
def chiral_states(key: tuple = KEY) -> tuple:
    """Every left-handed chiral multiplet weight state: (charges, t, r_B), t the sector of its
    fermion (0 untwisted), r_B the bosonic H-momentum. Untwisted E_j: r_B = e_j."""
    out = []
    for w, ex in c14.untwisted_states(key):
        if ex in (1, 2, 3):
            rb = tuple(F(int(i == ex - 1)) for i in range(3))
            out.append((charges(w, key), 0, rb))
    for k in range(1, 6):
        for (p, r), n in c14.invariant_states(k, key).items():
            if r[0] == -HALF:
                rb = tuple(x + HALF for x in r[1:])
                out.extend([(charges(p, key), k, rb)] * (-n))
    return tuple(out)


@cache
def roots_charges(key: tuple = KEY) -> tuple:
    """Roots of g0 as Cartan charge vectors, per simple factor (same order as g0_structure)."""
    return tuple(tuple(charges(a, key) for a in sorted(f["all"]))
                 for f in c14.g0_structure(key)["factors"])


@cache
def anomalous(key: tuple = KEY) -> dict:
    """t_A (charges), |t_A|^2 = Tr(mu . t_A) and the normalised trace Tr Q_A = |t_A|, and the
    FI parameter sqrt(xi)/M_P = sqrt(g^2 |t_A| / (192 pi^2)) at g^2 = 1/2."""
    u = c14.anomalous_u1(key)
    ta = charges(u["t_A"], key)
    tot = [sum(s[0][i] for s in chiral_states(key)) for i in range(len(ta))]
    assert tuple(tot) == ta, "t_A = sum of the chiral weights (gauginos cancel)"
    norm = u["norm"]
    trq = math.sqrt(norm)
    return {"t_A": ta, "norm": norm, "trQ_normalised": trq,
            "sqrt_xi_over_MP": math.sqrt(0.5 * trq / (192 * math.pi**2))}


def q_anomalous(ch: tuple, key: tuple = KEY) -> F:
    """Q_A = mu . t_A / |t_A|^2 (in units of |t_A|: the sign and ratios are what matter)."""
    i1 = c14.fixed_lattice(key)
    ginv = i1["gram"].inv()
    ta = anomalous(key)["t_A"]
    val = sum(ch[i] * c14._fr(ginv[i, j]) * ta[j] for i in range(len(ch)) for j in range(len(ch))
              if ch[i] and ta[j])
    return val / anomalous(key)["norm"]


def _scaled(vecs: list, den: int) -> list:
    out = []
    for v in vecs:
        w = tuple(x * den for x in v)
        assert all(x.denominator == 1 for x in w)
        out.append(tuple(int(x) for x in w))
    return out


def _den(vecs) -> int:
    d = 1
    for v in vecs:
        for x in v:
            d = math.lcm(d, F(x).denominator)
    return d


def classes(key: tuple = KEY) -> list:
    """Distinct chiral weight states (charges, t, r_B) with their multiplicity."""
    return sorted(Counter(chiral_states(key)).items())


def neighbours_ok(idx: int, factor_ids: tuple, key: tuple = KEY) -> bool:
    """True if the weight state idx of `classes` lies only in irreps that are singlets of the
    factors factor_ids: no state of the same (t, r_B) class sits at mu +- alpha, alpha a root of
    those factors (a non-trivial irrep of su(n) with a weight orthogonal to the factor has such
    neighbours) and mu is orthogonal to their roots."""
    cl = classes(key)
    (ch, t, rb), _ = cl[idx]
    present = {(c, tt, r) for (c, tt, r), _ in cl}
    i1g = c14.fixed_lattice(key)["gram"].inv()
    for fi in factor_ids:
        for a in roots_charges(key)[fi]:
            if sum(ch[i] * c14._fr(i1g[i, j]) * a[j] for i in range(len(a)) for j in range(len(a))
                   if ch[i] and a[j]):
                return False
            for sgn in (1, -1):
                if (tuple(x + sgn * y for x, y in zip(ch, a, strict=True)), t, rb) in present:
                    return False
    return True


@cache
def all_roots(key: tuple = KEY) -> frozenset:
    return frozenset(a for f in roots_charges(key) for a in f)


def conflicts(S: list, key: tuple = KEY) -> list:
    """Pairs of vev weight states of one (t, r_B) class that differ by a root of g0 (they could
    give an off-diagonal non-abelian D-term)."""
    cl = classes(key)
    ar = all_roots(key)
    out = []
    for i, j in itertools.combinations(S, 2):
        (ci, ti, ri), _ = cl[i]
        (cj, tj, rj), _ = cl[j]
        if (ti, ri) == (tj, rj) and tuple(x - y for x, y in zip(ci, cj, strict=True)) in ar:
            out.append((i, j))
    return out


def exact_weights(S: list, key: tuple = KEY) -> list | None:
    """Exact w > 0 (scaled to integers) with sum_i w_i mu_i + lambda t_A = 0, lambda > 0, on
    the support S (indices into `classes`), or None. LP interior point + exact rounding."""
    from strings4d.rigid_census_vacua import positive_weights

    cl = classes(key)
    vecs = [cl[i][0][0] for i in S] + [anomalous(key)["t_A"]]
    w = positive_weights([tuple(x) for x in vecs])
    if w is None:
        return None
    n = len(vecs[0])
    assert all(sum((wi * v[j] for wi, v in zip(w, vecs, strict=True)), F(0)) == 0
               for j in range(n))
    return w


def lp_vertex(cands: list, key: tuple = KEY, seed: int = 0) -> list | None:
    """A vertex of {w >= 0 : sum w_i mu_i = -t_A} over the candidate states (random cost)."""
    from scipy.optimize import linprog

    cl = classes(key)
    a = np.array([[float(x) for x in cl[i][0][0]] for i in cands]).T
    b = -np.array([float(x) for x in anomalous(key)["t_A"]])
    rng = np.random.default_rng(seed)
    lp = linprog(rng.random(len(cands)), A_eq=a, b_eq=b, bounds=[(0, None)] * len(cands),
                 method="highs")
    if lp.status != 0:
        return None
    return [cands[i] for i in range(len(cands)) if lp.x[i] > 1e-9]


def feasible(cands: list, key: tuple = KEY) -> bool:
    return lp_vertex(cands, key) is not None


class Monomials:
    """Multisets of the vev states S (indices) by their summed charge, for F-term sources:
    meet in the middle over halves of size <= ceil(dmax / 2)."""

    def __init__(self, S: list, dmax: int, key: tuple = KEY):
        cl = classes(key)
        self.S, self.dmax = S, dmax
        vecs = [cl[i][0][0] for i in S]
        self.den = _den(vecs + [s[0] for s, _ in cl])
        self.vecs = _scaled(vecs, self.den)
        n = len(self.vecs[0])
        self.levels: list[dict] = [{(0,) * n: [()]}]
        for _ in range((dmax + 1) // 2):
            nxt: dict = {}
            for v, mss in self.levels[-1].items():
                for ms in mss:
                    for i in range(ms[-1] if ms else 0, len(S)):
                        k2 = tuple(a + b for a, b in zip(v, self.vecs[i], strict=True))
                        nxt.setdefault(k2, []).append((*ms, i))
            self.levels.append(nxt)

    def find(self, target: tuple, dmin: int, dmax: int) -> list:
        out = set()
        for d in range(max(dmin, 0), dmax + 1):
            d1, d2 = d // 2, d - d // 2
            for v1, l1 in self.levels[d1].items():
                l2 = self.levels[d2].get(tuple(a - b for a, b in zip(target, v1, strict=True)))
                if l2:
                    out.update(tuple(sorted(m1 + m2)) for m1 in l1 for m2 in l2)
        return sorted(out, key=lambda x: (len(x), x))


def rules_ok(parts: list) -> bool:
    """parts: [(t, r_B)] of a monomial (with repetition). Z6 twist; exact H-momentum if cubic."""
    if sum(t for t, _ in parts) % 6:
        return False
    if len(parts) == 3:
        tot = [sum(r[i] for _, r in parts) for i in range(3)]
        if tot != [1, 1, 1]:
            return False
    return True


def f_sources(S: list, dmax: int, key: tuple = KEY) -> list:
    """Rule-passing monomials that give F != 0 at the vevs S: prod phi (degree 3..dmax, all in S)
    and psi prod phi (psi any weight state without vev -- another copy of a vev class
    included --, degree 3..dmax). [(degree, psi, ms)]."""
    cl = classes(key)
    mono = Monomials(S, dmax, key)
    n = len(mono.vecs[0])
    out = []
    for ms in mono.find((0,) * n, 3, dmax):
        if rules_ok([cl[S[i]][0][1:] for i in ms]):
            out.append((len(ms), None, ms))
    sset = set(S)
    for j, ((ch, t, rb), mult) in enumerate(cl):
        if j in sset and mult == 1:
            continue  # psi = phi itself is a pure-vev monomial; another copy is a new field
        tgt = tuple(-int(x * mono.den) for x in ch)
        for ms in mono.find(tgt, 2, dmax - 1):
            if rules_ok([(t, rb)] + [cl[S[i]][0][1:] for i in ms]):
                out.append((len(ms) + 1, j, ms))
    return sorted(out, key=lambda x: x[0])


def flat_degree(S: list, dmax: int, key: tuple = KEY) -> int:
    """Largest d0 <= dmax with no F source of degree <= d0 (2 means: a cubic source)."""
    src = f_sources(S, dmax, key)
    return (min(d for d, _, _ in src) - 1) if src else dmax


def unbroken(S: list, key: tuple = KEY) -> dict:
    """The subalgebra of g0 left unbroken by single-weight vevs S: Cartan directions orthogonal
    to every vev weight, and roots alpha orthogonal to every vev weight with no state of the
    same class at mu +- alpha (so E_{+-alpha} annihilate the vev). Returns the rank, the
    number of unbroken roots per factor of g0 and the root system type of the unbroken roots."""
    cl = classes(key)
    i1 = c14.fixed_lattice(key)
    ginv = i1["gram"].inv()
    present = {s for s, _ in cl}
    mus = [cl[i][0] for i in S]

    def ip(a, b):
        return sum(a[i] * c14._fr(ginv[i, j]) * b[j] for i in range(len(a)) for j in range(len(b))
                   if a[i] and b[j])

    kept = []
    for rs in roots_charges(key):
        kr = []
        for a in rs:
            ok = True
            for ch, t, rb in mus:
                if ip(ch, a):
                    ok = False
                    break
                for sgn in (1, -1):
                    if (tuple(x + sgn * y for x, y in zip(ch, a, strict=True)), t, rb) in present:
                        ok = False
            if ok:
                kr.append(a)
        kept.append(kr)
    m = sp.Matrix([[c14._fr(x) for x in ch] for ch, _, _ in mus]) if mus else sp.zeros(0, 1)
    rank = len(i1["basis"].tolist()) - (m.rank() if mus else 0)
    allk = [a for kr in kept for a in kr]
    return {"rank": rank, "roots_per_factor": [len(k) for k in kept],
            "n_roots": len(allk), "dim": rank + len(allk),
            "types": _root_types(allk, ip), "roots": allk,
            "u1": rank - sp.Matrix([[c14._fr(x) for x in a] for a in allk]).rank()
            if allk else rank}


def _root_types(roots: list, ip) -> list:
    """Simple components of a root system given as charge vectors (types A_n, D_n, ... by
    number of roots and rank)."""
    rs = list(roots)
    n = len(rs)
    adj = [[j for j in range(n) if j != i and ip(rs[i], rs[j])] for i in range(n)]
    seen, comps = set(), []
    for i in range(n):
        if i in seen:
            continue
        stack, comp = [i], {i}
        while stack:
            a = stack.pop()
            for b in adj[a]:
                if b not in comp:
                    comp.add(b)
                    stack.append(b)
        seen |= comp
        sub = [rs[c] for c in comp]
        rank = sp.Matrix([[c14._fr(x) for x in a] for a in sub]).rank()
        comps.append((len(sub), rank))
    names = {(2, 1): "A1", (6, 2): "A2", (12, 3): "A3", (8, 2): "C2", (18, 3): "C3",
             (12, 2): "G2", (20, 4): "A4"}
    return sorted(names.get(c, str(c)) for c in comps)


def search(cands: list, key: tuple = KEY, seeds: range = range(40), dmax: int = 4,
           avoid: set | None = None) -> list:
    """D-flat vertices over the candidate states (random LP costs); conflicting pairs (one
    class, differing by a root) are removed one state at a time until none is left. For each:
    the exact weights, the F-flat degree up to dmax and the unbroken subalgebra. Sorted by
    (flat degree, unbroken dimension), best first."""
    out, seen = [], set()
    for seed in seeds:
        pool = [i for i in cands if not avoid or i not in avoid]
        rng = np.random.default_rng(1000 + seed)
        S = None
        for _ in range(60):
            S = lp_vertex(pool, key, seed)
            if S is None:
                break
            bad = conflicts(S, key)
            if not bad:
                break
            drop = bad[rng.integers(len(bad))][rng.integers(2)]
            pool = [i for i in pool if i != drop]
        if S is None or conflicts(S, key) or tuple(S) in seen:
            continue
        seen.add(tuple(S))
        w = exact_weights(S, key)
        if w is None:
            continue
        u = unbroken(S, key)
        out.append({"S": S, "w": w, "flat": flat_degree(S, dmax, key), "unbroken": u})
    out.sort(key=lambda r: (-r["flat"], -r["unbroken"]["dim"]))
    return out


def net_after(S: list, factor: int, key: tuple = KEY) -> dict:
    """Net chiral content under su(n)_factor x u(1)^r after the vevs S, u(1)^r the unbroken
    abelian directions (orthogonal to the vevs and to every unbroken root): left-handed fermion
    weights grouped by those charges (other unbroken factors summed with their dimension),
    decomposed into irreps of the factor, minus conjugates. Mass terms pair R with Rbar of the
    unbroken group, so this is what can remain massless (an index). Returns
    the net irreps by dimension (with sign: + for the conjugate side of the 3bar convention
    used in net_chirality), the weighted net fundamentals and the number of distinct net
    chiral (irrep, charge) entries."""
    cl = classes(key)
    f = c14.g0_structure(key)["factors"][factor]
    gm = c14._gm(key)
    simple = f["simple"]
    rows = [[c14._fr(x) for x in cl[i][0][0]] for i in S]
    rows += [[F(x) for x in charges(a, key)] for a in simple]
    rows += [list(a) for a in unbroken(S, key)["roots"]]
    z = sp.Matrix(rows).nullspace()
    zm = sp.Matrix.hstack(*z) if z else sp.zeros(len(rows[0]), 0)
    zo = np.array([[c14._fr(x) for x in row] for row in zm.tolist()], dtype=object)
    groups: dict = {}
    for p in c14.all_left_fermions(key):
        lab = tuple(int(2 * c14._dot(p, s, gm) / c14._dot(s, s, gm)) for s in simple)
        q = tuple(np.array(charges(p, key), dtype=object) @ zo) if zo.shape[1] else ()
        groups.setdefault(q, Counter())[lab] += 1
    dec: Counter = Counter()
    for q, cnt in groups.items():
        cnt = Counter(cnt)
        while True:
            cnt = Counter({k: v for k, v in cnt.items() if v})
            if not cnt:
                break
            top = max(cnt, key=lambda lb: (sum(lb), lb[0]))
            assert all(x >= 0 for x in top) and cnt[top] > 0
            m = cnt[top]
            dec[(top, q)] += m
            for lb, mult in c14._irrep_weights(factor, top, key).items():
                cnt[lb] -= m * mult
    net: Counter = Counter()
    for (hw, q), m in dec.items():
        conj = (c14._conj_labels(f, hw), tuple(-x for x in q))
        if conj[0] == hw and conj[1] == q:
            continue
        net[(hw, q)] += m
        net[conj] -= m
    net = Counter({k: v for k, v in net.items() if v > 0})
    by_dim: Counter = Counter()
    fund = 0
    for (hw, _q), m in net.items():
        d = c14._dim(factor, hw, key)
        canon = sorted([hw, c14._conj_labels(f, hw)])[0] == hw
        by_dim[(d, "R" if canon else "Rbar")] += m
        if d == f["rank"] + 1:
            fund += m if canon else -m
    return {"net_by_dim": dict(by_dim), "net_fundamentals": fund, "entries": len(net),
            "abelian_rank": zm.shape[1]}


def b1_neutral_untwisted(key: tuple = KEY) -> list:
    """Indices (into `classes`) of the untwisted weight states with zero B1 charge: the states
    whose vevs are the torus moduli towards the generic point (R317: the B1-neutral chirals)."""
    i1 = c14.fixed_lattice(key)["basis"]
    b1 = sp.Matrix(c14.kac_frame(key)["b1"].tolist())
    coef = b1 * i1.T * (i1 * i1.T).inv()  # b1 rows in the I1 basis (exact)
    assert coef * i1 == b1
    co = np.array([[c14._fr(x) for x in row] for row in coef.tolist()], dtype=object)
    return [i for i, ((ch, t, _), _) in enumerate(classes(key))
            if t == 0 and not any(co @ np.array(ch, dtype=object))]


# ------------------------------- Part B': the candidates are conjugate by the Weyl group


@cache
def i1_roots_perp_b1(key: tuple = BALANCED) -> tuple:
    """Roots (norm 2) of I1 orthogonal to B1, Gamma coordinates. Each is a root of g_L fixed by
    g' with zero B1 charge: a lift of its reflection is an inner automorphism of the left
    current group commuting with g' (up to a sign character) and with the B1 charges."""
    from strings4d.leech import lll_gram, short_vectors_exact

    i1 = c14.fixed_lattice(key)
    gm = sp.Matrix(c14._gm(key))
    t, red = lll_gram([[c14._fr(x) for x in row] for row in i1["gram"].tolist()])
    tb = sp.Matrix(t) * i1["basis"]
    b1 = sp.Matrix(c14.kac_frame(key)["b1"].tolist())
    out = []
    for v in short_vectors_exact(red, 2):
        if not any(v):
            continue
        r = sp.Matrix([v]) * tb
        if (r * gm * r.T)[0] == 2 and (r * gm * b1.T).is_zero_matrix:
            out.append(tuple(int(x) for x in r))
    return tuple(out)


def alcove(chi: tuple, key: tuple = BALANCED) -> dict:
    """Reduce the shift of chi by the affine Weyl group of the roots of I1 orthogonal to B1
    (reflections s -> s - (s.r) r and affine reflections in r.s = 1 for the highest root of each
    component, i.e. translations by roots, which do not change chi) into the fundamental alcove.
    Returns the Kac labels (s.alpha_i, 1 - s.theta per component), the B1 projection of s and
    the reduced chi (exponents mod 6 on the basis of I1)."""
    gm = sp.Matrix(c14._gm(key))
    gmo = np.array(gm.tolist(), dtype=object)
    roots = [np.array(r, dtype=object) for r in i1_roots_perp_b1(key)]
    n = len(roots)
    adj = [[j for j in range(n) if j != i and roots[i] @ gmo @ roots[j]] for i in range(n)]
    seen, comps = set(), []
    for i in range(n):
        if i in seen:
            continue
        stack, comp = [i], {i}
        while stack:
            a = stack.pop()
            for b in adj[a]:
                if b not in comp:
                    comp.add(b)
                    stack.append(b)
        seen |= comp
        comps.append([roots[c] for c in sorted(comp)])
    rng = np.random.default_rng(7)
    gen = np.array([F(int(x)) for x in rng.integers(-10**6, 10**6, size=gm.shape[0])],
                   dtype=object)
    data = []
    for comp in comps:
        pos = [a for a in comp if a @ gmo @ gen > 0]
        ps = {tuple(a) for a in pos}
        simple = [a for a in pos if not any(tuple(a - b) in ps for b in pos
                                            if not np.array_equal(a, b))]
        theta = max(pos, key=lambda a: a @ gmo @ gen)
        data.append((simple, theta))
    s = np.array([c14._fr(x) for x in shift_of(chi, key)], dtype=object)
    for _ in range(10000):
        moved = False
        for simple, theta in data:
            for a in simple:
                x = s @ gmo @ a
                if x < 0:
                    s = s - x * a
                    moved = True
            x = s @ gmo @ theta
            if x > 1:
                s = s - (x - 1) * theta
                moved = True
        if not moved:
            break
    else:
        raise RuntimeError("no convergence")
    i1 = c14.fixed_lattice(key)["basis"]
    chi2 = tuple(int(6 * F(s @ gmo @ np.array([int(y) for y in row], dtype=object))) % 6
                 for row in i1.tolist())
    labels = [(tuple(s @ gmo @ a for a in simple), 1 - s @ gmo @ theta)
              for simple, theta in data]
    b1 = c14.kac_frame(key)["b1"]
    return {"labels": labels, "b1": tuple(s @ gmo @ np.array(row, dtype=object) for row in b1),
            "chi": chi2, "components": [len(c) for c in comps]}


def all_orders_bound(S: list, key: tuple = KEY) -> dict:
    """For vevs S with linearly independent weights: a degree D such that no monomial
    psi prod phi^n or prod phi^n with |n| >= D can be gauge invariant, because
    |sum n_i mu_i|^2 >= lam_min |n|^2 / len(S) exceeds the largest |mu_psi|^2 (lam_min the
    smallest eigenvalue of the Gram matrix of the vev weights). Then flat_degree(S, D) = D
    means F-flat by absence to all orders (under the rules of `rules_ok`)."""
    cl = classes(key)
    ginv = c14.fixed_lattice(key)["gram"].inv()
    gi = np.array([[float(c14._fr(x)) for x in row] for row in ginv.tolist()])
    mus = np.array([[float(x) for x in cl[i][0][0]] for i in S])
    gram = mus @ gi @ mus.T
    lam = float(np.linalg.eigvalsh(gram).min())
    allm = np.array([[float(x) for x in s[0]] for s, _ in cl])
    mx = float(np.max(np.einsum("ij,jk,ik->i", allm, gi, allm)))
    assert lam > 1e-9, "dependent weights"
    d = math.isqrt(int(math.ceil(len(S) * mx / lam))) + 2
    return {"lambda_min": lam, "max_norm": mx, "degree": d + 1}


def kac_copy(chi: tuple, key: tuple = BALANCED):
    """A private copy of core_fourteen with the shift character chi for `key` (own caches)."""
    spec = importlib.util.find_spec("strings4d.core_fourteen")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.CHI = {**c14.CHI, key: tuple(chi)}
    return mod


def candidate_check(chi: tuple, ks: tuple = (1, 2, 3, 4, 5), key: tuple = BALANCED) -> dict:
    """Does the Kac-frame spectrum with the shift character chi reproduce, state by state, the
    chi-free original-frame spectrum (B1 charge, r) of each twisted sector in ks?"""
    mod = kac_copy(chi, key)
    return {k: mod.b1_resolved(k, key) == r319_resolved(k, key) for k in ks}


# ------------------------------------------------------------ the two vacua of the note


def _st(ch, t, rb) -> tuple:
    return (tuple(F(x) for x in ch), t, tuple(F(x) for x in rb))


# R389: balanced form, 2 vevs (untwisted E_3 and theta^3), w = (24, 24), lambda = 1
VACUUM_BALANCED = (
    _st(("0",) * 12 + ("-2", "1") + ("0",) * 4, 0, ("0", "0", "1")),
    _st(("1/2", "0", "0", "-1/2", "0", "0", "0", "-1/2", "0", "1/2", "0", "-1/2", "0", "-1/2",
         "1/2", "0", "-1/2", "1/2"), 3, ("1/2", "0", "1/2")),
)
# R388: 6A, 4 B1-neutral vevs (untwisted E_2, theta^2, untwisted E_3, theta),
# w = (24, 40, 16, 16), lambda = 1
VACUUM_6A = (
    _st(("-4", "0", "-4", "-3", "0", "0", "0", "0", "0", "-2", "0", "0", "-2", "0", "0", "0", "0",
         "0"), 0, ("0", "1", "0")),
    _st(("-5/3", "2/3", "-1/3", "-1", "1/3", "1/3", "-1/3", "-1/3", "0", "-2/3", "1/3", "-2/3",
         "-2/3", "0", "1/3", "-4/3", "-1", "2/3"), 2, ("1/3", "2/3", "0")),
    _st(("0",) * 11 + ("-1",) + ("0",) * 5 + ("-1",), 0, ("0", "0", "1")),
    _st(("5/3", "-2/3", "1/3", "1", "-1/3", "-1/3", "1/3", "1/3", "0", "2/3", "-1/3", "1/6",
         "2/3", "0", "-1/3", "-1/6", "-1/2", "1/3"), 1, ("1/6", "1/3", "1/2")),
)


def vacuum_indices(states: tuple, key: tuple) -> list:
    idx = {s: i for i, (s, _) in enumerate(classes(key))}
    return [idx[s] for s in states]


def b1_charges_of(S: list, key: tuple = KEY) -> list:
    """B1 charges (b1 rows . mu) of the vev states."""
    i1 = c14.fixed_lattice(key)["basis"]
    b1 = sp.Matrix(c14.kac_frame(key)["b1"].tolist())
    coef = b1 * i1.T * (i1 * i1.T).inv()
    co = np.array([[c14._fr(x) for x in row] for row in coef.tolist()], dtype=object)
    return [tuple(co @ np.array(classes(key)[i][0][0], dtype=object)) for i in S]
