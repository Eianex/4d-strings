"""R420-R423: 6A x Z6-I at the D4 point B: Fayet-Iliopoulos term, D/F-flat vacua, the unbroken
group, the net chiral content after the vevs, and a Pati-Salam test.

Author: opus-5.5-high (2026-12-16). Note: notes/core-20.md. Only the primes 2 and 3.

Input: the spectrum of R377 (core_seventeen, frame candidate (0, 1) of point B): every
left-handed chiral multiplet as (h0 weight in f-coordinates, sector t of its fermion (0 =
untwisted), bosonic H-momentum r_B), the metric G_f of the weight coordinates, the 40 roots of
g0 = sp(4) + su(4) + sp(6) + su(2) + u(1)^3 and the simple roots of each factor. Building it
takes about 6 minutes (`build_point_b`); a frozen copy is in core_twenty_point_b.json, checked
against core_seventeen by a slow test.

Untwisted E_j (j = 1, 2, 3): left currents of sigma'-eigenvalue e(V_j), V = (1/6, 1/6, -1/3),
with r_B = e_j. Twisted: R states with r_0 = -1/2 at weight pi(P), r_B = r[1:] + (1/2, 1/2, 1/2)
(as core_eighteen). Gauginos are not included (adjoint, they cancel in t_A).

Method as core_eighteen (R387-R389): D-flat vevs on single weight states with
sum_phi w_phi mu_phi + lambda t_A = 0 on the whole Cartan, w, lambda > 0, and no two vevs of one
(t, r_B) class differing by a root (no off-diagonal D-term). F-flat "by absence": no monomial
phi^n or psi phi^n allowed by (1) g0 gauge invariance, (2) the Z6 twist (sector labels add to
0 mod 6), (3) for cubics the exact H-momentum sum r_B = (1, 1, 1). Fewer rules allow more terms:
this F-flatness is conservative. The unbroken algebra is the stabiliser of the vevs; the net
chiral content under it is an index (mass terms pair R with Rbar of the unbroken group).
"""

from __future__ import annotations

import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path

import numpy as np
import sympy as sp

F = Fraction
DATA = Path(__file__).with_name("core_twenty_point_b.json")
WHICH = (0, 1)
HALF = F(1, 2)


# ---------------------------------------------------------------------------- the input data


def build_point_b(which: tuple = WHICH) -> dict:
    """The point-B spectrum from core_seventeen (slow, ~6 min), as JSON-ready strings."""
    from strings4d import core_seventeen as c

    fr = c.frame("B", which=which)
    gs = c.g0_structure("B", which=which)
    eig = c.g0_roots("B", which=which)["eig"]
    states = []
    for j, v in enumerate(c.V_Z6I[1:]):
        rb = tuple(F(int(i == j)) for i in range(3))
        for (wt, e), n in sorted(eig.items()):
            if e == v % 1:
                states += [(wt, 0, rb)] * n
    for k in range(1, 6):
        for (p, r), n in sorted(c.invariant_new("B", k, which=which).items()):
            if r[0].denominator == 2 and r[0] < 0:
                states += [(c.weight(fr, p), k, tuple(x + HALF for x in r[1:]))] * (-n)

    def s(v):
        return [str(F(str(x))) for x in v]

    return {"which": list(which),
            "fgram": [s(row) for row in fr["fgram"].tolist()],
            "roots": [s(r) for r in c.g0_roots("B", which=which)["roots"]],
            "factors": [{"type": f["type"], "simple": [s(a) for a in f["simple"]]}
                        for f in gs["factors"]],
            "states": [[s(w), t, s(rb)] for w, t, rb in states]}


@cache
def point_b() -> dict:
    raw = json.loads(DATA.read_text())
    tup = lambda v: tuple(F(x) for x in v)  # noqa: E731
    g = sp.Matrix([[sp.Rational(x) for x in row] for row in raw["fgram"]])
    return {"fgram": g, "gi": g.inv(),
            "roots": tuple(tup(r) for r in raw["roots"]),
            "factors": tuple({"type": f["type"], "simple": tuple(tup(a) for a in f["simple"])}
                             for f in raw["factors"]),
            "states": tuple((tup(w), t, tup(rb)) for w, t, rb in raw["states"])}


def use_data(path) -> None:
    """Point the module at another frozen spectrum (e.g. another frame candidate) and clear the
    caches."""
    global DATA
    DATA = Path(path)
    for f in (point_b, _gi_float, _gi_frac, classes, factor_roots, anomalous, g0_factors,
              g0_centre):
        f.cache_clear()


@cache
def _gi_float() -> np.ndarray:
    return np.array(point_b()["gi"].tolist(), dtype=float)


@cache
def _gi_frac() -> tuple:
    return tuple(tuple(F(str(x)) for x in row) for row in point_b()["gi"].tolist())


def ip(x, y) -> F:
    """Inner product of two weights in f-coordinates (lattice metric: G_f^-1)."""
    gi = _gi_frac()
    return sum((x[i] * gi[i][j] * y[j] for i in range(len(x)) if x[i]
                for j in range(len(y)) if y[j]), F(0))


def _vsum(vs) -> tuple:
    vs = list(vs)
    return tuple(sum((v[i] for v in vs), F(0)) for i in range(len(vs[0])))


def _neg(v) -> tuple:
    return tuple(-x for x in v)


@cache
def classes() -> tuple:
    """Distinct chiral weight states ((weight, t, r_B), multiplicity), sorted."""
    return tuple(sorted(Counter(point_b()["states"]).items()))


@cache
def factor_roots() -> tuple:
    """All roots of g0 split by simple factor (order of point_b()['factors'])."""
    pb = point_b()
    out = []
    for f in pb["factors"]:
        m = sp.Matrix([list(a) for a in f["simple"]])
        out.append(tuple(r for r in pb["roots"]
                         if sp.Matrix.vstack(m, sp.Matrix([list(r)])).rank() == m.rank()))
    assert sum(len(x) for x in out) == len(pb["roots"])
    return tuple(out)


# ------------------------------------------------------------ the anomalous U(1) and FI term


@cache
def anomalous() -> dict:
    """t_A = sum of the left-handed chiral weights (the anomalous direction, gauginos cancel),
    |t_A|^2, the normalised trace Tr Q_A = |t_A| (Q_A = mu . t_A / |t_A|) and sqrt(xi)/M_P =
    sqrt(g^2 Tr Q_A / (192 pi^2)) at g^2 = 1/2 (Dine-Seiberg-Witten). Also: t_A is central
    (orthogonal to every root) and the primitive generator h_A with Tr q = 544, h_A^2 = 136."""
    ta = _vsum(s[0] for s in point_b()["states"])
    norm = ip(ta, ta)
    central = all(ip(ta, a) == 0 for a in point_b()["roots"])
    trq = math.sqrt(norm)
    return {"t_A": ta, "norm": norm, "central": central, "trQ_normalised": trq,
            "sqrt_xi_over_MP": math.sqrt(0.5 * trq / (192 * math.pi ** 2))}


def q_anomalous(w) -> F:
    """Q_A in units of |t_A|: mu . t_A / |t_A|^2."""
    a = anomalous()
    return ip(w, a["t_A"]) / a["norm"]


# -------------------------------------------------------------------------- D-flat search


def conflicts(S: list) -> list:
    """Pairs of vev states of one (t, r_B) class whose weights differ by a root of g0."""
    cl = classes()
    roots = set(point_b()["roots"])
    out = []
    for i, j in itertools.combinations(S, 2):
        (wi, ti, ri), _ = cl[i]
        (wj, tj, rj), _ = cl[j]
        if (ti, ri) == (tj, rj) and tuple(x - y for x, y in zip(wi, wj, strict=True)) in roots:
            out.append((i, j))
    return out


def exact_weights(S: list) -> list | None:
    """Exact integers w_i > 0 (and lambda, last) with sum w_i mu_i + lambda t_A = 0, or None."""
    from strings4d.rigid_census_vacua import positive_weights

    cl = classes()
    vecs = [cl[i][0][0] for i in S] + [anomalous()["t_A"]]
    w = positive_weights([tuple(v) for v in vecs])
    if w is None:
        return None
    assert _vsum([tuple(wi * x for x in v) for wi, v in zip(w, vecs, strict=True)]) == \
        (F(0),) * len(vecs[0])
    return w


def lp_vertex(cands: list, seed: int = 0) -> list | None:
    """A vertex of {w >= 0 : sum w_i mu_i = -t_A} over the candidate states (random cost)."""
    from scipy.optimize import linprog

    cl = classes()
    a = np.array([[float(x) for x in cl[i][0][0]] for i in cands]).T
    b = -np.array([float(x) for x in anomalous()["t_A"]])
    rng = np.random.default_rng(seed)
    lp = linprog(rng.random(len(cands)), A_eq=a, b_eq=b, bounds=[(0, None)] * len(cands),
                 method="highs")
    if lp.status != 0:
        return None
    return [cands[i] for i in range(len(cands)) if lp.x[i] > 1e-9]


def singlet_of(idx: int, factors: tuple) -> bool:
    """The weight state idx lies only in singlets of the given g0 factors: orthogonal to their
    roots, and no state of the same (t, r_B) class at mu +- alpha (alpha one of their roots)."""
    cl = classes()
    (w, t, rb), _ = cl[idx]
    present = {s for s, _ in cl}
    for fi in factors:
        for a in factor_roots()[fi]:
            if ip(w, a):
                return False
            for sg in (1, -1):
                if (tuple(x + sg * y for x, y in zip(w, a, strict=True)), t, rb) in present:
                    return False
    return True


# -------------------------------------------------------------------------- F-flatness


def rules_ok(parts: list) -> bool:
    """parts: [(t, r_B)] of a monomial. Z6 twist; exact H-momentum (1, 1, 1) for cubics."""
    if sum(t for t, _ in parts) % 6:
        return False
    if len(parts) == 3 and [sum(r[i] for _, r in parts) for i in range(3)] != [1, 1, 1]:
        return False
    return True


def _den(vecs) -> int:
    d = 1
    for v in vecs:
        for x in v:
            d = math.lcm(d, F(x).denominator)
    return d


class Monomials:
    """Multisets of the vev states S by summed weight (meet in the middle, halves of size
    <= ceil(dmax / 2))."""

    def __init__(self, S: list, dmax: int):
        cl = classes()
        self.den = _den([s[0] for s, _ in cl])
        self.vecs = [tuple(int(x * self.den) for x in cl[i][0][0]) for i in S]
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


def f_sources(S: list, dmax: int) -> list:
    """Rule-passing monomials with F != 0 at the vevs S: prod phi (degree 3..dmax) and
    psi prod phi (psi any state without vev, another copy of a vev class included).
    [(degree, psi index or None, multiset of positions in S)]."""
    cl = classes()
    mono = Monomials(S, dmax)
    n = len(mono.vecs[0])
    out = []
    for ms in mono.find((0,) * n, 3, dmax):
        if rules_ok([cl[S[i]][0][1:] for i in ms]):
            out.append((len(ms), None, ms))
    sset = set(S)
    for j, ((w, t, rb), mult) in enumerate(cl):
        if j in sset and mult == 1:
            continue
        tgt = tuple(-int(x * mono.den) for x in w)
        for ms in mono.find(tgt, 2, dmax - 1):
            if rules_ok([(t, rb)] + [cl[S[i]][0][1:] for i in ms]):
                out.append((len(ms) + 1, j, ms))
    return sorted(out, key=lambda x: x[0])


def flat_degree(S: list, dmax: int) -> int:
    """Largest d0 <= dmax with no F source of degree <= d0 (2: a cubic source)."""
    src = f_sources(S, dmax)
    return (min(d for d, _, _ in src) - 1) if src else dmax


def all_orders_bound(S: list) -> dict:
    """For linearly independent vev weights: a degree D such that no psi phi^n or phi^n with
    |n| >= D is gauge invariant, since |sum n_i mu_i|^2 >= lam_min |n|^2 / len(S) exceeds the
    largest |mu_psi|^2 (lam_min: smallest eigenvalue of the vevs' Gram matrix). Then
    flat_degree(S, D) == D means F-flat by absence to all orders (with rules_ok)."""
    cl = classes()
    gi = _gi_float()
    mus = np.array([[float(x) for x in cl[i][0][0]] for i in S])
    lam = float(np.linalg.eigvalsh(mus @ gi @ mus.T).min())
    allm = np.array([[float(x) for x in s[0]] for s, _ in cl])
    mx = float(np.max(np.einsum("ij,jk,ik->i", allm, gi, allm)))
    assert lam > 1e-9, "dependent weights"
    d = math.isqrt(int(math.ceil(len(S) * mx / lam))) + 2
    return {"lambda_min": lam, "max_norm": mx, "degree": d + 1}


# ---------------------------------------------------------- the unbroken group and its index


def unbroken(S: list) -> dict:
    """Stabiliser of the single-weight vevs S: Cartan directions orthogonal to every vev weight
    (rank) and the roots alpha orthogonal to every vev weight with no state of the vev's class
    at mu +- alpha. Simple factors (connected components), their type and simple roots."""
    cl = classes()
    present = {s for s, _ in cl}
    vevs = [cl[i][0] for i in S]
    kept = []
    for a in point_b()["roots"]:
        ok = all(ip(w, a) == 0 for w, _, _ in vevs)
        if ok:
            for w, t, rb in vevs:
                for sg in (1, -1):
                    if (tuple(x + sg * y for x, y in zip(w, a, strict=True)), t, rb) in present:
                        ok = False
        if ok:
            kept.append(a)
    n = len(point_b()["roots"][0])
    m = sp.Matrix([[sp.Rational(str(x)) for x in w] for w, _, _ in vevs]) if vevs else None
    rank = n - (m.rank() if vevs else 0)
    facs = root_factors(kept)
    nss = sum(f["rank"] for f in facs)
    return {"rank": rank, "roots": kept, "factors": facs, "dim": rank + len(kept),
            "u1": rank - nss, "types": sorted(f["type"] for f in facs)}


def root_factors(roots: list) -> list:
    """Split a root system (weights in f-coordinates) into simple factors with simple roots
    (positive for a fixed generic functional), Cartan matrix, simple-root norms and type."""
    if not roots:
        return []
    rng = np.random.default_rng(7)
    func = rng.normal(size=len(roots[0]))
    pos = [r for r in roots if float(np.dot([float(x) for x in r], func)) > 0]
    sums = {tuple(a + b for a, b in zip(x, y, strict=True))
            for x, y in itertools.combinations(pos, 2)}
    simple = [r for r in pos if r not in sums]
    comps, seen = [], set()
    for s0 in simple:
        if s0 in seen:
            continue
        comp, stack = [s0], [s0]
        seen.add(s0)
        while stack:
            a = stack.pop()
            for b in simple:
                if b not in seen and ip(a, b):
                    seen.add(b)
                    comp.append(b)
                    stack.append(b)
        comps.append(comp)
    out = []
    for comp in comps:
        cart = tuple(tuple(int(2 * ip(a, b) / ip(b, b)) for b in comp) for a in comp)
        norms = tuple(str(ip(a, a)) for a in comp)
        m = sp.Matrix([list(a) for a in comp])
        mine = [r for r in roots if sp.Matrix.vstack(m, sp.Matrix([list(r)])).rank() == m.rank()]
        out.append({"simple": tuple(comp), "cartan": cart, "norms": norms, "rank": len(comp),
                    "n_roots": len(mine), "type": _type(len(comp), len(mine), norms),
                    "level": _level(norms)})
    return out


def _type(rank: int, n_roots: int, norms: tuple) -> str:
    if len(set(norms)) == 1:
        if n_roots == rank * (rank + 1):
            return f"su({rank + 1})"
        return f"D/E rank {rank}, {n_roots} roots"
    if n_roots == 2 * rank * rank:
        long_ = [F(x) for x in norms].count(max(F(x) for x in norms))
        return f"sp({2 * rank})" if long_ == 1 else f"so({2 * rank + 1})"
    return f"rank {rank}, {n_roots} roots"


def _level(norms: tuple) -> F:
    """Affine level k = 2 / |long root|^2 in the lattice (level-one) metric."""
    return F(2) / max(F(x) for x in norms)


def _labels(w, facs: list) -> tuple:
    return tuple(tuple(int(2 * ip(w, a) / ip(a, a)) for a in f["simple"]) for f in facs)


def _centre_basis(rank_dirs: list, roots: list) -> list:
    """Basis (weight-space vectors) of the unbroken Cartan orthogonal to the unbroken roots:
    x with ip(x, v) = 0 for v in rank_dirs (the vevs) and for every root."""
    rows = [list(v) for v in rank_dirs] + [list(a) for a in roots]
    n = len(point_b()["roots"][0])
    gi = point_b()["gi"]
    if not rows:
        return [tuple(F(int(i == j)) for j in range(n)) for i in range(n)]
    m = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in rows]) * gi
    return [tuple(F(str(x)) for x in v) for v in m.nullspace()]


def decompose(weights: Counter, facs: list, centre: list) -> Counter:
    """Irreps of (simple factors facs) + u(1)^r (charges ip(w, z), z in centre) in a weight
    multiset: Counter ((labels per factor), charges) -> multiplicity."""
    from strings4d.core_seventeen import character

    groups: dict = {}
    for w, m in weights.items():
        q = tuple(ip(w, z) for z in centre)
        groups.setdefault(q, Counter())[_labels(w, facs)] += m
    cinv = [sp.Matrix(f["cartan"]).inv() for f in facs]
    out = Counter()
    for q, wt in groups.items():
        def height(lab):
            return sum(sum(sp.Matrix([list(p)]) * ci) for p, ci in zip(lab, cinv, strict=True))

        wt = +wt
        while wt:
            top = max(wt, key=height)
            assert all(all(v >= 0 for v in p) for p in top), "not dominant"
            mult = wt[top]
            out[(top, q)] += mult
            chars = [character(f["cartan"], f["norms"], p) for f, p in zip(facs, top,
                                                                            strict=True)]
            for combo in itertools.product(*[list(c.items()) for c in chars]):
                lab = tuple(c[0] for c in combo)
                wt[lab] -= math.prod(c[1] for c in combo) * mult
                assert wt[lab] >= 0, "not a character"
            wt = +wt
    return out


def _conj_label(f: dict, p: tuple) -> tuple:
    """Dynkin labels of the conjugate irrep (su(n): reversed; sp, so(odd), su(2): itself)."""
    return tuple(reversed(p)) if f["type"].startswith("su(") else p


def dim_of(f: dict, p: tuple) -> int:
    from strings4d.core_seventeen import character

    return sum(character(f["cartan"], f["norms"], p).values())


def fermion_weights() -> Counter:
    return Counter(s[0] for s in point_b()["states"])


def net_content(S: list, keep_u1: bool = True) -> dict:
    """Net chiral content under the group left by the vevs S: N(R) - N(Rbar) > 0 for every irrep
    of (unbroken simple factors) x (unbroken u(1)s if keep_u1). Keyed by dimensions per factor
    (with the factor types) and labels."""
    ub = unbroken(S)
    facs = ub["factors"]
    cl = classes()
    centre = _centre_basis([cl[i][0][0] for i in S], ub["roots"]) if keep_u1 else []
    dec = decompose(fermion_weights(), facs, centre)
    net = Counter()
    for (lab, q), m in dec.items():
        conj = (tuple(_conj_label(f, p) for f, p in zip(facs, lab, strict=True)), _neg(q))
        if conj == (lab, q):
            continue
        net[(lab, q)] += m
        net[conj] -= m
    net = +net
    out = Counter()
    for (lab, q), m in net.items():
        out[(tuple(dim_of(f, p) for f, p in zip(facs, lab, strict=True)), lab, q)] += m
    return {"types": [f["type"] for f in facs], "levels": [f["level"] for f in facs],
            "net": out, "n_net": sum(out.values()), "u1": len(centre)}


# --------------------------------------------------------------------------- vacuum search


def search(cands: list, seeds: range = range(40), dmax: int = 4) -> list:
    """D-flat LP vertices over the candidates; root conflicts removed one state at a time.
    For each: exact weights, flat degree up to dmax, unbroken algebra. Best first."""
    out, seen = [], set()
    for seed in seeds:
        pool = list(cands)
        rng = np.random.default_rng(1000 + seed)
        S = None
        for _ in range(60):
            S = lp_vertex(pool, seed)
            if S is None:
                break
            bad = conflicts(S)
            if not bad:
                break
            drop = bad[rng.integers(len(bad))][rng.integers(2)]
            pool = [i for i in pool if i != drop]
        if S is None or conflicts(S) or tuple(S) in seen:
            continue
        seen.add(tuple(S))
        w = exact_weights(S)
        if w is None:
            continue
        ub = unbroken(S)
        out.append({"S": S, "w": w, "flat": flat_degree(S, dmax), "dim": ub["dim"],
                    "types": ub["types"], "u1": ub["u1"]})
    out.sort(key=lambda r: (-r["flat"], -r["dim"]))
    return out


# ------------------------------------------------------------------ the vacuum of R422


def _st(w, t, rb) -> tuple:
    return (tuple(F(x) for x in w), t, tuple(F(x) for x in rb))


# R421: two g0-singlet vevs (one theta^2 state, one untwisted E_3 state), w = (12, 24),
# lambda = 1: sum w mu + t_A = 0 exactly.
VACUUM_B = (
    _st(("-12", "0", "-2/3", "2", "2", "-32/3", "4/3", "-16/3", "4/3", "2/3", "-4", "4/3"), 2,
        ("1/3", "1/3", "1/3")),
    _st(("0", "0", "4", "3", "0", "0", "2", "0", "0", "-2", "0", "0"), 0, ("0", "0", "1")),
)
# a second one: three singlet vevs (two theta^2, one E_3), w = (6, 6, 36): breaks every u(1)
VACUUM_B3 = (
    _st(("-12", "0", "-17/3", "-1", "2", "-32/3", "-2/3", "-16/3", "4/3", "8/3", "-4", "4/3"), 2,
        ("1/3", "1/3", "1/3")),
    _st(("-12", "0", "-11/3", "-1", "2", "-32/3", "-2/3", "-16/3", "4/3", "8/3", "-4", "4/3"), 2,
        ("1/3", "1/3", "1/3")),
    _st(("0", "0", "4", "3", "0", "0", "2", "0", "0", "-2", "0", "0"), 0, ("0", "0", "1")),
)


def vacuum_indices(states: tuple) -> list:
    idx = {s: i for i, (s, _) in enumerate(classes())}
    return [idx[s] for s in states]


def vev_sizes(S: list, g2: float = 0.5) -> list:
    """<phi_i>/M_P = sqrt(w_i g^2 / (192 pi^2)) for exact weights normalised to lambda = 1
    (then sum_i w_i Q_A(phi_i) = -1 in units of |t_A|, which is the D_A = 0 condition)."""
    w = exact_weights(S)
    lam = w[-1]
    return [math.sqrt(F(wi, lam) * g2 / (192 * math.pi ** 2)) for wi in w[:-1]]


def u1_anomalies_after(S: list) -> dict:
    """Anomalies of the unbroken abelian directions x (orthogonal to the vevs): Tr q_x,
    Tr q_x^3, Tr q_x q_y^2 (y in the unbroken Cartan) and the mixed gravitational Tr q_x."""
    cl = classes()
    ub = unbroken(S)
    xs = _centre_basis([cl[i][0][0] for i in S], ub["roots"])
    ws = fermion_weights()
    hdirs = _centre_basis([cl[i][0][0] for i in S], [])  # whole unbroken Cartan
    out = {"trQ": [], "trQ3": [], "mixed": []}
    for x in xs:
        out["trQ"].append(sum((ip(w, x) * m for w, m in ws.items()), F(0)))
        out["trQ3"].append(sum((ip(w, x) ** 3 * m for w, m in ws.items()), F(0)))
        out["mixed"].append([sum((ip(w, x) * ip(w, y) ** 2 * m for w, m in ws.items()), F(0))
                             for y in hdirs])
    return out


# --------------------------------------------------------------- light spectrum at a vacuum


@cache
def g0_factors() -> tuple:
    return tuple(root_factors(list(point_b()["roots"])))


@cache
def g0_centre() -> tuple:
    return tuple(_centre_basis([], list(point_b()["roots"])))


def indicator(f: dict, p: tuple) -> int:
    """Frobenius-Schur sign (+1 real, -1 pseudoreal) of a self-conjugate irrep of one factor:
    (-1)^{<lambda, 2 rho^vee>}, 2 rho^vee = sum of the positive coroots."""
    simple = f["simple"]
    m = sp.Matrix([[sp.Rational(str(x)) for x in a] for a in simple])
    pos = []
    for r in point_b()["roots"]:
        mr = sp.Matrix.vstack(m, sp.Matrix([[sp.Rational(str(x)) for x in r]]))
        if mr.rank() == m.rank():
            c = m.T.solve_least_squares(sp.Matrix([sp.Rational(str(x)) for x in r]))
            if all(x >= 0 for x in c):
                pos.append(r)
    tot = 0
    for r in pos:
        # alpha^vee = sum_i c_i alpha_i^vee, c_i = coefficient of alpha_i times |a_i|^2/|a|^2
        c = m.T.solve_least_squares(sp.Matrix([sp.Rational(str(x)) for x in r]))
        nr = ip(r, r)
        tot += sum(F(str(c[i])) * ip(simple[i], simple[i]) / nr * p[i] for i in range(len(p)))
    assert F(tot).denominator == 1
    return -1 if int(tot) % 2 else 1


def irreps_by_class() -> list:
    """g0 irreps of every (t, r_B) class (copies listed separately): [(labels, centre charges,
    t, r_B)]."""
    facs, cen = list(g0_factors()), list(g0_centre())
    by: dict = {}
    for (w, t, rb), m in classes():
        by.setdefault((t, rb), Counter())[w] += m
    out = []
    for (t, rb), ws in sorted(by.items()):
        for (lab, q), m in sorted(decompose(ws, facs, cen).items()):
            out.extend([(lab, q, t, rb)] * m)
    return out


def mass_couplings(S: list, dmax: int = 8) -> dict:
    """Allowed mass terms Phi_A Phi_B prod phi^n (1 <= |n| <= dmax - 2) at g0-singlet vevs S:
    conjugate semisimple labels, centre charges adding to zero, Z6 twist, cubic H-momentum.
    Returns the nodes, the edges {(A, B): lowest degree} and the self-conjugacy signs."""
    cl = classes()
    facs, cen = list(g0_factors()), list(g0_centre())
    for i in S:
        assert singlet_of(i, tuple(range(len(point_b()["factors"])))), "vevs must be singlets"
    vq = [tuple(ip(cl[i][0][0], z) for z in cen) for i in S]
    vt = [cl[i][0][1:] for i in S]
    nodes = irreps_by_class()
    combos = []
    for n in range(1, dmax - 1):
        for ms in itertools.combinations_with_replacement(range(len(S)), n):
            combos.append((n, _vsum([vq[i] for i in ms]), [vt[i] for i in ms]))
    conj = [tuple(_conj_label(f, p) for f, p in zip(facs, lab, strict=True))
            for lab, _, _, _ in nodes]
    edges = {}
    for a, b in itertools.combinations_with_replacement(range(len(nodes)), 2):
        la, qa, ta, ra = nodes[a]
        lb, qb, tb, rb = nodes[b]
        if conj[a] != lb:
            continue
        need = _neg(tuple(x + y for x, y in zip(qa, qb, strict=True)))
        for n, qs, ts in combos:
            if qs == need and rules_ok([(ta, ra), (tb, rb)] + ts):
                edges[(a, b)] = n + 2
                break
    sign = [math.prod(indicator(f, p) for f, p in zip(facs, lab, strict=True))
            if conj[i] == lab else 1 for i, (lab, _, _, _) in enumerate(nodes)]
    return {"nodes": nodes, "edges": edges, "sign": sign}


def light_spectrum(S: list, dmax: int = 8, trials: int = 3, seed: int = 0) -> dict:
    """Generic rank of the mass matrix (random coefficients on the allowed entries, symmetric
    with the Frobenius-Schur sign on self-conjugate irreps, no diagonal entry for a pseudoreal
    one): the massless g0 irreps left. The rules are necessary, not complete, and coefficients
    are not computed: the number of massive irreps is an upper bound."""
    mc = mass_couplings(S, dmax)
    nodes, edges, sign = mc["nodes"], mc["edges"], mc["sign"]
    n = len(nodes)
    rng = np.random.default_rng(seed)
    best, best_m = -1, None
    for _ in range(trials):
        m = np.zeros((n, n))
        for (a, b) in edges:
            if a == b:
                if sign[a] == 1:
                    m[a, a] = rng.normal()
                continue
            v = rng.normal()
            m[a, b] = v
            m[b, a] = v * (sign[a] if nodes[a][0] == nodes[b][0] else 1)
        r = np.linalg.matrix_rank(m, tol=1e-8)
        if r > best:
            best, best_m = r, m
    # per block of semisimple labels {R, Rbar}: rank r of the block; a complex block pairs R
    # with Rbar, so r/2 of each become massive; a self-conjugate block loses r irreps
    facs = list(g0_factors())
    blocks: dict = {}
    for i, (lab, _, _, _) in enumerate(nodes):
        cj = tuple(_conj_label(f, p) for f, p in zip(facs, lab, strict=True))
        blocks.setdefault(min(lab, cj), []).append(i)
    light = Counter()
    massive = Counter()
    for key, idx in blocks.items():
        r = int(np.linalg.matrix_rank(best_m[np.ix_(idx, idx)], tol=1e-8))
        dims = tuple(dim_of(f, p) for f, p in zip(facs, key, strict=True))
        cj = tuple(_conj_label(f, p) for f, p in zip(facs, key, strict=True))
        if cj == key:
            light[(dims, "R=Rb")] += len(idx) - r
            massive[(dims, "R=Rb")] += r
        else:
            assert r % 2 == 0
            n_r = sum(1 for i in idx if nodes[i][0] == key)
            light[(dims, "R")] += n_r - r // 2
            light[(dims, "Rb")] += len(idx) - n_r - r // 2
            massive[(dims, "pairs")] += r // 2
    return {"n_irreps": n, "rank": best, "massless_irreps": n - best,
            "light": +light, "massive": +massive, "edges": dict(edges),
            "massless_states": sum(math.prod(d) * m for (d, _), m in (+light).items()),
            "types": [f["type"] for f in facs]}


def mass_degree_bound(S: list) -> int:
    """Highest degree a mass term Phi_A Phi_B prod phi^n can have at the vevs S: gauge
    invariance needs |sum n_i mu_i| = |mu_A + mu_B| <= 2 max |mu|, and
    |sum n_i mu_i|^2 >= lam_min (sum n_i)^2 / len(S)."""
    b = all_orders_bound(S)
    nmax = math.isqrt(int(math.ceil(len(S) * 4 * b["max_norm"] / b["lambda_min"])))
    return nmax + 2


# ------------------------------------------------------------------------- Pati-Salam test


def ps_roots(embedding: str) -> list:
    """Roots of su(4) x su(2)_L x su(2)_R for an embedding: 'sp4' (both su(2) = the long-root
    sp(2) x sp(2) = so(4) inside sp(4) = so(5)), 'su2+sp4' (su(2)_L the su(2) factor, su(2)_R one
    long-root sp(2) of sp(4)), 'su2+sp6' (su(2)_R one long-root sp(2) of sp(6))."""
    fr = factor_roots()
    names = [f["type"] for f in point_b()["factors"]]
    su4 = list(fr[names.index("su(4)")])
    su2 = list(fr[names.index("su(2)")])
    sp4 = fr[names.index("sp(4)")]
    sp6 = fr[names.index("sp(6)")]

    def long_pairs(rs):
        mx = max(ip(a, a) for a in rs)
        lr = [a for a in rs if ip(a, a) == mx]
        pairs = []
        for a in lr:
            if a not in [p for q in pairs for p in q]:
                pairs.append((a, _neg(a)))
        return pairs

    if embedding == "sp4":
        return su4 + [a for p in long_pairs(sp4) for a in p]
    if embedding == "su2+sp4":
        return su4 + su2 + list(long_pairs(sp4)[0])
    if embedding == "su2+sp6":
        return su4 + su2 + list(long_pairs(sp6)[0])
    raise ValueError(embedding)


def pati_salam(embedding: str, weights: Counter | None = None) -> dict:
    """Net content under su(4) x su(2) x su(2) alone (everything else dropped): N(R) - N(Rbar)
    by dimensions, the levels, and the family counts n_L = N(4,2,1) - N(4b,2,1),
    n_R = N(4b,1,2) - N(4,1,2) in the su(4) convention where the net fundamentals are '4'
    (the SM family is (4,2,1) + (4b,1,2): both positive)."""
    facs = root_factors(ps_roots(embedding))
    order = sorted(range(3), key=lambda i: (facs[i]["type"] != "su(4)", i))
    facs = [facs[i] for i in order]
    if embedding.startswith("su2+"):
        names = [f["type"] for f in point_b()["factors"]]
        su2 = factor_roots()[names.index("su(2)")]
        if su2[0] not in [a for a in facs[1]["simple"]] + [_neg(a) for a in facs[1]["simple"]]:
            facs = [facs[0], facs[2], facs[1]]
    dec = decompose(weights if weights is not None else fermion_weights(), facs, [])
    net = Counter()
    for (lab, _), m in dec.items():
        conj = tuple(_conj_label(f, p) for f, p in zip(facs, lab, strict=True))
        if conj != lab:
            net[lab] += m
            net[conj] -= m
    net = +net
    # su(4) convention: the 4 with more net copies is '4'
    f4 = facs[0]

    def dims(lab):
        return tuple(dim_of(f, p) for f, p in zip(facs, lab, strict=True))

    fund = [lab for lab in net if dims(lab)[0] == 4]
    four = Counter(lab[0] for lab in fund for _ in range(net[lab]))
    main = max(four, key=four.get) if four else None

    def name(lab):
        d = dims(lab)
        s4 = str(d[0])
        if d[0] in (4, 10) and lab[0] != main and d[0] == 4:
            s4 = "4b"
        if d[0] == 10:
            # 10 = Sym^2 of the fundamental with labels (2,0,0) or (0,0,2)
            s4 = "10" if (main is not None and tuple(2 * x for x in main) == lab[0]) else "10b"
        return (s4, d[1], d[2])

    named = Counter()
    for lab, m in net.items():
        named[name(lab)] += m
    n_l = named[("4", 2, 1)] - named[("4b", 2, 1)]
    n_r = named[("4b", 1, 2)] - named[("4", 1, 2)]
    return {"levels": [f["level"] for f in facs], "types": [f["type"] for f in facs],
            "net": named, "n_L": n_l, "n_R": n_r, "su4": f4["type"]}
