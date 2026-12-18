"""core-55: the vacua of the two new three-family models P50a and P50b (R900-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-55.md. Only the primes 2 and 3.

P50a, P50b (core-50, R854): Spin(32)/Z2 on T6/Z6-II (SU(3)^3) with the order-3 Wilson line W
(plane 2) and two order-2 lines W5, W6 (plane 3), level-2 diagonal SU(5); groups
SU(5)^2 x SU(2) x U(1)^7 (P50a) and SU(5)^2 x SU(3) x U(1)^6 (P50b). The representatives are the
first hits of tests/data/core50_scan.json with each fingerprint.

This module repeats the P47 vacuum analysis (core-48 R830-R835, core-51 R860-R866, core-53
R880-R885) with every model-dependent object passed explicitly (core_fortyeight and
core_fiftyone default to P47). The selection rules are core_fortyeight.rules_ok, which do not
depend on the model: gauge (16-dim weights), Z6, H-momentum ("H"; "R" adds the discrete
R-symmetry Delta_i = 0 mod (6, 3, 2)), gamma and the space-group rules of the three planes.

Contents:
* Ctx / ctx(name): fields, vev fields (Phi, Phibar, FI singlet S0) and singlet variables;
* catalogue(): allowed pure-vev singlet monomials with their (Phi Phibar)^p dressings;
* r2_census(), r_symmetry_by_degree(): the plane-2 H-momentum sums (core-51 plane2_r_sums) and the
  existence of an accidental R-symmetry N r = 1 degree by degree;
* d_flat(), term_by_term_flat(), random term-by-term vacua;
* superpotential() / solve(): the explicit W (O(1) random coefficients, fixed seeds) and
  Levenberg-Marquardt F- and D-flat vacua with cancellation between terms (as core-51);
* pair_mass_matrices(): the 5 - 5b (triplet and doublet) and 10 - 10b (Q, U, E) mass matrices at a
  vacuum, adjoint masses, doublet-triplet count;
* unification: one loop with SUSY (core_fiftyone.unify_susy), two loops without SUSY
  (core_fiftytwo).
"""

from __future__ import annotations

import itertools
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from pathlib import Path

import numpy as np

from strings4d import core_fiftyone as c51
from strings4d import core_fortyeight as c48
from strings4d import core_fortyseven as c47

Fr = Fraction
ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "local" / "core55"
SCAN = ROOT / "tests" / "data" / "core50_scan.json"
SHA = {"P50a": "7318dc855b930a5a7518b76ccb5d23a1e70a4e643f32f9b7863e15f61d92021e",
       "P50b": "3db8c6e89ebef7906d07463bfb63d35b29239c8cf89d7633294efd8506875e4a"}


# ------------------------------------------------------------------ the models

@dataclass(eq=False)
class Ctx:
    name: str
    model: c47.Model
    d: c47.Diagonal
    fs: tuple
    byf: dict
    vf: dict
    var: tuple          # singlet vev candidates [(field idx, weight)]
    var_h: tuple        # the same plus every weight of the hidden-group (anti)fundamentals

    @property
    def n_singlets(self) -> int:
        return len(self.var)


def model_of(name: str) -> tuple:
    data = json.loads(SCAN.read_text())
    if name == "P47":
        return c48.P47, c48.diag47()
    h = next(x for x in data["hits"] if x["fingerprint_sha256"] == SHA[name])
    m = c47.Model(*(tuple(Fr(x) for x in h[k]) for k in ("V", "W", "W5", "W6")))
    bl = [(tuple(b[0]), tuple(b[1])) for b in h["blocks"]]
    d = next(x for x in c47.diag_candidates(m, bl)
             if abs(c47.net(c47.diag_counts(m, x))["fam"]) == 3)
    return m, d


def _is_singlet(f) -> bool:
    return set(f.rep.split("x")) == {"1"}


def _is_hidden_fund(f) -> bool:
    """A non-trivial irrep of the hidden factor only (both SU(5) parts trivial)."""
    return not _is_singlet(f) and set(f.su5) == {"1"}


@cache
def ctx(name: str) -> Ctx:
    m, d = model_of(name)
    fs = c48.fields(m, d)
    vf = c48.vev_fields(m, d)
    var, var_h = [], []
    for f in fs:
        if f.k == 0 and f.plane == 3:
            continue
        if _is_singlet(f) and any(f.weights[0]):
            var.append((f.idx, f.weights[0]))
            var_h.append((f.idx, f.weights[0]))
    for f in fs:
        if _is_hidden_fund(f) and not (f.k == 0 and f.plane == 3):
            for w in f.weights:
                var_h.append((f.idx, w))
    return Ctx(name, m, d, fs, {f.idx: f for f in fs}, vf, tuple(var), tuple(var_h))


def field_summary(cx: Ctx) -> dict:
    """Numbers of fields by SU(5)_2 content, singlets by sector and plane-2 R-charge."""
    su5 = Counter()
    for f in cx.fs:
        for r, n in f.su5.items():
            su5[r] += n
    sing = [cx.byf[i] for i, _ in cx.var]
    return {"n_fields": len(cx.fs), "su5": dict(su5), "n_singlets": len(sing),
            "singlets_by_sector_R2": sorted(Counter((f.sector, str(f.R[1])) for f in sing).items()),
            "hidden": sorted(Counter(f.rep for f in cx.fs if _is_hidden_fund(f)).items()),
            "S0": [f.idx for f in cx.vf["S0"]], "Phi": cx.vf["Phi"].idx,
            "Phibar": cx.vf["Phibar"].idx}


# ------------------------------------------------------------------ the catalogue

def catalogue(cx: Ctx, dmax: int = 6, hidden: bool = False, pmax: int = 3, rules: str = "H",
              use_cache: bool = True) -> dict:
    """Allowed pure-vev monomials M of degree 2..dmax in the vev candidates (singlets, plus the
    hidden-fundamental weights if hidden=True), each with the list of p in 0..pmax for which
    M (Phi Phibar)^p passes the rules (total length >= 3). Same convention as
    core_fiftyone.catalogue."""
    var = cx.var_h if hidden else cx.var
    path = CACHE / f"{cx.name}_cat_d{dmax}_h{int(hidden)}_p{pmax}_{rules}.json"
    if use_cache and path.exists():
        data = json.loads(path.read_text())
        return {"var": var, "terms": [(tuple(t), ps) for t, ps in data], "ctx": cx}
    phi, phib = cx.vf["Phi"], cx.vf["Phibar"]
    terms = []
    for dg, lst in c51.zero_weight_multisets(var, dmax).items():
        for t in lst:
            fs = [cx.byf[var[i][0]] for i in t]
            ps = [p for p in range(pmax + 1)
                  if dg + 2 * p >= 3 and c48.rules_ok(fs + [phi] * p + [phib] * p, rules)]
            if ps:
                terms.append((t, ps))
    if use_cache:
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps([[list(t), ps] for t, ps in terms]))
    return {"var": var, "terms": terms, "ctx": cx}


def catalogue_summary(cat) -> dict:
    var, cx = cat["var"], cat["ctx"]
    by_d = Counter(len(t) for t, _ in cat["terms"])
    dmin = min(by_d) if by_d else None
    low = sorted({tuple(sorted(var[i][0] for i in t)) for t, _ in cat["terms"] if len(t) == dmin})
    return {"by_degree": dict(sorted(by_d.items())), "min_degree": dmin, "lowest": low,
            "lowest_sectors": sorted(Counter(tuple(sorted(cx.byf[i].sector for i in t))
                                             for t in low).items()),
            "p_sets": dict(Counter(tuple(ps) for _, ps in cat["terms"]))}


def r2_census(cat) -> dict:
    """R900: the plane-2 H-momentum sum of every catalogue term (core-51 plane2_r_sums) keyed by
    (degree, sum), and the number of theta (k = 1, 5) singlets per term keyed by (degree, count).
    In P47 every term has sum 1 and exactly three theta singlets."""
    cx, var = cat["ctx"], cat["var"]
    r2, nth = Counter(), Counter()
    for t, _ in cat["terms"]:
        fs = [cx.byf[var[i][0]] for i in t]
        r2[(len(t), str(sum((f.R[1] for f in fs), Fr(0))))] += 1
        nth[(len(t), sum(1 for f in fs if f.k in (1, 5)))] += 1
    return {"r2": dict(sorted(r2.items())), "theta": dict(sorted(nth.items()))}


def r_symmetry_by_degree(cat, p0_only: bool = True) -> dict:
    """{dmax: residual} of the least-squares solution of N r = 1 over all catalogue terms of
    degree <= dmax (N the exponent matrix over the singlet variables; p = 0 terms if p0_only,
    otherwise every term with Phi pairs carrying r = 0, which is forced as soon as one M allows
    two different p). Residual < 1e-9: an accidental continuous R-symmetry of the truncated W
    (with every singlet allowed to get a vev) exists; otherwise it is broken at that degree."""
    var = cat["var"]
    out = {}
    degs = sorted({len(t) for t, _ in cat["terms"]})
    for dm in degs:
        rows = [t for t, ps in cat["terms"] if len(t) <= dm and (0 in ps or not p0_only)]
        N = np.zeros((len(rows), len(var)))
        for i, t in enumerate(rows):
            for v in t:
                N[i, v] += 1
        r, *_ = np.linalg.lstsq(N, np.ones(len(rows)), rcond=None)
        out[dm] = float(np.abs(N @ r - 1).max())
    return out


# ------------------------------------------------------------------ D-flatness

def _dterm(cx: Ctx, support: tuple, var) -> tuple:
    T = np.array([float(x) for x in cx.vf["T"]])
    w = np.array([float(sum(x[j] for x in cx.vf["x"])) for j in range(16)])
    q = np.array([[float(x) for x in var[v][1]] for v in support]).reshape(-1, 16)
    return T, w, q


def d_flat(cx: Ctx, support, var=None, delta: float = 1e-3) -> dict:
    """Cartan D-flatness with the FI term for vevs on the variables `support` (+ a Phi / Phibar
    imbalance d): LP n_v >= delta, sum n_v w_v + d w = -T. Non-Cartan D-terms of SU(5)^2 vanish
    (singlets; x_i - x_j is no root); hidden-group D-terms need a separate check (the LP only
    sees the Cartan part)."""
    from scipy.optimize import linprog
    var = var if var is not None else cx.var
    T, w, q = _dterm(cx, tuple(support), var)
    a = np.vstack([q, w, -w]).T
    nv = len(support)
    res = linprog(np.r_[np.ones(nv), 0, 0], A_eq=a, b_eq=-T,
                  bounds=[(delta, None)] * nv + [(0, None)] * 2, method="highs")
    return {"feasible": res.status == 0,
            "n": [round(float(x), 4) for x in res.x[:nv]] if res.status == 0 else None}


# ------------------------------------------------------------------ term-by-term vacua

def term_by_term_flat(cat, support) -> dict:
    """Term-by-term F-flatness of a support (variable indices): no catalogue term made only of
    support variables (W and all its derivatives vanish) and no term X M with one non-support
    variable X to the first power (F_X = 0). Phi, Phibar always have vevs; a term with p > 0
    pairs counts as soon as any allowed p exists (the same monomial)."""
    s = set(support)
    pure, lin = [], []
    for t, _ in cat["terms"]:
        out = [v for v in t if v not in s]
        if not out:
            pure.append(t)
        elif len(out) == 1:
            lin.append(t)
    return {"flat": not pure and not lin, "pure": pure, "linear": lin}


def random_flat_supports(cat, n: int = 2000, kmax: int = 12, seed: int = 55,
                         force=()) -> list:
    """Random greedy term-by-term F-flat and D-flat supports containing `force` (by default the
    FI singlet S0): add variables in random order whenever the support stays term-by-term flat
    (catalogue up to its dmax) and D-flat. Returns the distinct maximal supports found."""
    cx = cat["ctx"]
    var = cat["var"]
    if not force:
        s0 = {f.idx for f in cx.vf["S0"]}
        force = tuple(i for i, (fi, _) in enumerate(var) if fi in s0)[:1]
    rng = np.random.default_rng(seed)
    terms = [set(t) for t, _ in cat["terms"]]
    tlist = [Counter(t) for t, _ in cat["terms"]]
    found = set()
    for _ in range(n):
        sup = list(force)
        order = rng.permutation(len(var))
        for v in order:
            if v in sup or len(sup) >= kmax:
                continue
            s = set(sup) | {v}
            bad = False
            for ts, tc in zip(terms, tlist, strict=True):
                out = ts - s
                if not out or (len(out) == 1 and tc[next(iter(out))] == 1):
                    bad = True
                    break
            if bad:
                continue
            if not d_flat(cx, tuple(sorted(s)), var)["feasible"]:
                continue
            sup.append(int(v))
        found.add(tuple(sorted(sup)))
    return sorted(found, key=lambda s: (-len(s), s))


def flat_milp(cat, seed: int = 0, force=None, forbid=(), delta: float = 0.05,
              big: float = 1000.0, time_limit: float = 60.0) -> dict:
    """Term-by-term F-flat and Cartan D-flat support (MILP, scipy.optimize.milp): binary y_v
    (vev on variable v), n_v = |s_v|^2 in FI units with delta y_v <= n_v <= big y_v,
    sum n_v w_v + d w = -T, and for every catalogue term t: the variables of t are not all on
    (W = 0), and for every X appearing once in t, the variables of t other than X are not all on
    (F_X = 0). Objective: maximise sum_v (1 + u_v) y_v with u_v random in [0, 1) (seed) to
    sample different maximal supports. force: variables that must be on (default: S0)."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    cx, var = cat["ctx"], cat["var"]
    nv = len(var)
    if force is None:
        s0 = {f.idx for f in cx.vf["S0"]}
        force = [i for i, (fi, _) in enumerate(var) if fi in s0][:1]
    T, w, q = _dterm(cx, tuple(range(nv)), var)
    ntot = 2 * nv + 1
    rows, lo, hi = [], [], []
    for j in range(16):
        r = np.zeros(ntot)
        r[nv:2 * nv] = q[:, j]
        r[-1] = w[j]
        rows.append(r)
        lo.append(-T[j])
        hi.append(-T[j])
    for i in range(nv):
        r = np.zeros(ntot)
        r[nv + i], r[i] = 1, -delta
        rows.append(r)
        lo.append(0)
        hi.append(np.inf)
        r = np.zeros(ntot)
        r[nv + i], r[i] = 1, -big
        rows.append(r)
        lo.append(-np.inf)
        hi.append(0)
    sets = set()
    for t, _ in cat["terms"]:
        c = Counter(t)
        sets.add(frozenset(c))
        for x, k in c.items():
            if k == 1:
                sets.add(frozenset(c) - {x})
    for st in sets:
        if not st:
            continue
        r = np.zeros(ntot)
        for v in st:
            r[v] = 1
        rows.append(r)
        lo.append(-np.inf)
        hi.append(len(st) - 1)
    lb, ub = np.zeros(ntot), np.ones(ntot)
    ub[nv:2 * nv] = big
    lb[-1], ub[-1] = -big, big
    for i in force:
        lb[i] = 1
    for i in forbid:
        ub[i] = 0
    integ = np.zeros(ntot)
    integ[:nv] = 1
    rng = np.random.default_rng(seed)
    cost = np.zeros(ntot)
    cost[:nv] = -(1 + rng.random(nv))
    res = milp(cost, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=integ,
               bounds=Bounds(lb, ub), options={"time_limit": time_limit})
    if res.x is None:
        return {"feasible": False, "status": int(res.status)}
    sup = tuple(i for i in range(nv) if res.x[i] > 0.5)
    return {"feasible": True, "support": sup, "fields": sorted({var[i][0] for i in sup}),
            "n": [round(float(res.x[nv + i]), 3) for i in sup], "status": int(res.status)}


def mass_sets(cx: Ctx, comp: str = "D", dmax: int = 4, omax: int = 8) -> dict:
    """{(row field, col field): minimal sets of singlet fields} whose vevs give the pair a mass
    term of order <= omax (component comp; D for 5 - 5b, Q for 10 - 10b), from pair_terms with
    every singlet allowed (Phi always on). The empty set = a mass from Phi alone."""
    rep, rbar = ("5", "5b") if comp in ("D", "L") else ("10", "10b")
    allv = [f for f, _ in cx.var]
    As = [f for f in cx.fs if f.su5 == Counter({rep: 1})]
    Bs = [f for f in cx.fs if f.su5 == Counter({rbar: 1})]
    out = {}
    for fa in As:
        wa = _components(cx, fa, rep)[comp]
        la = cx.d.labels(wa)
        for fb in Bs:
            wbs = [w for w in fb.weights if cx.d.labels(w) == tuple(-x for x in la)]
            if not wbs:
                continue
            sets = set()
            for mono, cvec, p in pair_terms(cx, fa, wa, fb, wbs[0], allv, dmax, 1):
                if 2 + len(mono) + sum(abs(x) for x in cvec) + 2 * p <= omax:
                    sets.add(frozenset(mono))
            if sets:
                out[(fa.idx, fb.idx)] = sorted(c48._minimal_sets(sets), key=len)
    return out


def mass_milp(cat, msets: dict, seed: int = 0, force=None, time_limit: float = 120.0,
              delta: float = 0.05, big: float = 1000.0) -> dict:
    """flat_milp plus a maximum matching of vector-like pairs: pair (a, b) may be matched only
    if every field of one of its mass sets has a vev (msets from mass_sets). Maximises the
    matching size (then, weakly, the number of vevs). Returns the support and the matching."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    cx, var = cat["ctx"], cat["var"]
    vi = {f: i for i, (f, _) in enumerate(var)}
    nv = len(var)
    if force is None:
        force = [vi[f.idx] for f in cx.vf["S0"]][:1]
    pairs = sorted(msets)
    zlist = [(p, s) for p, pr in enumerate(pairs) for s in msets[pr]]
    nz, npair = len(zlist), len(pairs)
    ntot = 2 * nv + 1 + nz + npair
    iz, ix = 2 * nv + 1, 2 * nv + 1 + nz
    T, w, q = _dterm(cx, tuple(range(nv)), var)
    rows, lo, hi = [], [], []

    def add(co: dict, lb, ub):
        r = np.zeros(ntot)
        for k, v in co.items():
            r[k] += v
        rows.append(r)
        lo.append(lb)
        hi.append(ub)
    for j in range(16):
        co = {nv + i: q[i, j] for i in range(nv) if q[i, j]}
        co[2 * nv] = w[j]
        add(co, -T[j], -T[j])
    for i in range(nv):
        add({nv + i: 1, i: -delta}, 0, np.inf)
        add({nv + i: 1, i: -big}, -np.inf, 0)
    sets = set()
    for t, _ in cat["terms"]:
        c = Counter(t)
        sets.add(frozenset(c))
        for x, k in c.items():
            if k == 1:
                sets.add(frozenset(c) - {x})
    for st in sets:
        if st:
            add({v: 1 for v in st}, -np.inf, len(st) - 1)
    for k, (_, st) in enumerate(zlist):
        for f in st:
            add({iz + k: 1, vi[f]: -1}, -np.inf, 0)
    for p in range(npair):
        co = {ix + p: 1}
        for k, (pp, _) in enumerate(zlist):
            if pp == p:
                co[iz + k] = -1
        add(co, -np.inf, 0)
    rs, cs = defaultdict(list), defaultdict(list)
    for p, (a, b) in enumerate(pairs):
        rs[a].append(ix + p)
        cs[b].append(ix + p)
    for grp in list(rs.values()) + list(cs.values()):
        add({k: 1 for k in grp}, -np.inf, 1)
    lb, ub = np.zeros(ntot), np.ones(ntot)
    ub[nv:2 * nv] = big
    lb[2 * nv], ub[2 * nv] = -big, big
    for i in force:
        lb[i] = 1
    integ = np.zeros(ntot)
    integ[:nv] = 1
    integ[iz:] = 1
    rng = np.random.default_rng(seed)
    cost = np.zeros(ntot)
    cost[ix:] = -1.0
    cost[:nv] = -1e-3 * rng.random(nv)
    res = milp(cost, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=integ,
               bounds=Bounds(lb, ub), options={"time_limit": time_limit})
    if res.x is None:
        return {"feasible": False, "status": int(res.status)}
    sup = tuple(i for i in range(nv) if res.x[i] > 0.5)
    return {"feasible": True, "support": sup, "fields": sorted(var[i][0] for i in sup),
            "matched": [pairs[p] for p in range(npair) if res.x[ix + p] > 0.5],
            "status": int(res.status)}


# ------------------------------------------------------------------ explicit W (as core-51)

def superpotential(support, cat, seed: int = 0, pmax: int = 3, nmax: int = 99) -> dict:
    """core_fiftyone.superpotential on this model's catalogue (the code there is generic)."""
    W = c51.superpotential(support, cat, seed=seed, pmax=pmax, nmax=nmax)
    W["ctx"] = cat["ctx"]
    W["var"] = cat["var"]
    return W


def _system(z, W, xi: float, jac: bool = True):
    """core_fiftyone._system with this model's D-terms."""
    n2 = W["E"].shape[1]
    u = np.clip(z[:n2], -200.0, 30.0) + 1j * z[n2:2 * n2]
    E = W.setdefault("_Ef", W["E"].astype(float))
    m = W["C"] * np.exp(E @ u)
    cols = W.setdefault("_cols", [j for j in range(n2) if (W["E"][:, j] != 0).any()])
    R, Jx, Jy = c51._norm_block(E, m, E[:, cols], jac)
    Rs, Jxs, Jys = [R], [Jx], [Jy]
    for _, (Ex, Cx) in sorted(W["lin"].items()):
        Exf = Ex.astype(float)
        mx = Cx * np.exp(Exf @ u)
        r, jx, jy = c51._norm_block(Exf, mx, np.ones((len(mx), 1)), jac)
        Rs.append(r)
        Jxs.append(jx)
        Jys.append(jy)
    R = np.concatenate(Rs)
    T, w, q = W.setdefault("_D", _dterm(W["ctx"], tuple(W["support"]), W["var"]))
    s2 = np.exp(2 * z[:n2 - 2])
    D = (q.T @ s2 + z[-1] * w + xi * T) / xi
    res = np.concatenate([R.real, R.imag, D])
    if not jac:
        return res, None
    Jx = np.vstack(Jxs)
    Jy = np.vstack(Jys)
    JD = np.zeros((16, 2 * n2 + 1))
    JD[:, :n2 - 2] = (2 * q * s2[:, None]).T / xi
    JD[:, -1] = w / xi
    nr = len(R)
    J = np.zeros((2 * nr + 16, 2 * n2 + 1))
    J[:nr, :n2] = Jx.real
    J[:nr, n2:2 * n2] = Jy.real
    J[nr:2 * nr, :n2] = Jx.imag
    J[nr:2 * nr, n2:2 * n2] = Jy.imag
    J[2 * nr:] = JD
    return res, J


def residuals(z, W, xi):
    return _system(z, W, xi, jac=False)[0]


def jacobian(z, W, xi):
    return _system(z, W, xi)[1]


def solve(W, eps_fi: float = 0.2, seed: int = 0, tries: int = 4, tol: float = 1e-9,
          max_nfev: int = 3000, a_scale: float | None = None) -> list:
    """F- and D-flat points by cancellation (core_fiftyone.solve with this model's D-terms):
    trust-region least squares on the normalised residuals from random starts (fixed seed).
    xi = eps_fi^2 / 12 so that the minimal vacuum has |S0| = eps_fi. Returns every run as a dict
    with its max residual (converged if < tol)."""
    from scipy.optimize import least_squares
    xi = eps_fi ** 2 / 12
    n2 = W["E"].shape[1]
    rng = np.random.default_rng(seed)
    a0 = a_scale if a_scale is not None else eps_fi ** 2
    out = []
    for _ in range(tries):
        re = np.log(eps_fi) + rng.normal(scale=0.7, size=n2)
        re[-2:] = np.log(a0) + rng.normal(scale=0.5, size=2)
        im = rng.uniform(-math.pi, math.pi, size=n2)
        z0 = np.concatenate([re, im, [0.0]])
        try:
            r = least_squares(residuals, z0, jac=jacobian, args=(W, xi), method="trf",
                              xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=max_nfev)
        except ValueError:          # a run-away vev overflowed (|s| -> infinity): no vacuum
            continue
        mx = float(np.abs(r.fun).max())
        if not np.isfinite(mx):
            continue
        try:
            vd = c51.vacuum_data(r.x, W, None, eps_fi, mx)
        except ZeroDivisionError:   # A = B = 0 underflow (Phi sector absent, pmax = 0)
            continue
        vd["converged"] = mx < tol
        vd["z"] = r.x
        out.append(vd)
    return out


def solve_from(W, svals: dict, A: complex, B: complex, eps_fi: float = 0.2,
               max_nfev: int = 3000, tol: float = 1e-9) -> dict:
    """One least-squares run of the full system (singlets, A, B) from a warm start: the singlet
    vevs svals {variable index: vev} of a pmax = 0 vacuum and a root (A, B) of phi_sector."""
    from scipy.optimize import least_squares
    xi = eps_fi ** 2 / 12
    vals = [svals[v] for v in W["support"]] + [A, B]
    u = np.log(np.array(vals, dtype=complex))
    z0 = np.concatenate([u.real, u.imag, [0.0]])
    try:
        r = least_squares(residuals, z0, jac=jacobian, args=(W, xi), method="trf",
                          xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=max_nfev)
    except ValueError:
        return {"converged": False, "resid": float("inf")}
    mx = float(np.abs(r.fun).max())
    vd = c51.vacuum_data(r.x, W, None, eps_fi, mx)
    vd["converged"] = mx < tol
    vd["z"] = r.x
    return vd


def term_values(vac: dict, W) -> np.ndarray:
    """|value| of every pure term of W at a vacuum (to tell cancellation from term-by-term)."""
    n2 = W["E"].shape[1]
    z = vac["z"]
    u = z[:n2] + 1j * z[n2:2 * n2]
    return np.abs(W["C"] * np.exp(W["E"].astype(float) @ u))


def f_structures(svals: dict, W3) -> dict:
    """f_k = sum over terms M (Phi Phibar)-structure k of c M(s) at the singlet vevs
    svals = {variable index: vev}, for every structure k = (k1, k2, k3) (p1^k1 p2^k2 p3^k3)."""
    f: dict = defaultdict(complex)
    for t, k, c in W3["struct"]:
        f[k] += c * np.prod([svals[v] for v in t])
    return dict(f)


def phi_sector(f: dict, nstart: int = 200) -> dict:
    """R904: the Phi equations at fixed singlet vevs. W_Phi(a) = sum_k f_k p1^k1 p2^k2 p3^k3 with
    p_j = sum_i a_i^j; on the 24 direction a_1..3 = A, a_4,5 = B the F-terms of Phi are
    Q_A = dW/da_1 = 0 and Q_B = dW/da_4 = 0 (phi_i != 0). Returns the SU(5)_2-symmetric roots
    (A = B = a, nonzero), the split roots (A != B, both nonzero), and for each the adjoint masses
    (string units, core_fiftyone.adjoint_masses with dW/dp_k) and |sqrt A - sqrt B|."""
    import sympy as sp
    A, B = sp.symbols("A B")
    a = sp.symbols("a1:6")
    p = {j: sum(x ** j for x in a) for j in (1, 2, 3)}
    Wp = sum(complex(v) * p[1] ** k[0] * p[2] ** k[1] * p[3] ** k[2] for k, v in f.items()
             if k != (0, 0, 0))
    sub = {a[0]: A, a[1]: A, a[2]: A, a[3]: B, a[4]: B}
    qa = sp.expand(sp.diff(Wp, a[0]).subs(sub))
    qb = sp.expand(sp.diff(Wp, a[3]).subs(sub))
    out = {"symmetric": [], "split": [], "deg_QA": int(sp.Poly(qa, A, B).total_degree())
           if qa != 0 else -1}
    if qa == 0:
        return out
    qs = sp.Poly(qa.subs(B, A), A)
    for r in np.roots([complex(x) for x in qs.all_coeffs()]) if qs.degree() > 0 else []:
        if abs(r) > 1e-12:
            out["symmetric"].append(_phi_point(f, complex(r), complex(r)))
    if qb != 0:
        from scipy.optimize import root
        fa = sp.lambdify((A, B), qa, "numpy")
        fb = sp.lambdify((A, B), qb, "numpy")
        jac = [[sp.lambdify((A, B), sp.diff(q, v), "numpy") for v in (A, B)] for q in (qa, qb)]

        def fun(x):
            za, zb = complex(x[0], x[1]), complex(x[2], x[3])
            r = [complex(fa(za, zb)), complex(fb(za, zb))]
            return [r[0].real, r[0].imag, r[1].real, r[1].imag]

        def jf(x):
            za, zb = complex(x[0], x[1]), complex(x[2], x[3])
            J = np.zeros((4, 4))
            for i_, row in enumerate(jac):
                for j_, g in enumerate(row):
                    d = complex(g(za, zb))      # holomorphic: d/dRe = d, d/dIm = i d
                    J[2 * i_, 2 * j_], J[2 * i_ + 1, 2 * j_] = d.real, d.imag
                    J[2 * i_, 2 * j_ + 1], J[2 * i_ + 1, 2 * j_ + 1] = -d.imag, d.real
            return J
        rng = np.random.default_rng(904)
        found = []
        scale = max(abs(r["A"]) for r in out["symmetric"]) if out["symmetric"] else 1.0
        for _ in range(nstart):
            x0 = rng.normal(size=4) * scale * np.exp(rng.normal(size=4))
            sol = root(fun, x0, jac=jf, method="hybr")
            za, zb = complex(sol.x[0], sol.x[1]), complex(sol.x[2], sol.x[3])
            if not sol.success or max(abs(v) for v in fun(sol.x)) > 1e-10:
                continue
            if min(abs(za), abs(zb)) < 1e-9 or abs(za - zb) < 1e-6 * max(abs(za), abs(zb)):
                continue
            if any(abs(za - u) + abs(zb - w) < 1e-6 * (abs(za) + abs(zb)) for u, w in found):
                continue
            found.append((za, zb))
            out["split"].append(_phi_point(f, za, zb))
    return out


def _phi_point(f: dict, A: complex, B: complex) -> dict:
    p = {j: 3 * A ** j + 2 * B ** j for j in (1, 2, 3)}
    dwdp = {1: 0j, 2: 0j, 3: 0j}
    for k, v in f.items():
        for kk in (1, 2, 3):
            if k[kk - 1]:
                e = list(k)
                e[kk - 1] -= 1
                dwdp[kk] += v * k[kk - 1] * p[1] ** e[0] * p[2] ** e[1] * p[3] ** e[2]
    m8, m3 = c51.adjoint_masses(dwdp, A, B)
    return {"A": A, "B": B, "absA": abs(A), "absB": abs(B), "m8": m8, "m3": m3,
            "dsqrt": abs(np.sqrt(A) - np.sqrt(B))}


# ------------------------------------------------------------------ mass matrices

@cache
def _mono_table(name: str, vs: tuple, dmax: int) -> dict:
    """{12 x weight: [multisets of at most dmax fields of vs with that weight]}."""
    cx = ctx(name)
    w12 = {v: np.array(c51._w12(cx.byf[v].weights[0]), dtype=np.int64) for v in vs}
    out = defaultdict(list)
    for dg in range(dmax + 1):
        for mono in itertools.combinations_with_replacement(vs, dg):
            tot = sum((w12[v] for v in mono), np.zeros(16, dtype=np.int64))
            out[tuple(int(x) for x in tot)].append(mono)
    return dict(out)


def pair_terms(cx: Ctx, fa, wa, fb, wb, vev_idx, dmax: int = 4, pmax: int = 1,
               rules: str = "H", lam=(-1, 0, 1)) -> list:
    """All allowed fa(wa) fb(wb) M Phi^.. Phibar^.. with M a multiset of at most dmax vev
    singlet fields (indices vev_idx): [(monomial, cvec, p)], cvec_i = #Phi_i - #Phibar_i (the
    representative c0 + lam (1, ..., 1), lam = +-1 being det Phi / det Phibar, which needs the
    epsilon tensors of both SU(5)) and p extra Phi Phibar pairs (lowest allowed, <= pmax);
    core_fiftyone.pair_terms is the lam = 0 case."""
    vf = cx.vf
    target = tuple(-x - y for x, y in zip(wa, wb, strict=True))
    sp = c48._phi_split(target, vf)
    if sp is None:
        return []
    c0, _ = sp
    table = _mono_table(cx.name, tuple(sorted(vev_idx)), dmax)
    out = []
    for la in lam:
        cvec = [x + la for x in c0]
        r = tuple(target[j] - sum(cvec[i] * vf["x"][i][j] for i in range(5)) for j in range(16))
        nphi = sum(x for x in cvec if x > 0)
        nphib = sum(-x for x in cvec if x < 0)
        for mono in table.get(c51._w12(r), ()):
            if True:
                for p in range(pmax + 1):
                    fs = [fa, fb] + [vf["Phi"]] * (nphi + p) + [vf["Phibar"]] * (nphib + p) + \
                        [cx.byf[v] for v in mono]
                    if len(fs) >= 3 and c48.rules_ok(fs, rules):
                        out.append((mono, tuple(cvec), p))
                        break
    return out


def _components(cx: Ctx, f, rep: str) -> dict:
    """{SM component name: weight} of a 5 / 5b / 10 / 10b field: D, L (5) and Q, U, E (10), read
    from the SU(5)_2 index set of the weight (indices 0..2 colour, 3..4 SU(2))."""
    d = cx.d
    out = {}
    for w in f.weights:
        ch = [c48.dot(w, d.vector([1 if j == i else 0 for j in range(5)])) for i in range(5)]
        common = Counter(ch).most_common(1)[0][0]
        idx = sorted(i for i, x in enumerate(ch) if x != common)
        if rep in ("5", "5b"):
            name = "D" if idx[0] < 3 else "L"
        else:
            nc = sum(1 for i in idx if i < 3)
            name = {1: "Q", 2: "U", 0: "E"}[nc]
        out.setdefault(name, w)
    return out


def pair_mass_matrices(cx: Ctx, svals: dict, A: complex, B: complex, dmax: int = 4,
                       seed: int = 0, pmax: int = 1) -> dict:
    """Vector-like mass matrices at a vacuum: svals = {singlet field idx: vev} (string units),
    A = a_3, B = a_2 the eigenvalues of Phi Phibar (sqrt a_i the Phi vevs). For each SM component
    (D, L of 5 - 5b; Q, U, E of 10 - 10b) the entry is the sum over allowed terms of
    c M(s) prod_i sqrt(a_i)^|c_i| abar^p, one O(1) coefficient per (pair, term) shared by all
    components (core_fiftyone.pair_mass_matrices convention). Returns {component: {M, pattern,
    lowest order matrix}}."""
    abar = (3 * A + 2 * B) / 5
    d = cx.d
    out = {}
    for rep, rbar, comps in (("5", "5b", ("D", "L")), ("10", "10b", ("Q", "U", "E"))):
        As = [f for f in cx.fs if f.su5 == Counter({rep: 1})]
        Bs = [f for f in cx.fs if f.su5 == Counter({rbar: 1})]
        for name in comps:
            M = np.zeros((len(As), len(Bs)), dtype=complex)
            order = np.full((len(As), len(Bs)), -1, dtype=int)
            for ia, fa in enumerate(As):
                wa = _components(cx, fa, rep)[name]
                la = d.labels(wa)
                for ib, fb in enumerate(Bs):
                    wbs = [w for w in fb.weights if d.labels(w) == tuple(-x for x in la)]
                    if not wbs:
                        continue
                    for mono, cvec, p in pair_terms(cx, fa, wa, fb, wbs[0], svals, dmax, pmax):
                        c = c51._coef(seed, (fa.idx, fb.idx, *mono, p, 4242))
                        val = c * np.prod([svals[v] for v in mono]) * abar ** p
                        for i, ci in enumerate(cvec):
                            val *= np.sqrt(A if i < 3 else B) ** abs(ci)
                        M[ia, ib] += val
                        o = 2 + len(mono) + sum(abs(x) for x in cvec) + 2 * p
                        if order[ia, ib] < 0 or o < order[ia, ib]:
                            order[ia, ib] = o
            out[name] = {"M": M, "order": order, "rows": [f.idx for f in As],
                         "cols": [f.idx for f in Bs]}
    return out


def mass_spectrum(mats: dict, m_string: float = 5.0e17) -> dict:
    """Singular values (GeV, M_string units times m_string) of each component matrix, sorted;
    the number of exactly-zero (structural) singular values beyond the chiral excess."""
    out = {}
    for name, mm in mats.items():
        M = mm["M"]
        sv = np.linalg.svd(M, compute_uv=False) if M.size else np.array([])
        k = min(M.shape)
        out[name] = {"shape": M.shape, "sv_GeV": sorted((float(x) * m_string for x in sv),
                                                         reverse=True),
                     "n_pairs": k, "n_massless": int(sum(1 for x in sv if x < 1e-14)) + (
                         k - len(sv))}
    return out


# ------------------------------------------------------------------ term-by-term mass orders

def pair_orders(cx: Ctx, vev_idx, dmax: int = 4, pmax: int = 1) -> dict:
    """Selection-rule mass orders: for every component (D, L, Q, U, E) the matrix of the lowest
    allowed order of the pair terms with vev fields `vev_idx` (Phi always on), -1 if none, and
    the structural rank order by order (maximum matching)."""
    d = cx.d
    out = {}
    for rep, rbar, comps in (("5", "5b", ("D", "L")), ("10", "10b", ("Q", "U", "E"))):
        As = [f for f in cx.fs if f.su5 == Counter({rep: 1})]
        Bs = [f for f in cx.fs if f.su5 == Counter({rbar: 1})]
        for name in comps:
            order = np.full((len(As), len(Bs)), -1, dtype=int)
            phi_only = np.zeros((len(As), len(Bs)), dtype=bool)
            for ia, fa in enumerate(As):
                wa = _components(cx, fa, rep)[name]
                la = d.labels(wa)
                for ib, fb in enumerate(Bs):
                    wbs = [w for w in fb.weights if d.labels(w) == tuple(-x for x in la)]
                    if not wbs:
                        continue
                    ts = pair_terms(cx, fa, wa, fb, wbs[0], vev_idx, dmax, pmax)
                    for mono, cvec, p in ts:
                        o = 2 + len(mono) + sum(abs(x) for x in cvec) + 2 * p
                        if order[ia, ib] < 0 or o < order[ia, ib]:
                            order[ia, ib] = o
                    phi_only[ia, ib] = any(not mono for mono, _, _ in ts)
            ranks = {}
            for o in sorted({int(x) for x in order.flat if x >= 0}):
                edges = {i: [j for j in range(len(Bs)) if 0 <= order[i, j] <= o]
                         for i in range(len(As))}
                ranks[o] = c48._matching(edges, list(range(len(As))), list(range(len(Bs))))
            out[name] = {"order": order, "ranks": ranks, "shape": order.shape,
                         "rows": [f.idx for f in As], "cols": [f.idx for f in Bs]}
    return out


def blind(orders: dict, group=("D", "L")) -> bool:
    """True if the components of `group` have identical lowest-order patterns (core-53 R881
    'component blind': no selection rule tells them apart at lowest order)."""
    pats = [orders[g]["order"] for g in group]
    return all(np.array_equal(pats[0], p) for p in pats[1:])


# ------------------------------------------------------------------ unification

def unify_susy(m_adj: float | None = None, pieces=(), m_susy: float = 1.0e3) -> dict:
    """One loop, MSSM above m_susy (core_fiftyone.unify_susy), with the physical adjoint
    (8, 1) + (1, 3) at m_adj and extra chiral pairs `pieces` = [(name, n, mass)]."""
    th = list(pieces)
    if m_adj is not None:
        th += [("G", 1, m_adj), ("T", 1, m_adj)]
    return c51.unify_susy(th, m_susy)


def nonsusy_fit(thresholds=(), two_loop: bool = True) -> dict:
    """Two-loop SM fit with fragments (core_fiftytwo.fit): thresholds [(fragment, n, mass)]."""
    from strings4d import core_fiftytwo as c52
    return c52.fit(list(thresholds), two_loop=two_loop)


def adjoint_for_mx(mx: float, m_susy: float = 1.0e3) -> dict:
    """R906, one loop: the octet and triplet masses (m8, m3) of the physical adjoint for which
    alpha_1 = alpha_2 = alpha_3 exactly at mx (SM below m_susy, MSSM above, adjoint chiral
    multiplets G = (0, 0, 3), T = (0, 2, 0) running between their masses and mx). alpha_1 = alpha_2
    fixes m3 (G does not touch alpha_1, alpha_2), then alpha_1 = alpha_3 fixes m8. Measured inputs
    of core_fortynine."""
    from strings4d import core_fortynine as c49
    a = c49.low_couplings()
    lz, ls, lx = math.log(c49.M_Z), math.log(m_susy), math.log(mx)
    inv = [a[i] - c49.SM_B[i] * (ls - lz) / (2 * math.pi)
           - c49.MSSM_B[i] * (lx - ls) / (2 * math.pi) for i in range(3)]
    # T adds b_2 = 2 above m3: alpha_2^-1(mx) -= 2 ln(mx/m3) / 2 pi
    l3 = (inv[1] - inv[0]) * 2 * math.pi / 2.0
    l8 = (inv[2] - inv[0]) * 2 * math.pi / 3.0
    return {"m3": mx * math.exp(-l3) if l3 >= 0 else None,
            "m8": mx * math.exp(-l8) if l8 >= 0 else None,
            "alpha_X_inv": inv[0], "ln_mx_over_m3": l3, "ln_mx_over_m8": l8}
