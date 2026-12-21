"""R550-: vacua with non-abelian vevs at the E7 point of the balanced form (core-28).

Author: opus-5.5-high (2026-12-16). Note: notes/core-28.md. Only the primes 2 and 3.

core-26 (R520-R524) found the E7 point of the balanced Z6-II form 1^7 2^-5 3^-5 6^7 (B2 plane
A1(-1)^2): g0 = su(2)_1^7 + su(3)_1 (colour) + su(3)_1 (family) + u(1)^10. Its vacuum search used
the rules "gauge + Z6" for F-flatness, without the H-momentum rule, and counted two vevs in one
non-abelian class as a conflict even when the class holds several copies of the multiplet.

Here:

* the frozen spectrum of the E7 point (347 left-handed Weyl fermions = chiral multiplets): sector
  k, untwisted plane j, Dynkin labels under the 9 simple factors, u(1)^21 charges in a rational
  basis; the k-form (invariant form, roots of length 2) in the same basis. Built from the
  core_twentysix code (slow builder `build_e7_data`, ~15 min); stored in
  `core_twentyeight_e7.json`;
* the right-moving H-momentum r_B of every chiral multiplet (untwisted E_j: unit vector e_j;
  theta^k: fractional parts of k v, v = (1/6, 1/3, -1/2), summing to 1);
* selection rules for a superpotential term of n fields: gauge (weights sum to 0), Z6 (sectors
  sum to 0 mod 6) and H-momentum:
    - n = 3: sum r_B = (1, 1, 1) exactly (free-fermion H charge, ground states on the right);
    - n > 3: Delta_i = sum r_B,i - 1 vanishes in every plane i in which fewer than 3 fields are
      twisted (no classical instanton, so dX_R pairs) and sum |Delta_i| <= n - 3 (one unit per
      picture-changing operator). This is the "exact" rule ("H").
    - "R" (conditional, symmetric-orbifold-like discrete R symmetry of each plane): in addition
      Delta_i = 0 mod (6, 3, 2)_i.
* D-flat vacua with vevs in weight states of non-abelian multiplets: in each class (sector,
  plane, centre charge) and irrep type with n copies, at most n distinct weights get a vev (each
  in its own copy, so the off-diagonal D-terms vanish); Cartan D-terms + FI by linear programming;
* the unbroken algebra (centraliser of the vev weights: all irreps are minuscule), the
  hypercharge search with the true SM index (R501: conjugates with the same SM quantum numbers
  are subtracted), light spectrum (mass matrix rank) and Yukawa couplings.

Conventions: charge of state i under c in R^21 is R_i . c; k(c) = c^T K c with K the k-form.
"""

from __future__ import annotations

import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path

import numpy as np

F = Fraction
DATA = Path(__file__).with_name("core_twentyeight_e7.json")
V = (F(1, 6), F(1, 3), F(-1, 2))
R_ORDER = (6, 3, 2)
COLOUR, FAMILY, SU2L = 1, 2, 4
KEEP = (COLOUR, SU2L)
E7_PLANES = {"B6": ((-1, -1) + (0,) * 14, (1,) + (0,) * 15),
             "B3": ((0, 1, 0, -1, 0, 1), (1, 0, 1, 1, 1, 0)),
             "B2": ((-2, -3, -4, -5), (-2, -3, -3, -5))}
TOL = 1e-7


# ---------------------------------------------------------------------------------- the data


def build_e7_data(key: tuple = (7, -5, -5, 7)) -> dict:
    """Recompute the frozen E7-point data with core_twentysix (slow, ~15 min)."""
    from strings4d import core_twentysix as c26

    c26.POINTS["E7"] = E7_PLANES
    m = c26.point_c21("E7", key)
    cw = c26.chiral_weights("E7", key)
    un = m.untwisted_h0_weights(key)
    split = [j for j in (1, 2, 3) for _ in un[j]]
    gf = m.g0_factors(key)["factors"]
    sec = {"untwisted": 0, "theta": 1, "theta2": 2, "theta3": 3, "theta4": 4}
    mus, rec = [], []
    for s in ("untwisted", "theta", "theta2", "theta3", "theta4"):
        for i, mu in enumerate(cw[s]):
            mus.append(mu)
            rec.append((sec[s], split[i] if s == "untwisted" else 0, m.labels(mu, key)))
    mus = np.array(mus)
    rows: list[int] = []
    for i in range(len(mus)):
        if np.linalg.matrix_rank(mus[rows + [i]], tol=1e-6) > len(rows):
            rows.append(i)
    binv = np.linalg.inv(mus[rows])
    r = (mus @ binv).real
    cart = m.ct.gauge_algebra(key)["cartan"]
    bf = c26.invariant_form(m, key)
    g21 = np.array([[bf(cart[:, i], cart[:, j]) for j in range(cart.shape[1])]
                    for i in range(cart.shape[1])]).real
    kf = 2 * binv.T @ g21 @ binv

    def fr(x, d=100000):
        f = F(float(np.real(x))).limit_denominator(d)
        assert abs(float(f) - np.real(x)) < 1e-8
        return str(f)

    return {"point": "E7", "basis_rows": rows,
            "factors": [[f["type"], np.array(f["cartan"]).astype(int).tolist()] for f in gf],
            "roots": [[[fr(x) for x in (np.array(a) @ binv)] for a in f["simple"]] for f in gf],
            "kform": [[fr(x) for x in row] for row in kf.real],
            "states": [[k, j, [list(x) for x in lb], [fr(x) for x in row]]
                       for (k, j, lb), row in zip(rec, r, strict=True)]}


@cache
def data() -> dict:
    raw = json.loads(DATA.read_text())
    st = raw["states"]
    rq = [tuple(F(x) for x in s[3]) for s in st]
    den = 1
    for row in rq:
        for x in row:
            den = int(np.lcm(den, x.denominator))
    return {"sector": np.array([s[0] for s in st]), "plane": np.array([s[1] for s in st]),
            "labels": [tuple(tuple(x) for x in s[2]) for s in st],
            "Rq": rq, "R": np.array([[float(x) for x in row] for row in rq]),
            "Ri": np.array([[int(x * den) for x in row] for row in rq], dtype=np.int64),
            "den": den,
            "factors": [(t, np.array(cm)) for t, cm in raw["factors"]],
            "roots": [np.array([[float(F(x)) for x in a] for a in f]) for f in raw["roots"]],
            "K": np.array([[float(F(x)) for x in row] for row in raw["kform"]])}


def r_b(k: int, j: int = 0) -> tuple:
    """Bosonic right-moving H-momentum of a chiral multiplet: E_j -> e_j; theta^k -> {k v}
    (fractional parts; they sum to 1 for k = 1..4)."""
    if k == 0:
        return tuple(F(int(i == j - 1)) for i in range(3))
    r = tuple((k * v) % 1 for v in V)
    assert sum(r) == 1, (k, r)
    return r


def twisted_planes(k: int) -> tuple:
    return tuple(bool((k * v) % 1) for v in V)


@cache
def rb_table() -> np.ndarray:
    d = data()
    return np.array([[float(x) for x in r_b(int(k), int(j))]
                     for k, j in zip(d["sector"], d["plane"], strict=True)])


def anomalous() -> np.ndarray:
    """L = sum of all charge rows (Tr Q in every direction)."""
    return data()["R"].sum(axis=0)


# ------------------------------------------------------------------------ selection rules


def h_rule(ks: list, rbs: list, strong: bool = False) -> bool:
    """H-momentum rule for a superpotential term with sectors ks and H-momenta rbs (Fractions
    or floats). See the module docstring. SUPERSEDED (core-58, R930): "H" violates twist
    invariance and "R" omits the gamma-phase terms; see core_fiftyeight.rules_ok_lit."""
    n = len(ks)
    delta = [round(float(sum(r[i] for r in rbs)) - 1, 6) for i in range(3)]
    if any(abs(x - round(x)) > 1e-6 for x in delta):
        return False
    delta = [int(round(x)) for x in delta]
    if n == 3:
        return delta == [0, 0, 0]
    tw = [sum(twisted_planes(k)[i] for k in ks) for i in range(3)]
    if any(delta[i] and tw[i] < 3 for i in range(3)):
        return False
    if sum(abs(x) for x in delta) > n - 3:
        return False
    if strong and any(delta[i] % R_ORDER[i] for i in range(3)):
        return False
    return True


def rules_ok(idx: list, rules: str = "H") -> bool:
    """Gauge + Z6 (+ H-momentum if rules in ('H', 'R')) for the states idx (with repeats)."""
    d = data()
    if np.any(d["Ri"][idx].sum(axis=0)):
        return False
    ks = [int(d["sector"][i]) for i in idx]
    if sum(ks) % 6:
        return False
    if rules == "Z6":
        return True
    rbs = [r_b(ks[t], int(d["plane"][i])) for t, i in enumerate(idx)]
    return h_rule(ks, rbs, strong=(rules == "R"))


@cache
def _by_weight() -> dict:
    d = data()
    out = defaultdict(list)
    for i, row in enumerate(d["Ri"]):
        out[tuple(row)].append(i)
    return out


def f_sources(vevs: list, dmax: int = 8, rules: str = "H", first: bool = True) -> list:
    """Superpotential terms psi phi_1 ... phi_m (m = 2..dmax-1; psi any state, a vev state
    included) with all phi among the vev states (state indices) and passing the rules: they
    give F_psi != 0. Returns [(degree, psi, phis)] (only the first if first=True)."""
    d = data()
    bw = _by_weight()
    vr = d["Ri"][vevs]
    out = []
    for m in range(2, dmax):
        for combo in itertools.combinations_with_replacement(range(len(vevs)), m):
            tot = vr[list(combo)].sum(axis=0)
            for psi in bw.get(tuple(-tot), ()):
                idx = [psi] + [vevs[c] for c in combo]
                if rules_ok(idx, rules):
                    out.append((m + 1, psi, tuple(vevs[c] for c in combo)))
                    if first:
                        return out
    return out


# --------------------------------------------------------------- multiplets and D-flatness


def irrep_type(lab: tuple) -> tuple:
    """Irrep of each factor that contains a weight with these Dynkin labels (all irreps here
    are minuscule): su(2): 1 or 2; su(3): 1, 3 or 3b."""
    out = []
    for x in lab:
        if len(x) == 1:
            out.append("2" if x[0] else "1")
        else:
            if x == (0, 0):
                out.append("1")
            elif x in ((1, 0), (-1, 1), (0, -1)):
                out.append("3")
            else:
                assert x in ((0, 1), (1, -1), (-1, 0)), x
                out.append("3b")
    return tuple(out)


@cache
def centre_basis() -> np.ndarray:
    """Directions c orthogonal to every root of g0 (the centre u(1)^10)."""
    d = data()
    a = np.vstack(d["roots"])
    _, s, vt = np.linalg.svd(a)
    return vt[int(np.sum(s > 1e-9)):].T


@cache
def multiplets() -> dict:
    """Classes (sector, plane, centre charge, irrep type) -> {'states': [...], 'copies': n,
    'weights': {weight row: [states]}}. copies = number of states / dim(irrep)."""
    d = data()
    z = centre_basis()
    out: dict = {}
    for i, lab in enumerate(d["labels"]):
        key = (int(d["sector"][i]), int(d["plane"][i]), tuple(np.round(d["R"][i] @ z, 6)),
               irrep_type(lab))
        e = out.setdefault(key, {"states": [], "weights": defaultdict(list)})
        e["states"].append(i)
        e["weights"][tuple(d["Ri"][i])].append(i)
    for key, e in out.items():
        dim = int(np.prod([{"1": 1, "2": 2, "3": 3, "3b": 3}[t] for t in key[3]]))
        assert len(e["states"]) % dim == 0
        e["copies"] = len(e["states"]) // dim
        assert all(len(v) == e["copies"] for v in e["weights"].values()), key
        e["weights"] = dict(e["weights"])
    return out


def state_class(i: int) -> tuple:
    for key, e in multiplets().items():
        if i in e["states"]:
            return key
    raise KeyError(i)


def conflicts(vevs: list) -> list:
    """Pairs of vev states in one class with different weights beyond the number of copies
    (then two vevs share a copy and an off-diagonal D-term survives)."""
    bad = []
    by = defaultdict(set)
    for i in vevs:
        by[state_class(i)].add(tuple(data()["Ri"][i]))
    for key, ws in by.items():
        if len(ws) > multiplets()[key]["copies"]:
            bad.append((key, len(ws)))
    return bad


def candidate_slots(keep: tuple = KEEP) -> list:
    """(class key, weight row, representative state) for states that are singlets of `keep`."""
    out = []
    for key, e in multiplets().items():
        if any(key[3][f] != "1" for f in keep):
            continue
        for w, sts in e["weights"].items():
            out.append((key, w, sts[0]))
    return out


def lp_vacua(keep: tuple = KEEP, draws: int = 400, seed: int = 1, copies: bool = True) -> dict:
    """D-flat vertices: sum_s w_s R_s = -L, w_s >= 0, with per draw at most `copies` distinct
    weights per class (random subset). Returns {support (state indices): weights}."""
    from scipy.optimize import linprog

    d = data()
    slots = candidate_slots(keep)
    rows = np.array([d["R"][s[2]] for s in slots])
    L = anomalous()
    bycls = defaultdict(list)
    for t, s in enumerate(slots):
        bycls[s[0]].append(t)
    rng = np.random.default_rng(seed)
    out: dict = {}
    for _ in range(draws):
        bounds = [(0, 0)] * len(slots)
        for key, ts in bycls.items():
            n = multiplets()[key]["copies"] if copies else 1
            for t in rng.permutation(ts)[:n]:
                bounds[t] = (0, None)
        r = linprog(rng.random(len(slots)), A_eq=rows.T, b_eq=-L, bounds=bounds,
                    method="highs")
        if r.status != 0:
            continue
        sup = tuple(sorted(slots[t][2] for t in np.nonzero(r.x > 1e-9)[0]))
        out.setdefault(sup, r.x[r.x > 1e-9])
    return out


def exact_weights(vevs: list) -> list | None:
    """Exact positive solution w of sum w_s R_s = -L on the support (None if not unique or not
    positive)."""
    import sympy as sp

    d = data()
    a = sp.Matrix([[x for x in d["Rq"][i]] for i in vevs]).T
    L = [sum(d["Rq"][i][c] for i in range(len(d["Rq"]))) for c in range(len(d["Rq"][0]))]
    b = sp.Matrix([-x for x in L])
    try:
        sol, params = a.gauss_jordan_solve(b)
    except ValueError:
        return None
    if params.shape[0]:
        sol = sol.subs({p: 0 for p in params})
    w = [F(str(x)) for x in sol]
    return w if all(x > 0 for x in w) else None


# ---------------------------------------------------------------------- unbroken algebra


def _all_roots(f: int) -> list:
    """Positive roots of factor f as integer combinations of its simple roots."""
    _, cm = data()["factors"][f]
    r = cm.shape[0]
    simple = [tuple(int(i == j) for j in range(r)) for i in range(r)]
    pos = set(simple)
    layer = list(simple)
    while layer:
        new = []
        for a in layer:
            for s in simple:
                b = tuple(x + y for x, y in zip(a, s, strict=True))
                if b not in pos and np.array(b) @ cm @ np.array(b) == 2:
                    pos.add(b)
                    new.append(b)
        layer = new
    return sorted(pos)


def unbroken(vevs: list) -> dict:
    """Unbroken algebra = centraliser of the vev weights (minuscule irreps): per factor the
    positive roots alpha with <mu, alpha> = 0 for every vev weight mu; rank = 21 - rank(mu)."""
    d = data()
    out = {"factors": {}, "rank": 21 - int(np.linalg.matrix_rank(d["R"][vevs], tol=1e-8))}
    for f, (t, _cm) in enumerate(d["factors"]):
        keep = [a for a in _all_roots(f)
                if all(sum(n * x for n, x in zip(a, d["labels"][i][f], strict=True)) == 0
                       for i in vevs)]
        out["factors"][f] = (t, len(keep))
    nsimple = sum(_rank_from_pos(n) for _, n in out["factors"].values())
    out["u1"] = out["rank"] - nsimple
    return out


def _rank_from_pos(npos: int) -> int:
    """Rank of the unbroken part of an A1 or A2 factor from its number of positive roots."""
    return {0: 0, 1: 1, 3: 2}[npos]


def unbroken_name(u: dict) -> str:
    parts = Counter()
    for _t, n in u["factors"].values():
        if n == 3:
            parts["su(3)"] += 1
        elif n == 1:
            parts["su(2)"] += 1
    s = " + ".join(f"{k}^{v}" if v > 1 else k for k, v in sorted(parts.items()))
    return f"{s} + u(1)^{u['u1']}"


# ---------------------------------------------------------------- hypercharge and index


def y_space(vevs: list, commute: tuple | None = None) -> np.ndarray:
    """Orthonormal basis (in R^21) of the c with R_vev . c = 0 and alpha . c = 0 for the simple
    roots of the factors in `commute` (default: every factor with an unbroken root)."""
    d = data()
    if commute is None:
        u = unbroken(vevs)
        commute = tuple(f for f, (_, n) in u["factors"].items() if n)
    cons = [d["R"][i] for i in vevs] + [a for f in commute for a in d["roots"][f]]
    a = np.array(cons) if cons else np.zeros((0, 21))
    _, s, vt = np.linalg.svd(a) if len(a) else (None, np.array([]), np.eye(21))
    return vt[int(np.sum(s > 1e-9)):].T


SM = {"Q": ((1, 0), (1,), F(1, 6)), "u": ((0, 1), (0,), F(-2, 3)), "d": ((0, 1), (0,), F(1, 3)),
      "L": ((0, 0), (1,), F(-1, 2)), "e": ((0, 0), (0,), F(1))}


def _conj(x):
    return tuple(reversed(x))


def net_classes(vevs: list, p: np.ndarray, states: list | None = None) -> list:
    """Net classes (colour hw, su(2)_L hw, charges on p) after removing pairs with conjugate
    labels and opposite charges. States are counted by highest weights of colour x su(2)_L."""
    d = data()
    states = range(len(d["labels"])) if states is None else states
    grp = defaultdict(Counter)
    for i in states:
        q = tuple(np.round(d["R"][i] @ p, 6))
        grp[q][(d["labels"][i][COLOUR], d["labels"][i][SU2L])] += 1
    from strings4d import core_twentyone as c21

    cmc = data()["factors"][COLOUR][1]
    cml = data()["factors"][SU2L][1]
    net = Counter()
    for q, wts in grp.items():
        wts = Counter(wts)
        while wts:
            top = max(wts, key=lambda t: (sum(t[0]) + sum(t[1]), t))
            m = wts[top]
            net[(top, q)] += m
            net[((_conj(top[0]), top[1]), tuple(-x for x in q))] -= m
            for a, ma in c21._freudenthal(cmc, top[0]).items():
                for b, mb in c21._freudenthal(cml, top[1]).items():
                    wts[(a, b)] -= m * ma * mb
            wts = Counter({k: v for k, v in wts.items() if v})
            assert all(v > 0 for v in wts.values())
    return [(hw, np.array(q), v) for (hw, q), v in net.items() if v > 0]


def sm_counts(cls: list, cy: np.ndarray, flip: bool = False) -> dict:
    """True SM index: for each SM field, N(R, y) - N(Rbar, -y) with y = Y on the class."""
    out = {}
    for nm, (col, su2, y) in SM.items():
        col2 = _conj(col) if flip else col
        y2 = -float(y) if flip else float(y)
        n = 0
        for hw, q, v in cls:
            yq = q @ cy
            if hw == (col2, su2) and abs(yq - y2) < 1e-6:
                n += v
            if hw == (_conj(col2), su2) and abs(yq + y2) < 1e-6:
                n -= v
        out[nm] = n
    return out


def hypercharge_search(vevs: list, commute: tuple | None = None, extra: int = 2,
                       seed: int = 0, max_combos: int = 200000) -> dict:
    """Minimal k_Y per number of net families (min over the five SM indices). Y = p cy with p
    the y_space; for one class per SM field (and up to `extra` greedy additions) the
    min-k solution of the linear conditions is evaluated (and a random point of the solution
    space). Every candidate that would improve a record is snapped to rationals and checked
    exactly (exact_hypercharge); best[f] = (k exact, exact index, False, Y as c). Not
    exhaustive."""
    d = data()
    p = y_space(vevs, commute)
    if p.shape[1] == 0:
        return {"dim": 0, "best": {}}
    cls = net_classes(vevs, p)
    kk = p.T @ d["K"] @ p
    kinv = np.linalg.pinv(kk)
    rng = np.random.default_rng(seed)
    best: dict = {}

    def solve(a, b):
        m = a @ kinv @ a.T
        lam = np.linalg.lstsq(m, b, rcond=None)[0]
        cy = kinv @ a.T @ lam
        return cy if np.allclose(a @ cy, b, atol=1e-8) else None

    def record(cy, flip):
        n = sm_counts(cls, cy, flip)
        fam = min(n.values())
        ky = float(cy @ kk @ cy)
        if any(f not in best or ky < best[f][0] - 1e-9 for f in range(1, fam + 1)):
            # exact check: snap to rationals, Y(vev) = 0, commutation, exact index and k
            y = p @ cy
            yc = snap(-y if flip else y)
            if yc is None:
                return n
            e = exact_hypercharge(tuple(vevs), yc)
            if not (e["y_vev_zero"] and e["commutes"]):
                return n
            for f in range(1, e["families"] + 1):
                if f not in best or e["k"] < best[f][0]:
                    best[f] = (e["k"], e["index"], False, np.array([float(x) for x in yc]))
        return n

    seen = set()
    for flip in (False, True):
        cand = {}
        for nm, (col, su2, y) in SM.items():
            col2 = _conj(col) if flip else col
            sgn = -1 if flip else 1
            cand[nm] = [(q, float(y if hw[0] == col2 else -y) * sgn) for hw, q, v in cls
                        if hw[1] == su2 and hw[0] in (col2, _conj(col2))]
        sizes = [len(cand[nm]) for nm in SM]
        if 0 in sizes:
            continue
        combos = itertools.product(*[range(s) for s in sizes])
        for t, combo in enumerate(combos):
            if t >= max_combos:
                break
            rows = [(cand[nm][i][0], cand[nm][i][1]) for nm, i in zip(SM, combo, strict=True)]
            for _ in range(extra + 1):
                a = np.array([r[0] for r in rows])
                b = np.array([r[1] for r in rows])
                cy = solve(a, b)
                if cy is None:
                    break
                key = tuple(np.round(cy, 6))
                if key in seen:
                    break
                seen.add(key)
                n = record(cy, flip)
                ns = np.linalg.svd(a)[2][np.linalg.matrix_rank(a):]
                if len(ns):
                    record(cy + ns.T @ rng.normal(size=ns.shape[0]), flip)
                worst = min(n, key=n.get)
                opts = [c for c in cand[worst] if abs(c[0] @ cy - c[1]) > 1e-6]
                if not opts:
                    break
                rows.append(opts[rng.integers(len(opts))])
    return {"dim": p.shape[1], "best": best, "searched": len(seen)}


# ------------------------------------------------------------- light spectrum and Yukawas


def mass_terms(vevs: list, dmax: int = 6, rules: str = "H") -> list:
    """Allowed W terms Phi_a Phi_b phi^m (m = 1..dmax-2) among all states (a <= b, a, b not
    necessarily distinct): [(a, b, degree)] with the lowest degree."""
    d = data()
    bw = _by_weight()
    vr = d["Ri"][vevs]
    n = len(d["labels"])
    found: dict = {}
    for m in range(1, dmax - 1):
        for combo in itertools.combinations_with_replacement(range(len(vevs)), m):
            tot = vr[list(combo)].sum(axis=0)
            phis = [vevs[c] for c in combo]
            for a in range(n):
                tgt = tuple(-(tot + d["Ri"][a]))
                for b in bw.get(tgt, ()):
                    if b < a or (a, b) in found:
                        continue
                    if rules_ok([a, b] + phis, rules):
                        found[(a, b)] = m + 2
    return [(a, b, g) for (a, b), g in found.items()]


def massless(vevs: list, dmax: int = 6, rules: str = "H", seed: int = 3) -> list:
    """States in the kernel of a random complex mass matrix with the allowed entries (weight
    level). Returns the list of light states (an orthonormal-basis count per state is
    approximated by the states with no surviving mass partner: kernel support)."""
    n = len(data()["labels"])
    rng = np.random.default_rng(seed)
    m = np.zeros((n, n), dtype=complex)
    for a, b, _ in mass_terms(vevs, dmax, rules):
        z = rng.normal() + 1j * rng.normal()
        m[a, b] += z
        m[b, a] += z
    _, s, vh = np.linalg.svd(m)
    ker = vh[int(np.sum(s > 1e-8)):].conj().T
    return ker


def light_counts(vevs: list, cy: np.ndarray, dmax: int = 6, rules: str = "H") -> dict:
    """SM-charged light states after the mass terms: for each (colour hw, su2 hw, Y) the number
    of massless states (weight level, highest weights), and their net index."""
    d = data()
    ker = massless(vevs, dmax, rules)
    proj = np.real(np.einsum("ik,ik->i", ker, ker.conj()))
    cnt = Counter()
    for i in range(len(d["labels"])):
        lab = (d["labels"][i][COLOUR], d["labels"][i][SU2L])
        if lab[0] in ((1, 0), (0, 1), (0, 0)) and lab[1] in ((1,), (0,)):
            y = round(float(d["R"][i] @ cy), 4)
            cnt[(lab, y)] += proj[i]
    return {k: round(v, 3) for k, v in cnt.items() if v > 1e-6}


def yukawas(vevs: list, cy: np.ndarray, dmax: int = 6, rules: str = "H") -> dict:
    """Lowest degree of an allowed coupling (weight components chosen so that colour and su(2)
    labels sum to zero) for Q u^c H_u, Q d^c H_d and L e^c H_d (+ vevs), and the number of
    distinct (Q, u^c) state pairs that couple at that degree."""
    d = data()
    lab = d["labels"]
    y = d["R"] @ cy

    def pick(col, su2, yy):
        return [i for i in range(len(lab)) if lab[i][COLOUR] == col and lab[i][SU2L] == su2
                and abs(y[i] - yy) < 1e-6]

    qs = pick((1, 0), (1,), 1 / 6)
    lls = pick((0, 0), (1,), -1 / 2)
    terms = {"up": (qs, pick((-1, 0), (0,), -2 / 3), pick((0, 0), (-1,), 1 / 2)),
             "down": (qs, pick((-1, 0), (0,), 1 / 3), pick((0, 0), (-1,), -1 / 2)),
             "lepton": (lls, pick((0, 0), (0,), 1.0), pick((0, 0), (-1,), -1 / 2))}
    bw = _by_weight()
    vr = d["Ri"][vevs]
    out = {}
    for nm, (a1, a2, a3) in terms.items():
        res = None
        for m in range(0, dmax - 2):
            hits = set()
            for combo in itertools.combinations_with_replacement(range(len(vevs)), m):
                tot = vr[list(combo)].sum(axis=0) if m else np.zeros(vr.shape[1], dtype=np.int64)
                phis = [vevs[c] for c in combo]
                s3 = set(a3)
                for i in a1:
                    for j in a2:
                        tgt = tuple(-(tot + d["Ri"][i] + d["Ri"][j]))
                        for h in bw.get(tgt, ()):
                            if h in s3 and rules_ok([i, j, h] + phis, rules):
                                hits.add((i, j))
            if hits:
                res = {"degree": m + 3, "pairs": len(hits), "a": len(a1), "b": len(a2),
                       "h": len(a3)}
                break
        out[nm] = res or {"degree": None, "a": len(a1), "b": len(a2), "h": len(a3)}
    return out


# ------------------------------------------------------------------------- the pipeline


def assess(vevs: list, dmax: int = 8, rules: str = "H") -> dict:
    """D-term check (conflicts, exact weights), F-flatness to degree dmax, unbroken algebra."""
    return {"vevs": list(vevs), "conflicts": conflicts(vevs), "w": exact_weights(vevs),
            "f": f_sources(vevs, dmax, rules), "unbroken": unbroken(vevs)}


def running(ky: float, susy: bool) -> dict:
    """k_3 = k_2 = 1 with three SM (MSSM) families and one Higgs (pair), two loops, no
    thresholds (core_twentysix.predict_thr)."""
    from strings4d import core_twentyfour as c24
    from strings4d import core_twentysix as c26

    return c26.predict_thr((1, 1, ky), c24.sm_content(), susy)


def farkas_certificate(keep: tuple = tuple(range(9))) -> dict | None:
    """Exact proof that sum_s w_s R_s = -L has no solution w >= 0 with vevs only in states that
    are singlets of the factors `keep`: a vector y with y . R_s >= 0 for every candidate and
    y . L > 0 (then y . (sum w R) >= 0 > -y . L). Found by an LP and checked in rationals."""
    from scipy.optimize import linprog

    d = data()
    sl = candidate_slots(keep)
    rows = np.array([d["R"][s[2]] for s in sl])
    L = anomalous()
    r = linprog(np.zeros(21), A_ub=np.vstack([-rows, -L[None, :]]),
                b_ub=np.concatenate([np.zeros(len(sl)), [-1.0]]),
                bounds=[(-50, 50)] * 21, method="highs")
    if r.status != 0:
        return None
    y = [F(float(x)).limit_denominator(1000) for x in r.x]
    rq = [d["Rq"][s[2]] for s in sl]
    lq = [sum(row[c] for row in d["Rq"]) for c in range(21)]
    ok = all(sum(a * b for a, b in zip(y, row, strict=True)) >= 0 for row in rq) and \
        sum(a * b for a, b in zip(y, lq, strict=True)) > 0
    return {"y": y, "ok": ok, "n_candidates": len(sl)}


def exact_check(vevs: list, w: np.ndarray) -> dict:
    """Rationalise LP weights on the support and check sum w R + L = 0 exactly."""
    d = data()
    wq = [F(float(x)).limit_denominator(10000) for x in w]
    lq = [sum(row[c] for row in d["Rq"]) for c in range(21)]
    res = [sum(wq[t] * d["Rq"][i][c] for t, i in enumerate(vevs)) + lq[c] for c in range(21)]
    return {"w": wq, "exact": all(x == 0 for x in res) and all(x > 0 for x in wq)}


def snap(cf, maxden: int = 1152, tol: float = 1e-4) -> tuple | None:
    """Rational c (Fractions) from a float hypercharge (c_i = Y of basis state i, since the
    basis states have unit charge rows), or None if some entry is not close to a small fraction."""
    out = []
    for x in cf:
        f = F(float(x)).limit_denominator(maxden)
        if abs(float(f) - x) > tol:
            return None
        out.append(f)
    return tuple(out)


def sm_index_exact(yc: tuple) -> dict:
    """True SM index with exact charges: N(R, y) - N(Rbar, -y) for Q, u^c, d^c, L, e^c, counting
    multiplets by their colour x su(2)_L highest-weight states (all irreps are minuscule)."""
    d = data()
    c = [F(x) for x in yc]
    y = [sum(a * b for a, b in zip(row, c, strict=True)) for row in d["Rq"]]
    lab = [(lb[COLOUR], lb[SU2L]) for lb in d["labels"]]
    cnt = Counter(zip(lab, y, strict=True))
    out = {}
    for nm, (col, su2, yy) in SM.items():
        out[nm] = cnt[((col, su2), yy)] - cnt[((_conj(col), su2), -yy)]
    return out


def exact_hypercharge(vevs: tuple, yc: tuple) -> dict:
    """Exact checks of a hypercharge c (Fractions): Y(vev) = 0, Y commutes with every unbroken
    root of g0, k_Y = c^T K c, and the true SM index."""
    d = data()
    c = [F(x) for x in yc]
    yv = [sum(a * b for a, b in zip(d["Rq"][i], c, strict=True)) for i in vevs]
    u = unbroken(list(vevs))
    raw = json.loads(DATA.read_text())["roots"]
    comm = all(sum(F(x) * b for x, b in zip(a, c, strict=True)) == 0
               for f, (_, n) in u["factors"].items() if n for a in raw[f])
    kq = _kform_q()
    k = sum(c[i] * kq[i][j] * c[j] for i in range(21) for j in range(21))
    idx = sm_index_exact(c)
    return {"y_vev_zero": all(x == 0 for x in yv), "commutes": comm, "k": k, "index": idx,
            "families": min(idx.values())}


@cache
def _kform_q() -> list:
    raw = json.loads(DATA.read_text())
    return [[F(x) for x in row] for row in raw["kform"]]


def verify_best(vevs: tuple, best: dict) -> dict:
    """Snap every stored best hypercharge to rationals and keep the exactly valid ones:
    {families: (k exact, index)} (the minimal exact k reaching each family number)."""
    out: dict = {}
    for _, (_, _, flip, y) in best.items():
        yc = snap(-y if flip else y)
        if yc is None:
            continue
        e = exact_hypercharge(tuple(vevs), yc)
        if not (e["y_vev_zero"] and e["commutes"]):
            continue
        for f in range(1, e["families"] + 1):
            if f not in out or e["k"] < out[f][0]:
                out[f] = (e["k"], e["index"], yc)
    return out


# best 3-family vacuum of the su(3)_F-keeping search (R552) and its hypercharge (c_i = Y of
# basis state i, exact)
VAC3 = (5, 38, 40, 306, 310, 338)
Y3 = ("-5/8", "-5/8", "0", "1/2", "1/6", "0", "1/2", "1/6", "1/2", "1/2", "1/6", "1/6", "1/8",
      "1/2", "1/6", "-1/4", "0", "0", "-3/8", "-1/4", "1/8")
