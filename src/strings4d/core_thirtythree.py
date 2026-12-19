"""R650-: can thresholds, exotic masses or the SUSY scale escape the k_Y >= 2 wall? (core-33).

Author: opus-5.5-high (2026-12-17). Note: notes/core-33.md. Debate #529, tasks 4-5, with the
priority set by Astra (thread message of 2026-12-17): the R474 vacuum first, the E7 point second.
Only the primes 2 and 3.

Part A, the R474 vacuum (k_Y = 2; copy 1 000100, copies 0120/020000/000000, pair (4, 2)).
The frozen data tests/data/core33_r474.json (scripts/core33_r474.py) hold dot's objects: the
41 + 41 colour/weak singlets with Y = +-1/2 ("half-charge pairs"), the 28-vev canonical D-flat
support of agents/dot/ASTRA-R474-SOPORTE-F5.md and, for every pair (i, j), the smallest number n
of vev insertions of a mass operator allowed by charges + Z6 twist ("raw") and also by the
implemented R rules ("r"), n <= 6 (operator degree d = n + 2 <= 8).

* With a common vev ratio eps = <phi>/M, entry (i, j) is ~ M eps^{C_ij}, C_ij = d - 2 = n.
  A minimum-cost perfect matching of cost p means det(M_frac / M) = O(eps^p): no term of the
  Leibniz expansion has a lower power (exact statement about the support), and the eps^p
  coefficient is the signed sum of the products of couplings over the minimum-cost matchings.
* The generic singular values follow tropical algebra (strings4d.gauge_running uses the same
  rule): sigma_k ~ M eps^{D_k - D_{k-1}}, D_k the minimum cost of a k-edge matching (D_0 = 0).
  This is a heuristic for O(1) couplings, not a bound.
* At one loop, if all 41 masses m_k lie between M_Z and M, their total effect on the hypercharge
  is fixed by the determinant alone:
      sum_k log(M / m_k) = -log |det(M_frac / M)| =: X,
  and each pair (a chiral superfield pair with Y = +-1/2) adds b_Y = 2 (1/2)^2 = 1/2 (Y
  normalisation, SUSY) above its mass, so alpha_Y^-1(M_Z) gains X / (4 pi). Lower bound on X
  (for |coefficient of eps^p| <= c): X >= p log(1/eps) - log c. Estimate: X ~ p log(1/eps).
* The split-MSSM fit of dot (agents/dot/ASTRA-R474-AJUSTE-ESCINDIDO.md, -JERARQUIA-MINIMA.md):
      sum_i v_i x_i + v_ex X = R(u) = 2 pi [A - c - k (u + delta)] - b_SM T,
  x_i = log(M_string / M_i) in [0, log(M_string / floor)] for the 9 MSSM mass groups, with
  the rigid R474 thresholds delta. We re-optimise the minimal log-width max x - min x with the
  exotic column v_ex = (1/2, 0, 0) at fixed X, and the largest X compatible with the data.

Part B, the E7 point (97/48). b^{N=2} of the 97/48 hypercharge, colour su(3)_1 and su(2)_L in the
two N = 2 sectors, computed from the E7 twisted ground states (core_twentysix machinery, core-26
R522 formulas; slow builder `build_e7_betas`, ~6 min) and frozen in E7_BETAS.

Conventions: one loop as in dot's fit and R402 (strings4d.ky_running for checks), Y normalisation
(b_Y^SM = 41/6), alpha_Y^-1 = k_Y (alpha_string^-1 + Delta_Y / 4 pi) at the Kaplunovsky scale
M_string = 5.27e17 GeV sqrt(4 pi / u).
"""

from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment, linprog

F = Fraction
DATA = Path(__file__).resolve().parents[2] / "tests" / "data" / "core33_r474.json"
BIG = 10 ** 6

# ------------------------------------------------------------------- Part A: the 41 x 41 costs


def load(path: Path = DATA) -> dict:
    return json.loads(path.read_text())


def cost_matrix(data: dict, rules: str = "r", nmax: int | None = None) -> np.ndarray:
    """C_ij = minimal insertions (operator degree - 2); BIG if none up to nmax."""
    nmax = data["nmax"] if nmax is None else nmax
    c = np.full((len(data["pos"]), len(data["neg"])), BIG, dtype=np.int64)
    for i, j, n, _ in data[rules]:
        if n <= nmax:
            c[i, j] = n
    return c


def structural_rank(c: np.ndarray, nmax: int) -> int:
    """Size of a maximum matching using entries with cost <= nmax."""
    w = np.where(c <= nmax, 0, 1)
    r, s = linear_sum_assignment(w)
    return int(np.sum(w[r, s] == 0))


def min_matching(c: np.ndarray) -> tuple[int, list]:
    """Minimum-cost perfect matching: (cost p, [(i, j)]); p >= BIG if none exists."""
    r, s = linear_sum_assignment(c)
    return int(c[r, s].sum()), list(zip(r.tolist(), s.tolist(), strict=True))


def k_matching_costs(c: np.ndarray) -> list[int]:
    """D_k, k = 0..n: minimum cost of a matching with exactly k edges (bipartite LP, integral)."""
    n, m = c.shape
    ok = c < BIG
    idx = np.argwhere(ok)
    cost = c[ok].astype(float)
    a_ub = np.zeros((n + m, len(idx)))
    for e, (i, j) in enumerate(idx):
        a_ub[i, e] = 1
        a_ub[n + j, e] = 1
    out = [0]
    for k in range(1, min(n, m) + 1):
        res = linprog(cost, A_ub=a_ub, b_ub=np.ones(n + m), A_eq=np.ones((1, len(idx))),
                      b_eq=[k], bounds=(0, 1), method="highs")
        if not res.success:
            break
        out.append(int(round(res.fun)))
    return out


def tropical_exponents(c: np.ndarray) -> list[int]:
    """e_k = D_k - D_{k-1} (sorted from heaviest, e = 0 ~ mass M, to lightest)."""
    d = k_matching_costs(c)
    return [d[k] - d[k - 1] for k in range(1, len(d))]


def forced_edges(c: np.ndarray) -> dict:
    """Edges of one minimum-cost matching that lie in every minimum-cost matching (removing
    the edge raises the cost). If all are forced, the minimum-cost matching is unique and the
    eps^p coefficient of the determinant is a single product of couplings (no cancellation
    between matchings)."""
    p, mt = min_matching(c)
    forced = []
    for i, j in mt:
        c2 = c.copy()
        c2[i, j] = BIG
        if min_matching(c2)[0] > p:
            forced.append((i, j))
    return {"p": p, "edges": mt, "forced": forced, "unique": len(forced) == len(mt)}


def duplicate_labels(data: dict) -> dict:
    """Groups of identical (weight, twist, r) labels among the 41 + 41: identical rows
    (columns) of every coupling pattern; if their couplings were proportional the rank
    would drop to the number of distinct labels."""
    out = {}
    for side in ("pos", "neg"):
        keys = [json.dumps(r[:3]) for r in data[side]]
        out[side] = {"distinct": len(set(keys)),
                     "groups": sorted(keys.count(k) for k in set(keys) if keys.count(k) > 1)}
    return out


def hidden_charged(data: dict, edges: list, rules: str = "r") -> dict:
    """How many matched operators involve a field that is not a singlet of the hidden
    non-abelian factors (its invariant contraction is not checked by the charge rules)."""
    ops = {(i, j): b for i, j, _, b in data[rules]}

    def charged(r):
        return any(any(x) for x in r[3])
    n_ch, ex = 0, []
    for i, j in edges:
        fields = [data["pos"][i], data["neg"][j]] + [data["vevs"][k] for k in ops[i, j]]
        if any(charged(f) for f in fields):
            n_ch += 1
            ex.append((i, j))
    return {"charged_ops": n_ch, "examples": ex[:5],
            "charged_exotics": (sum(charged(r) for r in data["pos"]),
                                sum(charged(r) for r in data["neg"])),
            "charged_vevs": sum(charged(r) for r in data["vevs"])}


# ------------------------------------------------- Part A: one-loop running with the exotics

MZ = 91.1876
KAP = 5.27e17
A2 = 127.951 * 0.23121
AY = 127.951 - A2
A3 = 1 / 0.1180
MEAS = np.array([AY, A2, A3])
SCHEME = np.array([0.0, 2 / (12 * math.pi), 3 / (12 * math.pi)])
SM_B = np.array([41 / 6, -19 / 6, -7.0])
LEVELS = np.array([2.0, 1.0, 1.0])
# dot's MSSM mass groups (3 generations together), Y normalisation: Q, U, D, L, E scalars,
# extra Higgs doublet, higgsinos, wino, gluino (bino: no one-loop effect)
MSSM_NAMES = ("Q", "U", "D", "L", "E", "H2", "higgsinos", "wino", "gluino")
V = np.array([[1 / 6, 4 / 3, 1 / 3, 1 / 2, 1.0, 1 / 6, 2 / 3, 0.0, 0.0],
              [1.5, 0.0, 0.0, 1 / 2, 0.0, 1 / 6, 2 / 3, 4 / 3, 0.0],
              [1.0, 1 / 2, 1 / 2, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0]])
V_EX = np.array([0.5, 0.0, 0.0])           # one Y = +-1/2 chiral superfield pair
R474_DELTA = np.array([-2.14383, 43.6055, 48.42922])   # R474 rigid thresholds (astra-line18)


def target(u: float, delta: np.ndarray = R474_DELTA) -> tuple:
    ms = KAP * math.sqrt(4 * math.pi / u)
    t = math.log(ms / MZ)
    return ms, t, 2 * math.pi * (MEAS - SCHEME - LEVELS * (u + delta / (4 * math.pi))) - SM_B * t


def width_at(u: float, x_ex: float, floor: float = 1e3, delta=R474_DELTA) -> tuple:
    """Minimal log-width max x - min x of the 9 MSSM groups at fixed u and exotic X (LP);
    (inf, None) if infeasible."""
    ms, t, rr = target(u, delta)
    span = t - math.log(floor / MZ)
    if span <= 0:
        return math.inf, None
    ident, ones, zeros = np.eye(9), np.ones((9, 1)), np.zeros((9, 1))
    a_ub = np.block([[ident, -ones, zeros], [-ident, zeros, ones]])
    res = linprog([0] * 9 + [1, -1], A_ub=a_ub, b_ub=np.zeros(18),
                  A_eq=np.hstack([V, np.zeros((3, 2))]), b_eq=rr - V_EX * x_ex,
                  bounds=[(0, span)] * 11, method="highs")
    if not res.success:
        return math.inf, None
    return float(res.fun), ms * np.exp(-res.x[:9])


def best_width(x_ex: float, floor: float = 1e3, delta=R474_DELTA,
               u_grid=None) -> dict:
    """Minimise the log-width over u (grid, then golden refinement)."""
    u_grid = np.linspace(5.0, 60.0, 221) if u_grid is None else u_grid
    vals = [width_at(u, x_ex, floor, delta)[0] for u in u_grid]
    k = int(np.argmin(vals))
    if not math.isfinite(vals[k]):
        return {"width": math.inf}
    lo, hi = u_grid[max(k - 1, 0)], u_grid[min(k + 1, len(u_grid) - 1)]
    g = (math.sqrt(5) - 1) / 2
    for _ in range(60):
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        if width_at(a, x_ex, floor, delta)[0] < width_at(b, x_ex, floor, delta)[0]:
            hi = b
        else:
            lo = a
    u = (lo + hi) / 2
    w, masses = width_at(u, x_ex, floor, delta)
    return {"width": w, "ratio": math.exp(w), "u": u, "masses": masses,
            "m_string": KAP * math.sqrt(4 * math.pi / u)}


def max_exotic_x(floor: float = 1e3, delta=R474_DELTA,
                 u_grid=None) -> dict:
    """Largest X compatible with the data for MSSM masses in [floor, M_string] (any width):
    LP maximising X at each u."""
    u_grid = np.linspace(2.0, 80.0, 313) if u_grid is None else u_grid
    best = {"x": -math.inf}
    for u in u_grid:
        ms, t, rr = target(u, delta)
        span = t - math.log(floor / MZ)
        if span <= 0:
            continue
        res = linprog([0] * 9 + [-1], A_eq=np.hstack([V, V_EX[:, None]]), b_eq=rr,
                      bounds=[(0, span)] * 9 + [(0, None)], method="highs")
        if res.success and -res.fun > best["x"]:
            best = {"x": float(-res.fun), "u": float(u), "m_string": ms}
    return best


def exotic_x(p: int, eps: float, log_c: float = 0.0) -> float:
    """X = -log|det(M_frac/M)| ~ p log(1/eps) - log|c| (the estimate with |c| = 1)."""
    return p * math.log(1 / eps) - log_c


def eps_window(p: int, e_max: int, floor: float, m_string: float, x_max: float) -> tuple:
    """(eps_lo, eps_hi): eps >= eps_lo keeps X <= x_max (estimate X = p log 1/eps);
    eps >= (floor / M)^(1/e_max) keeps the lightest tropical mass above the floor."""
    eps_x = math.exp(-x_max / p) if p > 0 else 0.0
    eps_m = (floor / m_string) ** (1 / e_max) if e_max > 0 else 0.0
    return max(eps_x, eps_m), eps_x, eps_m


# ---------------------------------------------------------------- Part B: the E7 point

KY_E7 = F(97, 48)
# b^{N=2} of the E7 point, (untwisted, twisted, total); G3 = <g^2> fixes the B2 plane (weight
# 1/2), G2 = <g^3> fixes the B3 plane (weight 1/3). Y: the 97/48 optimum of core-30 (minimiser of
# the optimal flat of tests/data/core30_floors.json), physical normalisation (Tr Y^2).
E7_BETAS = {
    "Y": {"G3": (F(113, 16), F(339, 16), F(113, 4)), "G2": (F(98, 9), F(196, 9), F(98, 3))},
    "su3_c": {"G3": (F(0), F(0), F(0)), "G2": (F(4), F(8), F(12))},
    "su3_F": {"G3": (F(0), F(0), F(0)), "G2": (F(4), F(8), F(12))},
    "su2_L": {"G3": (F(9), F(27), F(36)), "G2": (F(4), F(8), F(12))},
}
E7_WEIGHT = {"G3": F(1, 2), "G2": F(1, 3)}


def e7_bprime() -> dict:
    """Weighted b' = (|G_i|/|G|) b^{N=2} of (Y / sqrt(k_Y), su(2)_L, su(3)_c) per sector and the
    induced (x, y) slopes per unit of X_i = -log(|eta(T)|^4 Im T ...) (R402 conventions:
    x = (Delta_2 - Delta_Y)/4 pi, y = (Delta_3 - Delta_2)/4 pi)."""
    out = {}
    for s, w in E7_WEIGHT.items():
        by = w * E7_BETAS["Y"][s][2] / KY_E7
        b2 = w * E7_BETAS["su2_L"][s][2]
        b3 = w * E7_BETAS["su3_c"][s][2]
        out[s] = {"bprime": (by, b2, b3), "dx": (b2 - by), "dy": (b3 - b2)}
    return out


def build_e7_betas(key: tuple = (7, -5, -5, 7)) -> dict:  # pragma: no cover - slow (~6 min)
    """Recompute E7_BETAS from the E7 twisted ground states (core_twentysix, core-26 R522)."""
    from strings4d import core_thirty as c30
    from strings4d import core_twentyeight as c28
    from strings4d import core_twentysix as c26

    c26.POINTS["E7"] = c28.E7_PLANES
    m = c26.point_c21("E7", key)
    cw = c26.chiral_weights("E7", key)
    order = ("untwisted", "theta", "theta2", "theta3", "theta4")
    mus = np.array([mu for s in order for mu in cw[s]])
    raw = json.loads(c28.DATA.read_text())
    binv = np.linalg.inv(mus[raw["basis_rows"]])
    rec = next(r for r in json.loads((DATA.parent / "core30_floors.json").read_text())
               if r["point"] == "E7" and r["families"] == 3 and r["quant"] is None)
    pt = c30.e7_point()
    x = c30.verify(pt, tuple((i, F(y)) for i, y in rec["S"]))["x"]
    roots = [[F(a) for a in r] for f in (c28.COLOUR, c28.SU2L) for r in raw["roots"][f]]
    basis = c30.nullspace(roots, 21)
    c = np.array([float(sum((x[j] * basis[j][a] for j in range(len(basis))), F(0)))
                  for a in range(21)])
    kf = np.array([[float(F(z)) for z in row] for row in raw["kform"]])
    kinv = np.linalg.inv(kf)

    def coroot(f):
        a = np.array([float(F(z)) for z in raw["roots"][f][0]])
        return binv @ (2 * kinv @ a / (a @ kinv @ a))
    hs = {"Y": (binv @ c, 1.0), "su3_c": (coroot(c28.COLOUR), 0.25),
          "su3_F": (coroot(c28.FAMILY), 0.25), "su2_L": (coroot(c28.SU2L), 0.25)}
    ca = m.ct.current_algebra(key)
    cart = m.ct.gauge_algebra(key)["cartan"]
    ads = np.array(m.ct.fixed_subalgebra(key)["ads"])
    w, v = np.linalg.eig(ca["sigma"])
    vi = np.linalg.inv(v)
    g2 = c26._ground_weights(m, 2, key)
    g3 = c26._ground_weights(m, 3, key)
    out = {}
    for name, (yh, nrm) in hs.items():
        adh = np.tensordot(cart @ yh, ads, axes=(0, 0))
        diag = np.einsum("ij,jk,ki->i", vi, adh @ adh, v).real

        def tr(pred, diag=diag, nrm=nrm):
            return nrm * float(np.sum(diag[[pred(z) for z in w]]))
        t1 = tr(lambda z: abs(z ** 2 - 1) < 1e-6)
        tw = tr(lambda z: abs(z ** 2 - np.exp(2j * np.pi / 3)) < 1e-6)
        tw2 = tr(lambda z: abs(z ** 2 - np.exp(-2j * np.pi / 3)) < 1e-6)
        tp = tr(lambda z: abs(z ** 3 - 1) < 1e-6)
        tm = tr(lambda z: abs(z ** 3 + 1) < 1e-6)
        t2 = nrm * sum(float(np.real(mu @ yh)) ** 2 for q in g2.values() for mu in q)
        t3 = nrm * sum(float(np.real(mu @ yh)) ** 2 for q in g3.values() for mu in q)
        u3, u2 = -2 * t1 + tw + tw2, -2 * tp + 2 * tm

        def fr(z):
            return F(z).limit_denominator(144)
        out[name] = {"G3": (fr(u3), fr(2 * t2), fr(u3 + 2 * t2)),
                     "G2": (fr(u2), fr(t3), fr(u2 + t3))}
    return out
