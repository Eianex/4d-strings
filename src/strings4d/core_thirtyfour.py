"""R660-: the vev scale of R474, and one common test for Z6-I against Z6-II (core-34).

Author: opus-5.5-high (2026-12-17). Note: notes/core-34.md. Only the primes 2 and 3.

Part A, the vev scale of the R474 vacuum (k_Y = 2; copy 1 000100, copies 0120/020000/000000,
pair (4, 2)), continuing core-33 (R650-R654). Frozen data: tests/data/core33_r474.json (dot's
41 + 41 half-charge pairs and 28-vev support) and tests/data/core34_r474.json
(scripts/core34_r474.py: the anomalous vector and every allowed vev batch of every mass entry,
n <= 8 insertions).

* FI term. xi = g^2 Tr Q_A M^2 / (192 pi^2) with Tr Q_A = t_A . t_A; at R474 t_A = 0 exactly,
  so xi = 0: the D-terms do not fix any vev scale (they are homogeneous in |phi|^2).
* D-flat directions of the support: the Cartan D-terms are sum_k |phi_k|^2 w_k = 0 (24
  equations, w_k the weights of the 28 support fields); the root D-terms vanish identically on
  this support (dot's certificate). The solution set is the cone {n > 0, W n = 0}; its
  dimension is 28 - rank W. Every point of it, at every overall scale, is D-flat.
* Individual vevs. v_k = |phi_k| / M = exp(-a_k). A mass entry (i, j) is a sum over the allowed
  batches b of couplings times prod_k v_k^{b_k}; its tropical size is exp(-min_b b . a). The
  determinant is then exp(-X) with X the minimum over perfect matchings of the summed entry
  costs (tropical determinant). Batches with more than NMAX insertions cost at least
  (NMAX + 1) min_k a_k; taking that as the cost of every entry (capped) gives a LOWER bound on X.
* General bound (any vev distribution): every insertion costs at least log(1 / v_max), so
  X >= p log(1 / v_max) with p = 154 the common-epsilon matching cost of R650.

Part B, Astra's common criterion for Z6-I against Z6-II (owner-approved): at fixed levels
(colour su(3) and su(2)_L of level 1),
  (a) a signed index n_Q >= 3 and n_u >= 3 for one hypercharge;
  (b) the exact floor of k_Y over hypercharges with n_Q >= 3 and n_u >= 3 together
      (core_thirty.floor with need = ("Q", "u")), in the direct and CP-conjugate readings;
  (c) a cubic Q u^c H_u among the states of that flat: full weights summing to zero (every
      Cartan charge, colour and T3 included), Z6 twist sum 0 mod 6 and H-momentum (1, 1, 1)
      (core_twenty.rules_ok). Selection rules only: the correlator coefficient is not computed.
The sweep is scripts/core34_criterion.py -> tests/data/core34_criterion.json.
"""

from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, linear_sum_assignment, linprog

F = Fraction
ROOT = Path(__file__).resolve().parents[2]
DATA33 = ROOT / "tests" / "data" / "core33_r474.json"
DATA34 = ROOT / "tests" / "data" / "core34_r474.json"
CRIT = ROOT / "tests" / "data" / "core34_criterion.json"
P_COMMON = 154           # R650
X_MAX_1TEV = 25.0        # R652: largest exotic X with the split-MSSM fit, floor 1 TeV
X_MAX_MZ = 52.1          # R652: floor M_Z
RULE_B_SECTORS = (0, 3)   # strings4d.z6ii_flat.RULE_B_SECTORS

# ------------------------------------------------------------------------ Part A: data


def load33(path: Path = DATA33) -> dict:
    return json.loads(path.read_text())


def load34(path: Path = DATA34) -> dict:
    return json.loads(path.read_text())


def fields(d33: dict, key: str) -> list:
    """[(weight tuple, twist t, r_B tuple of Fractions)] of 'pos', 'neg' or 'vevs'."""
    return [(tuple(r[0]), r[1], tuple(F(x) for x in r[2])) for r in d33[key]]


def r_rule(parts: list) -> bool:
    """strings4d.z6ii_flat.r_rule_allows in Fractions: parts [(power, t, r_B)]."""
    ts = [t for n, t, _ in parts if n]
    if all(t in RULE_B_SECTORS for t in ts):
        if (sum(n * r[1] for n, _, r in parts) - 1) % 3 != 0:
            return False
    if 3 not in ts:
        tot = sum(n * (r[0] / 3 - r[2]) for n, _, r in parts)
        if (tot - F(1, 3)) % 1 != 0:
            return False
    return True


# ----------------------------------------------------------------- Part A: FI and D-flatness


def fi_xi(trace_qa, g2: float = 0.5, m2: float = 1.0) -> float:
    """xi = g^2 Tr Q_A M^2 / (192 pi^2) (heterotic one-loop FI term, M the string scale)."""
    return g2 * float(trace_qa) * m2 / (192 * math.pi ** 2)


def trace_qa(d34: dict) -> Fraction:
    """Tr Q_A up to the positive LEFT_FORM norm: zero iff the anomalous vector is zero (we only
    need its vanishing; the frozen vector is in Cartan coordinates)."""
    return sum((F(x) ** 2 for x in d34["anomalous_vector"]), F(0))


def support_rank(d33: dict) -> tuple[int, int]:
    """(rank of the 24 x 28 weight matrix of the support, dimension of the D-flat cone)."""
    import sympy as sp

    w = sp.Matrix([v[0] for v in d33["vevs"]]).T
    r = w.rank()
    return int(r), w.cols - int(r)


def norms_flat(d33: dict, norms) -> bool:
    w = np.array([v[0] for v in d33["vevs"]], dtype=float).T
    return bool(np.allclose(w @ np.asarray(norms, dtype=float), 0))


def sample_cone(d33: dict, count: int, seed: int = 0, total: float = 200.0) -> list:
    """Vertices of {W n = 0, n_k >= 1, sum n <= total} for random objectives: D-flat |phi|^2
    distributions spread over the cone (each is exactly D-flat up to LP tolerance)."""
    w = np.array([v[0] for v in d33["vevs"]], dtype=float).T
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(count):
        r = linprog(rng.normal(size=w.shape[1]), A_eq=w, b_eq=np.zeros(w.shape[0]),
                    bounds=[(1, None)] * w.shape[1], A_ub=np.ones((1, w.shape[1])),
                    b_ub=[total], method="highs")
        if r.status == 0:
            out.append(r.x)
    return out


# ------------------------------------------------------- Part A: tropical determinant, X


def batch_matrices(d34: dict, n_vev: int = 28) -> dict:
    """(i, j) -> integer matrix whose rows are the insertion-count vectors of allowed batches."""
    return {(i, j): np.array([np.bincount(b, minlength=n_vev) for b in bs], dtype=float)
            for i, j, bs in d34["batches"]}


def tropical_x(bm: dict, a: np.ndarray, nmax: int = 8, size: int = 41) -> float:
    """Lower bound on X = -log|det(M_frac / M)| for vev logs a_k = log(M / |phi_k|) >= 0:
    entry cost = min(min_b b . a over allowed batches with <= nmax insertions,
    (nmax + 1) min a), minimum-cost perfect matching."""
    cap = (nmax + 1) * float(np.min(a))
    c = np.full((size, size), cap)
    for (i, j), m in bm.items():
        c[i, j] = min(float(np.min(m @ a)), cap)
    r, s = linear_sum_assignment(c)
    return float(c[r, s].sum())


def vev_logs(norms, vmax: float) -> np.ndarray:
    """a_k = log(1 / v_k), v_k = vmax sqrt(n_k / max n): |phi_k|^2 proportional to n_k."""
    n = np.asarray(norms, dtype=float)
    return np.log(1.0 / (vmax * np.sqrt(n / n.max())))


def x_common(vmax: float, p: int = P_COMMON) -> float:
    """General lower bound X >= p log(1 / vmax) (any distribution with all v_k <= vmax)."""
    return p * math.log(1.0 / vmax)


def vmax_needed(bm: dict, norms, xmax: float = X_MAX_1TEV) -> float | None:
    """Smallest largest-vev ratio v_max with X(v_max) <= xmax for the D-flat shape `norms`
    (X decreases with v_max), or None if even v_max = 1 is not enough."""
    def f(v):
        return tropical_x(bm, vev_logs(norms, v)) - xmax
    if f(1.0) > 0:
        return None
    return brentq(f, 1e-3, 1.0, xtol=1e-6)


def vmax_common_bound(xmax: float = X_MAX_1TEV, p: int = P_COMMON) -> float:
    """v_max >= exp(-xmax / p): necessary for any vev distribution (core-33 epsilon bound)."""
    return math.exp(-xmax / p)


def lift_scale(degree: int, m_over_m: float) -> float:
    """Heuristic vev of a direction lifted by an F-term source of superpotential degree d
    (V ~ |phi|^{2(d-1)} / M^{2(d-3)}) against a soft mass -m^2 |phi|^2:
    epsilon ~ (m / M)^{1 / (d - 2)}."""
    return m_over_m ** (1.0 / (degree - 2))


# ------------------------------------------------- Part B: the cubic Q u^c H_u (criterion c)

_W3 = {(1, 0), (-1, 1), (0, -1)}
_W3B = {(0, 1), (1, -1), (-1, 0)}
SM = {"Q": ("3", 2, F(1, 6)), "u": ("3b", 1, F(-2, 3)), "Hu": ("1", 2, F(1, 2))}


def sm_kind(p: int, q: int, t2: int, y: Fraction, conj: bool) -> list:
    """SM types (Q, u, Hu) of a weight state with colour Dynkin labels (p, q), 2 T3 = t2 and
    hypercharge y; conj = CP-conjugate reading (labels and charges flipped)."""
    if conj:
        p, q, t2, y = q, p, -t2, -y
    col = "3" if (p, q) in _W3 else "3b" if (p, q) in _W3B else "1" if (p, q) == (0, 0) else None
    d = 2 if abs(t2) == 1 else 1 if t2 == 0 else None
    return [k for k, v in SM.items() if v == (col, d, y)]


def top_cubic(states: list, rules_ok) -> dict:
    """states: [(weight tuple, kinds list, rule key)]. Q u H_u triples with weights summing to
    zero and rules_ok([key_Q, key_u, key_H]). Returns counts and the sector triples."""
    by_w: dict = {}
    for k, (w, kinds, _key) in enumerate(states):
        if "Hu" in kinds:
            by_w.setdefault(w, []).append(k)
    qs = [k for k, s in enumerate(states) if "Q" in s[1]]
    us = [k for k, s in enumerate(states) if "u" in s[1]]
    found = []
    for i in qs:
        for j in us:
            tgt = tuple(-x - y for x, y in zip(states[i][0], states[j][0], strict=True))
            for k in by_w.get(tgt, []):
                if rules_ok([states[i][2], states[j][2], states[k][2]]):
                    found.append((i, j, k))
    return {"n_Q": len(qs), "n_u": len(us), "n_Hu": sum(map(len, by_w.values())),
            "triples": len(found),
            "sectors": sorted({(states[i][2][0], states[j][2][0], states[k][2][0])
                               for i, j, k in found})}


def load_criterion(path: Path = CRIT) -> list:
    return json.loads(path.read_text())


def criterion_summary(rows: list) -> dict:
    """Per twist: readings computed, readings passing (a), best (b) floor, readings with (c)."""
    out: dict = {}
    for r in rows:
        s = out.setdefault(r["twist"], {"readings": 0, "a": 0, "best_b": None, "c": 0,
                                        "best_full": None})
        s["readings"] += 1
        if r["Qu"] is not None:
            s["a"] += 1
            v = F(r["Qu"])
            if s["best_b"] is None or v < F(s["best_b"]):
                s["best_b"] = str(v)
        if r.get("full") is not None:
            v = F(r["full"])
            if s["best_full"] is None or v < F(s["best_full"]):
                s["best_full"] = str(v)
        if r.get("cubic") and r["cubic"]["triples"] > 0:
            s["c"] += 1
    return out
