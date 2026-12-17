"""R750-: flavour textures from the family SU(3) breaking and the doublet-triplet question at the
three-family k_Y = 5/3 point (core-40).

Author: opus-5.5-high (2026-12-17). Note: notes/core-40.md. Only the primes 2 and 3.

Point: Z6-II, D4 + E7 + E8, colour and su(2)_L inside su(6)_1, CP-conjugate reading, hypercharge
at the exact five-type floor 5/3 (core-30, core-32, core-35; data tests/data/core35_tri.json).

What is here:

* ``su5_facts``: every SM-singlet Y = 0 weight (all 238 candidate vev fields) has zero Dynkin
  labels on the su(5) = A4 subalgebra (nodes 0-3) of su(6)_1, and Y is a combination of those
  four labels on all 403 states. So no field vev of this kind can break SU(5): it stays an exact
  gauge symmetry of every such vacuum (group theory, exact).
* ``fields``: the SU(5) x family-SU(3) content: T (10, family singlet, plane 1), T_a (10, family
  triplet, plane 2), Tbar (10bar, plane 1), the ten 5's (H_u + dbar) and the thirteen 5bar's
  (L + d^c), each with its (sector, plane) and family weight.
* ``VevSet``: sums of 1..m vevs drawn from a chosen list of SM-singlet weights, e.g. the 12-vev
  D-flat direction of astra-line22 (R683) or all 238 candidates.
* ``mass_degrees`` / ``yukawa_degrees``: the lowest degree of every mass entry (bar x unbar) and of
  every Yukawa entry (A_i B_j C_k), with the selection rules of core-35 (gauge, Z6, H-momentum;
  "R" adds the discrete R rule). Selection rules only: no coefficients, no space-group rule.
* ``light_textures``: a numerical tropical model. Every allowed entry of degree n is
  c * eps^(n - 3) (Yukawa) or c * eps^(n - 2) M (mass) with c a seeded random O(1) complex
  number; the untwisted cubic Yukawas use the exact group-theory structure (family delta for
  T T_a H^a, family epsilon for T_a F_b F'_c, |y| = g = 1, SU(5) symmetric / antisymmetric
  structure). It integrates out the vector-like pairs and returns the light singular values and
  the CKM matrix. A numerical estimate of hierarchies, not a computation of coefficients.
"""

from __future__ import annotations

import itertools
from collections import defaultdict
from fractions import Fraction

import numpy as np

from strings4d import core_thirtyfive as c35

F = Fraction
R683_SUPPORT = (15, 247, 259, 268, 299, 304, 316, 337, 344, 361, 365, 382)
SU5_NODES = (0, 1, 2, 3)              # inside su(6)_1 = A5 (factor 0); colour (0, 1), weak 3
FAM_FACTOR = 1                        # the hidden su(3)_1 whose triplet are the families (R682)
_W3 = {(1, 0), (-1, 1), (0, -1)}
_W3B = {(0, 1), (1, -1), (-1, 0)}


def load() -> tuple:
    """(raw, five_flat, states) at the 5/3 point."""
    raw = c35.load_tri()
    ff = c35.five_flat(raw)
    return raw, ff, c35.typed_states(raw, ff["x"])


# --------------------------------------------------------------------------- SU(5) facts


def hypercharges(raw: dict, x: list) -> list:
    from strings4d import core_thirty as c30

    fc, ic = c35.SU6_COLOUR
    fw, iw = c35.SU6_WEAK
    roots = [[F(v) for v in raw["roots"][fc][ic]], [F(v) for v in raw["roots"][fc][ic + 1]],
             [F(v) for v in raw["roots"][fw][iw]]]
    basis = c30.nullspace(roots, len(raw["kform"]))
    out = []
    for r in raw["q12"]:
        q = tuple(F(v, 12) for v in r)
        out.append(c30._dot(tuple(c30._dot(q, b) for b in basis), x))
    return out


def su5_facts(raw: dict, ff: dict, states: list) -> dict:
    """Exact: (i) the SM-singlet Y = 0 weights have zero su(5) labels; (ii) Y = sum_i c_i
    label_i over the su(5) nodes on every state (solved exactly on the first states, checked on
    all of them)."""
    import sympy as sp

    lab = raw["labels"]
    cand = [i for i, s in enumerate(states) if s[4]]
    zero = all(all(lab[i][0][n] == 0 for n in SU5_NODES) for i in cand)
    y = hypercharges(raw, ff["x"])
    rows = [[lab[i][0][n] for n in SU5_NODES] for i in range(len(states))]
    A = sp.Matrix(rows)
    b = sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in y])
    sol, params = A.gauss_jordan_solve(b)
    sol = sol.subs({p: 0 for p in params})
    ok = all(sp.simplify((A[i, :] * sol)[0] - b[i]) == 0 for i in range(len(states)))
    return {"candidates": len(cand), "su5_singlets": zero, "y_in_su5": ok,
            "y_coefficients": [str(v) for v in sol]}


# --------------------------------------------------------------------------- fields


def _fam(lab: list) -> str:
    w = tuple(lab[FAM_FACTOR])
    return "3" if w in _W3 else "3b" if w in _W3B else "1" if w == (0, 0) else "?"


def fields(raw: dict, states: list) -> dict:
    """SM type -> list of multiplets {key, where, fam, fam_w, idx (weight states)} in a fixed
    order (sector, plane, family weight)."""
    lab = raw["labels"]
    out = {}
    for k in ("Q", "u", "e", "Qb", "ub", "eb", "Hu", "db", "L", "d"):
        groups = defaultdict(list)
        for i, s in enumerate(states):
            if k in s[1]:
                groups[c35.multiplet(s)].append(i)
        lst = []
        for key, idx in groups.items():
            lst.append({"key": key, "where": key[:2], "fam": _fam(lab[idx[0]]),
                        "fam_w": tuple(lab[idx[0]][FAM_FACTOR]),
                        "hid": tuple(tuple(v) for v in lab[idx[0]][2:]), "idx": sorted(idx)})
        lst.sort(key=lambda d: (d["where"], d["fam_w"], d["hid"]))
        out[k] = lst
    return out


def su5_partners(fl: dict) -> bool:
    """The 5 (H_u, dbar) and 5bar (L, d^c) and 10 (Q, u^c, e^c) components sit at the same
    (sector, plane, family weight, hidden labels) in the same order, so index i of each list is one
    SU(5) multiplet."""
    def sig(k):
        return [(d["where"], d["fam_w"], d["hid"]) for d in fl[k]]
    return (sig("Q") == sig("u") == sig("e") and sig("Qb") == sig("ub") == sig("eb")
            and sig("Hu") == sig("db") and sig("L") == sig("d"))


# --------------------------------------------------------------------------- vev sets


class VevSet:
    """Sums of 1..m vev weights from `idx` (with repetition), by total weight (the interface of
    core_thirtyfive.Singlets)."""

    def __init__(self, states: list, idx, mmax: int):
        self.idx = list(idx)
        self.mmax = mmax
        self.sums: dict = defaultdict(list)
        n = len(states[0][0])
        for mm in range(1, mmax + 1):
            for combo in itertools.combinations_with_replacement(self.idx, mm):
                w = tuple(sum(states[t][0][i] for t in combo) for i in range(n))
                self.sums[w].append(combo)


def mass_degrees(states: list, bars: list, unbars: list, vev: VevSet, rules: str = "H") -> list:
    """Lowest degree (2 + insertions) of bar_i unbar_j phi..., None if absent within vev.mmax."""
    out = []
    for b in bars:
        row = []
        for u in unbars:
            r = c35.lowest(states, [b["idx"], u["idx"]], vev, rules=rules, with_cubic=False)
            row.append(r["degree"])
        out.append(row)
    return out


def yukawa_degrees(states: list, A: list, B: list, C: list, vev: VevSet,
                   rules: str = "H") -> list:
    """deg[i][j][k] of A_i B_j C_k phi... (3 + insertions), None if absent."""
    out = []
    for a in A:
        pa = []
        for b in B:
            pb = []
            for c in C:
                r = c35.lowest(states, [a["idx"], b["idx"], c["idx"]], vev, rules=rules)
                pb.append(r["degree"])
            pa.append(pb)
        out.append(pa)
    return out


def structural_rank(deg: list) -> int:
    """Maximum matching of the finite entries (the generic rank)."""
    from scipy.optimize import linear_sum_assignment

    d = np.array([[0 if v is not None else 1 for v in row] for row in deg])
    r, c = linear_sum_assignment(d)
    return int(sum(1 for i, j in zip(r, c, strict=True) if d[i, j] == 0))


def tropical_light(deg: list) -> dict:
    """Min-cost matching of a bar x unbar mass-degree table: cost, unmatched columns."""
    from scipy.optimize import linear_sum_assignment

    d = np.array([[v if v is not None else 99 for v in row] for row in deg])
    r, c = linear_sum_assignment(d)
    return {"cost": int(d[r, c].sum()), "light_cols": sorted(set(range(d.shape[1])) - set(c)),
            "rank": structural_rank(deg)}


# --------------------------------------------------------------------------- numerical model


def _rand(rng, shape):
    return (rng.normal(size=shape) + 1j * rng.normal(size=shape)) / np.sqrt(2)


def _entries(deg, eps, rng, shift):
    a = np.array(deg, dtype=object)
    out = np.zeros(a.shape, dtype=complex)
    c = _rand(rng, a.shape)
    for ix in np.ndindex(a.shape):
        if a[ix] is not None:
            out[ix] = c[ix] * eps ** (a[ix] - shift)
    return out


def _light_basis(mu: np.ndarray, rng) -> np.ndarray:
    """Orthonormal basis (columns) of the complement of the heavy direction conj(mu)."""
    n = len(mu)
    q, _ = np.linalg.qr(np.column_stack([mu.conj(), _rand(rng, (n, n - 1))]))
    return q[:, 1:]


def light_textures(t: dict, cub: dict, eps: float, seed: int = 0, split: bool = False) -> dict:
    """Tropical model of the light Yukawas from the degree tables `t` (build_tables) and the
    exact cubic structure `cub` (cubic_structure).

    Masses (units of M): Tbar x T (1 x 4) and the SU(5)-identical 5 x 5bar table (10 x 13).
    Yukawas: up T_i T_j H_k (symmetric in i, j: SU(5)) and down T_i F_l F_m (antisymmetric in
    l, m: SU(5)). Untwisted cubic entries take the exact family-invariant value (|y| = g = 1);
    every other allowed entry of degree n is a seeded random O(1) complex number times
    eps^(n - 3) (Yukawa) or eps^(n - 2) (mass). Light states: complement of the heavy directions.
    The 10 x 13 Higgs mass matrix has rank 10: its 3 null 5bar are the d^c / L families, and the
    pair of smallest singular value is taken as the light H_u / H_d (a tuned mu term; in SU(5)
    the colour triplets of that pair are exactly as light, see dt_facts).

    split=True models an SU(5)-breaking mechanism (not field vevs; e.g. a Wilson line, core-36)
    that leaves Q_1 light but makes u^c_1 heavy: the light u^c are then the three plane-2 copies.

    Returns the light singular values (descending) of Y_u, Y_d (= Y_e^T) and the CKM moduli."""
    rng = np.random.default_rng(seed)
    mt = _entries(t["mass_T"], eps, rng, 2)[0]
    PQ = _light_basis(mt, rng)
    if split:
        e1 = np.zeros(4, dtype=complex)
        e1[0] = 1.0
        Pu = _light_basis(e1, rng)
    else:
        Pu = PQ
    mh = _entries(t["mass_H"], eps, rng, 2)
    u, s, vh = np.linalg.svd(mh)
    hu = u[:, -1].conj()
    right = vh.conj().T
    hd = right[:, len(s) - 1].conj()
    PF = right[:, len(s):]
    yu = _entries(t["yuk_up"], eps, rng, 3)
    yu = (yu + yu.transpose(1, 0, 2)) / 2
    for (i, j, k), v in cub["up"].items():
        yu[i, j, k] = v
    Yu = PQ.T @ np.einsum("ijk,k->ij", yu, hu) @ Pu
    yd = _entries(t["yuk_down"], eps, rng, 3)
    yd = (yd - yd.transpose(0, 2, 1)) / 2
    for (i, ll, mm), v in cub["down"].items():
        yd[i, ll, mm] = v
        yd[i, mm, ll] = -v
    Yd = PQ.T @ np.einsum("ilm,m->il", yd, hd) @ PF
    uu, su, _ = np.linalg.svd(Yu)
    ud, sd, _ = np.linalg.svd(Yd)
    return {"up": su, "down": sd, "ckm": np.abs(uu.conj().T @ ud), "higgs_sv": s,
            "hu_U3": float(np.linalg.norm(hu[3:6])), "hd_untw": float(np.linalg.norm(hd[:6]))}


def cubic_structure(fl: dict, states: list, raw: dict) -> dict:
    """Exact untwisted cubics in the SU(5) x family basis: up T T_a H^a (family delta) and down
    T_a F_b F'_c (family epsilon). Returns index maps for light_textures with |y| = 1 (g) and the
    family-invariant sign (epsilon for the down)."""
    T = fl["Q"]
    H = fl["Hu"]
    Fb = fl["L"]
    cub_up, cub_dn = {}, {}
    for i, a in enumerate(T):
        for j, b in enumerate(T):
            for k, h in enumerate(H):
                keys = [a["where"], b["where"], h["where"]]
                if not all(w[0] == 0 for w in keys) or not c35.cubic_rules(keys):
                    continue
                if a["where"][1] == 1 and b["where"][1] == 2:
                    ws = [tuple(-x for x in b["fam_w"]), tuple(h["fam_w"])]
                    if ws[0] == ws[1]:                         # family delta: T T_a H^a
                        cub_up[(i, j, k)] = 1.0
                        cub_up[(j, i, k)] = 1.0
    order = {(1, 0): 0, (-1, 1): 1, (0, -1): 2}                 # triplet weights -> a = 0, 1, 2
    for i, a in enumerate(T):
        if a["where"] != (0, 2):
            continue
        for ll, f in enumerate(Fb):
            for mm, g in enumerate(Fb):
                if f["where"] != (0, 1) or g["where"] != (0, 3):
                    continue
                ia, ib, ic = order[a["fam_w"]], order[f["fam_w"]], order[g["fam_w"]]
                if len({ia, ib, ic}) == 3:
                    perm = (ia, ib, ic)
                    sign = 1.0 if perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1.0
                    cub_dn[(i, ll, mm)] = sign
    return {"up": cub_up, "down": cub_dn}


def build_tables(states: list, fl: dict, vev: VevSet, rules: str = "H",
                 down: bool = True) -> dict:
    """All degree tables the numerical model needs, for one vev set."""
    t = {"mass_T": mass_degrees(states, fl["Qb"], fl["Q"], vev, rules),
         "mass_u": mass_degrees(states, fl["ub"], fl["u"], vev, rules),
         "mass_e": mass_degrees(states, fl["eb"], fl["e"], vev, rules),
         "mass_H": mass_degrees(states, fl["Hu"], fl["L"], vev, rules),
         "mass_D": mass_degrees(states, fl["db"], fl["d"], vev, rules),
         "yuk_up": yukawa_degrees(states, fl["Q"], fl["u"], fl["Hu"], vev, rules)}
    if down:
        t["yuk_down"] = yukawa_degrees(states, fl["Q"], fl["d"], fl["L"], vev, rules)
    return t


def fit_exponent(fn, eps_list=(1e-3, 1e-4)) -> float:
    """Slope of log fn(eps) between two small eps (the tropical exponent)."""
    a, b = (np.log(abs(fn(e))) for e in eps_list)
    return float((a - b) / (np.log(eps_list[0]) - np.log(eps_list[1])))


def cone_reachable(states: list, fixed_idx: list, vev_idx, integral: bool = False) -> bool:
    """Is -(sum of the weights of fixed_idx) a non-negative (real, or integer if `integral`)
    combination of the vev weights? If not (real), no operator with these fields and these vevs
    exists at ANY order (gauge rule alone; exact)."""
    from scipy.optimize import linprog

    n = len(states[0][0])
    tgt = np.array([-float(sum(states[t][0][i] for t in fixed_idx)) for i in range(n)])
    A = np.array([[float(states[v][0][i]) for v in vev_idx] for i in range(n)])
    r = linprog(np.zeros(len(vev_idx)), A_eq=A, b_eq=tgt, bounds=[(0, None)] * len(vev_idx),
                method="highs", integrality=[1] * len(vev_idx) if integral else None)
    return r.status == 0


def never(states: list, lists: list, vev_idx) -> bool:
    """True if no weight choice from `lists` (one state per multiplet) is cone-reachable."""
    for combo in itertools.product(*lists):
        if cone_reachable(states, list(combo), vev_idx):
            return False
    return True


def cubic_up_light(mu: np.ndarray, h: np.ndarray) -> np.ndarray:
    """Singular values of the light up Yukawa (units of g) from the cubic alone, SU(5)-symmetric
    vacuum: Y = e_T h^T + h e_T^T on the four tens (T, T_1..3), h = the plane-3 Higgs components
    (family delta), projected on the three light tens (complement of the heavy 10bar partner
    mu = (mu_0, mu_1, mu_2, mu_3))."""
    y = np.zeros((4, 4), dtype=complex)
    y[0, 1:] = h
    y[1:, 0] = h
    rng = np.random.default_rng(1)
    P = _light_basis(np.asarray(mu, dtype=complex), rng)
    return np.linalg.svd(P.T @ y @ P, compute_uv=False)
