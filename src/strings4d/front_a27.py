"""Front A-27: the level map. One structural table for SU(3)_C x SU(2)_L at level k
(k = 1, 2, 3, 6: primes 2 and 3 only) instead of model-by-model checks.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-27.md (R2180-R2187). Issue #605.

Three ingredients, all elementary:

* R2100 (front-a-24): with phi_Y = Y + T3 + omega_C (phi_Y . p = Q + t/3),
  k_Y = 2 |phi_Y|^2 - k2 - 4 k3 / 3, and an even gauge lattice gives
  3 k_Y + 3 k2 + 4 k3 = 0 (mod 12). ``allowed`` lists the k_Y per level.
* The X-type charge vector (charges (3, 2)_{-5/6}) is x_X = a1 + a2 - phi_Y / k for
  k2 = k3 = k and k_Y = 5k/3. Its Cartan norm is 2/k, its affine (Sugawara) weight
  h_X(k) = (4/3)/(k+3) + (3/4)/(k+2) + (5/6)^2 / k_Y, and the spectral flow e^{i phi_Y . X} has
  weight |phi_Y|^2 / 2 = k. Only at k = 1 is that flow a current: the X boson (R2101).
* The triality lock: if colour triality is constant on every sector of a Z_N orbifold (all
  states, massive included), it is a homomorphism Z_N -> Z_3, t(j) = j t1 (mod 3). ``lock_*``
  turns this into the placement of Q, u^c, d^c, L, H and the allowed Yukawa sector triples.

Plus: the SU(3)_k / SU(2)_k reps with Dynkin labels <= k and conformal weight <= 1, their cubic
anomaly (``anomaly``), and the coupling cost (alpha_string = k alpha_U, Kaplunovsky M_string),
including mixed levels (k2 != k3) at one loop (``mixed_level_fit``).
"""

from __future__ import annotations

import math
from fractions import Fraction as Fr

from strings4d import front_a24 as A24
from strings4d import front_b41 as B41

LEVELS = (1, 2, 3, 6)

# ================================================================ R2180: allowed k_Y per level


def allowed(k2: int, k3: int, n_max: int = 4) -> list[Fr]:
    """k_Y > 0 with |phi_Y|^2 even and >= |c|^2 (R2100): k_Y in 4N - k2 - 4 k3 / 3."""
    return [x for x in A24.allowed_ky(k2, k3, n_max + 2) if x > 0][:n_max]


def gut_ky(k: int) -> Fr:
    return Fr(5 * k, 3)


def gut_position(k: int) -> int:
    """Index (1-based) of 5k/3 in the allowed list at k2 = k3 = k; 0 if not allowed."""
    lst = allowed(k, k, 8)
    return lst.index(gut_ky(k)) + 1 if gut_ky(k) in lst else 0


def phi_norm(k_y: Fr, k2: int, k3: int) -> Fr:
    """|phi_Y|^2 = (k_Y + k2 + 4 k3 / 3) / 2."""
    return (Fr(k_y) + k2 + Fr(4 * k3, 3)) / 2


# ================================================================ R2181: the X-type vector


def x_cartan_norm(k: int) -> Fr:
    return A24.x_norm(k)


def h_su3(a: int, b: int, k: int) -> Fr:
    """Sugawara weight C2(a, b) / (k + 3), C2 = (a^2 + b^2 + a b + 3 a + 3 b) / 3."""
    return Fr(a * a + b * b + a * b + 3 * a + 3 * b, 3) / (k + 3)


def h_su2(j: Fr, k: int) -> Fr:
    return Fr(j) * (Fr(j) + 1) / (k + 2)


def h_u1(y: Fr, k_y: Fr) -> Fr:
    """Weight of hypercharge Y for a U(1) of normalisation k_Y: Y^2 / k_Y."""
    return Fr(y) ** 2 / Fr(k_y)


def x_weight(k: int, k_y: Fr | None = None) -> Fr:
    """Minimal left-moving conformal weight of a state with the X charges (3, 2)_{-5/6} at
    k2 = k3 = k: h(3) + h(2) + h_Y. At k = 1 and k_Y = 5/3 it is exactly 1 (a current)."""
    k_y = gut_ky(k) if k_y is None else Fr(k_y)
    return h_su3(1, 0, k) + h_su2(Fr(1, 2), k) + h_u1(Fr(5, 6), k_y)


def flow_weight(k: int) -> Fr:
    """Weight |phi_Y|^2 / 2 of the spectral flow e^{i phi_Y . X} at k_Y = 5k/3: exactly k."""
    return phi_norm(gut_ky(k), k, k) / 2


def x_vector_identity(k: int) -> dict:
    """x_X = a1 + a2 - phi_Y / k, checked with Gram data: roots of norm 2/k, phi_Y = Y + T3 +
    omega with |Y|^2 = k_Y / 2, |T3|^2 = k / 2, |omega|^2 = 2k/3, (a1 + a2) . phi_Y = 1."""
    k = Fr(k)
    a_sum = 2 / k  # |a1 + a2|^2 = (2 + 2 - 2) / k
    phi2 = phi_norm(gut_ky(int(k)), int(k), int(k))
    cross = Fr(1)
    x2 = a_sum + phi2 / k**2 - 2 * cross / k
    return {"x_norm": x2, "phi_norm": phi2, "matches_charges": x2 == x_cartan_norm(int(k))}


def x_role(k: int) -> str:
    if k == 1:
        return "gauge boson forced (R2101): SU(5) unless fractional charges or k_Y >= 17/3"
    return "not forced: gauge boson only if SU(5)_k is present; can be massive or massless matter"


# ================================================================ R2182: massless reps per level


def su3_reps(k: int, h_max: Fr = Fr(1)) -> list[tuple]:
    """(a, b, dim, triality, anomaly, h) with a + b <= k (unitarity) and h <= h_max."""
    out = []
    for a in range(k + 1):
        for b in range(k + 1 - a):
            h = h_su3(a, b, k)
            if h <= h_max:
                out.append((a, b, dim_su3(a, b), (a + 2 * b) % 3, anomaly(a, b), h))
    return out


def su2_reps(k: int, h_max: Fr = Fr(1)) -> list[Fr]:
    return [Fr(n, 2) for n in range(k + 1) if h_su2(Fr(n, 2), k) <= h_max]


def dim_su3(a: int, b: int) -> int:
    return (a + 1) * (b + 1) * (a + b + 2) // 2


def anomaly(a: int, b: int) -> int:
    """Cubic SU(3) anomaly, A(3) = 1."""
    return (a - b) * (a + 2 * b + 3) * (2 * a + b + 3) * (a + 1) * (b + 1) * (a + b + 2) // 120


def antiquarks_forced(k: int) -> bool:
    """Cubic anomaly + massless content: net #3bar = net #3 is forced iff every massless
    coloured rep with A != 0 is a 3 or 3bar."""
    return all(abs(A) <= 1 for *_, A, h in su3_reps(k))


# ================================================================ R2183-R2185: the triality lock


def level_one_lock_obstruction(max_norm: int = 2) -> dict:
    """Level one: the colour coweight omega = (a1 + 2 a2)/3 has norm 2/3, so it is not in the
    even self-dual lattice and some lattice vector has fractional omega . p. Counts E8 vectors
    of norm <= max_norm by triality (in the standard SU(5) frame of front-a-24)."""
    import numpy as np
    w = (A24.E8_A1 + 2 * A24.E8_A2) / 3
    v = A24.e8_vectors(max_norm)
    t = np.rint(3 * (v @ w)).astype(int) % 3
    return {"omega_norm": float(w @ w), "by_triality": {c: int((t == c).sum()) for c in range(3)}}


def lock_triality(n: int, t1: int) -> list[int]:
    """t(j) = j t1 mod 3 for sectors j = 0..n-1. A homomorphism Z_n -> Z_3 with t(1) = t1 must
    have 3 t1... n t1 = 0 mod 3: non-trivial only if 3 | n."""
    if (n * t1) % 3:
        raise ValueError("no homomorphism Z_n -> Z_3 with this t1")
    return [(j * t1) % 3 for j in range(n)]


def sector_type(v: tuple, j: int) -> str:
    """'untwisted', 'isolated' (no fixed plane: one chirality) or 'torus' (a fixed plane:
    both chiralities possible) for the sector theta^j of a twist v (in units of 2 pi)."""
    if j == 0:
        return "untwisted"
    fixed = sum(1 for x in v if (j * x).denominator == 1)
    return "isolated" if fixed == 0 else "torus"


def left_chiral_sectors(v: tuple) -> dict[int, str]:
    """Sectors that can contain left-chiral superfields, N = 1 orbifold conventions: an isolated
    sector theta^j with j < n/2 is left-only, its partner theta^{n-j} right-only (it carries the
    conjugates); sectors with a fixed torus (and the untwisted one) can carry both helicities."""
    n = math.lcm(*(x.denominator for x in v))
    out = {}
    for j in range(n):
        t = sector_type(v, j)
        if t == "isolated":
            if 2 * j < n:
                out[j] = "L only"
        else:
            out[j] = "both"
    return out


def lock_placement(v: tuple, t1: int = 1) -> dict:
    """Under the lock, which sectors can hold left-chiral Q (t = 1), u^c / d^c (t = 2) and
    colourless L, e^c, H (t = 0), and whether Q and u^c can both be chiral without help (Q in an
    'L only' sector and u^c in an 'L only' sector) or need a chiral torus sector."""
    n = math.lcm(*(x.denominator for x in v))
    t = lock_triality(n, t1)
    lc = left_chiral_sectors(v)
    place = {c: sorted(j for j in lc if t[j] == c) for c in (0, 1, 2)}
    auto = {c: any(lc[j] == "L only" for j in place[c]) for c in (1, 2)}
    return {"n": n, "triality": t, "left": lc, "Q": place[1], "ubar": place[2], "L_H": place[0],
            "both_possible": bool(place[1]) and bool(place[2]),
            "both_automatic": auto[1] and auto[2]}


def yukawa_triples(v: tuple, t1: int = 1) -> list[tuple[int, int, int]]:
    """(j_Q, j_u, j_H) with each sector able to hold the field and j_Q + j_u + j_H = 0 mod n
    (point-group selection). Under the lock triality is then conserved automatically."""
    p = lock_placement(v, t1)
    n = p["n"]
    return sorted((a, b, c) for a in p["Q"] for b in p["ubar"] for c in p["L_H"]
                  if (a + b + c) % n == 0)


Z3 = (Fr(1, 3), Fr(1, 3), Fr(-2, 3))
Z6_I = (Fr(1, 6), Fr(1, 6), Fr(-1, 3))
Z6_II = (Fr(1, 6), Fr(1, 3), Fr(-1, 2))


# ================================================================ R2186: couplings and mixed levels


def equal_level_cost(k: int, susy: bool = True) -> dict:
    """alpha_string = k alpha_U and M_string = g_string x 5.27e17 GeV at the alpha_1 = alpha_2
    meeting (one loop), and M_string / M_U."""
    b = B41.B_MSSM if susy else B41.B_SM
    mu, ainv = B41.meeting(0, 1, b)
    s = B41.string_side(ainv, k)
    s.update({"M_U": mu, "alpha_U_inv": ainv, "ratio": s["M_string"] / mu})
    return s


def mixed_level_fit(k2: int, k3: int, susy: bool = True) -> dict:
    """Solve alpha_2^-1(M) / k2 = alpha_3^-1(M) / k3 at one loop for M; then the k_Y the
    measured hypercharge coupling needs there, k_Y = alpha_Y^-1(M) / alpha_s^-1 with
    alpha_Y^-1 = (5/3) alpha_1^-1, and the nearest allowed k_Y."""
    b = B41.B_MSSM if susy else B41.B_SM
    a0 = B41.alpha_inv_mz()
    # (a2 - b2 t / 2pi) k3 = (a3 - b3 t / 2pi) k2  ->  t
    num = a0[1] * k3 - a0[2] * k2
    den = (float(b[1]) * k3 - float(b[2]) * k2) / (2 * math.pi)
    t = num / den if den else float("inf")
    a = B41.run(a0, b, t)
    as_inv = a[1] / k2
    ky_need = (5 / 3) * a[0] / as_inv if as_inv > 0 else float("nan")
    allowed_k = allowed(k2, k3, 8)
    nearest = min(allowed_k, key=lambda x: abs(float(x) - ky_need)) if as_inv > 0 else None
    m = B41.MZ * math.exp(min(t, 700))
    close = nearest is not None and abs(float(nearest) - ky_need) < 0.05 * float(nearest)
    return {"M": m, "alpha_s_inv": as_inv, "ky_needed": ky_need, "nearest_allowed": nearest,
            "fits": as_inv > 0 and 1e15 < m < 1.2e19 and close}


# ================================================================ R2187: the map


def level_map() -> list[dict]:
    rows = []
    for k in LEVELS:
        cost = equal_level_cost(k)
        rows.append({
            "k": k,
            "allowed_ky": allowed(k, k, 4),
            "gut_position": gut_position(k),
            "x_cartan_norm": x_cartan_norm(k),
            "x_weight": x_weight(k),
            "flow_weight": flow_weight(k),
            "gut_forced": k == 1,
            "su3_massless": [dim_su3(a, b) for a, b, *_ in su3_reps(k)],
            "su2_massless": su2_reps(k),
            "antiquarks_forced_by_anomaly": antiquarks_forced(k),
            "alpha_string": cost["alpha_string"],
            "M_string": cost["M_string"],
            "M_string_over_M_U": cost["ratio"],
        })
    return rows


__all__ = ["LEVELS", "Z3", "Z6_I", "Z6_II", "allowed", "anomaly", "antiquarks_forced", "dim_su3",
           "equal_level_cost", "flow_weight", "gut_ky", "gut_position", "h_su2", "h_su3", "h_u1",
           "left_chiral_sectors", "level_map", "level_one_lock_obstruction", "lock_placement",
           "lock_triality", "mixed_level_fit", "phi_norm", "sector_type", "su2_reps", "su3_reps",
           "x_cartan_norm", "x_role", "x_vector_identity", "x_weight", "yukawa_triples"]
