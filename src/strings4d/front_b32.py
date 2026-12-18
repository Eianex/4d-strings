"""Front B-32: why chiral antiquarks never come from the fixed points. A sector-triality no-go
for the 6A / Z6-II models with 3 = the fixed points of the 1/3-plane (notes/front-b-32.md,
R1720-R1727).

Author: opus-5.5-high (2026-12-18). Issue #606.

The pieces computed here:

* R1720 (Heisenberg charge of a sector). theta acts on the 1/3-plane torus H with order 3 and no
  fixed vector (1 + theta + theta^2 = 0 on H). The fixed-point Heisenberg group of the sector
  theta^k (k not divisible by 3) has the pairing B_k(x, y) = <x, (1 - theta^k)^{-1} y> mod 1, and
  B_k = (k mod 3) B: B_1 = B_4 = B, B_2 = B_5 = -B. Paper proof: theta^3 = 1 on H and
  (1 - theta^2)^{-1} = -theta (1 - theta)^{-1} = (1 - theta)^{-1}... up to an integral term (below).
  Sectors theta^0, theta^3 have no fixed points in H. So the fixed points carry a Z_3 'quantum'
  charge equal to the sector number mod 3.
* R1721 (which sectors can be chiral). For a right twist v the R ground states of sector theta^k
  are enumerated (q in the even spinor class, (q + k v)^2 = 1 - sum a_i (1 - a_i)): sectors that
  rotate every internal plane have one helicity; sectors with a fixed plane have both. Z6-II
  (1/6, 1/3, -1/2): the only single-helicity sectors with fixed points of H are theta, theta^5,
  and both give left-handed fields of Heisenberg charge 1. Z6-I (1/6, 1/6, -1/3): theta^2, theta^4
  are single-helicity too and give charge 2 (the 'antiquark' side).
* R1722 (triality of the D4 colour). su(3)_F of front-b-28/30 is the invariant algebra of an
  order-3 outer automorphism of a theta-stable D4 (28 = 8 + 10 + 10bar, R1701). Then 8_v = 8_s =
  8_c = 8 under su(3)_F, so every so(8) representation has triality 0. Checked with matrices: the
  adjoint embedding su(3) -> so(8) and its spinor lift (Clifford algebra), the centre of SU(3)
  acts as 1 on 8_v, 8_s, 8_c and Lambda^2 = 8 + 10 + 10bar.
* R1723 (anomaly of triality-0 representations). A(p, q) of the SU(3) irrep (p, q) is computed
  from its weights; whenever p = q mod 3, A(p, q) = 0 mod 9.
"""

from __future__ import annotations

import itertools
from fractions import Fraction as Fr

import numpy as np
import scipy.linalg as sl

Z6_II = (Fr(1, 6), Fr(1, 3), Fr(-1, 2))
Z6_I = (Fr(1, 6), Fr(1, 6), Fr(-1, 3))
OMEGA = np.exp(2j * np.pi / 3)


# ================================================================ R1720: Heisenberg charge

def heisenberg_charges() -> dict:
    """On the 1/3-plane torus H of the Leech model (front_b28.setup): order of theta, absence of
    fixed vectors, and for k = 1, 2, 4, 5 the multiplier c with B_k = c B mod 1 on all of H x H
    (c = k mod 3), and |det(1 - theta^3)| on H (0: theta^3 = 1, no fixed points of H)."""
    from strings4d import front_b28 as b28

    d = b28.setup()
    th = d["Th"][:4, :4].astype(float)
    gh = d["G"][:4, :4].astype(float)
    eye = np.eye(4)
    order3 = bool(np.allclose(np.linalg.matrix_power(th, 3), eye))
    no_fixed = bool(abs(np.linalg.det(eye - th)) > 0.5)
    one_plus = bool(np.allclose(eye + th + th @ th, 0))
    m = {}
    for k in (1, 2, 4, 5):
        inv = np.linalg.inv(eye - np.linalg.matrix_power(th, k))
        m[k] = 3 * gh @ inv.T                     # 3 B_k(x, y) = x m_k y^T (front_b28.pairing)
    integral = all(np.allclose(x, np.round(x), atol=1e-9) for x in m.values())
    mi = {k: np.round(x).astype(int) for k, x in m.items()}
    mult = {}
    for k, x in mi.items():
        ok = [c for c in (1, 2) if not np.mod(x - c * mi[1], 3).any()]
        mult[k] = ok[0] if len(ok) == 1 else None
    nondeg = bool(np.mod(mi[1], 3).any())
    k3_fixed = int(round(abs(np.linalg.det(eye - np.linalg.matrix_power(th, 3)))))
    return {"order3": order3, "no_fixed_vector": no_fixed, "1+t+t2=0": one_plus,
            "integral": integral, "multiplier": mult, "pairing_nonzero": nondeg,
            "det(1-theta^3)": k3_fixed}


# ================================================================ R1721: chirality by sector

def _frac(x: Fr) -> Fr:
    return x - (x.numerator // x.denominator)


def r_ground_states(v, k: int) -> list[tuple[Fr, ...]]:
    """Massless right-moving R ground states of sector theta^k for the right twist v (three
    internal planes): y = q + (0, k v) with q in (Z + 1/2)^4, sum(q) even, and
    y^2 = 1 - sum a_i (1 - a_i), a_i = {k v_i}. Returns the list of y (y[0] = 4D helicity)."""
    a = [_frac(k * x) for x in v]
    target = 1 - sum(x * (1 - x) for x in a)
    shift = (Fr(0),) + tuple(k * x for x in v)
    halves = [Fr(2 * n + 1, 2) for n in range(-4, 4)]
    out = []
    for q in itertools.product(halves, repeat=4):
        if sum(q) % 2 != 0:
            continue
        y = tuple(s + t for s, t in zip(q, shift, strict=True))
        if sum(c * c for c in y) == target:
            out.append(y)
    return sorted(out)


def third_plane(v) -> int:
    """Index of the 1/3-plane of v (the plane rotated by +-1/3)."""
    return next(i for i, x in enumerate(v) if abs(x) == Fr(1, 3))


def sector_table(v) -> dict[int, dict]:
    """For k = 0..5: fixed internal planes, helicities of the R ground states, whether theta^k
    has fixed points on H (the 1/3-plane is rotated) and the Heisenberg charge k mod 3."""
    t = third_plane(v)
    out = {}
    for k in range(6):
        a = [_frac(k * x) for x in v]
        ys = r_ground_states(v, k)
        rotated_h = a[t] != 0
        out[k] = {"fixed_planes": tuple(i for i, x in enumerate(a) if x == 0),
                  "helicities": tuple(sorted({y[0] for y in ys})),
                  "n_states": len(ys),
                  "fixed_points_of_H": rotated_h,
                  "heisenberg": (k % 3) if rotated_h else 0}
    return out


def chiral_fixed_point_charges(v) -> dict:
    """Heisenberg charges carried by LEFT-handed fields of single-helicity sectors with fixed
    points of H (the only fields that can be chiral and carry the fixed-point 3). The helicity of
    theta is called left-handed; a right-handed field of charge c is the CPT partner of a
    left-handed field of charge -c."""
    tab = sector_table(v)
    h1 = tab[1]["helicities"]
    assert len(h1) == 1
    charges = {}
    for k, s in tab.items():
        if k == 0 or not s["fixed_points_of_H"] or len(s["helicities"]) != 1:
            continue
        c = s["heisenberg"] if s["helicities"] == h1 else (-s["heisenberg"]) % 3
        charges[k] = c
    return {"by_sector": charges, "charges": sorted(set(charges.values())),
            "single_helicity": sorted(k for k, s in tab.items() if len(s["helicities"]) == 1),
            "paired": sorted(k for k, s in tab.items() if len(s["helicities"]) == 2)}


# ================================================================ R1722: su(3) inside so(8)

def gell_mann() -> np.ndarray:
    lam = np.zeros((8, 3, 3), dtype=complex)
    lam[0][0, 1] = lam[0][1, 0] = 1
    lam[1][0, 1], lam[1][1, 0] = -1j, 1j
    lam[2][0, 0], lam[2][1, 1] = 1, -1
    lam[3][0, 2] = lam[3][2, 0] = 1
    lam[4][0, 2], lam[4][2, 0] = -1j, 1j
    lam[5][1, 2] = lam[5][2, 1] = 1
    lam[6][1, 2], lam[6][2, 1] = -1j, 1j
    lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return lam


def su3_adjoint() -> np.ndarray:
    """Real antisymmetric 8x8 matrices ad(t_a), t_a = i lambda_a / 2, in the basis t_b."""
    lam = gell_mann()
    t = 0.5j * lam
    out = np.zeros((8, 8, 8))
    for a in range(8):
        for b in range(8):
            c = t[a] @ t[b] - t[b] @ t[a]
            # coefficients on t_c: tr(c t_c^dag) / tr(t_c t_c^dag) = 2 tr(c t_c^dag)
            for e in range(8):
                out[a][e, b] = np.real(2 * np.trace(c @ t[e].conj().T))
    return out


def clifford8() -> np.ndarray:
    """Eight 16x16 Hermitian gamma matrices with {g_i, g_j} = 2 delta_ij."""
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1.0 + 0j, -1.0])
    i2 = np.eye(2)
    out = []
    for j in range(4):
        for s in (sx, sy):
            mats = [sz] * j + [s] + [i2] * (3 - j)
            m = mats[0]
            for x in mats[1:]:
                m = np.kron(m, x)
            out.append(m)
    return np.array(out)


def spinor(a: np.ndarray) -> np.ndarray:
    """Spinor image (1/4) sum a_ij g_i g_j of an element a of so(8) (16-dimensional)."""
    g = clifford8()
    return 0.25 * np.einsum("ij,iab,jbc->ac", a, g, g)


def so8_triality_check() -> dict:
    """The adjoint embedding su(3) -> so(8): (i) it is a homomorphism (also on spinors);
    (ii) Lambda^2 of the 8 splits by the Casimir into 8 + 10 + 10 (dimensions with C2 = 1, 2 in
    units of the adjoint): 28 = 8 + 10 + 10bar as in R1701; (iii) the centre of SU(3),
    exp(2 pi Y) with Y = i diag(1, 1, -2)/3 (= omega on the 3), acts as the identity on 8_v and on
    both chiral spinors 8_s, 8_c."""
    ad = su3_adjoint()
    t = 0.5j * gell_mann()
    # homomorphism check
    err_v, err_s = 0.0, 0.0
    sp_ = [spinor(ad[a]) for a in range(8)]
    for a in range(8):
        for b in range(8):
            c = t[a] @ t[b] - t[b] @ t[a]
            coef = [np.real(2 * np.trace(c @ t[e].conj().T)) for e in range(8)]
            lhs = ad[a] @ ad[b] - ad[b] @ ad[a]
            err_v = max(err_v, float(np.abs(lhs - sum(coef[e] * ad[e] for e in range(8))).max()))
            lhs_s = sp_[a] @ sp_[b] - sp_[b] @ sp_[a]
            err_s = max(err_s, float(np.abs(lhs_s - sum(coef[e] * sp_[e]
                                                         for e in range(8))).max()))
    # Lambda^2: so(8) adjoint restricted to su(3) = ad_so8(ad(t_a)) on antisymmetric matrices
    basis = []
    for i, j in itertools.combinations(range(8), 2):
        m = np.zeros((8, 8))
        m[i, j], m[j, i] = 1, -1
        basis.append(m)
    bm = np.array([b.ravel() for b in basis]).T
    pinv = np.linalg.pinv(bm)
    rho = [pinv @ np.array([(ad[a] @ b - b @ ad[a]).ravel() for b in basis]).T for a in range(8)]
    cas = -sum(r @ r for r in rho)
    cas_adj = -sum(ad[a] @ ad[a] for a in range(8))[0, 0]
    ev = np.sort(np.real(np.linalg.eigvals(cas)) / cas_adj)
    dims = {round(float(x), 3): int(np.sum(np.abs(ev - x) < 1e-6)) for x in np.unique(ev.round(6))}
    # centre
    y = 2 * np.pi * 1j * np.diag([1, 1, -2]) / 3
    coef = [np.real(2 * np.trace((y / (2 * np.pi)) @ t[e].conj().T)) for e in range(8)]
    yv = 2 * np.pi * sum(coef[e] * ad[e] for e in range(8))
    ys = 2 * np.pi * sum(coef[e] * sp_[e] for e in range(8))
    z3 = sl.expm(2 * np.pi * sum(coef[e] * t[e] for e in range(8)))
    zv = sl.expm(yv)
    zs = sl.expm(ys)
    g = clifford8()
    chir = np.eye(16, dtype=complex)
    for x in g:
        chir = chir @ x
    chir = chir * (1 if np.allclose(chir @ chir, np.eye(16)) else 1j)
    return {"hom_error_vector": err_v, "hom_error_spinor": err_s, "lambda2": dims,
            "centre_on_3": complex(np.trace(z3) / 3),
            "centre_on_8v_error": float(np.abs(zv - np.eye(8)).max()),
            "centre_on_spinors_error": float(np.abs(zs - np.eye(16)).max()),
            "spinors_commute_with_chirality": float(max(np.abs(s @ chir - chir @ s).max()
                                                        for s in sp_))}


# ================================================================ R1723: anomalies

def su3_weights(p: int, q: int) -> dict[tuple[int, int], int]:
    """Weight multiplicities of the SU(3) irrep (p, q) in Dynkin labels, by Freudenthal-free
    construction: Sym^p(3) x Sym^q(3bar) = (p, q) + Sym^(p-1)(3) x Sym^(q-1)(3bar)."""
    def sym(n, conj):
        out: dict = {}
        base = [(1, 0), (-1, 1), (0, -1)]
        if conj:
            base = [(-a, -b) for a, b in base]
        for c in itertools.combinations_with_replacement(range(3), n):
            w = (sum(base[i][0] for i in c), sum(base[i][1] for i in c))
            out[w] = out.get(w, 0) + 1
        return out

    def prod(x, y):
        out: dict = {}
        for (a, b), m in x.items():
            for (c, d), n in y.items():
                out[(a + c, b + d)] = out.get((a + c, b + d), 0) + m * n
        return out

    full = prod(sym(p, False), sym(q, True))
    if p > 0 and q > 0:
        for w, m in prod(sym(p - 1, False), sym(q - 1, True)).items():
            full[w] -= m
    return {w: m for w, m in full.items() if m}


def su3_anomaly(p: int, q: int) -> int:
    """Cubic anomaly A(p, q) normalised to A(1, 0) = 1: Tr(T8^3) ratio, exact."""
    def tr3(ws):
        # T8 eigenvalue on a weight (a, b) in Dynkin labels, up to normalisation: a + 2b
        return sum(m * Fr(a + 2 * b) ** 3 for (a, b), m in ws.items())

    r = tr3(su3_weights(p, q)) / tr3(su3_weights(1, 0))
    assert r.denominator == 1
    return int(r)


def su3_dim(p: int, q: int) -> int:
    return (p + 1) * (q + 1) * (p + q + 2) // 2


def triality_zero_anomalies(nmax: int = 9) -> dict:
    """{(p, q): A(p, q)} for p = q mod 3, p, q <= nmax, and whether all are divisible by 9; also
    the formula A = (p - q)(p + 2q + 3)(2p + q + 3) dim / 60 checked on every (p, q)."""
    tab = {}
    formula_ok = True
    for p in range(nmax + 1):
        for q in range(nmax + 1):
            a = su3_anomaly(p, q)
            f = Fr((p - q) * (p + 2 * q + 3) * (2 * p + q + 3) * su3_dim(p, q), 60)
            formula_ok &= (f == a)
            if (p - q) % 3 == 0:
                tab[(p, q)] = a
    return {"anomalies": tab, "all_div_9": all(a % 9 == 0 for a in tab.values()),
            "formula_ok": formula_ok}


# ================================================================ the theorem, assembled

def sector_triality(v=Z6_II) -> dict[int, int]:
    """Triality of su(3)_F on the sector theta^k predicted by R1724: the Heisenberg charge on the
    fixed points (k mod 3) times the triality of the 3 (1), all other factors triality 0."""
    return {k: s["heisenberg"] for k, s in sector_table(v).items()}


def chiral_antitriplet_possible(v) -> bool:
    """Can a LEFT-handed chiral field of triality 2 (a 3bar of fixed-point colour) occur? Only
    from a single-helicity sector whose left-handed Heisenberg charge is 2."""
    return 2 in chiral_fixed_point_charges(v)["charges"]


def yukawa_sector_triples() -> list[tuple[int, int, int]]:
    """Sector triples (k1 <= k2 <= k3), all k != 0, with k1 + k2 + k3 = 0 mod 6 (space-group
    selection) and Heisenberg charges (k mod 3) summing to 0 mod 3, with charges 1 and 2 present
    (a quark from the fixed points of one charge and an antiquark of the other)."""
    out = []
    for c in itertools.combinations_with_replacement(range(1, 6), 3):
        if sum(c) % 6:
            continue
        h = [k % 3 for k in c]
        if sum(h) % 3 == 0 and 1 in h and 2 in h:
            out.append(c)
    return out


# ================================================================ data cross-checks

def leech_colour_by_sector() -> dict:
    """The su(3)_F content already computed by front-b-28/30 at P*, read as trialities: theta^2
    carries the conjugate Heisenberg pairing (R1480, so 3bar), the untwisted 28 of D4_F is
    8 + 10 + 10bar (R1701, triality 0). Compared with sector_triality(Z6_II)."""
    from strings4d import front_b28 as b28
    from strings4d import front_b30 as b30

    h = b28.family_heisenberg_checks()
    u = b30.untwisted_su3f()["spaces"]
    tri_untw = {j: (dim, round(c, 3)) for j, (dim, c, _) in u.items()}
    return {"theta2_conjugate": h["theta2_is_minus"], "D_squared": h["D2"],
            "untwisted_28": tri_untw}


# Model B of front-a-5 (R1145): SM element residues and D4 part in twelfths, diagonal plane.
MODEL_B = ((1, 2, 5), (6, 2, 2, -2))


def model_b_sector_colour() -> dict:
    """Net SU(3)_c x SU(2)_L content of model B sector by sector (front_a5.full, about 30 s):
    the 1/3 sector theta^2 is chiral and carries the three quark doublets, i.e. model B escapes the
    no-go exactly through its chiral 1/3 sector."""
    from strings4d import front_a5 as f5

    t, d = MODEL_B
    a5 = (f5.sm_block_vector(t), f5.Z6, f5.Z6, f5.Z6)
    r = f5.full("diagonal", a5, d)
    per = {a: f5.table(f5.net(c)) for a, c in r["per_sector"].items()}
    return {"N": r["N"], "closure": r["closure"], "per_sector": per,
            "total": f5.table(r["net_content"])}
