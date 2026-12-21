"""Front B-21: the phase with which the Leech-point Z3 acts on the theta-twisted family states,
the reflection that fixes the Wilson-line-free sub-ball, and the mass pattern at the Leech point
(notes/front-b-21.md, R1360-R1366).

Setting as in strings4d.front_b20: the chiral Leech model Gamma = glue(Lambda ∩ F^perp, N(-1)),
N = A2 + D4, theta = g (6A on the 24 Leech coordinates) + theta_R (Coxeter element of A2, a Z6-II
element of W(D4)); the omega-block L_omega (rank 10, signature (8, 2)), the Leech point
L_omega ⊃ L_L ⊕ L_R (index 3, L_R = A2(-1) = the 1/3-plane), and the family group F_3^2.

What is checked here (exact integer or sympy arithmetic unless stated):

* R1360. theta factorises into three commuting automorphisms of Gamma: the left-only 6A (g_L),
  the right-only rotation of the 1/3-plane r (Coxeter element on the A2 summand of N, identity
  elsewhere) and the right-only rotation of the D4 summand (r_rest). On L_omega, r restricts to
  (1 on L_L, omega on L_R): an element of the Leech stabilizer of R1350 that acts on F_3^2 as the
  transvection Z -> XZ fixing X. g_L restricts to theta r^-1 and gives Z -> X^2 Z. The 144
  internal elements of R1350 are g_L^c times a kernel acting trivially on F_3^2; their
  determinants on the left omega- and zeta6-blocks of Leech are both +-omega^c.
* R1361. On all 864 elements of the Leech stabilizer, the cube-root part of det(h on W_L) /
  (h on W_R) equals omega^c, with c the transvection parameter of h on F_3^2. No X-fixing
  transvection in the stabilizer acts without rotation.
* R1362. Benchmark (Z3 torus, y_j = Theta_{A2+jw}(T)): T0 = rho - 1 is an SU(3) point (G - B and
  G + B integral, so Gamma^{2,2} ⊃ A2 ⊕ A2(-1)); the right-only rotation is an automorphism of
  Gamma^{2,2} that commutes with theta_H, is not +-theta_H^k and fixes T0, so it acts on T through
  the order-3 stabilizer gamma = [[-2, -3], [1, 1]]. Numerically (fit of y(gamma T) = (cT + d)
  rho(gamma) y(T)), (cT0 + d) rho(gamma) has eigenvalue 1 on (2, -1, -1) and omega on (1, 1, 1).
* R1365. In a det-432 cusp frame L_omega = H ⊕ K, the reflection s_H = -1 on H, +1 on H^perp
  preserves Gamma (H is unimodular, so Gamma = H ⊕ H^perp) and commutes with theta; its fixed
  locus on the ball is the Wilson-line-free sub-ball. With the central -1 it equals
  1_H ⊕ -1_K ⊕ -1 on L_omega^perp. The map 1_H ⊕ -1_K extended by +1 does not preserve Gamma.
* R1366. With the symmetric Higgs h = (1, 1, 1) the mass matrix is the circulant of y, so the three
  masses are |y0 + omega^k y1 + omega^2k y2| (k = 0, 1, 2); at y = (2, -1, -1) they are (3, 3, 0).
"""

from __future__ import annotations

import itertools
from collections import Counter
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_b12 as f12
from strings4d import front_b15 as f15
from strings4d import front_b16 as b16
from strings4d import front_b17 as b17
from strings4d import front_b20 as b20
from strings4d import leech as lch

OMEGA = np.exp(2j * np.pi / 3)
RHO = b16.RHO
SIXTH = 2 * np.pi / 6


def _sixth(z: complex) -> int:
    """k with z = e^{2 pi i k / 6} (z a sixth root of unity)."""
    return int(round(np.angle(z) / SIXTH)) % 6


def cube_part(k: int) -> int:
    """For z = e^{2 pi i k/6} = (-1)^k omega^(2k): the exponent of omega, 2k mod 3."""
    return (2 * k) % 3


# ================================================================ R1360: theta = g_L r r_rest

@cache
def ambient_factors() -> dict:
    """theta and its three commuting factors as 30 x 30 matrices on the ambient coordinates
    (24 Leech + 6 N coordinates, A2 first; rows act on the right)."""
    m = f12.leech_model(f12.CHIRAL)
    cox, t4 = m.theta[:2, :2], m.theta[2:, 2:]
    perm = sp.Matrix(lch._perm_matrix(lch.ELEMENT_6A).tolist())
    return {"theta": m.action(1),
            "g_left": sp.diag(perm, sp.eye(6)),
            "r": sp.diag(sp.eye(24), cox, sp.eye(4)),
            "r_rest": sp.diag(sp.eye(24), sp.eye(2), t4)}


def preserves_gamma(a: sp.Matrix) -> bool:
    m = f12.leech_model(f12.CHIRAL)
    img = m.coords * a * m.form * m.coords.T * m.gram.inv()
    return all(x.is_integer for x in img)


def restrict_to_omega(a: sp.Matrix) -> np.ndarray:
    """The 10 x 10 integer matrix of a on L_omega (reduced basis of front_b16)."""
    m = f12.leech_model(f12.CHIRAL)
    lo = b16.reduced_omega()["lo"]
    r = (lo * a) * m.form * lo.T * (lo * m.form * lo.T).inv()
    assert all(x.is_integer for x in r)
    return np.array(r.tolist(), dtype=np.int64)


def factor_checks() -> dict:
    f = ambient_factors()
    th = f["theta"]
    out = {"product": th == f["g_left"] * f["r"] * f["r_rest"]}
    for k in ("g_left", "r", "r_rest"):
        out[k] = (preserves_gamma(f[k]), f[k] * th == th * f[k])
    r = restrict_to_omega(f["r"])
    keys = {h.tobytes() for h in b20.leech_stabilizer()}
    out["r_in_stabilizer"] = r.tobytes() in keys
    out["r_f3"] = b20.f3_action(r)
    out["r_order"] = b20._order(r)
    out["g_left_f3"] = b20.f3_action(restrict_to_omega(f["g_left"]))
    return out


# ------------------------------------------------------------------ determinants on blocks

def _eigen_rows(mat: np.ndarray, rows: np.ndarray, lam: complex) -> np.ndarray:
    """Rows x in span(rows) with x mat = lam x (mat acting on row vectors)."""
    a = np.linalg.lstsq(rows.T, (rows @ mat).T, rcond=None)[0].T
    w, v = np.linalg.eig(a.T)
    return v[:, np.isclose(w, lam)].T @ rows


def _det_on(h: np.ndarray, x: np.ndarray) -> complex:
    y = x @ h
    a = np.linalg.lstsq(x.T, y.T, rcond=None)[0].T
    assert np.allclose(a @ x, y, atol=1e-7)
    return complex(np.linalg.det(a))


@cache
def _omega_blocks() -> tuple:
    d, s = b16.reduced_omega(), b16.leech_point_splitting()
    t = np.array(d["t"].tolist(), dtype=float)
    wl = _eigen_rows(t, np.array(s["left"].tolist(), dtype=float), OMEGA)
    wr = _eigen_rows(t, np.array(s["right"].tolist(), dtype=float), OMEGA)
    return wl, wr


def left_right_determinants(h: np.ndarray) -> tuple[int, int]:
    """(det of h on W_L, eigenvalue of h on W_R) as sixth-root exponents, W = omega-eigenspace
    of theta at the Leech point (W_L 4-dim, W_R 1-dim)."""
    wl, wr = _omega_blocks()
    hf = h.astype(float)
    return _sixth(_det_on(hf, wl)), _sixth(_det_on(hf, wr))


def stabilizer_rotation_table(group) -> Counter:
    """Counter of (F_3^2 action, det on W_L, eigenvalue on W_R) (sixth-root exponents)."""
    return Counter((b20.f3_action(h),) + left_right_determinants(h) for h in group)


def psi_table() -> Counter:
    """Counter of (F_3^2 action, cube part of det_L / g_R) over the 864-element stabilizer."""
    out = Counter()
    for (f3, dl, gr), n in stabilizer_rotation_table(b20.leech_stabilizer()).items():
        out[(f3, cube_part((dl - gr) % 6))] += n
    return out


def internal_leech_block_determinants() -> Counter:
    """For the 288 internal elements (automorphisms of Lambda^g fixing K, extended, times g^j),
    Counter of (F_3^2 action, det on the zeta6-, omega-, -1- and 1-eigenblocks of 6A on the
    24-dim Leech space) as sixth-root exponents."""
    c = f15.centralizer_6a()
    m = f12.leech_model(f12.CHIRAL)
    fx = np.array(c.fixed, dtype=float)
    kk = np.array(sp.Matrix.vstack(m.ku, m.kw).tolist(), dtype=float)
    kc = np.rint(kk @ np.linalg.pinv(fx))
    fix_k = [a for a in f15.fixed_automorphisms(c.gram_fixed) if np.allclose(kc @ a, kc)]
    p = np.array(lch._perm_matrix(lch.ELEMENT_6A).tolist(), dtype=float)
    w, v = np.linalg.eig(p.T)
    blocks = {}
    for k, lam in ((1, np.exp(1j * SIXTH)), (2, OMEGA), (3, -1.0), (0, 1.0)):
        q, _ = np.linalg.qr(v[:, np.isclose(w, lam)])
        blocks[k] = q.T
    d, s = b16.reduced_omega(), b16.leech_point_splitting()
    llx = np.array((s["left"] * d["lo"]).tolist(), dtype=float)[:, :24]
    out = Counter()
    for a in fix_k:
        h = np.array(c.matrix(c.extensions(a, limit=1)[0]).tolist(), dtype=float)
        for j in range(6):
            hh = h @ np.linalg.matrix_power(p, j)
            co = np.linalg.lstsq(llx.T, (llx @ hh).T, rcond=None)[0].T
            wom = b20._block_to_omega(np.rint(co), np.eye(2))
            out[(b20.f3_action(wom),) + tuple(_sixth(_det_on(hh, blocks[k]))
                                              for k in (1, 2, 3, 0))] += 1
    return out


# ================================================================ R1362: the Z3 benchmark

T0 = RHO - 1                      # T = b + i g sqrt3 with g = 1/2, b = -3/2
A2_GRAM = sp.Matrix([[2, -1], [-1, 2]])
GAMMA_T0 = (-2, -3, 1, 1)         # the order-3 element of SL(2, Z) fixing T0 (a + d = -1)


G_T0, B_T0 = sp.Rational(1, 2), sp.Rational(-3, 2)


def benchmark_moduli(g=G_T0, b=B_T0) -> tuple[sp.Matrix, sp.Matrix]:
    """(G, B) of the Z3 torus in the conventions of front_b17 (T = b + i g sqrt3)."""
    return g * A2_GRAM, sp.Matrix([[0, b], [-b, 0]])


def benchmark_su3_point() -> dict:
    """At T0: n = (G - B) w and n = -(G + B) w are integral, so the vectors with p_R = 0 and with
    p_L = 0 both have rank 2: Gamma^{2,2} ⊃ A2 ⊕ A2(-1). Returns the left and right sublattices
    (rows (n, w) of Z^4) and their Grams under 2 n.w."""
    gm, bm = benchmark_moduli()
    form = sp.Matrix(sp.BlockMatrix([[sp.zeros(2), sp.eye(2)], [sp.eye(2), sp.zeros(2)]]))
    left = sp.Matrix([list((gm - bm) * sp.eye(2).col(i)) + list(sp.eye(2).col(i))
                      for i in range(2)])
    right = sp.Matrix([list(-(gm + bm) * sp.eye(2).col(i)) + list(sp.eye(2).col(i))
                       for i in range(2)])
    return {"integral": all(x.is_integer for x in list(left) + list(right)),
            "left": left, "right": right, "form": form,
            "gram_left": left * form * left.T, "gram_right": right * form * right.T,
            "index": sp.sqrt(abs((left * form * left.T).det() * (right * form * right.T).det()))}


def _a2_rotation() -> sp.Matrix:
    """An order-3 integer matrix C (rows act on the right) with C A2 C^T = A2."""
    for e in itertools.product(range(-1, 2), repeat=4):
        c = sp.Matrix(2, 2, e)
        if c * A2_GRAM * c.T == A2_GRAM and c**3 == sp.eye(2) and c != sp.eye(2):
            return c
    raise ValueError


def benchmark_rotations() -> dict:
    """theta_H (rotation of both sides) and r (rotation of the right side only) at T0, as 4 x 4
    rational matrices on (n, w) (rows act on the right)."""
    s = benchmark_su3_point()
    c = _a2_rotation()
    basis = sp.Matrix.vstack(s["left"], s["right"])
    one = sp.eye(2)

    def build(cl, cr):
        return basis.inv() * sp.diag(cl, cr) * basis

    th, r = build(c, c), build(one, c)
    powers = [th**k * sgn for k in range(3) for sgn in (1, -1)]
    return {"theta_H": th, "r": r,
            "integral": all(x.is_integer for x in list(th) + list(r)),
            "isometry": r * s["form"] * r.T == s["form"],
            "commutes": r * th == th * r,
            "not_theta_power": all(r != p for p in powers)}


def benchmark_yukawa(t: complex) -> np.ndarray:
    return np.array([b16.a2_coset_theta(j, t, 14) for j in range(3)])


def benchmark_stabilizer_action(seed: int = 1) -> dict:
    """(cT0 + d) rho(gamma) on y, fitted from y(gamma T) / (cT + d) = rho(gamma) y(T) at random T,
    and its eigenvalues on (1, 1, 1) and (2, -1, -1) (the antisymmetric direction (0, 1, -1) is
    invisible because Theta_{A2+w} = Theta_{A2-w})."""
    a, b, c, d = GAMMA_T0
    assert abs((a * T0 + b) / (c * T0 + d) - T0) < 1e-12
    rng = np.random.default_rng(seed)
    ts = [complex(rng.uniform(-0.5, 0.5), rng.uniform(0.8, 1.5)) for _ in range(6)]
    y = np.array([benchmark_yukawa(t) for t in ts]).T
    yg = np.array([benchmark_yukawa((a * t + b) / (c * t + d)) / (c * t + d) for t in ts]).T
    m = yg @ np.linalg.pinv(y)
    j0 = c * T0 + d
    act = j0 * m

    def eig(v):
        v = np.array(v, dtype=complex)
        w = act @ v
        return complex(w @ v.conj() / (v @ v.conj())), float(np.abs(w - (w @ v.conj()) /
                                                                   (v @ v.conj()) * v).max())

    y0 = benchmark_yukawa(T0)
    return {"residual": float(np.abs(m @ y - yg).max()), "automorphy": complex(j0),
            "line": eig([1, 1, 1]), "plane": eig([2, -1, -1]),
            "y_T0": y0 / y0[0]}


# ================================================================ R1365: the sub-ball reflection

def cusp_split() -> dict:
    """A det-432 cusp frame L_omega = H ⊕ K (front_b17.split_cusp), H and K as ambient rows."""
    lo = b16.reduced_omega()["lo"]
    for i_rows, det, _, _ in b17.cusp_lines(12):
        if det == 432:
            s = b17.split_cusp(i_rows)
            return {"H": s["H"] * lo, "K": s["K"] * lo}
    raise ValueError


def _reflection(rows: sp.Matrix) -> sp.Matrix:
    """-1 on span(rows), +1 on its orthogonal complement (ambient, rows act on the right)."""
    m = f12.leech_model(f12.CHIRAL)
    gram = rows * m.form * rows.T
    return sp.eye(30) - 2 * m.form * rows.T * gram.inv() * rows


def sub_ball_reflection() -> dict:
    m = f12.leech_model(f12.CHIRAL)
    s = cusp_split()
    th = ambient_factors()["theta"]
    s_h = _reflection(s["H"])
    naive = _reflection(s["K"])            # 1_H ⊕ -1_K ⊕ +1 on L_omega^perp
    return {"det_H": (s["H"] * m.form * s["H"].T).det(),
            "det_K": (s["K"] * m.form * s["K"].T).det(),
            "s_H_preserves": preserves_gamma(s_h), "s_H_commutes": s_h * th == th * s_h,
            "naive_preserves": preserves_gamma(naive),
            "minus_s_H_on_omega": restrict_to_omega(-s_h)}


# ================================================================ R1366: masses at the Leech point

def circulant_masses(y) -> np.ndarray:
    """Masses for the symmetric Higgs h = (1, 1, 1): M[f1, f2] = y[f2 - f1] is circulant, so the
    singular values are |sum_j omega^{jk} y_j|, k = 0, 1, 2."""
    y = np.asarray(y, dtype=complex)
    return np.array([abs(sum(OMEGA ** (j * k) * y[j] for j in range(3))) for k in range(3)])


def leading_light_mass(dy) -> float:
    """First-order mass of the massless family at y = (2, -1, -1) + dy (h = (1, 1, 1)), relative
    to the heavy pair (3): |dy0 + dy1 + dy2| / 3."""
    return float(abs(sum(dy)) / 3)
