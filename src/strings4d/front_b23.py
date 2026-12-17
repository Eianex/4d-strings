"""Front B-23: the kernel Z3 of the Leech stabilizer does not kill the Yukawa coupling (its fixed
sub-ball ends at det-27 cusps where it is a cyclic permutation of K = A2 ⊕ A2 ⊕ A2), and the
modulus T of the 1/3-plane torus has no natural minimum at the heights the mass hierarchy needs
(notes/front-b-23.md, R1370-R1376).

Setting as in strings4d.front_b16 / front_b20 / front_b21 (L_omega, rank 10, signature (8, 2),
theta = omega on it; the 144 internal elements of Stab(Leech) are g_L^c times a 48-element kernel
acting trivially on the family Heisenberg group F_3^2).

What is checked here:

* Q1. The 8 kernel elements k of order 3 fix a rank-6 lattice F_k (det 432, signature (4, 2)),
  i.e. a complex 2-dim sub-ball through the Leech point. Its cusps are of type det K = 3 (E6,
  family-blind) and det K = 27 with 18 roots and family lines X, Z, other. At a det-27 cusp I of
  F_k: k fixes I pointwise, K = I^perp / I is exactly A2 ⊕ A2 ⊕ A2 with theta = omega on each copy,
  and k permutes the three copies cyclically (it fixes the diagonal A2). Moving along F_k ⊗ C from
  the Leech point to the cusp, the family norms of front_b17 (Siegel theta of L_omega at tau = rho,
  split by the family translation along I) satisfy N_0 / Im T -> (2/sqrt3) Theta_{A2}(rho)^3 and
  sqrt(N_1/N_0) -> kappa 3 e^{-2 pi Im T/3}: the leading Fourier-Jacobi coefficient is the product
  of three identical A2 factors that k permutes.
* Q2. j(T) = 27 (1 + 8x)^3 / (x (1 - x)^3) with x = (Theta_{A2+w}/Theta_{A2})^3 (Borwein cubic
  theta identity): on the Wilson-line-free sub-ball the family ratio |y1/y0| is an algebraic
  function of the j-invariant of the 1/3-plane torus, |y1/y0| ≈ 3 |j|^{-1/3} for large Im T.
  The T-duality group of that sub-ball contains SL(2, Z)_T (integer automorphisms of the Narain
  lattice of the symmetric Z3 torus that commute with its rotation). The DKL threshold
  -log(Im T |eta(T)|^4) has its only stationary points in the fundamental domain at T = rho
  (minimum) and T = i (saddle), and the gaugino-condensation potential of Font-Ibanez-Lust-Quevedo
  type has its minimum at Im T = 1.23 (k = 3, literature value) or 1.31 (k = 1), or at the
  self-dual points when the dilaton F-term is turned on. None reaches Im T ≈ 2-3.5.
"""

from __future__ import annotations

import itertools
from functools import cache

import mpmath as mp
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from strings4d import front_b16 as b16
from strings4d import front_b17 as b17
from strings4d import front_b20 as b20
from strings4d.front_b7 import _left_kernel
from strings4d.leech import short_vectors

OMEGA = np.exp(2j * np.pi / 3)
RHO = b16.RHO
TRIVIAL = ((1, 0), (0, 1))


# ================================================================ Q1: the kernel Z3

@cache
def kernel_elements() -> tuple:
    """The internal elements of Stab(Leech) acting trivially on F_3^2 (front_b21: 48 of them)."""
    _, grp = b20.internal_stabilizer()
    return tuple(h for h in grp if b20.f3_action(h) == TRIVIAL)


def kernel_order_three() -> list:
    return [h for h in kernel_elements() if b20._order(h) == 3]


def fixed_lattice_data(h: np.ndarray) -> dict:
    """Rank, det and signature (positive, negative) of the lattice fixed by h."""
    d = b16.reduced_omega()
    f = b20.fixed_lattice(h)
    gram = f * d["g"] * f.T
    ev = np.linalg.eigvalsh(np.array(gram.tolist(), dtype=float))
    return {"rows": f, "rank": f.rows, "det": int(gram.det()),
            "signature": (int((ev > 0).sum()), int((ev < 0).sum()))}


def kernel_cusps(h: np.ndarray, bound: int = 20) -> dict:
    """Isotropic omega-lines of L_omega inside Fix(h), from vectors of Leech majorant <= bound:
    {(det K, roots of K, family line): [I rows, ...]}."""
    d = b16.reduced_omega()
    f = b20.fixed_lattice(h)
    gram, maj = f * d["g"] * f.T, f * (d["gl"] - d["gr"]) * f.T
    seen, out = set(), {}
    for v in short_vectors(maj.tolist(), bound):
        vm = sp.Matrix([v])
        if not any(v) or (vm * gram * vm.T)[0] != 0:
            continue
        vv = vm * f
        sat = _left_kernel(_left_kernel(sp.Matrix.vstack(vv, vv * d["t"]).T).T)
        key = tuple(sat.rref()[0])
        if key in seen:
            continue
        seen.add(key)
        typ = b16.cusp_type(sat) + (b16.line_name(b16.cusp_family_line(sat)),)
        out.setdefault(typ, []).append(sat)
    return out


def det27_cusp_structure(h: np.ndarray, i_rows: sp.Matrix) -> dict:
    """At a cusp I ⊂ Fix(h): K = I^perp / I with its Gram, the actions of h and theta on K, the
    root components of K and how h and theta permute them, whether h fixes I pointwise, and the
    gcd of <I, L_omega>."""
    d = b16.reduced_omega()
    g, t = d["g"], d["t"]
    hs = sp.Matrix(np.asarray(h).tolist())
    perp = _left_kernel(g * i_rows.T)
    c = i_rows * perp.T * (perp * perp.T).inv()
    _, _, v = smith_normal_decomp(c, domain=sp.ZZ)
    kb = v.inv()[2:, :] * perp
    full = sp.Matrix.vstack(i_rows, kb)
    fpinv = full.pinv()

    def on_k(m):
        co = (kb * m) * fpinv
        assert all(x.is_integer for x in co)
        return co[:, 2:]

    gram = kb * g * kb.T
    kk, tk = on_k(hs), on_k(t)
    cn = np.array(gram.tolist(), dtype=float)
    kn, tn = (np.array(x.tolist(), dtype=float) for x in (kk, tk))
    roots = [np.array(r, dtype=float) for r in short_vectors(gram.tolist(), 2)]
    roots = [r for r in roots if abs(r @ cn @ r - 2) < 1e-9]
    comps: list = []
    for r in roots:
        for cpt in comps:
            if any(abs(r @ cn @ s) > 1e-9 for s in cpt):
                cpt.append(r)
                break
        else:
            comps.append([r])

    def comp_of(x):
        return next(i for i, cpt in enumerate(comps) if any(np.allclose(x, s) for s in cpt))

    # root lattice of the components: index 1 in K iff K is exactly the root lattice
    basis = []
    for cpt in comps:
        r0 = cpt[0]
        basis += [r0, r0 @ tn]
    bm = sp.Matrix(np.rint(np.array(basis)).astype(int).tolist())
    return {"gram": gram, "det": int(gram.det()), "roots": len(roots),
            "components": [len(cpt) for cpt in comps],
            "root_index": abs(int(bm.det())) if bm.rows == bm.cols else None,
            "component_grams": [bm[2 * i:2 * i + 2, :] * gram * bm[2 * i:2 * i + 2, :].T
                                for i in range(len(comps))],
            "h_perm": [comp_of(cpt[0] @ kn) for cpt in comps],
            "theta_perm": [comp_of(cpt[0] @ tn) for cpt in comps],
            "h_fixed_rank_on_K": 6 - (kk - sp.eye(6)).rank(),
            "h_fixes_I": i_rows * hs == i_rows,
            "pairing_gcd": int(sp.gcd(list(i_rows * g)))}


def _omega_row(rows: np.ndarray) -> np.ndarray:
    """An omega-eigenvector x (x t = omega x) in the span of `rows`."""
    tn = np.array(b16.reduced_omega()["t"].tolist(), dtype=float)
    a = np.linalg.lstsq(rows.T, (rows @ tn).T, rcond=None)[0].T
    w, v = np.linalg.eig(a.T)
    return v[:, np.argmin(abs(w - OMEGA))] @ rows


def majorant_forms(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(q_L, q_R) on L_omega for the ball point spanned by the omega-vector z (B(z, z̄) < 0):
    q_R(x) = 2|B(x, z)|^2/|B(z, z̄)| (minus the right norm), q_L = x^2 + q_R."""
    gn = np.array(b16.reduced_omega()["g"].tolist(), dtype=float)
    n = (z @ gn @ np.conj(z)).real
    assert n < 0
    mz = gn @ z
    qr = 2 * np.real(np.outer(mz, np.conj(mz))) / abs(n)
    return gn + qr, qr


def path_to_cusp(i_rows: sp.Matrix, steps=(0, 1, 2, 4, 8, 16), bound: float = 13.0) -> list:
    """Move from the Leech point z0 (omega-vector of L_R) towards the cusp I along
    z = z0 + lambda e, e the omega-vector of I, lambda chosen so that |B(z, z̄)| grows linearly in
    s; z stays in Fix(k) ⊗ C for every k fixing L_R and I. Returns (s, height, N_0, N_1, N_2), the
    height being Im T = sqrt(det G), G^{-1} = the majorant on the frame basis of I."""
    gn = np.array(b16.reduced_omega()["g"].tolist(), dtype=float)
    z0 = _omega_row(np.array(b16.leech_point_splitting()["right"].tolist(), dtype=float))
    e_rows = b17.frame_basis(i_rows)
    en = np.array(e_rows.tolist(), dtype=float)
    e = _omega_row(en)
    c = z0 @ gn @ np.conj(e)
    n0 = abs((z0 @ gn @ np.conj(z0)).real)
    out = []
    for s in steps:
        z = z0 - s * c * n0 / abs(c) ** 2 * e      # lambda conj(c) real: B(z, z̄) = -n0 (1 + 2s)
        ql, qr = majorant_forms(z)
        height = float(1 / np.sqrt(np.linalg.det(en @ (ql + qr) @ en.T)))
        norms = b17.family_norms(b17.family_twined_sums(ql, qr, e_rows, bound, gn))
        out.append((s, height) + tuple(norms))
    return out


def a2_cube_constant() -> float:
    """(2/sqrt3) Theta_{A2}(rho)^3: the leading Fourier-Jacobi coefficient expected at a cusp with
    K = A2^3 (three identical factors)."""
    return float((2 / np.sqrt(3) * b16.a2_coset_theta(0, RHO, 14) ** 3).real)


def kappa_from_path(row) -> float:
    """kappa in sqrt(N1/N0) = kappa 3 e^{-2 pi h/3}."""
    _, h, n0, n1, _ = row
    return float(np.sqrt(n1 / n0) / (3 * np.exp(-2 * np.pi * h / 3)))


# ================================================================ Q2: the modulus T

def theta_ratio(t: complex) -> complex:
    """r(T) = Theta_{A2+w}(T) / Theta_{A2}(T) = y1/y0 on the Wilson-line-free sub-ball (Z frame)."""
    return b16.a2_coset_theta(1, t, 14) / b16.a2_coset_theta(0, t, 14)


def j_invariant(t: complex) -> complex:
    return complex(1728 * mp.kleinj(mp.mpc(t.real, t.imag)))


def j_from_ratio(r: complex) -> complex:
    """Borwein cubic identity: j = 27 (1 + 8x)^3 / (x (1 - x)^3), x = r^3."""
    x = r ** 3
    return 27 * (1 + 8 * x) ** 3 / (x * (1 - x) ** 3)


def ratio_from_j(j: float) -> float:
    """The real root r in (0, 1) of j_from_ratio(r) = j (j > 1728 real): |y1/y0| at T = i t."""
    from scipy.optimize import brentq
    return float(brentq(lambda r: np.log(j_from_ratio(r).real) - np.log(j), 1e-6, 0.36,
                        xtol=1e-15))


def eta(t: complex) -> complex:
    return complex(mp.eta(mp.mpc(t.real, t.imag)))


def e2(t: complex) -> complex:
    q = mp.exp(2j * mp.pi * mp.mpc(t.real, t.imag))
    return complex(1 - 24 * mp.nsum(lambda n: n * q ** n / (1 - q ** n), [1, mp.inf]))


def e2_hat(t: complex) -> complex:
    """Non-holomorphic weight-2 Eisenstein series E2 - 3/(pi Im T): d/dT log(Im T |eta|^4)
    = (pi i/6) E2_hat."""
    return e2(t) - 3 / (np.pi * t.imag)


def dkl_threshold(t: complex) -> float:
    """-log(Im T |eta(T)|^4): the T-dependence of the one-loop gauge thresholds from the sector
    that leaves the 1/3 plane untwisted (Dixon-Kaplunovsky-Louis), up to its beta coefficient."""
    return float(-np.log(t.imag * abs(eta(t)) ** 4))


def condensate_potential(t: complex, k: int = 1, lam: float = 0.0) -> float:
    """V/|h(S)|^2 for K = -k log(2 Im T), W = h(S) eta(T)^{-2k} (gaugino condensation with the
    modular-invariant threshold), plus a dilaton F-term lam = K^{SS̄}|D_S W|^2/|W|^2 >= 0:
    V = (2 Im T |eta|^4)^{-k} [(k pi^2 Im T^2/9)|E2_hat|^2 - 3 + lam]."""
    y = t.imag
    return float((2 * y * abs(eta(t)) ** 4) ** (-k)
                 * (k * np.pi ** 2 * y ** 2 / 9 * abs(e2_hat(t)) ** 2 - 3 + lam))


def minimum_in_fundamental_domain(fun, grid: int = 24) -> tuple[complex, float]:
    """Grid search over the standard fundamental domain (|Re T| <= 1/2, |T| >= 1, Im T <= 4),
    refined by a local scan."""
    best = (None, np.inf)
    for x in np.linspace(-0.5, 0.0, grid // 2 + 1):          # T -> -conj(T) symmetric
        for y in np.linspace(0.866, 4.0, grid * 3):
            t = complex(x, y)
            if abs(t) < 1 - 1e-12:
                continue
            v = fun(t)
            if v < best[1]:
                best = (t, v)
    t0 = best[0]
    for h in (0.02, 0.004, 0.0008):
        for dx, dy in itertools.product(np.linspace(-3 * h, 3 * h, 7), repeat=2):
            t = complex(min(max(t0.real + dx, -0.5), 0.0), max(t0.imag + dy, 0.8))
            if abs(t) < 1 - 1e-12:
                continue
            v = fun(t)
            if v < best[1]:
                best = (t, v)
        t0 = best[0]
    return best


def narain_duality_generators(t: complex = complex(0.2, 1.1)) -> dict:
    """Integer automorphisms of Gamma^{2,2} (Narain coordinates (n, w), form n.w, conventions of
    front_b16) that commute with its rotation theta_H: the B-shift (n, w) -> (n - eps w, w) and
    the inversion (n, w) -> (eps w, eps n). For each: isometry, commutes with theta_H, and the
    largest change of (p_L^2, p_R^2) between the lattice at T and its image at T + 1 resp. -1/T
    (zero: they realise T -> T + 1 and T -> -1/T, so SL(2, Z)_T acts on the sub-ball)."""
    th = b16.narain_theta_matrix()
    eps = np.array([[0.0, 1.0], [-1.0, 0.0]])
    z, one = np.zeros((2, 2)), np.eye(2)
    shift = np.block([[one, -eps], [z, one]])
    inv = np.block([[z, eps], [eps, z]])
    form = np.block([[z, one], [one, z]])
    v = b16._box(2, 4)
    out = {}
    for name, m, tp in (("shift", shift, t + 1), ("inversion", inv, -1 / t)):
        pl, pr = b16.narain_norms(v, t.imag / np.sqrt(3), t.real)
        pl2, pr2 = b16.narain_norms(v @ m.T, tp.imag / np.sqrt(3), tp.real)
        out[name] = {"isometry": bool(np.allclose(m.T @ form @ m, form)),
                     "commutes": bool(np.allclose(m @ th, th @ m)),
                     "integral": bool(np.allclose(m, np.rint(m))),
                     "moduli_map_error": float(max(np.abs(pl - pl2).max(),
                                                   np.abs(pr - pr2).max()))}
    return out


def family_norm_total(t: complex) -> float:
    """(2/sqrt3) Im T sum_j |Theta_{A2 + j w}(T)|^2 = Siegel theta of Gamma^{2,2}(T, rho) at rho
    (R1330): SL(2, Z)_T-invariant."""
    return float(2 / np.sqrt(3) * t.imag
                 * sum(abs(b16.a2_coset_theta(j, t, 14)) ** 2 for j in range(3)))


def required_j(height: float) -> float:
    """|j(i Im T)| at the heights of the PDG fits (R1356)."""
    return abs(j_invariant(1j * height))


def e2_hat_away_from_elliptic_points(radius: float = 0.08, grid: int = 30) -> float:
    """min |E2_hat| over a grid of the fundamental domain (Im T <= 3) at distance >= radius from
    T = i and T = rho: a positive value means the DKL threshold has no other stationary point
    there (E2_hat = 0 exactly at i and rho)."""
    best = np.inf
    for x in np.linspace(-0.5, 0.0, grid // 2 + 1):
        for y in np.linspace(0.866, 3.0, grid):
            t = complex(x, y)
            if abs(t) < 1 - 1e-12 or abs(t - 1j) < radius or abs(t - RHO) < radius:
                continue
            best = min(best, abs(e2_hat(t)))
    return float(best)
