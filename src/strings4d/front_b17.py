"""Front B-17: the left lattice at the Leech point is A2 (x) D4, the det-432 cusps of the 4-ball are
the symmetric Z3 torus of the 1/3 plane times a family-blind chiral lattice, and the family
couplings in every cusp frame (notes/front-b-17.md, R1340-R1347).

Setting as in strings4d.front_b16 (L_omega, rank 10, signature (8, 2), theta = omega on it).

What is checked here (exact sympy arithmetic for lattices, double precision for theta sums):

* Q1. The pure-left part L_L of L_omega at the Leech point is isometric to A2 (x) D4, with theta
  acting as (rotation of A2) (x) 1: an explicit basis of L_L with Gram kron(A2, D4) whose second
  half is theta of the first half. Hence (R1403) L_L is strongly 6-modular; its 3-partial dual is
  (1 - theta)^{-1} L_L, and the family glue vector lies there (a left fixed point of theta).
* Q3. At a cusp I of type det K = 432, L_omega = H ⊕ K exactly, H even unimodular of signature
  (2, 2) (the Narain lattice of the symmetric Z3 torus), K ≅ A2 ⊕ A2(2) ⊕ A2(2) (theta-equivariant).
  The translations (1 - theta)^{-1} H reach all 9 classes of the family Heisenberg group F_3^2 and
  those of K reach none: the families are the three fixed points of the torus H, K is family-blind.
* Q2. In Narain coordinates (n, w, k) of H ⊕ K with moduli (G, B, A) (torus metric, B field,
  Wilson lines), the Poisson resummation over the momenta n turns the Siegel theta at tau = rho into
  a sum over instanton numbers (m, w); the class c = (1, 2).m + (2, 1).w mod 3 splits it into three
  family norms N_j, equal to Theta_K(rho) (2/sqrt3) Im T |Theta_{A2 + j w}(T)|^2 when A = 0.
  Undoing the Poisson sum, N_j is a shifted-and-twined theta of L_omega (shift s delta, phase
  exp(-2 pi i <s delta, lambda>), delta a generator of (1 - theta)^{-1} I / I), computable at any
  point of the ball, the Leech point included.
"""

from __future__ import annotations

import itertools
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_b14 as f14
from strings4d import front_b16 as b16
from strings4d.front_b7 import _left_kernel
from strings4d.leech import short_vectors

RHO = b16.RHO
OMEGA = np.exp(2j * np.pi / 3)
A2 = sp.Matrix([[2, -1], [-1, 2]])
D4 = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
R_A2 = sp.Matrix([[0, 1], [-1, -1]])     # rows act on the right: a1 -> a2, a2 -> -a1 - a2
THETA_REF = sp.Matrix([[-1, -1], [1, 0]])  # theta on a cusp basis of I in the reference frame
FAMILY_SHIFT = (1, 2)    # delta = (1, 2)/3 . E generates (1 - theta)^{-1} I / I in that frame
FAMILY_PHASE = (2, 1)    # phase vector (2, 1)/3 . E = -delta mod I


# ------------------------------------------------------------------ Q1: L_L = A2 (x) D4

def left_theta() -> sp.Matrix:
    """theta on L_L in its basis (rows act on the right)."""
    s, d = b16.leech_point_splitting(), b16.reduced_omega()
    ll, g = s["left"], d["g"]
    return (ll * d["t"] * g * ll.T) * (ll * g * ll.T).inv()


@cache
def left_tensor_basis() -> sp.Matrix:
    """Rows (coordinates in the basis of L_L): v_i = image of a1 (x) d_i and theta v_i = image of
    a2 (x) d_i, found by backtracking over the 72 minimal vectors. Gram = kron(A2, D4)."""
    gram = b16.leech_point_splitting()["gram_left"]
    gn = np.array(gram.tolist(), dtype=float)
    xn = np.array(left_theta().tolist(), dtype=float)
    d4 = np.array(D4.tolist(), dtype=float)
    mins = [np.array(v, dtype=float) for v in short_vectors(gram.tolist(), 4)]
    mins = [v for v in mins if abs(v @ gn @ v - 4) < 1e-9]

    def rec(chosen):
        i = len(chosen)
        if i == 4:
            return chosen
        for v in mins:
            tv = v @ xn
            if all(v @ gn @ u == 2 * d4[i, j] and v @ gn @ (u @ xn) == -d4[i, j]
                   and tv @ gn @ u == -d4[i, j] for j, u in enumerate(chosen)):
                out = rec(chosen + [v])
                if out:
                    return out
        return None

    vs = rec([])
    rows = [list(map(int, v)) for v in vs] + [list(map(int, v @ xn)) for v in vs]
    return sp.Matrix(rows)


def left_is_a2_tensor_d4() -> dict:
    """Exact checks of the theta-equivariant isometry L_L ≅ A2 (x) D4."""
    v = left_tensor_basis()
    gram = b16.leech_point_splitting()["gram_left"]
    x = left_theta()
    tens = sp.kronecker_product(R_A2, sp.eye(4))
    return {"gram": v * gram * v.T == sp.kronecker_product(A2, D4),
            "unimodular_change": abs(v.det()) == 1,
            "equivariant": v * x == tens * v}


def glue_in_tensor_coordinates() -> sp.Matrix:
    """The left glue vector of the family classes in the A2 (x) D4 basis."""
    return b16.leech_point_splitting()["glue_left"] * left_tensor_basis().inv()


def three_dual_is_one_minus_theta_inverse() -> bool:
    """L_L^{#3} = L_L* ∩ (1/3) L_L equals (1 - theta)^{-1} L_L (both of index 81 over L_L)."""
    gram = b16.leech_point_splitting()["gram_left"]
    x = left_theta()
    gens = (sp.eye(8) - x).inv()          # rows: a basis of (1 - theta)^{-1} L_L
    in_dual = all(e.is_integer for e in gens * gram)
    in_third = all((3 * e).is_integer for e in gens)
    disc3 = sum(1 for e in sp.matrices.normalforms.smith_normal_form(gram, domain=sp.ZZ)
                .diagonal() if e % 3 == 0)
    return in_dual and in_third and abs((sp.eye(8) - x).det()) == 3 ** disc3


def glue_d4_class() -> tuple:
    """(1 - theta) glue, reduced to D4 / 3 D4 (a1 (x) d and a2 (x) d have the same class)."""
    z = glue_in_tensor_coordinates() * (sp.eye(8) - sp.kronecker_product(R_A2, sp.eye(4)))
    return tuple(int((z[i] + z[4 + i]) % 3) for i in range(4))


# ------------------------------------------------------------------ cusps: splitting

@cache
def cusp_lines(bound: int = 12) -> tuple:
    """(I rows, det K, roots of K, family line) for the isotropic lines in the window."""
    out = []
    for i_rows in b16.isotropic_lines(bound):
        out.append((i_rows,) + b16.cusp_type(i_rows)
                   + (b16.line_name(b16.cusp_family_line(i_rows)),))
    return tuple(out)


def frame_basis(i_rows: sp.Matrix) -> sp.Matrix:
    """Basis E of I with theta|_I = THETA_REF (E t = THETA_REF E)."""
    t = b16.reduced_omega()["t"]
    x = (i_rows * t) * i_rows.pinv()
    for p in itertools.product(range(-2, 3), repeat=4):
        pm = sp.Matrix(2, 2, list(p))
        if abs(pm.det()) == 1 and pm * x * pm.inv() == THETA_REF:
            return pm * i_rows
    raise ValueError("no reference frame")


def cusp_height(e_rows: sp.Matrix) -> float:
    """Im T of the Leech point in the frame of the cusp: sqrt(det G) with G^{-1} the Leech
    majorant Gram on the basis of I (the Narain torus metric)."""
    d = b16.reduced_omega()
    mi = np.array((e_rows * (d["gl"] - d["gr"]) * e_rows.T).tolist(), dtype=float)
    return float(1 / np.sqrt(np.linalg.det(mi)))


def split_cusp(e_rows: sp.Matrix) -> dict:
    """L_omega = H ⊕ K with H = span(E, W) unimodular, <E_a, W_b> = delta_ab, W isotropic."""
    d = b16.reduced_omega()
    g, t = d["g"], d["t"]
    for v in short_vectors((d["gl"] - d["gr"]).tolist(), 10):
        f0 = sp.Matrix.vstack(sp.Matrix([v]), sp.Matrix([v]) * t)
        p = e_rows * g * f0.T
        if abs(p.det()) == 1:
            break
    else:
        raise ValueError("I has no unimodular partner: not a det-432 cusp")
    w = p.inv().T * f0
    m = w * g * w.T
    x = sp.Matrix(2, 2, lambda i, j: m[i, j] if j > i else (m[i, i] / 2 if i == j else 0))
    w = w - x * e_rows
    h = sp.Matrix.vstack(e_rows, w)
    kb = _left_kernel(g * h.T)
    full = sp.Matrix.vstack(h, kb)
    return {"H": h, "K": kb, "full": full, "gram_H": h * g * h.T, "gram_K": kb * g * kb.T,
            "theta": full * t * full.inv()}


def leech_narain_moduli(split: dict) -> dict:
    """(G, B, A) of the Leech point in Narain coordinates (n, w, k) of H ⊕ K: p_R vanishes on
    L_L, p_R = n + (B - G - A^T C A/2) w - A^T C k."""
    ll = b16.leech_point_splitting()["left"]
    ann = _left_kernel((ll * split["full"].inv()).T)
    mf = ann[:, :2].inv() * ann
    c = split["gram_K"]
    mw, mk = mf[:, 2:4], mf[:, 4:]
    a = -c.inv() * mk.T
    return {"G": -(mw + mw.T) / 2 - a.T * c * a / 2, "B": (mw - mw.T) / 2, "A": a, "C": c}


def narain_grams(g, b, a, c) -> tuple[np.ndarray, np.ndarray]:
    """Left and right quadratic forms on (n, w, k) for torus metric g, B field b, Wilson lines a
    (6 x 2) and K Gram c: left = p_L^2/2 (G^-1) + p_K^2, right = p_R^2/2 (G^-1)."""
    g, b, a, c = (np.array(sp.Matrix(x).tolist(), dtype=float) for x in (g, b, a, c))
    gi = np.linalg.inv(g)
    base = np.hstack([np.eye(2), b - 0.5 * a.T @ c @ a, -a.T @ c])
    shift = np.hstack([np.zeros((2, 2)), g, np.zeros((2, 6))])
    pk = np.hstack([np.zeros((6, 2)), a, np.eye(6)])
    pl, pr = base + shift, base - shift
    return 0.5 * pl.T @ gi @ pl + pk.T @ c @ pk, 0.5 * pr.T @ gi @ pr


def family_twined_sums(ql: np.ndarray, qr: np.ndarray, e_rows=None, bound: float = 13.0,
                       ambient=None) -> list:
    """Z_s = sum_{lambda in L + s delta} exp(-2 pi i <s delta, lambda>) exp(i pi rho l_L -
    i pi conj(rho) l_R), s = 0, 1, 2. Coordinates: (n, w, k) when e_rows is None (delta = (1, 2)/3
    on n, phase on w), else L_omega coefficients with delta = (1, 2)/3 . E and Gram `ambient`."""
    out = []
    for s in range(3):
        if e_rows is None:
            delta = np.zeros(ql.shape[0])
            delta[:2] = s * np.array(FAMILY_SHIFT) / 3
            phase_vec = np.zeros(ql.shape[0])
            phase_vec[2:4] = s * np.array(FAMILY_PHASE) / 3
        else:
            en = np.array(e_rows.tolist(), dtype=float)
            delta = s * np.array(FAMILY_SHIFT) / 3 @ en
            phase_vec = ambient @ (s * np.array(FAMILY_PHASE) / 3 @ en)
        vs = np.array(short_vectors((ql + qr).tolist(), bound, center=list(-delta)),
                      dtype=float) + delta
        lsq = np.einsum("ij,jk,ik->i", vs, ql, vs)
        rsq = np.einsum("ij,jk,ik->i", vs, qr, vs)
        weight = np.exp(1j * np.pi * RHO * lsq - 1j * np.pi * np.conj(RHO) * rsq)
        out.append(complex((np.exp(2j * np.pi * vs @ phase_vec) * weight).sum()))
    return out


def family_norms(z: list) -> list:
    """N_j = (1/3) sum_s omega^{-s j} Z_s: family-j part of the Yukawa norm in the cusp frame."""
    return [sum(OMEGA ** (-s * j) * z[s] for s in range(3)).real / 3 for j in range(3)]


def leech_family_norms(e_rows: sp.Matrix, bound: float = 13.0) -> list:
    """N_j at the Leech point in the frame of the cusp with basis E (reference frame)."""
    d = b16.reduced_omega()
    ql = np.array(d["gl"].tolist(), dtype=float)
    qr = -np.array(d["gr"].tolist(), dtype=float)
    z = family_twined_sums(ql, qr, e_rows, bound, np.array(d["g"].tolist(), dtype=float))
    return family_norms(z)


def ratio(norms: list) -> float:
    """|y1/y0| = sqrt(N1/N0) in the cusp frame."""
    return float(np.sqrt(norms[1] / norms[0]))


# ------------------------------------------------------------------ the benchmark labels

def poisson_class_sums(g: float, b: float, labels=FAMILY_SHIFT + FAMILY_PHASE, n: int = 12):
    """Benchmark (K = 0, G = g [[2,1],[1,2]] in the reference frame, B = b eps): the Poisson dual
    sum over instanton numbers (m, w) of the Siegel theta at rho, split by c = labels.(m, w) mod 3.
    The labels (1, 2, 2, 1) give (2/sqrt3) Im T |Theta_{A2 + j w}(T)|^2 (R1343)."""
    gm = g * np.array([[2.0, 1.0], [1.0, 2.0]])
    bm = b * np.array([[0.0, 1.0], [-1.0, 0.0]])
    r = np.arange(-n, n + 1)
    mw = np.array(list(itertools.product(r, repeat=4)), dtype=float)
    m, w = mw[:, :2], mw[:, 2:]
    u, v = m - RHO * w, m - np.conj(RHO) * w
    ex = (-(np.pi / RHO.imag) * np.einsum("ij,jk,ik->i", u, gm, v)
          + 2j * np.pi * np.einsum("ij,jk,ik->i", m, bm, w))
    terms = np.sqrt(np.linalg.det(gm)) / RHO.imag * np.exp(ex)
    cls = (mw.astype(int) @ np.array(labels)) % 3
    return [complex(terms[cls == j].sum()) for j in range(3)]


def benchmark_family_norms(g: float, b: float) -> list:
    t = complex(b, np.sqrt(3) * g)
    return [2 / np.sqrt(3) * t.imag * abs(b16.a2_coset_theta(j, t)) ** 2 for j in range(3)]


# ------------------------------------------------------------------ Q3: what the cusp is

def k_is_a2_122(split: dict) -> bool:
    """K ≅ A2 ⊕ A2(2) ⊕ A2(2), theta-equivariantly (explicit basis v, theta v of norms 2, 4, 4)."""
    d = b16.reduced_omega()
    kb, c = split["K"], split["gram_K"]
    tk = (kb * d["t"] * d["g"] * kb.T) * c.inv()
    cn, tn = np.array(c.tolist(), dtype=float), np.array(tk.tolist(), dtype=float)
    vs = [np.array(v, dtype=float) for v in short_vectors(c.tolist(), 4)]
    r2 = [v for v in vs if abs(v @ cn @ v - 2) < 1e-9]
    r4 = [v for v in vs if abs(v @ cn @ v - 4) < 1e-9]
    target = sp.diag(A2, 2 * A2, 2 * A2)

    def orth(v, chosen):
        return all(abs(v @ cn @ u) < 1e-9 and abs((v @ tn) @ cn @ u) < 1e-9 for u in chosen)

    for v1 in r2:
        base = [v1, v1 @ tn]
        for v3 in (v for v in r4 if orth(v, base)):
            b2 = base + [v3, v3 @ tn]
            for v5 in (v for v in r4 if orth(v, b2)):
                rows = np.array(b2 + [v5, v5 @ tn])
                vm = sp.Matrix(np.round(rows).astype(int).tolist())
                if abs(vm.det()) == 1 and vm * c * vm.T == target:
                    return True
    return False


def heisenberg_reach(rows: sp.Matrix) -> int:
    """Number of family Heisenberg classes (F_3^2, R1311) reached by (1 - theta)^{-1} span(rows)."""
    d = b16.reduced_omega()
    inv = (sp.eye(10) - d["t"]).inv()
    gens = [(rows.row(k) * inv) * d["lo"] for k in range(rows.rows)]
    zero = sp.zeros(1, gens[0].cols)
    return len({f14.heisenberg_class(sum((c * v for c, v in zip(cs, gens, strict=True)), zero))
                for cs in itertools.product(range(3), repeat=len(gens))})


def hierarchy_height(ratio_target: float, kappa: float) -> float:
    """Im T at which kappa 3 e^{-2 pi t/3} = ratio_target."""
    return float(3 / (2 * np.pi) * np.log(3 * kappa / ratio_target))


def instanton_family_norms(g, b, a, c, n: int = 6, cut: float = 40.0) -> list:
    """The same N_j as an explicit sum over instanton numbers (m, w) (Poisson dual of the
    momenta; the Fourier-Jacobi expansion at the cusp):
    N_j = sqrt(det G)/Im rho sum_{c(m,w) = j} exp(-pi/Im rho (m - rho w)G(m - conj(rho) w)
          + 2 pi i m.B.w - i pi m.A^T C A.w) Theta_K[A w](rho; A m),
    Theta_K[mu](rho; nu) = sum_k exp(i pi rho (k + mu)C(k + mu) - 2 pi i k.C.nu),
    c(m, w) = (1, 2).m + (2, 1).w mod 3. With A = 0 it is Theta_K(rho) (2/sqrt3) Im T
    |Theta_{A2+jw}(T)|^2."""
    g, b, a, c = (np.array(sp.Matrix(x).tolist(), dtype=float) for x in (g, b, a, c))
    out = np.zeros(3, dtype=complex)
    labels = np.array(FAMILY_SHIFT + FAMILY_PHASE)
    for mw in itertools.product(range(-n, n + 1), repeat=4):
        m, w = np.array(mw[:2], dtype=float), np.array(mw[2:], dtype=float)
        pre = (-(np.pi / RHO.imag) * ((m - RHO * w) @ g @ (m - np.conj(RHO) * w))
               + 2j * np.pi * m @ b @ w - 1j * np.pi * m @ a.T @ c @ a @ w)
        if pre.real < -cut:
            continue
        mu, nu = a @ w, a @ m
        ks = np.array(short_vectors(c.tolist(), 16, center=list(-mu)), dtype=float)
        sh = ks + mu
        th = np.exp(1j * np.pi * RHO * np.einsum("ij,jk,ik->i", sh, c, sh)
                    - 2j * np.pi * ks @ c @ nu).sum()
        pref = np.sqrt(np.linalg.det(g)) / RHO.imag
        out[int(np.array(mw) @ labels) % 3] += pref * np.exp(pre) * th
    return [complex(x) for x in out]
