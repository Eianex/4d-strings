"""Front B-20: the stabilizer of the Leech point in the omega-block, its Weil action on the three
families, the Hesse criterion for a massless family, the exact Wilson-line factor kappa, and what
Im T the measured mass ratios need (notes/front-b-20.md, R1350-R1357).

Setting as in strings4d.front_b16/front_b17: L_omega (rank 10, signature (8, 2), theta = omega
on it), the Leech point L_omega ⊃ L_L ⊕ L_R (index 3, L_L ≅ A2 (x) D4, L_R = A2(-1)), and the
family Heisenberg group F_3^2 with lines X (= T_w), Z, XZ, XZ^2 (front_b14/front_b16).

What is checked here:

* R1350. Stab(Leech) in U(L_omega) (theta-commuting isometries preserving L_L and L_R) has order
  864 = 3456 * 6 / 24: the 3456 unitary automorphisms of L_L times the 6 units on L_R, glued.
  The elements of C_Co0(6A) fixing the spacetime plane K pointwise (48 automorphisms of
  Lambda^g = A2 (x) D4, times <g>: 288 elements) restrict to 144 elements of it. On F_3^2 the
  internal ones act through Z3 = {X -> X, Z -> X^c Z}; the whole stabilizer through Z6 (with -1).
  So the Leech point fixes the X line and permutes Z, XZ, XZ^2 (and maps Z-line cusps to
  XZ/XZ^2-line cusps of the same height, X-line cusps to X-line cusps).
* R1351. The Weil lift U of the transvection acts on the 3-dim space of Heisenberg-invariant
  Yukawa tensors Y_abc = y_{b-a} delta(a + b + c = 0) with eigenspaces <(1, 1, 1)> and
  {sum y = 0}; with the inversion (y_j -> y_{-j}) the symmetric Yukawa vectors are (1, 1, 1),
  (2, -1, -1) (and (0, 1, -1) if the inversion acts by -1): |y1/y0| = 1, 1/2 (or y0 = 0).
* R1352. Hesse criterion (exact):
  det M = h0 h1 h2 (y0^3 + y1^3 + y2^3) - y0 y1 y2 (h0^3 + h1^3 + h2^3)
  for M[f1, f2] = y[f2 - f1] h[-f1 - f2]. Every Z3-symmetric vector lies on the singular Hesse
  cubic x0^3 + x1^3 + x2^3 = 3 x0 x1 x2, so any Z3-symmetric Higgs at the Leech point leaves at
  least one family massless; y = h = (1, 1, 1) is the democratic rank-1 texture.
* R1354. kappa: in the limit G -> lambda G, kappa^2 = (1/9) sum over the 9 leading instantons of
  their K-theta factors; the 3 with w = 0 carry a character-twisted Theta_K (about 1.03-1.04),
  the 6 with w != 0 are shifted by fractional Wilson lines A w (about -0.02). kappa = 0.574698,
  0.577301, 0.584131 in the three frames: 1/sqrt3 + O(e^{-pi sqrt3}), not exactly.
* R1355. Internal order-3 elements fix either the Leech point alone (fixed lattice rank 2) or a
  disc (fixed lattice rank 4, det 81, signature (2, 2)) whose cusps are all family-blind
  (det K = 48, 24 roots, family line "none").
* R1356. PDG mass ratios: Im T for one ratio with a Z-localised Higgs, and a two-parameter fit
  (Im T, Higgs admixture eta) for both ratios of a sector.
"""

from __future__ import annotations

import itertools
from collections import Counter
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_b12 as f12
from strings4d import front_b14 as f14
from strings4d import front_b15 as f15
from strings4d import front_b16 as b16
from strings4d import front_b17 as b17
from strings4d import leech as lch
from strings4d.front_b7 import _left_kernel
from strings4d.leech import short_vectors

OMEGA = np.exp(2j * np.pi / 3)
RHO = b16.RHO
UNITS_A2 = [np.linalg.matrix_power(np.array([[-1, -1], [1, 0]]), k) * s
            for k in range(3) for s in (1, -1)]      # the 6 theta-commuting automorphisms of A2

# PDG 2024 (S. Navas et al., Particle Data Group, Phys. Rev. D 110 (2024) 030001), in MeV.
# Charged leptons: pole masses. Up quarks: m_u = MSbar at 2 GeV, m_c = MSbar m_c(m_c),
# m_t = direct measurements. The quark ratios mix scales (see the note).
PDG_LEPTONS = {"e": 0.51099895, "mu": 105.6583755, "tau": 1776.93}
PDG_UP = {"u": 2.16, "c": 1273.0, "t": 172570.0}


# ================================================================ R1350: the stabilizer

def _order(h: np.ndarray) -> int:
    p, k = h.copy(), 1
    while not (p == np.eye(len(h), dtype=p.dtype)).all():
        p, k = p @ h, k + 1
    return k


@cache
def left_unitary_automorphisms() -> tuple:
    """The theta-commuting automorphisms of L_L (L_L basis, rows act on the right): images of
    the tensor basis v_1..v_4 (A2 (x) D4, front_b17) among the 72 minimal vectors."""
    gram = b16.leech_point_splitting()["gram_left"]
    gn = np.array(gram.tolist(), dtype=float)
    xn = np.array(b17.left_theta().tolist(), dtype=float)
    vb = np.array(b17.left_tensor_basis().tolist(), dtype=float)
    mins = [np.array(v, dtype=float) for v in short_vectors(gram.tolist(), 4)]
    mins = [v for v in mins if abs(v @ gn @ v - 4) < 1e-9]
    out = []

    def rec(ch):
        i = len(ch)
        if i == 4:
            img = np.array(ch + [v @ xn for v in ch])
            out.append(np.rint(np.linalg.solve(vb, img)).astype(np.int64))
            return
        for v in mins:
            if all(abs(v @ gn @ u - vb[i] @ gn @ vb[j]) < 1e-9
                   and abs(v @ gn @ (u @ xn) - vb[i] @ gn @ (vb[j] @ xn)) < 1e-9
                   and abs((v @ xn) @ gn @ u - (vb[i] @ xn) @ gn @ vb[j]) < 1e-9
                   for j, u in enumerate(ch)):
                rec(ch + [v])

    rec([])
    return tuple(out)


def _block_to_omega(ml: np.ndarray, mr: np.ndarray):
    """(h_L, h_R) on L_L ⊕ L_R as a matrix on L_omega coordinates, or None if not integral."""
    s = b16.leech_point_splitting()
    sub = np.array(sp.Matrix.vstack(s["left"], s["right"]).tolist(), dtype=float)
    b = np.zeros((10, 10))
    b[:8, :8], b[8:, 8:] = ml, mr
    h = np.linalg.solve(sub, b @ sub)
    if not np.allclose(h, np.rint(h), atol=1e-9):
        return None
    return np.rint(h).astype(np.int64)


@cache
def leech_stabilizer() -> tuple:
    """Stab(Leech point) in U(L_omega): theta-commuting isometries preserving L_L and L_R."""
    d = b16.reduced_omega()
    gn = np.array(d["g"].tolist(), dtype=np.int64)
    tn = np.array(d["t"].tolist(), dtype=np.int64)
    out = []
    for ml in left_unitary_automorphisms():
        for mr in UNITS_A2:
            h = _block_to_omega(ml, mr)
            if h is not None:
                assert (h @ gn @ h.T == gn).all() and (h @ tn == tn @ h).all()
                out.append(h)
    return tuple(out)


@cache
def internal_stabilizer() -> tuple:
    """Restrictions to L_omega of the elements of C_Co0(6A) fixing the spacetime plane K
    pointwise (extended by 1 on the right lattice N, they are automorphisms of Gamma commuting with
    theta; h_R = 1 on L_R). Returns (number of automorphisms of Lambda^g fixing K, distinct
    restrictions)."""
    c = f15.centralizer_6a()
    m = f12.leech_model(f12.CHIRAL)
    fx = np.array(c.fixed, dtype=float)
    kk = np.array(sp.Matrix.vstack(m.ku, m.kw).tolist(), dtype=float)
    kc = np.rint(kk @ np.linalg.pinv(fx))
    assert np.allclose(kc @ fx, kk)
    fix_k = [a for a in f15.fixed_automorphisms(c.gram_fixed) if np.allclose(kc @ a, kc)]
    d, s = b16.reduced_omega(), b16.leech_point_splitting()
    llx = np.array((s["left"] * d["lo"]).tolist(), dtype=float)
    assert np.allclose(llx[:, 24:], 0)
    llx = llx[:, :24]
    p = np.array(lch._perm_matrix(lch.ELEMENT_6A).tolist(), dtype=float)
    out = {}
    for a in fix_k:
        h = np.array(c.matrix(c.extensions(a, limit=1)[0]).tolist(), dtype=float)
        for j in range(6):
            img = llx @ h @ np.linalg.matrix_power(p, j)
            co = np.linalg.lstsq(llx.T, img.T, rcond=None)[0].T
            assert np.allclose(co @ llx, img)
            w = _block_to_omega(np.rint(co), np.eye(2))
            assert w is not None
            out[w.tobytes()] = w
    return len(fix_k), tuple(out.values())


# ------------------------------------------------------------------ action on F_3^2

@cache
def _heisenberg_data() -> dict:
    d = b16.reduced_omega()
    m = f12.leech_model(f12.CHIRAL)
    q1 = f12.moving_lattice(f12.CHIRAL, 1)
    pm = d["lo"] * m.form * q1.T
    inv = (sp.eye(10) - d["t"]).inv()
    gens = [inv.row(i) for i in range(10)]
    x = f14.heisenberg_class(f12.delta_w())
    z = f14.heisenberg_class(f14.z_generator())
    lab = {tuple((a * p + b * q) % 1 for p, q in zip(x, z, strict=True)): (a, b)
           for a in range(3) for b in range(3)}

    def cls(r):
        return lab[tuple(e % 1 for e in r * pm)]

    labels = [cls(r) for r in gens]
    ix = labels.index((1, 0))
    iz = next(i for i, lb in enumerate(labels) if lb[0] == 0 and lb[1] != 0)
    return {"cls": cls, "gens": gens, "ix": ix, "iz": iz, "zinv": pow(labels[iz][1], -1, 3)}


def f3_action(h: np.ndarray) -> tuple:
    """((images of X), (image of Z)) in (X, Z) labels: label(delta h) = label(delta) A over F_3."""
    hd = _heisenberg_data()
    hs = sp.Matrix(np.asarray(h).tolist())
    a = hd["cls"](hd["gens"][hd["ix"]] * hs)
    b = hd["cls"](hd["gens"][hd["iz"]] * hs)
    return (tuple(a), ((b[0] * hd["zinv"]) % 3, (b[1] * hd["zinv"]) % 3))


def f3_image(group) -> Counter:
    return Counter(f3_action(h) for h in group)


def cusp_permutation_summary(h: np.ndarray, bound: int = 12) -> Counter:
    """Counter of (det K, family line of I, family line of h I, height of I) over the cusp lines
    of the window (det-432 ones with their Leech height)."""
    lines = b17.cusp_lines(bound)
    keyed = {tuple(i.rref()[0]): n for n, (i, *_r) in enumerate(lines)}
    hs = sp.Matrix(h.tolist())
    out = Counter()
    for i_rows, det, _, line in lines:
        img = lines[keyed[tuple((i_rows * hs).rref()[0])]]
        ht = round(b17.cusp_height(b17.frame_basis(i_rows)), 4) if det == 432 else None
        out[(det, line, img[3], ht)] += 1
    return out


def order_three_transvections() -> list:
    """Internal stabilizer elements of order 3 acting on F_3^2 as a nontrivial transvection."""
    _, grp = internal_stabilizer()
    return [h for h in grp if _order(h) == 3 and f3_action(h) != ((1, 0), (0, 1))]


def fixed_lattice(h: np.ndarray) -> sp.Matrix:
    """Rows (L_omega coordinates) of the lattice of vectors fixed by h."""
    return _left_kernel(sp.Matrix(h.tolist()) - sp.eye(10))


def fixed_disc_cusps(h: np.ndarray, bound: int = 60) -> Counter:
    """Types (det K, roots, family line) of the isotropic omega-lines inside the fixed lattice of h
    (the cusps of the fixed disc), from vectors of Leech majorant <= bound."""
    d = b16.reduced_omega()
    f = fixed_lattice(h)
    gram, maj = f * d["g"] * f.T, f * (d["gl"] - d["gr"]) * f.T
    seen, out = set(), Counter()
    for v in short_vectors(maj.tolist(), bound):
        vm = sp.Matrix([v])
        if not any(v) or (vm * gram * vm.T)[0] != 0:
            continue
        vv = vm * f
        sat = _left_kernel(_left_kernel(sp.Matrix.vstack(vv, vv * d["t"]).T).T)
        key = tuple(sat.rref()[0])
        if key not in seen:
            seen.add(key)
            out[b16.cusp_type(sat) + (b16.line_name(b16.cusp_family_line(sat)),)] += 1
    return out


# ================================================================ R1351: Weil action on y

HEIS_X = np.roll(np.eye(3), 1, axis=0)
HEIS_Z = np.diag([OMEGA ** f for f in range(3)])


def weil_lift(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """U with U X U^-1 ∝ a and U Z U^-1 ∝ b (unique up to a scalar), det U = 1."""
    for ca, cb in itertools.product(range(3), repeat=2):
        rows = [np.kron(np.eye(3), p.T) - OMEGA ** c * np.kron(q, np.eye(3))
                for p, q, c in ((HEIS_X, a, ca), (HEIS_Z, b, cb))]
        _, s, vh = np.linalg.svd(np.vstack(rows))
        if s[-1] < 1e-9:
            u = vh[-1].conj().reshape(3, 3)
            return u / np.linalg.det(u) ** (1 / 3)
    raise ValueError("no lift")


def yukawa_tensor(y) -> np.ndarray:
    t = np.zeros((3, 3, 3), dtype=complex)
    for a, b in itertools.product(range(3), repeat=2):
        t[a, b, (-a - b) % 3] = y[(b - a) % 3]
    return t


def action_on_yukawa(u: np.ndarray) -> np.ndarray:
    """3 x 3 matrix of U (x) U (x) U on the Heisenberg-invariant tensors (coordinates y)."""
    cols = []
    for e in np.eye(3):
        t = np.einsum("ai,bj,ck,ijk->abc", u, u, u, yukawa_tensor(e))
        col = [t[0, j, (-j) % 3] for j in range(3)]
        assert np.allclose(t, yukawa_tensor(col))
        cols.append(col)
    return np.array(cols).T


def transvection_eigenspaces() -> dict:
    """Eigenspaces of the Weil transvection (X -> X, Z -> XZ) on y, as {rounded eigenvalue:
    orthonormal basis columns}."""
    m = action_on_yukawa(weil_lift(HEIS_X, HEIS_X @ HEIS_Z))
    w, v = np.linalg.eig(m)
    out: dict = {}
    for k in range(3):
        out.setdefault(complex(np.round(w[k], 9)), []).append(v[:, k])
    return {k: np.array(x).T for k, x in out.items()}


def benchmark_elliptic_yukawa() -> np.ndarray:
    """y_j = Theta_{A2 + j w}(T) at T = rho - 1 (the order-3 elliptic point of Gamma(3) whose
    stabilizer fixes the X cusp 0), normalized to y0 = 1: exactly (1, -1/2, -1/2)."""
    y = np.array([b16.a2_coset_theta(j, RHO - 1, 14) for j in range(3)])
    return y / y[0]


# ================================================================ R1352: Hesse criterion

def mass_matrix(y, h) -> np.ndarray:
    return np.array([[y[(f2 - f1) % 3] * h[(-f1 - f2) % 3] for f2 in range(3)]
                     for f1 in range(3)])


def mass_ratios(y, h) -> np.ndarray:
    s = np.linalg.svd(mass_matrix(y, h), compute_uv=False)
    return s / s[0]


def hesse_determinant_identity() -> bool:
    ys, hs = sp.symbols("y0:3"), sp.symbols("h0:3")
    m = sp.Matrix(3, 3, lambda a, b: ys[(b - a) % 3] * hs[(-a - b) % 3])
    rhs = hs[0] * hs[1] * hs[2] * sum(x**3 for x in ys) - ys[0] * ys[1] * ys[2] * sum(
        x**3 for x in hs)
    return sp.expand(m.det() - rhs) == 0


def hesse_cubic(x) -> complex:
    """x0^3 + x1^3 + x2^3 - 3 x0 x1 x2 (the singular member mu = 3 of the Hesse pencil)."""
    return complex(x[0] ** 3 + x[1] ** 3 + x[2] ** 3 - 3 * x[0] * x[1] * x[2])


# ================================================================ R1354: kappa exactly

def _k_factor(a, cm, mu, nu) -> complex:
    ks = np.array(short_vectors(cm.tolist(), 20, center=list(-mu)), dtype=float)
    sh = ks + mu
    return complex(np.exp(1j * np.pi * RHO * np.einsum("ij,jk,ik->i", sh, cm, sh)
                          - 2j * np.pi * ks @ cm @ nu).sum())


def kappa_limit(e_rows: sp.Matrix) -> dict:
    """lim_{lambda -> inf} of the ratio (with / without Wilson lines) of |y1/y0| along G -> lambda G
    at the Leech (B, A): kappa^2 = (1/n) sum over the n leading class-1 instantons (m, w) of
    Theta_K[A w](rho; A m) exp(2 pi i m.B.w - i pi m.A^T C A.w) / Theta_K(rho)."""
    s = b17.split_cusp(e_rows)
    mod = b17.leech_narain_moduli(s)
    g, b, a, cm = (np.array(mod[k].tolist(), dtype=float) for k in ("G", "B", "A", "C"))
    th0 = _k_factor(a, cm, np.zeros(6), np.zeros(6))
    rows = []
    for mw in itertools.product(range(-3, 4), repeat=4):
        m, w = np.array(mw[:2], dtype=float), np.array(mw[2:], dtype=float)
        if int(np.array(mw) @ np.array(b17.FAMILY_SHIFT + b17.FAMILY_PHASE)) % 3 == 1:
            rows.append((float(((m - RHO * w) @ g @ (m - np.conj(RHO) * w)).real), m, w))
    amin = min(r[0] for r in rows)
    lead = [(m, w) for act, m, w in rows if abs(act - amin) < 1e-9]
    winding, momentum = [], []
    for m, w in lead:
        ph = np.exp(2j * np.pi * m @ b @ w - 1j * np.pi * m @ a.T @ cm @ a @ w)
        kf = _k_factor(a, cm, a @ w, a @ m) * ph / th0
        (winding if w.any() else momentum).append(kf)
    k2 = (sum(winding) + sum(momentum)) / len(lead)
    return {"n": len(lead), "momentum": momentum, "winding": winding, "kappa2": k2,
            "kappa": float(np.sqrt(abs(k2)))}


# ================================================================ R1356: PDG

def benchmark_yukawa(t: float, b: float = 0.0) -> np.ndarray:
    return np.array([b16.a2_coset_theta(j, complex(b, t), 14) for j in range(3)])


def height_for_ratio(r: float) -> float:
    """Im T (B = 0, no Wilson lines) with |Theta_{A2+w}/Theta_{A2}|(i t) = r (Z-localized Higgs:
    masses (|y0|, |y1|, |y1|), so r = m_light/m_heavy)."""
    from scipy.optimize import brentq
    return float(brentq(lambda t: abs(benchmark_yukawa(t)[1] / benchmark_yukawa(t)[0]) - r,
                        0.3, 20.0))


def fit_height_and_higgs(m1: float, m2: float, m3: float, guess=(2.0, 0.01)) -> tuple:
    """(Im T, eta) with Higgs h = (1, eta, eta) (Z-localized plus a P-even admixture) reproducing
    m1/m3 and m2/m3 (B = 0, no Wilson lines)."""
    from scipy.optimize import fsolve

    def f(p):
        s = mass_ratios(benchmark_yukawa(p[0]), np.array([1.0, p[1], p[1]]))
        return [np.log(s[1] / (m2 / m3)), np.log(s[2] / (m1 / m3))]

    sol, _, ier, _ = fsolve(f, guess, full_output=True)
    assert ier == 1
    return float(sol[0]), float(sol[1])
