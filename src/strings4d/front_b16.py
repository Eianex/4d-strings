"""Front B-16: the family Yukawa couplings of the Leech model (6A | Z6-II) as functions on the
complex 4-ball of the omega-block, its cusps, and what the symmetric points do
(notes/front-b-16.md, R1330-R1337).

Setting as in strings4d.front_b14: L_omega = Gamma ∩ ker(theta^2 + theta + 1), rank 10, signature
(8, 2); theta acts on it as a primitive cube root of unity, so it is a Z[omega]-lattice of
Hermitian signature (4, 1) and its theta-invariant majorants form the ball B^4 (R1323).

What is checked here:

* Benchmark (symmetric Z3 plane, Narain Gamma^{2,2}(T, U = rho)): the Siegel theta of the whole
  Narain lattice at the worldsheet point tau = rho = e^{2 pi i/3} equals
  (2/sqrt3) Im T sum_j |Theta_{A2 + j w}(T)|^2 exactly. So the norm of the classical Yukawa vector
  is a Siegel theta of the omega-block evaluated at the CM point rho (the covering curve of a
  sphere with three Z3 branch points is the elliptic curve E_rho). No coset refinement of the
  same sum gives the individual |y_j|^2 (dead end): the components are frame dependent.
* The four Higgs directions (eigenbases of the four lines Z, X, XZ, XZ^2 of F_3^2) correspond to
  the four cusps of Gamma(3) (infinity, 0, -1, 1): each texture becomes rank one at its own cusp
  and nowhere else; at tau = i and tau = rho the ratios are algebraic and O(1).
* Leech point: L_omega contains L_L ⊕ A2(-1) with index 3, L_L of rank 8, det 1296 = 6^4, minimum
  4 with 72 minimal vectors (same counts as A2 ⊗ D4). The Siegel theta at the Leech point
  splits into three glue classes, one per fixed-point class of the 1/3 plane.
* Cusps of B^4: isotropic Z[omega]-lines I of L_omega; the definite lattice K = I^perp/I (rank 6)
  and the line l_I of F_3^2 reached by the translations along I.
"""

from __future__ import annotations

import itertools
from collections import Counter
from functools import cache

import mpmath as mp
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from strings4d import front_b12 as f12
from strings4d import front_b14 as f14
from strings4d.front_b7 import _left_kernel
from strings4d.leech import lll_gram, short_vectors

CHIRAL = f12.CHIRAL
A2 = np.array([[2.0, -1.0], [-1.0, 2.0]])
RHO = complex(-0.5, np.sqrt(3) / 2)

# ------------------------------------------------------------------ benchmark: Narain Z3 plane

_S1 = np.array([[-1, 1], [0, 1]])
_S2 = np.array([[1, 0], [1, -1]])
R3 = _S1 @ _S2   # order-3 rotation of A2 in simple-root coordinates (columns)


def narain_theta_matrix() -> np.ndarray:
    """theta on Narain coordinates (n, w): (R^{-T} n, R w); preserves Gamma^{2,2}(G = g A2, B)."""
    z = np.zeros((2, 2))
    return np.block([[np.linalg.inv(R3).T, z], [z, R3]])


def narain_norms(v: np.ndarray, g: float, b: float) -> tuple[np.ndarray, np.ndarray]:
    """(p_L^2, p_R^2) of rows v = (n, w): p_{L,R} = e^{-T}(n + (B ± G) w)/sqrt2, G = g A2,
    B = b eps. Then p_L^2 - p_R^2 = 2 n.w (even, self-dual) and T = b + i g sqrt3."""
    gm, bm = g * A2, b * np.array([[0.0, 1.0], [-1.0, 0.0]])
    gi = np.linalg.inv(gm)
    n, w = v[:, :2], v[:, 2:]
    a, c = n + w @ (bm + gm).T, n + w @ (bm - gm).T
    return np.einsum("ij,jk,ik->i", a, gi, a) / 2, np.einsum("ij,jk,ik->i", c, gi, c) / 2


@cache
def _box(n: int, dim: int) -> np.ndarray:
    return np.array(list(itertools.product(range(-n, n + 1), repeat=dim)), dtype=float)


def benchmark_siegel(tau: complex, g: float, b: float, shift=(0, 0, 0, 0), sub=None,
                     n: int = 7) -> complex:
    """sum over lambda in Gamma^{2,2} + shift (optionally only lambda ≡ sub mod (1 - theta)Gamma)
    of exp(i pi tau p_L^2 - i pi conj(tau) p_R^2)."""
    v = _box(n, 4) + np.array(shift, dtype=float)
    if sub is not None:
        coeff = v @ np.linalg.inv(np.eye(4) - narain_theta_matrix()).T
        key = np.round((coeff % 1) * 3).astype(int) % 3
        v = v[np.all(key == np.array(sub), axis=1)]
    pl, pr = narain_norms(v, g, b)
    return complex(np.exp(1j * np.pi * tau * pl - 1j * np.pi * np.conj(tau) * pr).sum())


def a2_coset_theta(j: int, tau: complex, n: int = 10) -> complex:
    """Theta_{A2 + j w}(tau) = sum_{v in A2 + j w} e^{i pi tau v^2}, w = (2/3, 1/3)."""
    v = _box(n, 2) + np.array([(2 * j % 3) / 3, (j % 3) / 3])
    return complex(np.exp(1j * np.pi * tau * np.einsum("ij,jk,ik->i", v, A2, v)).sum())


def triality_ratio(g: float, b: float) -> float:
    """Siegel(Gamma^{2,2}; tau = rho) / (Im T sum_j |Theta_{A2+jw}(T)|^2), T = b + i g sqrt3.
    Equal to 2/sqrt3 for every (g, b) (R1330)."""
    t = complex(b, g * np.sqrt(3))
    norm = sum(abs(a2_coset_theta(j, t)) ** 2 for j in range(3))
    return (benchmark_siegel(RHO, g, b) / (t.imag * norm)).real


def coset_refinement_residual(sub, points: int = 12, seed: int = 1) -> float:
    """Least-squares residual of fitting the (1 - theta)-coset Siegel sum (class `sub` of
    Gamma/(1 - theta)Gamma) by the nine products Theta_j conj(Theta_k)(T) times (2/sqrt3) Im T.
    The whole lattice Gamma fits exactly (R1330); every class of the sublattice (1 - theta)Gamma,
    the trivial one included, leaves a residual of order 1e-2 (dead end R1333)."""
    rng = np.random.default_rng(seed)
    rows, rhs = [], []
    for _ in range(points):
        g, b = 0.4 + rng.random(), rng.random() - 0.5
        t = complex(b, g * np.sqrt(3))
        th = [a2_coset_theta(j, t) for j in range(3)]
        rows.append([th[j] * np.conj(th[k]) for j in range(3) for k in range(3)])
        rhs.append(benchmark_siegel(RHO, g, b, sub=sub) / (2 / np.sqrt(3) * t.imag))
    am, y = np.array(rows), np.array(rhs)
    sol = np.linalg.lstsq(am, y, rcond=None)[0]
    return float(np.abs(am @ sol - y).max())


# ------------------------------------------------------------------ the four Higgs directions

_OM = np.exp(2j * np.pi / 3)
HEIS = {"Z": np.diag([_OM ** f for f in range(3)]), "X": np.roll(np.eye(3), 1, axis=0)}
HEIS["XZ"] = HEIS["X"] @ HEIS["Z"]
HEIS["XZ2"] = HEIS["X"] @ HEIS["Z"] @ HEIS["Z"]


def texture_ratios(y, line: str) -> tuple[float, float]:
    """(m2/m1, m3/m1) for the Higgs vev along an eigenvector of the Heisenberg line `line`
    (Z: localized at a fixed point; X: T_w-symmetric; XZ, XZ2: the other two mutually unbiased
    bases), with M[f1, f2] = sum_f3 y[f2 - f1] delta(f1 + f2 + f3 = 0) h[f3] (s = 0, R1321)."""
    _, vec = np.linalg.eig(HEIS[line])
    h = vec[:, 0]
    m = np.zeros((3, 3), dtype=complex)
    for f1, f2 in itertools.product(range(3), repeat=2):
        m[f1, f2] = y[(f2 - f1) % 3] * h[(-f1 - f2) % 3]
    s = np.linalg.svd(m, compute_uv=False)
    return float(s[1] / s[0]), float(s[2] / s[0])


def benchmark_textures(tau: complex) -> dict:
    y = [a2_coset_theta(j, tau, n=14) for j in range(3)]
    return {k: texture_ratios(y, k) for k in HEIS}


# ---------------------------------------------------------- the omega block at the Leech point

@cache
def reduced_omega() -> dict:
    """L_omega in a basis LLL-reduced for the Leech-point majorant |lambda_L|^2 + |lambda_R|^2.
    Returns ambient basis rows, Gram, left and right Grams and theta (rows act on the right)."""
    m = f12.leech_model(CHIRAL)
    lo = f14.omega_lattice()
    fl = m.form.copy()
    fl[24:, 24:] = sp.zeros(6, 6)
    fr = m.form - fl
    g, gl, gr = lo * m.form * lo.T, lo * fl * lo.T, lo * fr * lo.T
    t = lo * m.action(1) * m.form * lo.T * g.inv()
    tr, _ = lll_gram((gl - gr).tolist())
    tr = sp.Matrix(tr)
    return {"lo": tr * lo, "g": tr * g * tr.T, "gl": tr * gl * tr.T, "gr": tr * gr * tr.T,
            "t": tr * t * tr.inv()}


@cache
def leech_point_splitting() -> dict:
    """Pure-left and pure-right sublattices of L_omega at the Leech point and the glue vector."""
    d = reduced_omega()
    g = d["g"]
    ll, lr = _left_kernel(d["gr"]), _left_kernel(d["gl"])
    tl, _ = lll_gram((ll * g * ll.T).tolist())
    ll = sp.Matrix(tl) * ll
    sub = sp.Matrix.vstack(ll, lr)
    inv = sub.T * (sub * sub.T).inv()
    glue = next(c for c in (sp.eye(10).row(i) * inv for i in range(10))
                if not all(x.is_integer for x in c))
    gll, grr = ll * g * ll.T, lr * g * lr.T
    index = sp.sqrt(gll.det() * grr.det() / g.det())
    return {"left": ll, "right": lr, "gram_left": gll, "gram_right": grr,
            "glue_left": glue[:, :8], "glue_right": glue[:, 8:], "index": index}


def norm_counts(gram: sp.Matrix, bound: int, center=None) -> Counter:
    vs = short_vectors(gram.tolist(), bound, center=center)
    gn = np.array(gram.tolist(), dtype=float)
    c = np.zeros(gram.rows) if center is None else np.array([float(x) for x in center])
    out = Counter()
    for v in vs:
        x = np.array(v, dtype=float) - c
        nn = x @ gn @ x
        if nn > 1e-9:
            out[round(nn * 3) / 3] += 1
    return out


def a2_tensor_d4_gram() -> sp.Matrix:
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    d4 = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
    return sp.kronecker_product(a2, d4)


def coset_theta(gram: sp.Matrix, shift, tau: complex, bound: float = 24.0) -> complex:
    """sum over x in Z^n + shift of exp(i pi tau x G x) (G positive definite), double precision;
    the tail beyond `bound` is below exp(-pi Im(tau) bound)."""
    s = np.array([float(x) for x in shift])
    vs = np.array(short_vectors(gram.tolist(), bound, center=[-x for x in s]), dtype=float) + s
    gn = np.array(gram.tolist(), dtype=float)
    return complex(np.exp(1j * np.pi * tau * np.einsum("ij,jk,ik->i", vs, gn, vs)).sum())


@cache
def leech_point_glue_thetas(bound: float = 24.0) -> tuple:
    """(Theta_{L_L + j v_L}(rho), Theta_{A2 + j w}(rho)) for the three glue classes j."""
    sp_ = leech_point_splitting()
    out = []
    for j in range(3):
        left = coset_theta(sp_["gram_left"], [(j * x) % 1 for x in sp_["glue_left"]], RHO, bound)
        right = coset_theta(-sp_["gram_right"], [(j * x) % 1 for x in sp_["glue_right"]], RHO,
                            bound)
        out.append((left, right))
    return tuple(out)


def leech_point_norm() -> complex:
    """Siegel theta of L_omega at tau = rho and the Leech majorant, by glue classes."""
    return sum(lt * np.conj(rt) for lt, rt in leech_point_glue_thetas())


# ------------------------------------------------------------------ zeta6 block: family-blind

def zeta6_block() -> dict:
    """L_zeta6 = Gamma ∩ ker(theta^2 - theta + 1): rank, signature, det, det(1 - theta)."""
    m = f12.leech_model(CHIRAL)
    a = sp.Matrix([[int(x) for x in r] for r in m.action_in_basis(1).tolist()])
    lz = _left_kernel(a * a - a + sp.eye(28)) * m.coords
    gz = lz * m.form * lz.T
    tz = lz * m.action(1) * m.form * lz.T * gz.inv()
    return {"rank": lz.rows, "signature": f14.signature(gz), "det": gz.det(),
            "det_one_minus_theta": (sp.eye(lz.rows) - tz).det()}


# ------------------------------------------------------------------ cusps of the 4-ball

def isotropic_lines(bound: int = 16) -> list[sp.Matrix]:
    """Primitive rank-2 sublattices I = sat(v, theta v) of L_omega with v^2 = <v, theta v> = 0
    (isotropic Z[omega]-lines), from the vectors of Leech-point majorant <= bound."""
    d = reduced_omega()
    gn = np.array(d["g"].tolist(), dtype=float)
    tn = np.array(d["t"].tolist(), dtype=float)
    sv = np.array(short_vectors((d["gl"] - d["gr"]).tolist(), bound), dtype=float)
    n2 = np.einsum("ij,jk,ik->i", sv, gn, sv)
    m2 = np.einsum("ij,jk,ik->i", sv, gn, sv @ tn)
    iso = sv[(np.abs(n2) < 1e-9) & (np.abs(m2) < 1e-9) & (np.abs(sv).sum(1) > 0)]
    seen, out = set(), []
    for v in iso:
        rows = sp.Matrix([[int(x) for x in v], [int(x) for x in v @ tn]])
        sat = _left_kernel(_left_kernel(rows.T).T)
        key = tuple(sat.rref()[0])
        if key not in seen:
            seen.add(key)
            out.append(sat)
    return out


def cusp_lattice(i_rows: sp.Matrix) -> sp.Matrix:
    """Gram of K = I^perp / I (positive definite, rank 6)."""
    g = reduced_omega()["g"]
    perp = _left_kernel(g * i_rows.T)
    c = i_rows * perp.T * (perp * perp.T).inv()
    _, _, v = smith_normal_decomp(c, domain=sp.ZZ)
    kb = v.inv()[2:, :] * perp
    return kb * g * kb.T


def cusp_family_line(i_rows: sp.Matrix) -> frozenset:
    """Heisenberg classes (F_3^2, R1311) of the translations along I: (1 - theta)^{-1} I / I."""
    d = reduced_omega()
    inv = (sp.eye(10) - d["t"]).inv()
    dl = [(i_rows.row(k) * inv) * d["lo"] for k in range(2)]
    return frozenset(f14.heisenberg_class(a * dl[0] + c * dl[1])
                     for a in range(3) for c in range(3))


def x_line() -> frozenset:
    """The line of F_3^2 of the family translation X = T_w."""
    return frozenset(f14.heisenberg_class(j * f12.delta_w()) for j in range(3))


def cusp_type(i_rows: sp.Matrix) -> tuple:
    k = cusp_lattice(i_rows)
    counts = norm_counts(k, 2)
    return int(k.det()), counts.get(2, 0)


def line_name(line: frozenset) -> str:
    """'X' (family translation T_w), 'Z' (the honest Z of R1321), 'other' (XZ or XZ^2 line) or
    'none' (all translations along I lie in the radical)."""
    if len(line) == 1:
        return "none"
    if line == x_line():
        return "X"
    return "Z" if f14.heisenberg_class(f14.z_generator()) in line else "other"


def cusp_census(bound: int = 16) -> Counter:
    """Counter over isotropic lines of (det K, roots of K, family line l_I)."""
    out = Counter()
    for i_rows in isotropic_lines(bound):
        out[cusp_type(i_rows) + (line_name(cusp_family_line(i_rows)),)] += 1
    return out


# ---------------------------------------------------------- symmetric points: Weil eigenvectors

def dft_eigen_ratios() -> list:
    """Real eigenvectors of the 3x3 DFT with y1 = y2: y0/y1 = 1 ± sqrt3, i.e.
    |y1/y0| = (sqrt3 - 1)/2 or (sqrt3 + 1)/2 (the tau = i value of R1325 is the first)."""
    r = sp.symbols("r")
    return sorted(sp.solve(r**2 - 2 * r - 2, r), key=lambda e: float(e))


def hierarchy_parameter(ratio: float) -> float:
    """Im T needed near the localized cusp for light/heavy = ratio, from y1/y0 ≈ 3 e^{-2 pi t/3}
    (R1325)."""
    return float(3 / (2 * mp.pi) * mp.log(3 / ratio))
