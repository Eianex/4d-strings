"""Front B-26: hidden gauge group on the Wilson-line-free sub-ball (racetrack question) and the
flavour predictions of Delta(27) x| <P> = Delta(54) with generalized CP
(notes/front-b-26.md, R1460-R1466).

Author: opus-5.5-high (2026-12-18). Issue #606.

Setting as in strings4d.front_b24: Gamma = H ⊕ Gamma' (R1365), H = Gamma^{2,2}(T, rho) the 1/3-plane
torus, Gamma' ⊃ B1 ⊕ K ⊕ WLm ⊕ WL6 ⊕ W_R with W_R = D4(-1) the right-moving 1/6- and 1/2-planes.
On the Wilson-line-free sub-ball the right-moving space is (2-plane in H ⊗ R) ⊕ W_R ⊗ R, so the
purely left vectors of Gamma are (at generic T) those of Gamma' ∩ W_R^perp.

What is computed here:

* R1460. Gamma' ∩ W_R^perp (rank 20, det 4) has 120 roots, a D4^5 system. theta fixes one D4 and
  swaps the other four in two pairs; root orbits 8 x 3 + 16 x 6. With the physical lift (standard
  lift of theta, times e(h0.p) with the chiral shift h0; holonomy on a size-3 orbit
  (-1)^{alpha.(1 + theta + theta^2) alpha} e(3 h0.alpha), on a size-6 orbit 1), the theta-invariant
  currents form su(2)^3 ⊕ su(3)^2 ⊕ u(1)^5 (dim 30, rank 12): per block (dim, rank, derived) =
  (10, 4, 9), (10, 4, 8), (10, 4, 8). Twisted sectors carry no massless vectors (the right twist is
  non-trivial in every sector k = 1..5), so this is the whole 4D gauge algebra on the sub-ball at
  generic T. At the Leech point itself it is u(1)^6 (no roots).
* R1462. Delta(54) on the families: X (f -> f + 1), Z (phase omega^f), P (f -> -f). The Higgs
  representation is fixed by invariance of the coupling Y_{f1 f2 k} = y[f2 - f1] delta(f1 + f2 + k).
  Invariant Yukawa vectors: y1 = y2 (2-dim space); with CP (complex conjugation, or K o P, both in
  the CP class of R1432) y0, y1 relatively real. Theta-function Yukawas y_j = Theta_{A2 + j w}(T)
  obey y1 = y2 for every T and y(-conj T) = conj y(T): CP is broken only by Re T, with
  arg(y1/y0) -> 2 pi Re T / 3 for large Im T.
* R1463. Natural alignments. The 12 Heisenberg eigenvectors (4 lines x 3) each have projective
  stabilizer S3 = <Z3, involution> in Delta(54): with y1 = y2 the spectrum has an exactly degenerate
  pair (masses a : b : b). No Higgs direction has a stabilizer that is only Z3.
  The P-even Higgs plane h = (h0, h1, h1) keeps P: the P-odd family (0, 1, -1)/sqrt2 is a mass
  eigenvector with m_odd = |y0 h1 - y1 h0| exactly, and near a cusp it is the lightest family.
* R1464. Mixing from residual symmetries. Each pair of residual subgroups (one per sector) fixes
  one entry |V_ij|^2 = |<v_u, v_d>|^2 between the symmetry-fixed left eigenvectors: odd-odd in
  {1/4, 1} (same involution: one family decouples, V = 1 ⊕ U(2)), singlet-singlet in {0, 1/3, 1},
  singlet-odd in {0, 1/2}. Compared with PDG 2024 (CKM eq. 12.27, J = 3.12e-5; PMNS Table 14.7):
  CKM has no exact zero, but its smallest entries are O(lambda^2-lambda^3), so "same involution"
  is a leading-order CKM (with V_us = 0: the Cabibbo angle needs P breaking); PMNS has no entry
  below 0.14 and |U_e2|^2 in [0.263, 0.334] at 3 sigma.
"""

from __future__ import annotations

import itertools
from functools import cache

import numpy as np
import scipy.linalg as sl
import sympy as sp

OMEGA = np.exp(2j * np.pi / 3)

# PDG 2024 (S. Navas et al., Phys. Rev. D 110 (2024) 030001):
# CKM global fit, review 12, eq. (12.27); Jarlskog J = 3.12(+0.13 -0.12)e-5.
PDG_CKM_ABS = np.array([[0.97435, 0.22501, 0.003732],
                        [0.22487, 0.97349, 0.04183],
                        [0.00858, 0.04111, 0.999118]])
PDG_CKM_J = 3.12e-5
# Neutrino review 14, Table 14.7, NuFIT 5.2 (Ref. [181], without SK-ATM), normal ordering:
# best fit and 3 sigma ranges; J_max = 0.0330 (eq. 14.85).
PDG_PMNS = {"s12sq": (0.303, 0.270, 0.341), "s23sq": (0.572, 0.406, 0.620),
            "s13sq": (0.02203, 0.02029, 0.02391), "delta_deg": (197.0, 108.0, 404.0)}
PDG_PMNS_JMAX = 0.0330


# ======================================================== R1460: gauge algebra on the sub-ball

@cache
def subball_left_roots() -> dict:
    """Roots (p^2 = 2, p_R = 0) of Gamma at generic T on the Wilson-line-free sub-ball, with theta.

    Returns integer data in an LLL basis of Gamma' ∩ W_R^perp: roots R (rows), Gram G, theta
    matrix Th (row convention v -> v Th) and h0.basis (floats)."""
    from strings4d import front_b24 as b24
    from strings4d.front_b7 import _left_kernel
    from strings4d.front_b11 import lll_gram
    from strings4d.leech import short_vectors

    d = b24.setup()
    f, gp, th = d["form"], d["Gp"], d["theta"]
    wr = next(p for p in d["pieces"] if p["name"].startswith("WR"))["rows"]
    left = _left_kernel(gp * f * wr.T) * gp
    left = sp.Matrix(lll_gram(left * f * left.T)) * left
    g = left * f * left.T
    th_l = (left * th * f * left.T) * g.inv()
    assert all(x.is_integer for x in th_l)
    roots = np.array([v for v in short_vectors(g.tolist(), 2) if any(v)], dtype=int)
    return {"R": roots, "G": np.array(g.tolist(), dtype=int),
            "Th": np.array(th_l.tolist(), dtype=int),
            "h0": np.array([float(x) for x in d["h0"] * f * left.T]),
            "rank": left.rows, "det": int(g.det())}


def _components(r: np.ndarray, g: np.ndarray) -> np.ndarray:
    m = r @ g @ r.T
    comp = -np.ones(len(r), dtype=int)
    c = 0
    for i in range(len(r)):
        if comp[i] >= 0:
            continue
        stack, comp[i] = [i], c
        while stack:
            a = stack.pop()
            for j in np.nonzero(m[a])[0]:
                if comp[j] < 0:
                    comp[j] = c
                    stack.append(j)
        c += 1
    return comp


def _orbits(r: np.ndarray, th: np.ndarray) -> list[list[int]]:
    idx = {tuple(a): i for i, a in enumerate(r)}
    seen, out = set(), []
    for i in range(len(r)):
        if i in seen:
            continue
        o, x = [i], idx[tuple(r[i] @ th)]
        while x != i:
            o.append(x)
            x = idx[tuple(r[x] @ th)]
        seen |= set(o)
        out.append(o)
    return out


def root_system_summary() -> dict:
    d = subball_left_roots()
    r, g, th = d["R"], d["G"], d["Th"]
    comp = _components(r, g)
    perm = {int(comp[i]): int(comp[list(map(tuple, r)).index(tuple(r[i] @ th))])
            for i in range(len(r))}
    return {"n_roots": len(r), "rank": d["rank"], "det": d["det"],
            "component_sizes": sorted(np.bincount(comp).tolist()),
            "component_perm": perm,
            "orbit_sizes": sorted(len(o) for o in _orbits(r, th))}


def _structure_constants(r: np.ndarray, g: np.ndarray) -> np.ndarray:
    """Frenkel-Kac Lie algebra on Cartan (lattice coordinates) ⊕ root vectors; bilinear cocycle
    eps(a, b) = (-1)^{a B b}, B = upper triangle of G with G_ii / 2 on the diagonal."""
    n, k = len(r), g.shape[0]
    dim = k + n
    idx = {tuple(a): i for i, a in enumerate(r)}
    b = np.triu(g, 1) + np.diag(np.diag(g) // 2)
    f = np.zeros((dim, dim, dim))
    rg = r @ g
    for i in range(n):
        f[:k, k + i, k + i] = rg[i]
        f[k + i, :k, k + i] = -rg[i]
        for j in range(n):
            s = r[i] + r[j]
            e = (-1) ** int(r[i] @ b @ r[j])
            if not s.any():
                f[k + i, k + j, :k] = e * r[i]
            elif tuple(s) in idx:
                f[k + i, k + j, k + idx[tuple(s)]] = e
    return f


def _theta_lift(r: np.ndarray, g: np.ndarray, th: np.ndarray, v: np.ndarray) -> np.ndarray:
    """theta on the Lie algebra: h -> Th^T h, E_a -> eta(a) e(a.v) E_{theta a}, with eta the
    quadratic refinement of C = B + Th B Th^T (mod 2) that makes it an automorphism."""
    n, k = len(r), g.shape[0]
    idx = {tuple(a): i for i, a in enumerate(r)}
    b = np.triu(g, 1) + np.diag(np.diag(g) // 2)
    c = (b + th @ b @ th.T) % 2
    assert np.all(np.diag(c) % 2 == 0) and np.all((c - c.T) % 2 == 0)
    cu = np.triu(c, 1)

    def eta(a):
        return (-1) ** int(a @ cu @ a)

    m = np.zeros((k + n, k + n), dtype=complex)
    m[:k, :k] = th.T
    for i, a in enumerate(r):
        m[k + idx[tuple(a @ th)], k + i] = eta(a) * np.exp(2j * np.pi * (a @ g @ v))
    return m


def _holonomy(m: np.ndarray, k: int, o: list[int]) -> complex:
    h = 1.0 + 0j
    for t in range(len(o)):
        h *= m[k + o[(t + 1) % len(o)], k + o[t]]
    return h


def physical_holonomy(o: list[int]) -> complex:
    """theta^|O| on E_alpha for the physical lift (standard lift times e(h0.p)): on a size-3 orbit
    (-1)^{alpha.(1 + theta + theta^2) alpha} e(3 h0.alpha) (theta^3 alpha = alpha); 1 on a size-6
    orbit (the lift has order 6 by H1)."""
    d = subball_left_roots()
    r, g, h0 = d["R"], d["G"], d["h0"]
    a = r[o[0]]
    if len(o) == 6:
        return 1.0 + 0j
    s = sum(r[x] for x in o)
    return complex((-1) ** int(a @ g @ s) * np.exp(2j * np.pi * 3 * (h0 @ a)))


@cache
def invariant_gauge_algebra() -> dict:
    """The theta-invariant subalgebra of the D4^5 current algebra for the physical lift.

    The automorphism is fixed up to conjugacy by its action on roots and its orbit holonomies;
    the torus twist v (in the theta-fixed subspace) is solved so that all holonomies match."""
    d = subball_left_roots()
    r, g, th = d["R"], d["G"], d["Th"]
    k, n = g.shape[0], len(r)
    f = _structure_constants(r, g)
    orbs = _orbits(r, th)
    a0 = _theta_lift(r, g, th, np.zeros(k))
    fix = sl.null_space(th.T - np.eye(k))
    p = np.array([r[o[0]] @ g @ fix for o in orbs])
    mult = np.array([len(o) for o in orbs])
    c0 = np.array([np.angle(physical_holonomy(o) / _holonomy(a0, k, o)) / (2 * np.pi)
                   for o in orbs])
    rows: list[int] = []
    for i in range(len(orbs)):
        if np.linalg.matrix_rank(p[rows + [i]]) > len(rows):
            rows.append(i)
    v = None
    for ns in itertools.product(range(6), repeat=len(rows)):
        cv = np.linalg.solve(p[rows], np.array([(c0[i] + ns[j]) / mult[i]
                                                for j, i in enumerate(rows)]))
        res = mult * (p @ cv) - c0
        if np.abs(res - np.round(res)).max() < 1e-8:
            v = fix @ cv
            break
    assert v is not None
    a = _theta_lift(r, g, th, v)
    lhs = np.einsum("xyk,ak->xya", f, a, optimize=True)
    rhs = np.einsum("by,xbk->xyk", a, np.einsum("ax,abk->xbk", a, f, optimize=True),
                    optimize=True)
    auto_err = float(np.abs(lhs - rhs).max())
    hol_err = max(abs(_holonomy(a, k, o) - physical_holonomy(o)) for o in orbs)
    order6_err = float(np.abs(np.linalg.matrix_power(a, 6) - np.eye(k + n)).max())
    rng = np.random.default_rng(1)

    def analyze(basis):
        basis = sl.orth(basis)
        x = basis @ rng.normal(size=basis.shape[1])
        adx = np.einsum("x,xyk->ky", x, f, optimize=True)
        rank = sl.null_space(adx @ basis, rcond=1e-9).shape[1]
        br = np.einsum("xa,yb,xyk->abk", basis, basis, f, optimize=True).reshape(-1, k + n)
        return basis.shape[1], rank, int(np.linalg.matrix_rank(br, tol=1e-8))

    comp = _components(r, g)
    blocks = []
    for grp in ([0], [1, 2], [3, 4]):
        ridx = [i for i in range(n) if comp[i] in grp]
        span = sl.orth(r[ridx].T.astype(float))
        bk = np.zeros((k + n, span.shape[1] + len(ridx)))
        bk[:k, :span.shape[1]] = span
        for j, i in enumerate(ridx):
            bk[k + i, span.shape[1] + j] = 1
        ab = np.linalg.pinv(bk) @ a @ bk
        assert np.abs(bk @ ab - a @ bk).max() < 1e-9
        blocks.append(analyze(bk @ sl.null_space(ab - np.eye(ab.shape[0]))))
    total = analyze(sl.null_space(a - np.eye(k + n)))
    return {"total": total, "blocks": blocks, "automorphism_error": auto_err,
            "holonomy_error": float(hol_err), "order6_error": order6_err}


def identify(dim: int, rank: int, derived: int) -> str:
    """Name a reductive algebra from (dim, rank, dim of derived algebra), for the cases met here."""
    names = {(10, 4, 9): "su(2)^3 + u(1)", (10, 4, 8): "su(3) + u(1)^2",
             (30, 12, 25): "su(3)^2 + su(2)^3 + u(1)^5"}
    return names.get((dim, rank, derived), "?")


def twisted_sector_vector_masses() -> dict[int, float]:
    """Minimum right-moving L0 of a spacetime vector (helicity +-1 along the transverse plane) in
    sector theta^k: weights r in the SO(8) vector/spinor lattices shifted by k v, v = Z6-II twist
    (0; 1/6, 1/3, -1/2) in light-cone bosonised form, plus the twisted-boson vacuum shift.
    A massless vector needs E = 0; only k = 0 has it."""
    v = np.array([0.0, 1 / 6, 1 / 3, -1 / 2])
    out = {}
    for kk in range(6):
        shift = kk * v
        frac = np.abs(shift[1:] - np.round(shift[1:]))
        frac = np.minimum(frac, 1 - frac)
        e_bos = sum(x * (1 - x) / 2 for x in frac)       # twisted complex bosons
        best = np.inf
        for rr in itertools.product(range(-2, 3), repeat=4):
            if rr[0] not in (1, -1) or sum(rr) % 2 == 0:
                continue
            p = np.array(rr, dtype=float) + shift
            p[0] = rr[0]
            if abs(p[0]) != 1:
                continue
            best = min(best, float(p @ p / 2 + e_bos - 0.5))
        out[kk] = best
    return out


# ================================================================ R1462: Delta(54) and CP

HEIS_X = np.roll(np.eye(3), 1, axis=0)                 # f -> f + 1
HEIS_Z = np.diag([OMEGA ** f for f in range(3)])       # omega^f
PERM_P = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)   # f -> -f


def coupling_tensor(y) -> np.ndarray:
    """Y[f1, f2, k] = y[f2 - f1] if f1 + f2 + k = 0 mod 3 (fermion, fermion, Higgs)."""
    t = np.zeros((3, 3, 3), dtype=complex)
    for a, b in itertools.product(range(3), repeat=2):
        t[a, b, (-a - b) % 3] = y[(b - a) % 3]
    return t


HIGGS_X = np.roll(np.eye(3), 1, axis=0)                # H_k -> H_{k+1}
HIGGS_Z = np.diag([OMEGA ** k for k in range(3)])       # omega^k
HIGGS_P = PERM_P                                        # H_k -> H_{-k}
GENERATORS = {"X": (HEIS_X, HIGGS_X), "Z": (HEIS_Z, HIGGS_Z), "P": (PERM_P, HIGGS_P)}


def yukawa_action(g: np.ndarray, gh: np.ndarray) -> np.ndarray:
    """3 x 3 matrix of (g, g, g_H) on the coupling vectors y (columns: images of e_j)."""
    cols = []
    for e in np.eye(3):
        t = np.einsum("abc,ax,by,cz->xyz", coupling_tensor(e), g, g, gh)
        col = [t[0, j, (-j) % 3] for j in range(3)]
        assert np.allclose(t, coupling_tensor(col))
        cols.append(col)
    return np.array(cols).T


def invariant_yukawa_space(names=("X", "Z", "P"), cp: bool = False) -> np.ndarray:
    """Real basis (columns of a 6 x m matrix: Re y, Im y) of the y allowed by the named generators,
    and, with cp=True, by complex conjugation K (equivalently K o P, P being a symmetry)."""
    blocks = []
    for nm in names:
        a = yukawa_action(*GENERATORS[nm]) - np.eye(3)
        blocks.append(np.block([[a.real, -a.imag], [a.imag, a.real]]))
    if cp:
        blocks.append(np.block([[np.zeros((3, 3)), np.zeros((3, 3))],
                                [np.zeros((3, 3)), 2 * np.eye(3)]]))   # y = conj y
    return _null(np.vstack(blocks))


def _null(a: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    _, sv, vh = np.linalg.svd(a)
    rank = int((sv > tol).sum())
    return vh[rank:].conj().T


def delta54_group() -> list[np.ndarray]:
    """Delta(54) = <X, Z, P> on the fermions, modulo its centre {omega^k} (18 classes)."""
    gens = [HEIS_X, HEIS_Z, PERM_P]
    elems = [np.eye(3, dtype=complex)]
    keys = {_proj_key(elems[0])}
    frontier = list(elems)
    while frontier:
        new = []
        for a in frontier:
            for g in gens:
                b = g @ a
                kk = _proj_key(b)
                if kk not in keys:
                    keys.add(kk)
                    elems.append(b)
                    new.append(b)
        frontier = new
    return elems


def _proj_key(m: np.ndarray) -> tuple:
    i = np.argmax(np.abs(m.ravel()) > 1e-9)
    mm = m / (m.ravel()[i] / abs(m.ravel()[i]))
    return tuple(np.round(mm.ravel(), 6))


def theta_yukawas(t: complex) -> np.ndarray:
    from strings4d import front_b16 as b16
    return np.array([b16.a2_coset_theta(j, t, 14) for j in range(3)])


def cp_phase_of_yukawa(t: complex) -> float:
    """arg(y1/y0) for the theta-function Yukawas at T (Wilson-line-free sub-ball)."""
    y = theta_yukawas(t)
    return float(np.angle(y[1] / y[0]))


# ================================================================ R1463: alignments

def heisenberg_vectors() -> dict[str, list[np.ndarray]]:
    """The 12 Higgs eigenvectors of the four Heisenberg lines (X, Z, XZ, XZ^2) in the Higgs
    representation (H_k -> H_{k+1} for X, omega^k for Z)."""
    hx = np.roll(np.eye(3), 1, axis=0)
    hz = np.diag([OMEGA ** k for k in range(3)])
    out = {}
    for name, g in (("Z", hz), ("X", hx), ("XZ", hx @ hz), ("XZ2", hx @ hz @ hz)):
        _, v = np.linalg.eig(g)
        out[name] = [v[:, i] / v[np.argmax(np.abs(v[:, i])), i] for i in range(3)]
    return out


def higgs_group() -> list[np.ndarray]:
    """Delta(54) acting on the Higgs triplet (projectively)."""
    hx = np.roll(np.eye(3), 1, axis=0)
    hz = np.diag([OMEGA ** k for k in range(3)])
    gens = [hx, hz, PERM_P]
    elems, keys, frontier = [np.eye(3, dtype=complex)], {_proj_key(np.eye(3))}, [np.eye(3)]
    while frontier:
        new = []
        for a in frontier:
            for g in gens:
                b = g @ a
                kk = _proj_key(b)
                if kk not in keys:
                    keys.add(kk)
                    elems.append(b)
                    new.append(b)
        frontier = new
    return elems


def projective_stabilizer(h: np.ndarray) -> list[np.ndarray]:
    h = h / np.linalg.norm(h)
    return [g for g in higgs_group() if abs(abs(np.vdot(h, g @ h)) - 1) < 1e-9]


def masses(y, h) -> np.ndarray:
    from strings4d import front_b20 as b20
    return np.sort(np.linalg.svd(b20.mass_matrix(y, h), compute_uv=False))


def left_basis(y, h) -> tuple[np.ndarray, np.ndarray]:
    """Left mass eigenvectors (columns) ordered by increasing mass, and the masses."""
    from strings4d import front_b20 as b20
    u, s, _ = np.linalg.svd(b20.mass_matrix(y, h))
    o = np.argsort(s)
    return u[:, o], s[o]


def p_odd_mass(y, h) -> complex:
    """For y = (a, b, b) and h = (h0, h1, h1): M (0, 1, -1) = (y0 h1 - y1 h0) (0, 1, -1)."""
    return y[0] * h[1] - y[1] * h[0]


def involution_odd_vectors() -> list[np.ndarray]:
    """Odd eigenvectors (fermion basis) of the 9 involutions of Delta(54) (projectively)."""
    out, keys = [], set()
    for g in delta54_group():
        g2 = g @ g
        if abs(abs(np.trace(g2)) - 3) > 1e-9 or abs(abs(np.trace(g)) - 3) < 1e-9:
            continue
        g = g / np.sqrt(g2[0, 0])                       # normalise to g^2 = 1
        g = g * np.sign(np.trace(g).real)               # eigenvalues (1, 1, -1)
        w, v = np.linalg.eigh((g + g.conj().T) / 2)
        odd = v[:, np.argmin(w)]
        kk = _proj_key(np.outer(odd, odd.conj()))
        if kk not in keys:
            keys.add(kk)
            out.append(odd)
    return out


def singlet_vector(h: np.ndarray, seed: int = 0) -> np.ndarray:
    """For an S3-stabilised Higgs h (a Heisenberg vector), the non-degenerate left eigenvector of
    M M^dagger, checked to be the same for several random Delta(54) Yukawas."""
    from strings4d import front_b20 as b20
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(3):
        a, b = rng.normal(size=2) + 1j * rng.normal(size=2)
        mm = b20.mass_matrix(np.array([a, b, b]), h)
        w, u = np.linalg.eigh(mm @ mm.conj().T)
        k = next(i for i in range(3) if all(abs(w[i] - w[j]) > 1e-8 for j in range(3) if j != i))
        out.append(u[:, k])
    assert all(abs(abs(np.vdot(out[0], v)) - 1) < 1e-9 for v in out)
    return out[0]


def overlap_catalogue() -> dict:
    """The fixed entries |V_ij|^2 that residual symmetries can force: overlaps between the
    symmetry-fixed left eigenvectors of two sectors. odd = P-odd vectors of the 9 involutions
    (Higgs in the even plane); singlet = non-degenerate eigenvector for an S3-stabilised Higgs."""
    odd = involution_odd_vectors()
    sing = [singlet_vector(v) for vs in heisenberg_vectors().values() for v in vs]

    def vals(a, b):
        return sorted({round(abs(np.vdot(x, y)) ** 2, 9) for x in a for y in b})

    return {"n_odd": len(odd), "n_singlet": len(sing), "odd_odd": vals(odd, odd),
            "singlet_singlet": vals(sing, sing), "singlet_odd": vals(sing, odd)}


def jarlskog(v: np.ndarray) -> float:
    return float(np.imag(v[0, 1] * v[1, 2] * np.conj(v[0, 2]) * np.conj(v[1, 1])))


def mixing(y_u, h_u, y_d, h_d) -> np.ndarray:
    uu, _ = left_basis(y_u, h_u)
    ud, _ = left_basis(y_d, h_d)
    return uu.conj().T @ ud


# ================================================================ R1464: data

def pmns_abs_ranges(n: int = 21) -> tuple[np.ndarray, np.ndarray]:
    """Min and max of |U_ij| over the PDG 2024 3 sigma box of (s12^2, s23^2, s13^2, delta)."""
    lo, hi = np.full((3, 3), np.inf), np.zeros((3, 3))
    p = PDG_PMNS
    for s12, s23, s13, dl in itertools.product(
            np.linspace(*p["s12sq"][1:], 3), np.linspace(*p["s23sq"][1:], 3),
            np.linspace(*p["s13sq"][1:], 3), np.linspace(0, 2 * np.pi, n)):
        u = standard_matrix(np.arcsin(np.sqrt(s12)), np.arcsin(np.sqrt(s23)),
                            np.arcsin(np.sqrt(s13)), dl)
        a = np.abs(u)
        lo, hi = np.minimum(lo, a), np.maximum(hi, a)
    return lo, hi


def standard_matrix(t12: float, t23: float, t13: float, delta: float) -> np.ndarray:
    c12, s12, c23, s23, c13, s13 = (np.cos(t12), np.sin(t12), np.cos(t23), np.sin(t23),
                                    np.cos(t13), np.sin(t13))
    e = np.exp(1j * delta)
    return np.array([
        [c12 * c13, s12 * c13, s13 / e],
        [-s12 * c23 - c12 * s23 * s13 * e, c12 * c23 - s12 * s23 * s13 * e, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * e, -c12 * s23 - s12 * c23 * s13 * e, c23 * c13]])
