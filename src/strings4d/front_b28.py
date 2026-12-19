"""Front B-28: can gauge charges touch the families? The family grading of the gauge algebra and
the Wilson-line directions of the 4-ball (notes/front-b-28.md, R1480-R1486).

Author: opus-5.5-high (2026-12-18). Issue #606.

Setting as in strings4d.front_b24/b26/b27. Gamma = H ⊕ Gamma' with H = Gamma^{2,2} the
1/3-plane torus (unimodular, so the splitting is a property of the abstract lattice and holds at
every point of the moduli space; the moduli only rotate the left/right split). The 4-ball B^4 of
Wilson lines is the set of negative theta-stable 2-planes R in L_omega ⊗ R, L_omega = H ⊕ K; the
other right planes (1/6 and 1/2) stay at W_R. At a point v of B^4 (R = span(v, theta v)) the gauge
roots are the vectors of M = Gamma ∩ W_R^perp = H ⊕ (Gamma' ∩ W_R^perp) (rank 24, det 4) with
alpha^2 = 2 and alpha ⊥ R.

What is computed here:

* R1480 (family grading). The family Heisenberg group of the theta sector is
  N/K = Gamma_perp / (1 - theta) Gamma = H / (1 - theta) H ≅ F_3^2 (index 9, theta acts trivially,
  D^2 = det'(1 - theta) / |I*/I| = 15552 / 1728 = 9 = |H/(1 - theta)H|, so Gamma' adds no class).
  Every root alpha has an intrinsic family class c(alpha) = alpha_H mod (1 - theta) H (its
  commutation character with N), constant on theta-orbits, with the alternating non-degenerate
  pairing B(x, y) = <x, (1 - theta)^{-1} y> mod 1. So the invariant gauge algebra is F_3^2-graded:
  class-0 currents act on the theta sector as X ⊗ 1 on (27 momenta) ⊗ (3 fixed points), class-c
  currents as X ⊗ sigma_c (a non-scalar Heisenberg operator). In the theta^2 sector the pairing is
  -B (conjugate Heisenberg representation).
* R1481 (the naive no-go is false). At the A2 point of the sub-ball (T = rho type) the 6 roots of H
  form 2 theta-orbits of size 3 with holonomy 1; they add u(1)^2 = classes {c, -c} (one isotropic
  line), so the gauge algebra is su(3)^2 + su(2)^3 + u(1)^7 (dim 32) with family-blind part the
  sub-ball algebra (dim 30). On the fixed points the clock sigma_c has eigenvalues 1, omega,
  omega^2: the 3 families carry the u(1)^2 charges of the three weights of a triplet.
* R1482 (non-abelian loophole). At the point P* of B^4 (v = V_PSTAR) where an Eisenstein D4 made of
  one root orbit of H and one of H + (A2 root of K) is massless, the roots again form D4^5 and the
  invariant algebra again has dim 30, rank 12, derived 25. But the theta-fixed D4 now gives an
  su(3) whose 8 currents carry the 8 distinct non-zero family classes, one each (a Pauli grading),
  with zero I-weight: it acts on the 3 fixed points as an irreducible triplet (gauge SU(3) of the
  families). The other non-abelian factors carry classes on one line {0, +-c}; the family-blind
  subalgebra g_0 is abelian, u(1)^10.
* R1483-R1484 (scan of B^4 and the quark doublet). Random points of B^4 where 1-4 theta-orbits of
  class-0 roots (near the sub-ball) become massless. Family-blind non-abelian algebras do occur off
  the sub-ball (dim [g_0, g_0] up to 17, also with new class-0 roots that have an H part), but every
  class-0 root I-weight in the sample is one of the 18 non-zero I-weights of the sub-ball roots (or
  0), and those 18 weights admit no (3,2) pattern on the 27 family charges in any combination
  (quark_doublet_patterns, a generalisation of the R1473 test): no family-replicated quark doublet.
"""

from __future__ import annotations

import itertools
from collections import Counter
from functools import cache

import numpy as np
import scipy.linalg as sl
import sympy as sp

from strings4d import front_b12 as f12
from strings4d import front_b21 as b21
from strings4d import front_b26 as b26
from strings4d import front_b27 as b27
from strings4d.front_b7 import _left_kernel
from strings4d.front_b11 import lll_gram
from strings4d.leech import short_vectors

OMEGA = np.exp(2j * np.pi / 3)
# The point P* of B^4 (M coordinates), found by a seeded search orthogonal to the D4 span below.
V_PSTAR = (6, 3, -3, -3, 1, 0, -2, 1, -7, -6, -2, -1, -4, -4, 3, 4, 3, 3, 0, -7, 3, -7, 3, 0)
# Roots spanning the D4 at P*, in (H | K reduced) coordinates of L_omega.
D4_ALPHA = (-1, -1, -1, 0, 0, 0, 0, 0, 0, 0)
D4_BETA = (-1, -1, -1, 1, -1, -1, 0, 0, 0, 0)


# ================================================================ data

@cache
def setup() -> dict:
    """M = H ⊕ (Gamma' ∩ W_R^perp) in integer coordinates (H first), theta, L_omega = H ⊕ K,
    the chiral shift h0 and the I-charge map."""
    ld = b27.lattice_data()
    f, th = ld["form"], ld["theta"]
    s = b21.cusp_split()
    h_rows = s["H"]
    k_rows = sp.Matrix(lll_gram((s["K"] * f * s["K"].T).tolist())) * s["K"]
    mr = sp.Matrix.vstack(h_rows, ld["left"])
    gs = mr * f * mr.T
    th_m = (mr * th * f * mr.T) * gs.inv()
    assert all(x.is_integer for x in th_m)
    lw = sp.Matrix.vstack(h_rows, k_rows)
    lw_m = lw * f * mr.T * gs.inv()
    assert all(x.is_integer for x in lw_m)
    g = np.array(gs.tolist(), dtype=int)
    t = np.array(th_m.tolist(), dtype=int)
    return {"G": g, "Gs": gs, "Th": t, "Lw_M": np.array(lw_m.tolist(), dtype=int),
            "GL": np.array((lw * f * lw.T).tolist(), dtype=int),
            "TL": np.array(((lw * th * f * lw.T) * (lw * f * lw.T).inv()).tolist(), dtype=int),
            "h0": np.array([float(x) for x in ld["h_amb"] * f * mr.T]),
            "Ic": np.array((mr * f * ld["b1"].T).tolist(), dtype=float),
            "inv4": np.linalg.inv(np.eye(4) - t[:4, :4]), "rank": mr.rows, "det": int(gs.det())}


def family_class(x) -> tuple:
    """Class of the H-part of an M-vector in H/(1 - theta)H, as 3 (x_H (1 - theta)^{-1}) mod 3."""
    d = setup()
    return tuple(int(c) for c in np.round(3 * (np.asarray(x)[:4] @ d["inv4"])).astype(int) % 3)


def pairing(x, y) -> int:
    """3 B(x, y) mod 3, B(x, y) = <x_H, (1 - theta)^{-1} y_H>."""
    d = setup()
    gh = d["G"][:4, :4]
    return int(round(3 * (np.asarray(x)[:4] @ gh @ (np.asarray(y)[:4] @ d["inv4"])))) % 3


# ================================================================ R1480: the family grading

def family_heisenberg_checks() -> dict:
    """Index of (1 - theta)H, triviality of theta on the classes, the pairing table, the total
    NSV degeneracy of the theta sector and the theta^2 pairing."""
    d = setup()
    th = d["Th"][:4, :4]
    gh = d["G"][:4, :4]
    index = int(round(abs(np.linalg.det(np.eye(4) - th))))
    basis = np.eye(4, dtype=int)
    theta_trivial = all(family_class(np.concatenate([b @ th, np.zeros(20)]))
                        == family_class(np.concatenate([b, np.zeros(20)])) for b in basis)
    reps = {}
    for c in itertools.product(range(3), repeat=4):
        x = np.concatenate([np.array(c), np.zeros(20, dtype=int)])
        reps.setdefault(family_class(x), x)
    cl = list(reps)
    table = np.array([[pairing(reps[a], reps[b]) for b in cl] for a in cl])
    # theta^2 pairing: <x, (1 - theta^2)^{-1} y>
    inv2 = np.linalg.inv(np.eye(4) - th @ th)
    b2 = np.array([[int(round(3 * (reps[a][:4] @ gh @ (reps[b][:4] @ inv2)))) % 3 for b in cl]
                   for a in cl])
    # total degeneracy D^2 = det'(1 - theta) on Gamma / |I*/I|
    m = f12.leech_model(f12.CHIRAL)
    cg = m.coords * m.form * m.coords.T
    t_g = (m.coords * m.action(1) * m.form * m.coords.T) * cg.inv()
    x = sp.symbols("x")
    fixed_dim = len((t_g - sp.eye(t_g.rows)).nullspace())
    cp = sp.Poly(t_g.charpoly(x).as_expr(), x)
    quo, rem = sp.div(cp, sp.Poly((x - 1) ** fixed_dim, x))
    ld = b27.lattice_data()
    det_i = int((ld["b1"] * ld["form"] * ld["b1"].T).det())
    detp = int(abs(quo.eval(1)))
    return {"index": index, "theta_trivial": theta_trivial, "n_classes": len(cl),
            "pairing_alternating": bool((table == (-table.T) % 3).all()
                                        and (np.diag(table) == 0).all()),
            "pairing_nondegenerate": all(table[i].any() for i in range(len(cl))
                                         if cl[i] != (0, 0, 0, 0)),
            "theta2_is_minus": bool((b2 == (-table) % 3).all()),
            "rank_gamma": t_g.rows, "fixed_dim": fixed_dim, "det_prime": detp, "det_I": det_i,
            "D2": sp.Rational(detp, det_i), "exact_division": rem.is_zero}


# ================================================================ points of B^4

def left_roots(v_m) -> np.ndarray:
    """Roots of M left-moving at the point R = span(v, theta v) of B^4 (v in M coords, v^2 < 0)."""
    d = setup()
    gs, th = d["Gs"], sp.Matrix(d["Th"].tolist())
    vs = sp.Matrix([list(int(t) for t in v_m)])
    p = sp.Matrix.vstack(vs, vs * th)
    x = gs * p.T
    q = gs - 2 * x * (p * gs * p.T).inv() * x.T
    lt = sp.Matrix(lll_gram(q.tolist()))
    qr = np.array((lt * q * lt.T).tolist(), dtype=float)
    li = np.array(lt.tolist(), dtype=int)
    g = d["G"]
    out = set()
    for z in short_vectors(qr.tolist(), 2.0000001):
        y = np.array(z) @ li
        if y.any() and y @ g @ y == 2:
            out.add(tuple(int(t) for t in y))
            out.add(tuple(int(-t) for t in y))
    return np.array(sorted(out), dtype=int)


def physical_lift(r: np.ndarray) -> tuple[np.ndarray, bool]:
    """theta on the Frenkel-Kac algebra of the roots r: standard lift (eta refinement of
    B + Th B Th^T, torus twist making it trivial on I = M^theta) times e(h0.p)."""
    d = setup()
    g, th, h0 = d["G"], d["Th"], d["h0"]
    k, n = g.shape[0], len(r)
    b = np.triu(g, 1) + np.diag(np.diag(g) // 2)
    cu = np.triu((b + th @ b @ th.T) % 2, 1)

    def eta(a):
        return (-1) ** int(a @ cu @ a)

    ib = np.array(_left_kernel(sp.Matrix(th.tolist()) - sp.eye(k)).tolist(), dtype=int)
    char = all(eta(ib[i] + ib[j]) == eta(ib[i]) * eta(ib[j])
               for i in range(len(ib)) for j in range(len(ib)))
    fix = sl.null_space(th.T - np.eye(k))
    tgt = np.array([0.0 if eta(x) == 1 else 0.5 for x in ib])
    v = fix @ np.linalg.lstsq(ib @ g @ fix, tgt, rcond=None)[0]
    res = (ib @ g @ v - tgt) % 1
    assert np.minimum(res, 1 - res).max() < 1e-8
    idx = {tuple(x): i for i, x in enumerate(r)}
    m = np.zeros((k + n, k + n), dtype=complex)
    m[:k, :k] = th.T
    for i, x in enumerate(r):
        m[k + idx[tuple(x @ th)], k + i] = eta(x) * np.exp(2j * np.pi * (x @ g @ v + h0 @ x))
    return m, char


def _sub(a: np.ndarray, mask: np.ndarray) -> np.ndarray:
    z = np.diag((~mask).astype(float))
    return sl.null_space(np.vstack([a - np.eye(a.shape[0]), z]), rcond=1e-10)


def _derived(f: np.ndarray, basis: np.ndarray) -> int:
    if basis.shape[1] == 0:
        return 0
    br = np.einsum("xa,yb,xyk->abk", basis, basis, f, optimize=True).reshape(-1, f.shape[0])
    return int((np.linalg.svd(br, compute_uv=False) > 1e-7).sum())


def point_algebra(r: np.ndarray, blocks: bool = False) -> dict:
    """Invariant algebra at a point (dim, derived dim), its family-blind part g_0 (dim, derived),
    the class census of the roots and, optionally, per theta-stable union of components: the
    derived dimension, graded dimensions (class -> dim; for class 0 the count excludes the 6
    I-currents) and the number of roots with non-zero I-weight."""
    d = setup()
    g = d["G"]
    k, n = g.shape[0], len(r)
    f = b26._structure_constants(r, g)
    a, char = physical_lift(r)
    auto = np.einsum("xyk,ak->xya", f, a, optimize=True) - np.einsum(
        "by,xbk->xyk", a, np.einsum("ax,abk->xbk", a, f, optimize=True), optimize=True)
    cl = [family_class(x) for x in r]
    full = np.ones(k + n, bool)
    m0 = np.zeros(k + n, bool)
    m0[:k] = True
    for i in range(n):
        m0[k + i] = cl[i] == (0, 0, 0, 0)
    inv, g0 = _sub(a, full), _sub(a, m0)
    out = {"n_roots": n, "dim": inv.shape[1], "derived": _derived(f, inv),
           "dim0": g0.shape[1], "derived0": _derived(f, g0), "classes": Counter(cl),
           "new0": sum(1 for i in range(n) if cl[i] == (0, 0, 0, 0) and r[i][:4].any()),
           "I0": {tuple(int(round(t)) for t in r[i] @ d["Ic"]) for i in range(n)
                  if cl[i] == (0, 0, 0, 0)},
           "auto_error": float(np.abs(auto).max()), "eta_character": char,
           "holonomies": [complex(b26._holonomy(a, k, o)) for o in b26._orbits(r, d["Th"])]}
    if blocks:
        comp = b26._components(r, g)
        tidx = {tuple(x): i for i, x in enumerate(r)}
        nxt = {c: int(comp[tidx[tuple(r[np.nonzero(comp == c)[0][0]] @ d["Th"])]])
               for c in set(comp.tolist())}
        groups, seen = [], set()
        for c in sorted(nxt):
            if c in seen:
                continue
            grp, j = [c], nxt[c]
            while j != c:
                grp.append(j)
                j = nxt[j]
            seen |= set(grp)
            groups.append(grp)
        info = []
        for grp in groups:
            ridx = [i for i in range(n) if comp[i] in grp]
            mask = np.zeros(k + n, bool)
            mask[:k] = True
            for i in ridx:
                mask[k + i] = True
            sub = _sub(a, mask)
            graded = {}
            for c in sorted(set(cl[i] for i in ridx)):
                mc = np.zeros(k + n, bool)
                if c == (0, 0, 0, 0):
                    mc[:k] = True
                for i in ridx:
                    mc[k + i] = cl[i] == c
                graded[c] = _sub(a, mc).shape[1] - (6 if c == (0, 0, 0, 0) else 0)
            info.append({"components": grp, "n_roots": len(ridx), "derived": _derived(f, sub),
                         "graded": graded,
                         "I_weighted": sum(1 for i in ridx if np.abs(r[i] @ d["Ic"]).max() > 1e-9)})
        out["blocks"] = info
    return out


def quark_doublet_patterns(weights) -> int:
    """Number of (3,2) weight patterns among the 27 family I-charges for root I-weights in
    `weights`: a unit triangle (q, q + a, q + a + b with a, b, a + b in the set) all of whose points
    are shifted into the 27 by some r in the set that is not an edge of the triangle. Roots of zero
    I-weight act trivially on the 27 (each I-weight space is one-dimensional), so this is a
    necessary condition for a family-blind (3,2) (as in R1473, without fixing which roots form
    which factor)."""
    w = {tuple(x) for x in weights} - {(0,) * 6}
    st = b27.sector_supports()["theta"]
    add = b27._add
    tri = [(q, add(q, a), add(q, a, b)) for q in st for a in w if add(q, a) in st
           for b in w if add(a, b) in w and add(q, a, b) in st]
    count = 0
    for t in tri:
        edges = {tuple(x - y for x, y in zip(t[i], t[j], strict=True))
                 for i in range(3) for j in range(3)}
        count += sum(1 for r in w if r not in edges and all(add(p, r) in st for p in t))
    return count


def subball_root_weights() -> set:
    """The I-weights of the 120 sub-ball roots (D4^5)."""
    return {w for v in b27._root_weights().values() for w in v}


# ================================================================ R1481: the A2 point of H

def rho_point() -> dict:
    """Sub-ball point where the root orbit of h = (-1,-1,-1,0) in H is massless (T = rho type)."""
    d = setup()
    gh = d["G"][:4, :4]
    th = d["Th"][:4, :4]
    h = np.array([-1, -1, -1, 0])
    span = np.vstack([h, h @ th])
    c = np.array(_left_kernel(sp.Matrix((gh @ span.T).tolist())).T.tolist(), dtype=int).T
    vh = next(x @ c for x in itertools.product(range(-2, 3), repeat=c.shape[0])
              if (x @ c) @ gh @ (x @ c) < 0)
    v = np.concatenate([vh, np.zeros(20, dtype=int)])
    r = left_roots(v)
    hr = [x for x in r if x[:4].any()]
    pts = point_algebra(r)
    cls_h = sorted(set(family_class(x) for x in hr))
    iso = all(pairing(x, y) == 0 for x in hr for y in hr)
    return {"v": v, "algebra": pts, "H_roots": len(hr), "H_classes": cls_h,
            "H_line_isotropic": iso, "H_roots_pure": all(not x[4:].any() for x in hr)}


def clock_charges() -> np.ndarray:
    """Charges of the 3 fixed points under the two hermitian combinations of the class +-c
    currents (sigma_c = diag(1, omega, omega^2)): the weights of a triplet."""
    s = np.diag([1, OMEGA, OMEGA ** 2])
    j1, j2 = s + s.conj().T, 1j * (s - s.conj().T)
    return np.real(np.array([np.diag(j1), np.diag(j2)]).T)


# ================================================================ R1482: the point P*

def pstar() -> dict:
    """The point P*: D4 span, left roots, invariant algebra by blocks and family classes."""
    d = setup()
    gl, tl = d["GL"], d["TL"]
    a, b = np.array(D4_ALPHA), np.array(D4_BETA)
    s = np.vstack([a, a @ tl, b, b @ tl])
    gram = s @ gl @ s.T
    v = np.array(V_PSTAR)
    lwm = d["Lw_M"]
    ortho = [int(x @ d["G"] @ v) for x in (s @ lwm)]
    r = left_roots(v)
    alg = point_algebra(r, blocks=True)
    su3 = next(bk for bk in alg["blocks"] if len(bk["components"]) == 1)
    comp = b26._components(r, d["G"])
    fixed_c = su3["components"][0]
    fr = [x for i, x in enumerate(r) if comp[i] == fixed_c]
    classes = sorted(set(family_class(x) for x in fr))
    noncommuting = any(pairing(x, y) != 0 for x in fr for y in fr)
    return {"gram": gram, "det": int(round(np.linalg.det(gram))), "v2": int(v @ d["G"] @ v),
            "orthogonal": ortho, "algebra": alg, "su3_block": su3, "su3_classes": classes,
            "su3_noncommuting": noncommuting}


# ================================================================ R1483: scan of B^4

def _proj_lw(x: np.ndarray) -> np.ndarray:
    d = setup()
    lw, g = d["Lw_M"], d["G"]
    return np.linalg.solve(lw @ g @ lw.T, lw @ g @ x) @ lw


@cache
def class0_window(bound: float = 6.0) -> np.ndarray:
    """Class-0 roots of M with majorant norm <= bound at a reference sub-ball point."""
    d = setup()
    g, gs = d["G"], d["Gs"]
    v0 = np.zeros(24, dtype=int)
    v0[:4] = [1, 0, -2, 1]
    vs = sp.Matrix([v0.tolist()])
    p = sp.Matrix.vstack(vs, vs * sp.Matrix(d["Th"].tolist()))
    x = gs * p.T
    q = gs - 2 * x * (p * gs * p.T).inv() * x.T
    lt = sp.Matrix(lll_gram(q.tolist()))
    qr = np.array((lt * q * lt.T).tolist(), dtype=float)
    li = np.array(lt.tolist(), dtype=int)
    out = set()
    for z in short_vectors(qr.tolist(), bound):
        y = np.array(z) @ li
        if y.any() and y @ g @ y == 2 and family_class(y) == (0, 0, 0, 0):
            out.add(tuple(int(t) for t in y))
            out.add(tuple(int(-t) for t in y))
    return np.array(sorted(out), dtype=int)


def scan_b4(seed: int, n_points: int, bound: float = 6.0, max_orbits: int = 4) -> list[dict]:
    """Random points of B^4 where 1..max_orbits orbits of class-0 roots of the window are made
    massless (v a random negative vector of L_omega orthogonal to their L_omega projections)."""
    d = setup()
    g, th, lw = d["G"], d["Th"], d["Lw_M"]
    glw = lw @ g @ lw.T
    cand = class0_window(bound)
    xs = np.array([_proj_lw(c) for c in cand])
    rng = np.random.default_rng(seed)
    res, tries = [], 0
    while len(res) < n_points and tries < 200 * n_points:
        tries += 1
        m = int(rng.integers(1, max_orbits + 1))
        idx = rng.choice(len(cand), size=m, replace=False)
        s = np.vstack([np.vstack([xs[i], xs[i] @ th]) for i in idx])
        s = s[np.linalg.norm(s, axis=1) > 1e-12]
        if len(s) == 0:
            continue
        u, sv, _ = np.linalg.svd(s.T, full_matrices=False)
        bsp = u[:, sv > 1e-9]
        if np.linalg.eigvalsh(bsp.T @ g @ bsp).min() < 1e-9:
            continue
        a = lw @ g @ s.T
        arat = sp.Matrix([[sp.nsimplify(t, tolerance=1e-9, rational=True) for t in row]
                          for row in a.T.tolist()])
        ns = arat.nullspace()
        if not ns:
            continue
        c = np.array(sp.Matrix.hstack(*[w * sp.ilcm(*[sp.fraction(t)[1] for t in w])
                                        for w in ns]).T.tolist(), dtype=float)
        gc = c @ glw @ c.T
        v = None
        for _ in range(3000):
            cc = rng.integers(-5, 6, size=len(c))
            if cc @ gc @ cc < -1e-9:
                v = cc @ c
                break
        if v is None:
            continue
        vm = np.round(v @ lw).astype(int)
        r = left_roots(vm)
        alg = point_algebra(r)
        alg["n_orbits"] = m
        res.append(alg)
    return res
