"""R330-R334, R399: the 6A x Z6-II model at its Gepner point in Kac form
(lattice automorphism + shift).

Author: opus-5.5-high (2026-12-16). Note: notes/core-14.md. Only the primes 2 and 3.

At the Gepner point (R318) the left lattice Gamma_L (rank 22, det 27) has the roots
E6 + D7 + E7 and the twist sigma (standard lift of g) is, on the left, a lift of a lattice
isometry g_L whose fixed Cartan (B1, rank 6) is much smaller than the Cartan of the invariant
algebra g0 (rank 18). Kac's theorem: sigma is conjugate, by an inner automorphism of the left
current group (a symmetry of the whole heterotic CFT), to

    sigma' = hat(g') e^{2 pi i s.p},   g' = g w  (w in the Weyl group of the roots),

with g' preserving a Weyl chamber (a diagram automorphism tau on the roots, times g on the
right) and s a shift in the g'-fixed space. Then the twisted states' momenta are their gauge
weights: the Cartan of g0 is the g'-fixed space V^{g'} (rank 18).

Part A (R330): g' = g w by reflections (w in the Weyl group of the roots orthogonal to B1, so the
B1 charges are untouched). On the left, g' = tau has order 2: it fixes 18 directions (E7, F4 in
E6, B6 in D7 and one central direction) and reverses 4. The fixed lattice I1 = Gamma^{g'} has
det 48 and roots D4 + D6 + E7.
Part B (R331): the shift. chi(p) = e(s.p) on I1 is read off numerically from sigma itself: a
Cartan h0 of g0 containing B1, the Cartan h of g_L centralising h0 (sigma-stable), its roots
matched to the lattice roots (simple roots, Cartan matrix, B1 pairings, compatible with
sigma <-> g'), and the sigma-eigenvalues on the g'-fixed root vectors and on the pairs
{alpha, tau alpha}. 252 phase equations fix chi on I1 uniquely (rank 18 mod 2 and mod 3). Exact
check: the twining character Tr sigma' (theta series of I1 with character chi over the eta
quotient of g') equals that of sigma (theta of B1 over the eta quotient of g), resolved by the
B1 charge.
Part C (R332-R334, R399): the massless spectrum with g0 weights: untwisted sector from the
sigma'-eigenspaces of g_L; twisted sectors k = 1..5 from weight-resolved modular traces
(as core_twelve, with I1 and the character chi in place of B1) and, for k = 2, 3, 4, a direct
count with momenta in I_k^* + k s (p_R = 0); anomalies, Green-Schwarz and families.

Conventions as core_twelve: lattice vectors are rows (Gamma coordinates of model_basis), g acts
by x -> x g; the right movers and the R-sector conventions are those of core_twelve (left-handed
fermions: r_0 = -1/2).
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_twelve as ct
from strings4d.core_h4 import vacuum
from strings4d.lattice_lift import StandardLift, integer_kernel
from strings4d.rootless_spectrum import Series, e, frac

F = Fraction
KEY = ct.KEY
V = ct.V
LEFT_FRAME = {1: 16, 2: 4}  # g' = tau on the 24 transverse left bosons: 1^20 (-1)^4
LEFT_BOSONS = [F(1, 2)] * 2  # the 4 reversed directions as 2 complex bosons
NLF = 20  # untwisted real left bosons under sigma': light cone 2 + V^{g'} 18
NRF = ct.NRF

# chi(v_i) = e(CHI[i] / 6) on the basis v_i = integer_kernel(g' - 1) of I1 (R331), for 6A.
CHI = {KEY: (4, 2, 2, 0, 4, 4, 2, 2, 0, 4, 4, 1, 4, 0, 4, 5, 3, 2),
       (7, -5, -5, 7): (3, 4, 0, 1, 2, 4, 0, 1, 4, 3, 2, 1, 0, 5, 5, 2, 1, 3)}


def _np(m) -> np.ndarray:
    return np.array([[int(x) for x in row] for row in m.tolist()], dtype=np.int64)


def _fr(x) -> F:
    x = sp.Rational(x)
    return F(int(x.p), int(x.q))


# ------------------------------------------------------------------ Part A: the Kac frame


@cache
def kac_frame(key: tuple = KEY, seed: int = 1) -> dict:
    """g' = g w with w a product of reflections in roots orthogonal to B1, such that g' maps
    the positive system of x = b + eps y (b generic in B1) to itself. Returns g' (Gamma
    coordinates, rows), the reflections, the positive and simple roots, and checks."""
    mb = ct.model_basis(key)
    gr = ct.gepner_roots(key)
    gm = _np(mb["gram"])
    r = _np(mb["g"])
    n = gm.shape[0]
    roots = np.array(gr["roots"], dtype=np.int64)
    b1 = _np(integer_kernel(mb["g"] - sp.eye(n)))
    rng = np.random.default_rng(seed)
    bco = rng.normal(size=b1.shape[0])
    x = bco @ b1 + 1e-4 * (rng.normal(size=len(roots)) @ roots)
    gf = gm.astype(float)
    ax = roots @ gf @ x
    assert np.min(np.abs(ax)) > 1e-9
    pos = roots[ax > 0]
    posset = {tuple(a) for a in pos}
    simple = np.array([a for a in pos if not any(tuple(a - b) in posset for b in pos)])
    w = np.eye(n, dtype=np.int64)
    cur = x @ r.astype(float)
    used = []
    while True:
        bad = [a for a in simple if a @ gf @ cur < -1e-12]
        if not bad:
            break
        a = bad[0]
        s = np.eye(n, dtype=np.int64) - np.outer(gm @ a, a)
        cur, w = cur @ s, w @ s
        used.append(a)
    gp = r @ w
    order = next(k for k in range(1, 13)
                 if np.array_equal(np.linalg.matrix_power(gp, k), np.eye(n, dtype=np.int64)))
    return {"gp": gp, "w": w, "reflections": len(used), "roots": roots, "positive": pos,
            "simple": simple, "b1": b1, "gram": gm, "b_coeffs": bco,
            "isometry": bool(np.array_equal(gp @ gm @ gp.T, gm)),
            "reflections_fix_b1": all(not np.any(b1 @ gm @ a) for a in used),
            "preserves_chamber": {tuple(a @ gp) for a in pos} == posset, "order": order}


def kac_summary(key: tuple = KEY) -> dict:
    """Characteristic polynomial of g', its fixed ranks, the fixed lattice I1 (det, discriminant
    invariants, root components) and the order of the left part tau."""
    from sympy.matrices.normalforms import smith_normal_form

    from strings4d.core_h4 import root_components

    kf = kac_frame(key)
    gps = sp.Matrix(kf["gp"].tolist())
    n = gps.shape[0]
    i1 = fixed_lattice(key)
    g1 = i1["gram"]
    snf = smith_normal_form(g1, domain=sp.ZZ)
    return {"charpoly": sp.factor(gps.charpoly(sp.Symbol("x")).as_expr()),
            "fixed_ranks": [n - (gps**k - sp.eye(n)).rank() for k in range(1, 7)],
            "I1_det": int(g1.det()), "I1_disc": [int(snf[i, i]) for i in range(n - 10)
                                                 if abs(int(snf[i, i])) > 1],
            "I1_roots": root_components(g1)}


@cache
def fixed_lattice(key: tuple = KEY) -> dict:
    """I1 = Gamma ∩ ker(g' - 1): basis rows (Gamma coordinates) and Gram."""
    kf = kac_frame(key)
    gm = sp.Matrix(kf["gram"].tolist())
    n = gm.shape[0]
    basis = integer_kernel(sp.Matrix(kf["gp"].tolist()) - sp.eye(n))
    return {"basis": basis, "gram": basis * gm * basis.T}


# --------------------------------------------------------- Part B: the shift from sigma


def conjugation_character(key: tuple = KEY, seed: int = 5, verbose: bool = False) -> dict:
    """chi on I1, read off from sigma (slow, floating point on an exact algebra; ~3 min).

    h0: a Cartan of g0 containing B1 (centraliser in g0 of b + small element of the
    B1-centraliser); h: its centraliser in g_L (a sigma-stable Cartan, dim 22). The h-roots are
    matched to the lattice roots through simple roots of chambers containing the same generic
    b in B1 (Cartan matrix + B1 pairings); every matching is checked to intertwine sigma and
    g'. For g'-fixed roots alpha: e(s.alpha) = (sigma-eigenvalue) (-1)^{q'(alpha)}; for pairs:
    e(s.(alpha + g' alpha)) = c(alpha) c(g' alpha) (-1)^{q'(alpha) + q'(alpha g')}, q' the
    standard-lift sign of g'. The linear system for chi (mod 2 and mod 3, with chi = 1 on B1)
    is solved and its rank and consistency are returned."""
    ca = ct.current_algebra(key)
    gr = ct.gepner_roots(key)
    kf = kac_frame(key)
    kl = np.array(gr["basis"].tolist(), dtype=float)
    gmi = kf["gram"]
    nh, n, sig, idx, eps = ca["nh"], ca["n"], ca["sigma"], ca["idx"], ca["eps"]
    roots = np.array(ca["roots"], dtype=np.int64)
    ads = np.array(ct.ad_matrices(key))

    def ad(v):
        return np.tensordot(v, ads, axes=(0, 0))

    def null(m, tol=1e-7):
        _, s, vh = np.linalg.svd(m)
        return vh[int(np.sum(s > tol * max(1, s[0]))):].conj().T

    def vals(vec, ops):
        return np.array([np.vdot(vec, o @ vec) / np.vdot(vec, vec) for o in ops])

    b1 = kf["b1"]
    b1c = np.linalg.lstsq(kl.T, b1.T.astype(float), rcond=None)[0].T
    b1el = np.zeros((b1.shape[0], n))
    b1el[:, :nh] = b1c
    adb = [ad(b) for b in b1el]
    w, v = np.linalg.eig(sig)
    g0, _ = np.linalg.qr(v[:, np.abs(w - 1) < 1e-8])
    z = g0 @ null(np.vstack([a @ g0 for a in adb]), 1e-8)
    rng = np.random.default_rng(seed)
    y = rng.normal(size=len(b1el)) @ b1el + 0.05 * (z @ rng.normal(size=z.shape[1]))
    h0 = g0 @ null(ad(y) @ g0)
    h = null(np.vstack([ad(h0[:, i]) for i in range(h0.shape[1])]))
    t = h @ (rng.normal(size=h.shape[1]) + 1j * rng.normal(size=h.shape[1]))
    w, v = np.linalg.eig(ad(t))
    rv = v[:, np.abs(w) > 1e-6]
    adh = [ad(h[:, j]) for j in range(h.shape[1])]
    hv = np.array([vals(rv[:, i], adh) for i in range(rv.shape[1])])
    bp = np.array([vals(rv[:, i], adb) for i in range(rv.shape[1])]).real
    kform = np.zeros((n, n), dtype=complex)
    kform[:nh, :nh] = np.array(gr["gram"].tolist(), dtype=float)
    for a, i in idx.items():
        ma = tuple(-x for x in a)
        kform[nh + i, nh + idx[ma]] = eps(a, ma)
    ip = hv @ np.linalg.inv(h.T @ kform @ h) @ hv.T
    ad0 = [ad(h0[:, j]) for j in range(h0.shape[1])]
    r0 = np.array([vals(rv[:, i], ad0) for i in range(rv.shape[1])])
    sel: list[int] = []
    for i in range(len(r0)):
        if np.linalg.matrix_rank(r0[[*sel, i]], tol=1e-6) > len(sel):
            sel.append(i)
    coef = np.linalg.lstsq(r0[sel], rng.normal(size=len(sel)), rcond=None)[0]
    bco = kf["b_coeffs"]  # the same generic b as the Kac chamber
    ady = ad(bco @ b1el + 1e-3 * (h0 @ coef))
    yv = np.array([np.vdot(rv[:, i], ady @ rv[:, i]) / np.vdot(rv[:, i], rv[:, i])
                   for i in range(rv.shape[1])])
    posh = [i for i in range(len(yv)) if yv[i].real > 0]
    posset = {tuple(a) for a in kf["positive"]}
    posl = [i for i in range(len(roots)) if tuple(roots[i]) in posset]  # g'-stable chamber

    def simple_of(pos, vec):
        keys = {tuple(np.round(vec[i], 5)) for i in pos}
        return [i for i in pos
                if not any(tuple(np.round(vec[i] - vec[j], 5)) in keys for j in pos if j != i)]

    sh = simple_of(posh, np.concatenate([hv.real, hv.imag], axis=1))
    sl = simple_of(posl, roots.astype(float))
    order = [sl[0]]  # Dynkin-connected order, so that the matching prunes early
    while len(order) < len(sl):
        rest = [i for i in sl if i not in order]
        nxt = [i for i in rest if any(roots[i] @ gmi @ roots[j] for j in order)]
        order.append((nxt or rest)[0])
    sl = order
    gl_, gh_ = roots[sl] @ gmi @ roots[sl].T, np.rint(ip[np.ix_(sh, sh)].real).astype(int)
    bl_, bh_ = roots[sl] @ gmi @ b1.T, bp[sh]
    m = len(sl)
    sols: list[dict] = []

    def bt(i, assign, used):
        if i == m:
            sols.append(dict(assign))
            return
        for j in range(m):
            if j in used or not np.allclose(bl_[i], bh_[j], atol=1e-6):
                continue
            if all(gl_[i, i2] == gh_[j, j2] for i2, j2 in assign.items()) and \
                    gl_[i, i] == gh_[j, j]:
                assign[i] = j
                used.add(j)
                bt(i + 1, assign, used)
                del assign[i]
                used.discard(j)

    bt(0, {}, set())
    if verbose:
        print("h0", h0.shape[1], "h", h.shape[1], "simple", len(sh), len(sl), "matchings",
              len(sols), flush=True)
    coefl = np.rint(np.linalg.lstsq(roots[sl].T.astype(float), roots.T.astype(float),
                                    rcond=None)[0].T).astype(int)
    assert np.array_equal(coefl @ roots[sl], roots)
    img, cs = [], []
    for j in range(rv.shape[1]):
        vv = sig @ rv[:, j]
        jj = int(np.argmax(np.abs(rv.conj().T @ vv) / np.linalg.norm(rv, axis=0)))
        c = np.vdot(rv[:, jj], vv) / np.vdot(rv[:, jj], rv[:, jj])
        assert np.linalg.norm(vv - c * rv[:, jj]) < 1e-8
        img.append(jj)
        cs.append(c)
    gp = kf["gp"]
    lift = StandardLift(sp.Matrix(gp.tolist()), sp.Matrix(gmi.tolist()))
    i1 = _np(fixed_lattice(key)["basis"])
    ridx = {tuple(a): i for i, a in enumerate(roots)}
    b1i = np.rint(np.linalg.lstsq(i1.T.astype(float), b1.T.astype(float), rcond=None)[0].T)
    systems = []
    for sol in sols:
        hf = coefl @ hv[[sh[sol[i]] for i in range(m)]]
        mp = [int(np.argmin(np.linalg.norm(hv - hf[i], axis=1))) for i in range(len(roots))]
        if not all(img[mp[i]] == mp[ridx[tuple(roots[i] @ gp)]] for i in range(len(roots))):
            continue
        rows, rhs = [], []
        for i, a in enumerate(roots):
            ag = a @ gp
            j = ridx[tuple(ag)]
            if j == i:
                val, vec = cs[mp[i]] * (-1) ** lift.q(a), a
            elif i < j and np.array_equal((a + ag) @ gp, a + ag):
                val = cs[mp[i]] * cs[mp[j]] * (-1) ** (lift.q(a) + lift.q(ag))
                vec = a + ag
            else:
                continue
            ang = (np.angle(val) / (2 * np.pi)) % 1
            k6 = round(ang * 6)
            assert abs(ang * 6 - k6) < 1e-6 and abs(abs(val) - 1) < 1e-8
            ci = np.rint(np.linalg.lstsq(i1.T.astype(float), vec.astype(float),
                                         rcond=None)[0]).astype(int)
            assert np.array_equal(ci @ i1, vec)
            rows.append([int(x) for x in ci])
            rhs.append(k6 % 6)
        rows += [[int(x) for x in r] for r in b1i]
        rhs += [0] * len(b1i)
        systems.append(_solve_mod6(rows, rhs))
    return {"matchings": len(sols), "compatible": len(systems), "equations": len(rhs) - len(b1i),
            "solutions": systems, "h_dim": h.shape[1], "h0_dim": h0.shape[1]}


def _solve_mod_p(rows: list, rhs: list, p: int) -> tuple[bool, int, list[int], list]:
    m = [[x % p for x in r] + [b % p] for r, b in zip(rows, rhs, strict=True)]
    ncol = len(rows[0])
    piv, r = [], 0
    for col in range(ncol):
        pr = next((i for i in range(r, len(m)) if m[i][col]), None)
        if pr is None:
            continue
        m[r], m[pr] = m[pr], m[r]
        inv = pow(m[r][col], -1, p)
        m[r] = [(x * inv) % p for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][col]:
                f = m[i][col]
                m[i] = [(x - f * y) % p for x, y in zip(m[i], m[r], strict=True)]
        piv.append(col)
        r += 1
    bad = any(not any(row[:ncol]) and row[ncol] for row in m)
    sol = [0] * ncol
    for i, col in enumerate(piv):
        sol[col] = m[i][ncol]
    kernel = []
    for free in (c for c in range(ncol) if c not in piv):
        v = [0] * ncol
        v[free] = 1
        for i, col in enumerate(piv):
            v[col] = (-m[i][free]) % p
        kernel.append(v)
    return bad, len(piv), sol, kernel


def _solve_mod6(rows: list, rhs: list) -> dict:
    b2, r2, s2, k2 = _solve_mod_p(rows, rhs, 2)
    b3, r3, s3, k3 = _solve_mod_p(rows, rhs, 3)
    chi = tuple(next(v for v in range(6) if v % 2 == x and v % 3 == y)
                for x, y in zip(s2, s3, strict=True))
    return {"consistent": not (b2 or b3), "rank2": r2, "rank3": r3, "chi": chi,
            "kernel2": k2, "kernel3": k3}


def chi_candidates(sol: dict) -> list[tuple]:
    """All chi (mod 6) compatible with one solved system: chi + (kernel mod 2, mod 3)."""
    out = set()
    for a in itertools.product(range(2), repeat=len(sol["kernel2"])):
        for b in itertools.product(range(3), repeat=len(sol["kernel3"])):
            x2 = [(c % 2 + sum(t * k[i] for t, k in zip(a, sol["kernel2"], strict=True))) % 2
                  for i, c in enumerate(sol["chi"])]
            x3 = [(c % 3 + sum(t * k[i] for t, k in zip(b, sol["kernel3"], strict=True))) % 3
                  for i, c in enumerate(sol["chi"])]
            out.add(tuple(next(v for v in range(6) if v % 2 == u and v % 3 == w)
                          for u, w in zip(x2, x3, strict=True)))
    return sorted(out)


@cache
def character(key: tuple = KEY) -> tuple:
    """chi on the basis of I1 (exponents mod 6): the stored value (6A, R331) or, for another
    shape, the unique solution of conjugation_character (all matchings must agree)."""
    if key in CHI:
        return CHI[key]
    cc = conjugation_character(key)
    sols = {s["chi"] for s in cc["solutions"]}
    assert cc["compatible"] and len(sols) == 1
    s = cc["solutions"][0]
    assert s["consistent"] and s["rank2"] == s["rank3"] == len(s["chi"])
    return s["chi"]


@cache
def shift(key: tuple = KEY) -> dict:
    """The shift s (Gamma coordinates, in span I1) with e(s.v_i) = chi_i."""
    i1 = fixed_lattice(key)
    chi = character(key)
    s = sp.Matrix([list(chi)]) / 6 * i1["gram"].inv() * i1["basis"]
    return {"s": s, "chi": chi}


def chi_of(vec, key: tuple = KEY) -> int:
    """chi(v) as an exponent mod 6 for v in I1 (Gamma coordinates)."""
    c = sp.Matrix([list(vec)]) * sp.Matrix(ct.model_basis(key)["gram"]) * shift(key)["s"].T
    x = 6 * c[0]
    assert x.is_integer, "not in I1"
    return int(x) % 6


def _theta_coeffs(gram: sp.Matrix, basis: sp.Matrix, gm: np.ndarray, bound: int,
                  weight) -> dict:
    """sum over v in the lattice (rows `basis`, Gamma coordinates) with v.v <= 2 bound of
    weight(v) q^{v.v/2}, as {(h, key): coefficient}, where weight(v) = (key, value)."""
    from strings4d.leech import lll_gram, short_vectors_exact

    t, red = lll_gram([[F(int(x)) for x in row] for row in gram.tolist()])
    tb = np.array((sp.Matrix(t) * basis).tolist(), dtype=object)
    out: dict = {}
    for v in short_vectors_exact(red, 2 * bound):
        p = np.array(v, dtype=object) @ tb
        h = F(int(p @ gm @ p), 2)
        k, wv = weight(p)
        out[(h, k)] = out.get((h, k), 0) + wv
    return out


def _det_series(mat: sp.Matrix, kl: sp.Matrix, gm: sp.Matrix, order: int) -> list[int]:
    """prod_{n >= 1} det(1 - q^n M|Gamma_L) up to q^order (integer coefficients); M acts on
    Gamma coordinates (rows), Gamma_L = span(kl)."""
    x = sp.Symbol("x")
    a = (kl * mat * gm * kl.T) * (kl * gm * kl.T).inv()
    coeffs = [int(c) for c in sp.Poly(a.charpoly(x).as_expr(), x).all_coeffs()]
    out = [1] + [0] * order
    for nn in range(1, order + 1):
        new = [0] * (order + 1)
        for i, u in enumerate(out):
            for j, c in enumerate(coeffs):
                if c and i + j * nn <= order:
                    new[i + j * nn] += u * c
        out = new
    return out


def twining_check(key: tuple = KEY, order: int = 2) -> dict:
    """Exact check of chi: Tr sigma' = Tr sigma on the left lattice VOA, resolved by the B1
    charge, to q^order. Only fixed momenta contribute, so this reads
        Theta_{I1, chi}(q, y) / prod_n det(1 - q^n g'_L) = Theta_{B1}(q, y) / prod_n
        det(1 - q^n g_L),
    checked as Theta_{I1,chi} prod det(1 - q^n g_L) = Theta_{B1} prod det(1 - q^n g'_L)."""
    mb = ct.model_basis(key)
    kf = kac_frame(key)
    gm = sp.Matrix(mb["gram"].tolist())
    gmo = np.array(gm.tolist(), dtype=object)
    b1 = sp.Matrix(kf["b1"].tolist())
    gb = b1 * gm * b1.T
    proj = gm * b1.T * gb.inv()
    kl = integer_kernel(gm * ct.gepner_planes(key).T)
    s = shift(key)["s"]
    sg = gm * s.T

    def b1key(p):
        return tuple(_fr(a) for a in sp.Matrix([list(p)]) * proj)

    lhs = _theta_coeffs(fixed_lattice(key)["gram"], fixed_lattice(key)["basis"], gmo, order,
                        lambda p: (b1key(p), e(_fr((sp.Matrix([list(p)]) * sg)[0]))))
    rhs = _theta_coeffs(gb, b1, gmo, order, lambda p: (b1key(p), 1.0))
    num = _det_series(sp.Matrix(mb["g"].tolist()), kl, gm, order)
    den = _det_series(sp.Matrix(kf["gp"].tolist()), kl, gm, order)

    def mul(d, ser):
        out: dict = {}
        for (h, k), v in d.items():
            for j, c in enumerate(ser):
                if c and h + j <= order:
                    out[(h + j, k)] = out.get((h + j, k), 0) + v * c
        return out

    a, b = mul(lhs, num), mul(rhs, den)
    keys = set(a) | set(b)
    return {"max_error": max(abs(a.get(k, 0) - b.get(k, 0)) for k in keys),
            "terms": len(keys), "nonzero": sum(1 for k in keys if abs(b.get(k, 0)) > 1e-9)}


# ------------------------------------------- Part C: weight-resolved traces in the Kac frame


@cache
def kernel_lattice(key: tuple = KEY) -> dict:
    """M = ker chi in I1 (index 6) with its Weil representation (numerical S, T), the
    representatives j v0 (chi(v0) = e(1/6)) of I1/M, and a map class -> index."""
    from strings4d.leech import _int_row_reduce

    i1 = fixed_lattice(key)
    chi = list(character(key))
    n = len(chi)
    col = sp.Matrix([*chi, 6])
    ker = integer_kernel(col)  # rows (c, t) with c.chi + 6 t = 0
    gens = [[int(x) for x in row[:n]] for row in ker.tolist()]
    h, _, rank = _int_row_reduce(gens)
    assert rank == n
    mc = sp.Matrix(h[:n])
    basis = mc * i1["basis"]
    gm = sp.Matrix(ct.model_basis(key)["gram"].tolist())
    gram = basis * gm * basis.T
    ginv = gram.inv()
    den = 1
    for x in ginv:
        den = math.lcm(den, sp.Rational(x).q)
    # discriminant group: elements as integer tuples (den * coordinates mod den)
    gens_d = [tuple(int(den * sp.Rational(x)) % den for x in ginv.row(i)) for i in range(n)]
    zero = (0,) * n
    elems = {zero}
    frontier = [zero]
    while frontier:
        new = []
        for x in frontier:
            for g in gens_d:
                y = tuple((a + b) % den for a, b in zip(x, g, strict=True))
                if y not in elems:
                    elems.add(y)
                    new.append(y)
        frontier = new
    els = sorted(elems)
    assert len(els) == abs(int(gram.det()))
    xa = np.array(els, dtype=np.int64)
    gi = _np(gram)
    num = (xa @ gi @ xa.T) % (den * den)  # b(x,y) den^2
    smat = np.exp(-2j * np.pi * num / (den * den)) / math.sqrt(len(els))
    qd = np.einsum("ij,jk,ik->i", xa, gi, xa) % (2 * den * den)
    tvec = np.exp(2j * np.pi * qd / (2 * den * den))
    # v0 in I1 with chi(v0) = 1 (mod 6): coordinates of v0 in M basis (rational)
    v0 = next(sp.Matrix([[int(i == j) for j in range(n)]]) for i in range(n) if chi[i] % 6 in
              (1, 5))
    if chi[[i for i in range(n) if chi[i] % 6 in (1, 5)][0]] % 6 == 5:
        v0 = -v0
    v0c = v0 * mc.inv()  # M coordinates
    reps = []
    for j in range(6):
        reps.append(tuple(int(den * (j * sp.Rational(x))) % den for x in v0c))
    index = {x: i for i, x in enumerate(els)}
    return {"basis": basis, "gram": gram, "den": den, "elements": els, "index": index,
            "S": smat, "T": tvec, "reps": reps, "zero": index[zero], "mc": mc}


class Tr(ct.Tr):
    """A trace in the Kac frame: one invariant factor M (Weil vector A) + oscillators."""


def untwisted_trace(l: int, key: tuple = KEY) -> Tr:  # noqa: E741
    """Z(0, l) for l prime to 6: fixed momenta I1 with character chi^l (a Weil vector on
    M*/M supported on I1/M), left bosons: 2 complex with eigenvalue -1 (tau), right as R317."""
    kl = kernel_lattice(key)
    a = np.zeros(len(kl["elements"]), dtype=complex)
    for j, x in enumerate(kl["reps"]):
        a[kl["index"][x]] += e(F(l * j, 6))
    const = 1.0
    left, right = [], []
    for th in LEFT_BOSONS:
        b = frac(l * th)
        const *= -2 * math.sin(math.pi * b)
        left.append((F(0), b))
    for th in ct.RIGHT_BOSONS:
        b = frac(-l * th)
        const *= -2 * math.sin(math.pi * b)
        right.append((F(0), b))
    eps = {(F(0), F(0)): 1, (F(0), F(1, 2)): -1, (F(1, 2), F(0)): -1, (F(1, 2), F(1, 2)): 1}
    ferm = [(c / 2, [(s, t - l * v) for v in V]) for (s, t), c in eps.items()]
    return Tr(0, l, const, [a], left, right, ferm, f"Z(0,{l})")


def _S(z: Tr, key: tuple) -> Tr:
    kl = kernel_lattice(key)
    const = z.const
    left, right = [], []
    for src, dst in ((z.left, left), (z.right, right)):
        for al, be in src:
            aa, bb = F(1, 2) + al, F(1, 2) + be
            const *= e(-aa * bb)
            dst.append((be, -al - 1))
    ferm = []
    for c, chars in z.ferm:
        cc = c
        new = []
        for a, b in chars:
            cc *= e(a * b)
            new.append((b, -a))
        ferm.append((cc, new))
    return Tr(z.l, -z.k, const, [kl["S"].T @ z.A[0]], left, right, ferm, z.word + "S")


def _T(z: Tr, key: tuple, inverse: bool = False) -> Tr:
    kl = kernel_lattice(key)
    sgn = -1 if inverse else 1
    const = z.const * e(sgn * F(-NLF, 24)) * e(sgn * F(NRF, 24))

    def th_shift(a, b, direction):
        if direction > 0:
            return e(-a * (a + 1) / 2), (a, a + b + F(1, 2))
        return e(a * (a + 1) / 2), (a, b - a - F(1, 2))

    left = []
    for al, be in z.left:
        ph, (a2, b2) = th_shift(F(1, 2) + al, F(1, 2) + be, sgn)
        const *= e(sgn * F(1, 24)) / ph
        left.append((a2 - F(1, 2), b2 - F(1, 2)))
    right = []
    for al, be in z.right:
        ph, (a2, b2) = th_shift(F(1, 2) + al, F(1, 2) + be, -sgn)
        const *= e(-sgn * F(1, 24)) / ph
        right.append((a2 - F(1, 2), b2 - F(1, 2)))
    ferm = []
    for c, chars in z.ferm:
        cc = c
        new = []
        for a, b in chars:
            ph, (a2, b2) = th_shift(a, b, -sgn)
            cc *= ph * e(sgn * F(1, 24))
            new.append((a2, b2))
        ferm.append((cc, new))
    tp = kl["T"] if not inverse else kl["T"].conj()
    return Tr(z.k, z.l + sgn * z.k, const, [z.A[0] * tp], left, right, ferm,
              z.word + ("t" if inverse else "T"))


def _left_series(z: Tr, cut: F = ct.ONE) -> Series:
    s = ct._eta_power(NLF, cut + 3)
    for al, be in z.left:
        s = s * ct._boson_factor(al, be, cut + 2)
    return Series(s.t, cut)


@cache
def dual_momenta(key: tuple = KEY, max_h: F = ct.ONE) -> list[tuple]:
    """All p in M* with p^2/2 <= max_h: (Gamma coordinates as Fractions, h, class index)."""
    from strings4d.leech import lll_gram, short_vectors_exact

    kl = kernel_lattice(key)
    gi = kl["gram"].inv()
    t, red = lll_gram([[_fr(x) for x in row] for row in gi.tolist()])
    tm = sp.Matrix(t)
    out = []
    den = kl["den"]
    for v in short_vectors_exact(red, 2 * max_h):
        y = sp.Matrix([v]) * tm  # coordinates in the dual basis (rows of gi)
        x = y * gi  # M coordinates of p
        p = x * kl["basis"]
        h = _fr((y * gi * y.T)[0]) / 2
        cls = kl["index"][tuple(int(den * sp.Rational(a)) % den for a in x)]
        out.append((tuple(_fr(a) for a in p), h, cls))
    return out


def _resolved(z: Tr, key: tuple) -> dict:
    ls = _left_series(z)
    rc = ct.right_coefficients(z)
    out: dict = {}
    for p, h, cls in dual_momenta(key):
        lc = ls.coeff(-h)
        if abs(lc) < 1e-12:
            continue
        amp = z.const * lc * z.A[0][cls]
        if abs(amp) < 1e-12:
            continue
        for r, v in rc.items():
            out[(p, r)] = out.get((p, r), 0) + amp * v
    return {k: v for k, v in out.items() if abs(v) > 1e-9}


@cache
def trace(k: int, l: int, which: int = 0, key: tuple = KEY) -> dict:  # noqa: E741
    st, w = ct.words()[(k % 6, l % 6)][which]
    z = untwisted_trace(st, key)
    for ch in w:
        z = _S(z, key) if ch == "S" else _T(z, key, inverse=(ch == "t"))
    assert (z.k % 6, z.l % 6) == (k % 6, l % 6)
    return _resolved(z, key)


# ------------------------------------------------------------- direct counts N0(k)


def degeneracy(k: int, key: tuple = KEY) -> int:
    """NSV degeneracy of the g'^k sector: sqrt(det'(1 - g'^k) / |I_k^*/I_k|)."""
    x = sp.Symbol("x")
    kf = kac_frame(key)
    gps = sp.Matrix(kf["gp"].tolist())
    n = gps.shape[0]
    gm = sp.Matrix(kf["gram"].tolist())
    ik = integer_kernel(gps**k - sp.eye(n))
    p = sp.Poly((gps**k).charpoly(x).as_expr(), x)
    while p.eval(1) == 0:
        p = sp.Poly(sp.quo(p.as_expr(), x - 1), x)
    d2 = F(abs(int(p.eval(1))), abs(int((ik * gm * ik.T).det())))
    d = math.isqrt(d2.numerator)
    assert d2.denominator == 1 and d * d == d2.numerator
    return d


def left_vacuum(k: int) -> F:
    return vacuum(LEFT_FRAME, k)


def left_fock(k: int) -> dict:
    modes = [F(1)] * NLF
    for th in LEFT_BOSONS:
        ph = frac(k * th)
        modes += [F(1), F(1)] if ph == 0 else [ph, 1 - ph]
    return ct.fock_counts(modes, F(1))


@cache
def sector_momenta(k: int, key: tuple = KEY) -> list[tuple]:
    """Momenta of the sigma'^k sector that can be massless at the Gepner point: p in
    I_k^* + k s with p_R = 0 and p^2/2 <= -E_L (I_k = Gamma ∩ ker(g'^k - 1)). Returned as
    (Gamma coordinates, h, fixed by g')."""
    from strings4d.leech import lll_gram, short_vectors_exact

    kf = kac_frame(key)
    gm = sp.Matrix(kf["gram"].tolist())
    gps = sp.Matrix(kf["gp"].tolist())
    n = gm.shape[0]
    ik = integer_kernel(gps**k - sp.eye(n))
    dual = (ik * gm * ik.T).inv() * ik
    cons = dual * gm * ct.gepner_planes(key).T
    den = 1
    for v in cons:
        den = math.lcm(den, sp.Rational(v).q)
    basis = integer_kernel(cons * den) * dual
    gram = basis * gm * basis.T
    t, red = lll_gram([[_fr(x) for x in row] for row in gram.tolist()])
    tb = sp.Matrix(t) * basis
    sh = k * shift(key)["s"]
    gtb = tb * gm * tb.T
    c = (sh * gm * tb.T) * gtb.inv()  # coordinates of k s in the reduced basis
    assert (c * tb - sh).is_zero_matrix
    bound = -2 * left_vacuum(k)
    out = []
    for v in short_vectors_exact(red, bound, center=[-_fr(a) for a in c]):
        p = (sp.Matrix([v]) + c) * tb
        h = _fr((p * gm * p.T)[0]) / 2
        fixed = (p * gps - p).is_zero_matrix
        out.append((tuple(_fr(a) for a in p), h, fixed))
    return out


def n0(k: int, key: tuple = KEY) -> dict:
    """Signed direct count of the massless states of the sigma'^k sector, by (p, r)."""
    d = degeneracy(k, key)
    ev = left_vacuum(k)
    lf = left_fock(k)
    rs = ct.right_states(k)
    out = {}
    for p, h, _ in sector_momenta(k, key):
        nl = lf.get(-ev - h, 0)
        if not nl:
            continue
        for r, nr in rs.items():
            sgn = -1 if r[0].denominator == 2 else 1
            out[(p, r)] = sgn * d * nl * nr
    return out


def project(p: tuple, key: tuple = KEY) -> tuple:
    """Projection onto V^{g'} (the Cartan of g0): the average over the g'-orbit."""
    gp = kac_frame(key)["gp"]
    x = np.array(p, dtype=object)
    acc = x.copy()
    y = x
    for _ in range(5):
        y = y @ gp
        acc = acc + y
    return tuple(F(a) / 6 for a in acc)


@cache
def invariant_states(k: int, key: tuple = KEY) -> dict:
    """Signed number of sigma'-invariant massless states of the twisted sector k = 1..5, by
    (g0 weight in Gamma coordinates, r). k = 1, 5: (1/6) sum_l Z(k, l) from the traces. k = 2,
    3, 4: g'-fixed momenta: Z(k, l) from the traces for gcd(k, l, 6) = 1 and the direct count
    otherwise; momenta moved by g' (orbit 2, k = 2, 4): N0 / 2 at the projected weight.
    Checks the T-relations and that the traces live on the direct-count momenta."""
    ls = [l for l in range(6) if math.gcd(math.gcd(k, l), 6) == 1]  # noqa: E741
    z = {l: trace(k, l, 0, key) for l in ls}  # noqa: E741
    for l in ls:  # noqa: E741
        if (l + k) % 6 in z:
            assert ct._close(z[l], z[(l + k) % 6]), (k, l)
    out: dict = {}
    if len(ls) == 6:
        full = z
        moved: dict = {}
    else:
        base = n0(k, key)
        fixed = {p for p, _, f in sector_momenta(k, key) if f}
        bfix = {x: v for x, v in base.items() if x[0] in fixed}
        for l in ls:  # noqa: E741
            assert all(x[0] in fixed for x in z[l]), "trace momentum not in the sector"
        full = {l: z.get(l, bfix) for l in range(6)}  # noqa: E741
        moved = {}
        for (p, r), v in base.items():
            if p not in fixed:
                key2 = (project(p, key), r)
                moved[key2] = moved.get(key2, F(0)) + F(v, 2)
    for x in set().union(*full.values()):
        val = sum(full[j].get(x, 0) for j in range(6)) / 6
        assert abs(val.imag) < 1e-8 and abs(val.real - round(val.real)) < 1e-8, (k, x, val)
        if round(val.real):
            out[x] = out.get(x, 0) + round(val.real)
    for x, v in moved.items():
        assert v.denominator == 1
        if v:
            out[x] = out.get(x, 0) + int(v)
    return out


# ------------------------------------------------------------- untwisted sector and g0


@cache
def untwisted_states(key: tuple = KEY) -> list[tuple]:
    """sigma'-eigenvalues and g0 weights of the 22 + 282 left currents of g_L, exactly:
    (weight in Gamma coordinates, eigenvalue exponent mod 6). Cartan: g' eigenvalues (+1, -1).
    g'-fixed root alpha: (-1)^{q'(alpha)} e(s.alpha). Pair {alpha, g' alpha}: sigma'^2 =
    (-1)^{q'(alpha) + q'(alpha g')} e(s.(alpha + alpha g')) =: c, eigenvalues +-sqrt(c), at the
    weight (alpha + alpha g') / 2."""
    kf = kac_frame(key)
    gp, gm = kf["gp"], kf["gram"]
    lift = StandardLift(sp.Matrix(gp.tolist()), sp.Matrix(gm.tolist()))
    n = gm.shape[0]
    zero = (F(0),) * n
    out = [(zero, 0)] * 18 + [(zero, 3)] * 4
    roots = kf["roots"]
    ridx = {tuple(a): i for i, a in enumerate(roots)}
    for i, a in enumerate(roots):
        ag = a @ gp
        j = ridx[tuple(ag)]
        if j == i:
            ex = (3 * lift.q(a) + chi_of(a, key)) % 6
            out.append((tuple(F(int(x)) for x in a), ex))
        elif i < j:
            assert np.array_equal(ag @ gp, a)
            c2 = (6 * (lift.q(a) + lift.q(ag)) // 2 + chi_of(a + ag, key)) % 6  # in 1/6 units
            # c = e(c2/6); square roots e(c2/12), e(c2/12 + 1/2): exponents mod 6 need c2 even
            assert c2 % 2 == 0, "sigma' of order 12 on a pair"
            w = tuple(F(int(x) + int(y), 2) for x, y in zip(a, ag, strict=True))
            out.append((w, (c2 // 2) % 6))
            out.append((w, (c2 // 2 + 3) % 6))
    return out


def untwisted_counts(key: tuple = KEY) -> dict:
    st = untwisted_states(key)
    cnt = Counter(ex for _, ex in st)
    return {"vectors": cnt[0], "chiral_1": cnt[1], "chiral_2": cnt[2], "chiral_3": cnt[3],
            "eigenvalue_multiplicities": dict(sorted(cnt.items()))}


def _dot(a, b, gm) -> F:
    return sum((a[i] * sum(gm[i][j] * b[j] for j in range(len(b)) if gm[i][j]) for i in
                range(len(a)) if a[i]), F(0))


@cache
def g0_structure(key: tuple = KEY) -> dict:
    """g0 = sigma'-invariant currents: roots (weights of eigenvalue 1), simple components with
    simple roots and Cartan matrices, and an orthonormal-free basis of the u(1) directions
    (V^{g'} ∩ (root span)^perp) as rows of Gamma coordinates."""
    gm = [[int(x) for x in row] for row in kac_frame(key)["gram"].tolist()]
    roots = sorted({w for w, ex in untwisted_states(key) if ex == 0 and any(w)})
    nr = len(roots)
    adj = [[j for j in range(nr) if j != i and _dot(roots[i], roots[j], gm) != 0]
           for i in range(nr)]
    seen, comps = set(), []
    for i in range(nr):
        if i in seen:
            continue
        stack, comp = [i], {i}
        while stack:
            a = stack.pop()
            for b in adj[a]:
                if b not in comp:
                    comp.add(b)
                    stack.append(b)
        seen |= comp
        comps.append([roots[c] for c in sorted(comp)])
    rng = np.random.default_rng(3)
    gen = rng.normal(size=len(gm))
    gmf = np.array(gm, dtype=float)
    factors = []
    for comp in comps:
        rs = set(comp)
        pos = [a for a in comp if np.array(a, dtype=float) @ gmf @ gen > 0]
        ps = set(pos)
        simple = [a for a in pos if not any(tuple(x - y for x, y in zip(a, b, strict=True))
                                            in ps for b in pos if b != a)]
        cart = [[int(2 * _dot(a, b, gm) / _dot(b, b, gm)) for b in simple] for a in simple]
        factors.append({"roots": len(comp), "rank": len(simple), "simple": simple,
                        "cartan": cart, "type": _cartan_type(cart), "all": rs})
    factors.sort(key=lambda f: (f["type"], f["roots"]))
    # u(1) directions: V^{g'} ∩ (root span)^perp
    i1 = fixed_lattice(key)["basis"]
    gms = sp.Matrix(gm)
    span = sp.Matrix([list(a) for f in factors for a in f["simple"]])
    cons = i1 * gms * span.T
    u1 = integer_kernel(cons * _lcm_den(cons)) * i1
    return {"dim": len(roots) + len(i1.tolist()), "factors": factors, "u1": u1,
            "rank": i1.shape[0]}


def _lcm_den(m) -> int:
    den = 1
    for v in m:
        den = math.lcm(den, sp.Rational(v).q)
    return den


def _cartan_type(cart: list) -> str:
    n = len(cart)
    if n == 1:
        return "A1"
    nonsimply = any(x in (-2, -3) for row in cart for x in row)
    branch = any(sum(1 for j in range(n) if j != i and cart[i][j]) > 2 for i in range(n))
    if not nonsimply:
        return f"{'D' if branch else 'A'}{n}"
    # B_n / C_n: the short end (column with the -2 entry) decides
    for i in range(n):
        for j in range(n):
            if cart[i][j] == -2:
                # cart[i][j] = <alpha_i, alpha_j^vee> = -2: alpha_i is long, alpha_j short
                ends = [k for k in range(n) if sum(1 for m in range(n) if m != k and cart[k][m])
                        == 1]
                if n == 2:
                    return "C2"
                return f"{'B' if j in ends else 'C'}{n}"
    return f"?{n}"


# ------------------------------------------------------------- fermions and anomalies


def _gm(key: tuple = KEY) -> list:
    return [[int(x) for x in row] for row in kac_frame(key)["gram"].tolist()]


@cache
def left_fermions(key: tuple = KEY) -> dict:
    """Left-handed Weyl fermions by sector, as g0 weights (Gamma coordinates, with
    multiplicity). Untwisted: gauginos (eigenvalue 1) and the chiral multiplets E(e(V_j)),
    j = 1, 2, 3 (paired with psi^j; fermion r = e_j - (1/2)(1,1,1,1), r_0 = -1/2). Twisted
    k = 1..5: R states with r_0 = -1/2 at weight p, and CPT images (-p) of those with
    r_0 = +1/2, collected per conjugate pair of sectors {k, 6 - k}; each list must agree."""
    out: dict = {"gauginos": [], "untwisted": []}
    for w, ex in untwisted_states(key):
        if ex == 0:
            out["gauginos"].append(w)
        elif ex in (1, 2, 3):
            out["untwisted"].append(w)
    for name, pair in (("theta1+theta5", (1, 5)), ("theta2+theta4", (2, 4)), ("theta3", (3,))):
        minus, plus = [], []
        for k in pair:
            for (p, r), n in invariant_states(k, key).items():
                if r[0].denominator != 2:
                    continue
                assert n < 0
                (minus if r[0] < 0 else plus).extend([p] * (-n))
        neg = sorted(tuple(-x for x in p) for p in plus)
        assert sorted(minus) == neg, "CPT"
        out[name] = sorted(minus)
    for k in range(1, 6):
        out[f"theta{k}"] = sorted(p for (p, r), n in invariant_states(k, key).items()
                                  if r[0].denominator == 2 and r[0] < 0 for _ in range(-n))
    return out


def anomaly_test(fermions: list, key: tuple = KEY) -> dict:
    """Anomaly polynomial on the Cartan V^{g'} of g0 (coordinates c on the basis v_i of I1):
    P(c) = sum_mu (mu.c)^3, L(c) = sum_mu mu.c, Q(c) = c G1 c (the lattice metric = the gauge
    kinetic metric of the left currents). One-axion Green-Schwarz: P = lambda L Q (lambda = 1/4
    in this normalisation, from Tr Q_A / 24 = Tr Q_A^3 / (6 |t_A|^2)); no anomaly: P = L = 0."""
    i1 = fixed_lattice(key)
    gm = sp.Matrix(_gm(key))
    vb = np.array((i1["basis"] * gm).tolist(), dtype=object)
    mus = [list(np.array(p, dtype=object) @ vb.T) for p in fermions]
    den = 1
    for m in mus:
        for x in m:
            den = math.lcm(den, F(x).denominator)
    arr = np.array([[int(F(x) * den) for x in m] for m in mus], dtype=np.int64)
    lvec = arr.sum(axis=0)
    p3 = np.einsum("ai,aj,ak->ijk", arr, arr, arr)
    g1 = np.array(i1["gram"].tolist(), dtype=np.int64)
    sym = (np.einsum("i,jk->ijk", lvec, g1) + np.einsum("j,ik->ijk", lvec, g1)
           + np.einsum("k,ij->ijk", lvec, g1))  # 3 x sym(L Q), in units den
    lam = None
    ok = True
    for idx in itertools.product(range(len(lvec)), repeat=3):
        a, b = int(p3[idx]), int(sym[idx])
        if b == 0:
            ok = ok and a == 0
            continue
        val = F(a, b) * 3 / (den * den)  # P = lam L Q, P in den^3, L in den
        if lam is None:
            lam = val
        ok = ok and val == lam
    return {"n": len(fermions), "L_zero": not lvec.any(), "P_zero": not p3.any(),
            "factorizes": ok, "lambda": lam, "trQ": [F(int(x), den) for x in lvec]}


def anomalous_u1(key: tuple = KEY) -> dict:
    """The anomalous direction t_A (dual of L: L(x) = t_A . x), its norm, Tr Q_A and Tr Q_A^3."""
    allf = all_left_fermions(key)
    gm = sp.Matrix(_gm(key))
    t = sp.zeros(1, gm.shape[0])
    for p in allf:  # t_A = sum of the weights (in V^{g'}): L(x) = t_A . x
        t += sp.Matrix([list(p)])
    norm = (t * gm * t.T)[0]
    trq = norm
    trq3 = sum(((sp.Matrix([list(p)]) * gm * t.T)[0]) ** 3 for p in allf)
    return {"t_A": tuple(_fr(x) for x in t), "norm": _fr(norm), "trQ": _fr(trq),
            "trQ3": _fr(trq3), "gs_ratio": _fr(trq3) / (_fr(norm) * _fr(trq)) if norm else None}


def all_left_fermions(key: tuple = KEY) -> list:
    lf = left_fermions(key)
    return lf["gauginos"] + lf["untwisted"] + lf["theta1+theta5"] + lf["theta2+theta4"] + \
        lf["theta3"]


# --------------------------------------------------------- representations of g0


def _factor_data(f: dict, gm: list) -> dict:
    simple = f["simple"]
    cart = sp.Matrix(f["cartan"])
    gs = sp.Matrix([[_dot(a, b, gm) for b in simple] for a in simple])
    ainv = cart.inv()
    wgram = ainv * gs * ainv.T  # (omega_i, omega_j)
    rng = np.random.default_rng(3)
    gen = rng.normal(size=len(gm))
    gmf = np.array(gm, dtype=float)
    pos = [a for a in f["all"] if np.array(a, dtype=float) @ gmf @ gen > 0]
    poslab = [tuple(int(2 * _dot(a, s, gm) / _dot(s, s, gm)) for s in simple) for a in pos]
    return {"simple": simple, "cart": cart, "wgram": wgram, "pos": poslab,
            "rho": tuple([1] * len(simple)), "type": f["type"]}


def _ip(a, b, wgram) -> F:
    n = len(a)
    return sum((F(a[i]) * _fr(wgram[i, j]) * b[j] for i in range(n) for j in range(n)
                if a[i] and b[j]), F(0))


@cache
def _irrep_weights(fkey: int, hw: tuple, key: tuple = KEY) -> dict:
    """Weights (Dynkin labels) with multiplicities of the irrep hw of factor fkey (Freudenthal)."""
    fd = _factor_data(g0_structure(key)["factors"][fkey], _gm(key))
    cart = [[int(x) for x in row] for row in fd["cart"].tolist()]
    wg = fd["wgram"]
    rho = fd["rho"]
    lr = tuple(a + b for a, b in zip(hw, rho, strict=True))
    norm_top = _ip(lr, lr, wg)
    mult = {hw: 1}
    level = [hw]
    while level:
        cand = set()
        for mu in level:
            for i in range(len(cart)):
                cand.add(tuple(m - c for m, c in zip(mu, cart[i], strict=True)))
        new = []
        for mu in cand:
            if mu in mult:
                continue
            mr = tuple(a + b for a, b in zip(mu, rho, strict=True))
            dn = norm_top - _ip(mr, mr, wg)
            if dn == 0:
                continue
            s = F(0)
            for al in fd["pos"]:
                k = 1
                while True:
                    nu = tuple(m + k * a for m, a in zip(mu, al, strict=True))
                    if nu not in mult:
                        break
                    s += _ip(nu, al, wg) * mult[nu]
                    k += 1
            m = 2 * s / dn
            if m:
                assert m.denominator == 1
                mult[mu] = int(m)
                new.append(mu)
        level = new
    return mult


def _dim(fkey: int, hw: tuple, key: tuple = KEY) -> int:
    return sum(_irrep_weights(fkey, hw, key).values())


def weight_labels(p: tuple, key: tuple = KEY) -> tuple:
    """(Dynkin labels per factor, u(1) charges p.u_a) of a g0 weight."""
    g0 = g0_structure(key)
    gm = _gm(key)
    labs = []
    for f in g0["factors"]:
        labs.append(tuple(int(2 * _dot(p, s, gm) / _dot(s, s, gm)) for s in f["simple"]))
    u = tuple(_dot(p, tuple(_fr(x) for x in row), gm) for row in g0["u1"].tolist())
    return tuple(labs), u


def decompose(weights: list, key: tuple = KEY) -> Counter:
    """Decompose a multiset of g0 weights into irreps: Counter {(hw per factor, u1): mult}."""
    g0 = g0_structure(key)
    nf = len(g0["factors"])
    fds = [_factor_data(f, _gm(key)) for f in g0["factors"]]
    ainvs = [fd["cart"].inv() for fd in fds]
    w = Counter(weight_labels(p, key) for p in weights)

    def height(lab):
        return sum(sum(_fr(x) for x in (sp.Matrix([list(lb)]) * ai)) for lb, ai in
                   zip(lab, ainvs, strict=True))

    out: Counter = Counter()
    while True:
        w = Counter({k: v for k, v in w.items() if v})
        if not w:
            break
        assert all(v > 0 for v in w.values()), "negative multiplicity"
        top = max(w, key=lambda x: height(x[0]))
        labs, u = top
        assert all(x >= 0 for lb in labs for x in lb), "not dominant"
        m = w[top]
        out[top] += m
        chars = [_irrep_weights(i, labs[i], key) for i in range(nf)]
        for combo in itertools.product(*[c.items() for c in chars]):
            k = tuple(c[0] for c in combo)
            mult = math.prod(c[1] for c in combo)
            w[(k, u)] -= m * mult
    return out


def irrep_name(irrep: tuple, key: tuple = KEY) -> str:
    """Dimensions per non-abelian factor (A3: 'b' marks the conjugate of the end-node-0
    fundamental side) and the u(1) charges."""
    g0 = g0_structure(key)
    labs, u = irrep
    parts = []
    for i, (f, lb) in enumerate(zip(g0["factors"], labs, strict=True)):
        d = _dim(i, lb, key)
        tag = str(d)
        if f["type"][0] == "A" and f["rank"] > 1 and d > 1:
            conj = _conj_labels(f, lb)
            if conj != lb and sorted([lb, conj])[0] != lb:
                tag += "b"
        parts.append(tag)
    return "(" + ",".join(parts) + ")" + str(tuple(str(x) for x in u))


def _conj_labels(f: dict, lb: tuple) -> tuple:
    """Conjugate Dynkin labels for A_n (reverse the chain)."""
    cart = f["cartan"]
    n = len(cart)
    ends = [k for k in range(n) if sum(1 for m in range(n) if m != k and cart[k][m]) == 1]
    chain = [ends[0]]
    while len(chain) < n:
        chain.append(next(k for k in range(n) if k not in chain and cart[chain[-1]][k]))
    out = list(lb)
    for a, b in zip(chain, reversed(chain), strict=True):
        out[a] = lb[b]
    return tuple(out)


def conjugate(irrep: tuple, key: tuple = KEY) -> tuple:
    g0 = g0_structure(key)
    labs, u = irrep
    new = []
    for f, lb in zip(g0["factors"], labs, strict=True):
        new.append(_conj_labels(f, lb) if f["type"][0] == "A" and f["rank"] > 1 else lb)
    return tuple(new), tuple(-x for x in u)


def net_chirality(weights: list, key: tuple = KEY) -> dict:
    """Net number n(R) - n(Rbar) of left-handed fermions per complex irrep R of g0, and, for
    every su(N) factor (N >= 3), the net number of fundamentals minus antifundamentals
    (counted with the dimension of the rest of the irrep; which end is 'N' is a convention,
    so only the absolute value is meaningful)."""
    dec = decompose(weights, key)
    net: Counter = Counter()
    for r, m in dec.items():
        c = conjugate(r, key)
        if c == r:
            continue
        net[r] += m
        net[c] -= m
    net = Counter({r: v for r, v in net.items() if v > 0})
    g0 = g0_structure(key)
    sun = {}
    for i, f in enumerate(g0["factors"]):
        if f["type"][0] != "A" or f["rank"] < 2:
            continue
        tot = 0
        for (labs, _), m in dec.items():
            lb = labs[i]
            if _dim(i, lb, key) != f["rank"] + 1:
                continue
            rest = math.prod(_dim(j, labs[j], key) for j in range(len(labs)) if j != i)
            sgn = 1 if sorted([lb, _conj_labels(f, lb)])[0] == lb else -1
            tot += sgn * m * rest
        sun[i] = tot
    return {"net": net, "sun_net_fundamentals": sun, "irreps": dec}


def witten_anomaly(fermions: list, key: tuple = KEY) -> dict:
    """Global SU(2) anomaly of the pseudoreal factors (A1, C2, C3): (1/2) sum_mu <mu, theta^v>^2
    over the left-handed fermions, theta the highest (long) root; odd = anomalous."""
    g0 = g0_structure(key)
    gm = _gm(key)
    out = {}
    for i, f in enumerate(g0["factors"]):
        if f["type"][0] not in "AC" or f["type"] == "A3":
            continue
        longest = max(f["all"], key=lambda a: (_dot(a, a, gm), tuple(a)))
        nn = _dot(longest, longest, gm)
        tot = sum((2 * _dot(p, longest, gm) / nn) ** 2 for p in fermions)
        assert (tot / 2).denominator == 1
        out[i] = int(tot / 2) % 2
    return out


def b1_charges(key: tuple = KEY) -> list:
    """Rows: the B1 atom basis vectors e_a in Gamma coordinates (core_twelve charge basis)."""
    mb = ct.model_basis(key)
    n1 = mb["sizes"]["B1"]
    o = mb["offsets"]["B1"]
    n = mb["basis"].shape[0]
    rows = []
    for a in range(n1):
        x = [0] * n
        x[o + a] = 1
        rows.append(x)
    return sp.Matrix(rows) * mb["basis"].inv()


def b1_resolved(k: int, key: tuple = KEY) -> Counter:
    """Signed invariant massless states of sector k by (B1 charge q_a = p.e_a, r)."""
    gm = sp.Matrix(_gm(key))
    eb = b1_charges(key) * gm
    out: Counter = Counter()
    for (p, r), v in invariant_states(k, key).items():
        q = tuple(_fr(x) for x in sp.Matrix([list(p)]) * eb.T)
        out[(q, r)] += v
    return Counter({x: v for x, v in out.items() if v})


def r319_resolved(k: int, key: tuple = KEY) -> Counter:
    """The same from core_twelve: generic-point invariant states (R317) plus the states added at
    the Gepner point (R319), by (B1 charge, r)."""
    out: Counter = Counter()
    for (xs, r), v in ct.invariant_states(k, key).items():
        out[(ct.charge_vector(xs, key), r)] += v
    if k in (2, 3, 4):
        for (xs, r), v in ct.gepner_twisted_extra(k, key).items():
            out[(ct.charge_vector(xs, key), r)] += v
    return Counter({x: v for x, v in out.items() if v})


def b1_restriction(key: tuple = KEY) -> dict:
    """The full chiral index restricted to the gauge group common to the generic point and the
    Gepner point, U(1)^6 = B1 (it survives along every untwisted modulus, which is B1-neutral):
    the multiset of B1 charges of all left-handed fermions, per sector and in total, is
    vector-like iff it is symmetric under q -> -q. Also: is the anomalous direction t_A
    orthogonal to B1 (else the generic U(1)^6 would be anomalous)?"""
    gm = sp.Matrix(_gm(key))
    eb = b1_charges(key) * gm

    def q(p):
        return tuple(_fr(x) for x in sp.Matrix([list(p)]) * eb.T)

    lf = left_fermions(key)
    out = {}
    for name in ("gauginos", "untwisted", "theta1+theta5", "theta2+theta4", "theta3"):
        cnt = Counter(q(p) for p in lf[name])
        out[name] = cnt == Counter({tuple(-x for x in k): v for k, v in cnt.items()})
    tot = Counter(q(p) for p in all_left_fermions(key))
    out["total"] = tot == Counter({tuple(-x for x in k): v for k, v in tot.items()})
    out["tA_b1_charge"] = q(anomalous_u1(key)["t_A"])
    return out
