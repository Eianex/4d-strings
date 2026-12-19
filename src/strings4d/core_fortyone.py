"""R760-R764: the R714 lead -- Wilson lines on the spectator E8 of D4 + E8^2 (core-41).

Author: opus-5.5-high (2026-12-17). Note: notes/core-41.md. Only the primes 2 and 3.

core-36 (R713/R714) found six sigma-stable character lines W of the spectator E8_s of the
k_Y = 5/3 point D4 + E8^2 (Kac class s_3 = s_8 = 1), three of order 2 and three of order 3,
whose joint fixed algebra in E8_s is su(3)_1 + su(3)_1 + su(2)_1 + u(1)^k. Here we ask whether
any of them completes to a consistent Z6-II model.

A discrete Wilson line (R713 reading) is a group A of translations t_{u/p}, u in Gamma, acting on
V_Gamma by e^{2 pi i u.P/p}; U = A as a subspace of Gamma / p Gamma. Gamma = E8_s + M (E8_s
unimodular), and the action on E8_s is fixed by W: every u in U is a + m (mod p) with a =
sum f_i omega_i (or a multiple) and m in M / p M. The orbifold by <sigma-hat, A> exists iff

  (i)   U is sigma-stable;
  (ii)  U is totally isotropic (u . u' = 0 mod p, and u^2 = 0 mod 4 for p = 2): level matching
        of the A sectors;
  (iii) some even unimodular neighbour Gamma' (Gamma ∩ Gamma' = Gamma_0 = U^perp, Gamma'/Gamma_0
        lifting U; p^{d(d-1)/2} choices = the discrete torsion of A) is sigma-stable, and the
        sigma-orbifold of Gamma' is level matched in every twisted sector (`consistency`: lift of
        order 6, N_k lambda^2 / 2 integral on the duals of the g^k-fixed lattices; these sectors
        contain the Wilson-line-shifted fixed points).

R760 (`single_lines`): no one-dimensional U works (the m-norms in the sigma-eigenspace never
cancel a^2). R761 (`full_scan`): lemma -- a sigma-stable neighbour for U gives one for every
sigma-stable subgroup -- and the semisimple part of sigma (sigma^3 mod 3, sigma^2 mod 2) reduce
the question to the cyclic modules F_p[sigma](a + m), m in the semisimple eigenspace of M / p M
containing a: 3 (p = 2) and 19602 (p = 3) per line, none with a sigma-stable neighbour (sigma
permutes the torsion choices without fixed point, `sigma_on_complements`). R762 (`b1_after`):
the p = 2 groups also shrink the g-fixed lattice B1 = A2(2) to index 2 (theta momentum with
h = 1/24). R763: the same scan for all sigma-stable character lines of E8_s. R764: gauge algebras
of sampled consistent models of the other lines (`modules`, `g0_of`).
"""

from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from functools import cache
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d import core_twentysix as c26

F = Fraction
K = c26.BALANCED
NAME = "D4+E8^2"
HERE = Path(__file__).resolve().parents[2]
DATA = HERE / "tests" / "data" / "core41.json"
# the six R714 character lines (Bourbaki-ordered simple-root coordinates of core_thirtysix)
W_LINES = {2: ((0, 1, 1, 1, 0, 1, 0, 1), (1, 0, 0, 1, 0, 0, 1, 0), (1, 1, 1, 0, 0, 1, 1, 1)),
           3: ((0, 1, 1, 1, 0, 2, 0, 2), (1, 0, 0, 2, 0, 0, 2, 0), (1, 1, 1, 0, 0, 2, 2, 2))}


# ------------------------------------------------------------------ the point and its pieces


@cache
def point() -> dict:
    """Gram, g, the spectator E8 (simple roots, fundamental weights), M = E8_s^perp, the other
    root components (SM E8, D4) and the fixed lattice B1, all in Gamma coordinates."""
    from strings4d import core_thirtysix as c36
    from strings4d.lattice_lift import integer_kernel

    gm, g = c26._gm(K), c26._g(K)
    lr = c36.left_roots(NAME)
    comp = np.array(lr["comp"])
    spec = c36.e8_components(NAME)[0]
    assert c36.sigma_traces(spec) == [1, 5, -8, 5, 1]
    d = c36.e8_data(spec)
    simp = d["simp"]
    g8 = simp @ gm @ simp.T
    fund = np.rint(np.linalg.inv(g8.astype(float)) @ simp).astype(np.int64)
    assert np.array_equal(fund @ gm @ simp.T, np.eye(8, dtype=np.int64))
    mb = np.array(integer_kernel(sp.Matrix((gm @ simp.T).tolist())).tolist(), dtype=np.int64)
    gmm = np.rint(np.linalg.lstsq(mb.T.astype(float), (mb @ g).T.astype(float),
                                  rcond=None)[0].T).astype(np.int64)
    assert np.array_equal(gmm @ mb, mb @ g)
    specset = {tuple(x) for x in spec.tolist()}
    others = {}
    for cc in sorted(set(lr["comp"])):
        rs = lr["roots"][comp == cc]
        if tuple(rs[0]) in specset:
            continue
        others["E8" if len(rs) == 240 else "D4"] = rs
    b1 = np.array(integer_kernel(sp.Matrix((g - np.eye(28, dtype=np.int64)).tolist())).tolist(),
                  dtype=np.int64)
    return {"gm": gm, "g": g, "simp": simp, "fund": fund, "M": mb, "gM": gmm, "others": others,
            "B1": b1, "spec": spec}


def _left_kernel_mod(a: np.ndarray, p: int) -> np.ndarray:
    """Rows x (mod p) with x a = 0 mod p."""
    a = np.array(a, dtype=np.int64) % p
    r, c = a.shape
    m = np.hstack([a, np.eye(r, dtype=np.int64)])
    piv = 0
    for col in range(c):
        h = next((i for i in range(piv, r) if m[i, col] % p), None)
        if h is None:
            continue
        m[[piv, h]] = m[[h, piv]]
        m[piv] = (m[piv] * pow(int(m[piv, col]), -1, p)) % p
        for i in range(r):
            if i != piv and m[i, col]:
                m[i] = (m[i] - m[i, col] * m[piv]) % p
        piv += 1
    return m[piv:, c:]


def single_lines(p: int, f: tuple) -> dict:
    """The one-dimensional groups A = <t_{u/p}>, u = a + m with m g = lambda m mod p M: the
    lambda-eigenspace of g on M / p M and the norms m^2 there, against the needed -a^2."""
    pt = point()
    gm, g = pt["gm"], pt["g"]
    a = np.array(f, dtype=np.int64) @ pt["fund"]
    lam = next(x for x in range(1, p) if np.all((a @ g - x * a) % p == 0))
    e = _left_kernel_mod(pt["gM"] - lam * np.eye(20, dtype=np.int64), p)
    md = 4 if p == 2 else 3
    norms = sorted({int(((np.array(c) @ e) % p @ pt["M"]) @ gm @ ((np.array(c) @ e) % p @ pt["M"]))
                    % md for c in itertools.product(range(p), repeat=e.shape[0]) if any(c)})
    return {"lambda": lam, "eig_dim": int(e.shape[0]), "norms_mod": norms, "needed":
            (-int(a @ gm @ a)) % md, "exists": (-int(a @ gm @ a)) % md in norms}


def completions(p: int, f: tuple) -> dict:
    """Cyclic Wilson-line groups U = F_p[sigma] u, u = a + m, with m in C = {m in M / p M :
    m . alpha = 0 mod p for every root alpha of the SM E8 and of the D4} (the line acts only on
    the spectator E8 and on the torus), U isotropic (u . u g^k = 0 mod p, and u^2 = 0 mod 4 for
    p = 2). Distinct U only. Each with dim U and whether U pairs with B1."""
    pt = point()
    gm, g = pt["gm"], pt["g"]
    a = np.array(f, dtype=np.int64) @ pt["fund"]
    lam = next(x for x in range(1, p) if np.all((a @ g - x * a) % p == 0))
    r = np.vstack([pt["others"]["E8"], pt["others"]["D4"]])
    cb = _left_kernel_mod(pt["M"] @ gm @ r.T, p)
    out, seen = [], set()
    for c in itertools.product(range(p), repeat=cb.shape[0]):
        m = ((np.array(c) @ cb) % p) @ pt["M"]
        orb = [a + m]
        for _ in range(5):
            orb.append(orb[-1] @ g)
        orb = np.array(orb)
        gr = orb @ gm @ orb.T
        if np.any(gr % p) or (p == 2 and np.any(np.diag(gr) % 4)):
            continue
        basis = _rref_mod(orb, p)
        if basis in seen:
            continue
        seen.add(basis)
        ub = np.array(basis, dtype=np.int64)
        out.append({"m": m, "U": ub, "dim": len(basis),
                    "b1": bool(np.any((pt["B1"] @ gm @ ub.T) % p))})
    return {"a": a, "lambda": lam, "dim_C": int(cb.shape[0]), "groups": out}


def _rref_mod(rows, p: int) -> tuple:
    m = np.array(rows, dtype=np.int64) % p
    r = 0
    for col in range(m.shape[1]):
        h = next((i for i in range(r, len(m)) if m[i, col]), None)
        if h is None:
            continue
        m[[r, h]] = m[[h, r]]
        m[r] = (m[r] * pow(int(m[r, col]), -1, p)) % p
        for i in range(len(m)):
            if i != r and m[i, col]:
                m[i] = (m[i] - m[i, col] * m[r]) % p
        r += 1
    return tuple(map(tuple, m[:r].tolist()))


# ---------------------------------------------------------------- the neighbour lattices


def _hnf_rows(rows: np.ndarray) -> np.ndarray:
    from strings4d.leech import _int_row_reduce

    h, _, r = _int_row_reduce(np.array(rows, dtype=object).tolist())
    return np.array(h[:r], dtype=object)


def neighbours(ub: np.ndarray, p: int, keep_unstable: bool = False,
               build: bool = True) -> list[dict]:
    """Every even unimodular Gamma' with Gamma ∩ Gamma' = Gamma_0 = U^perp and Gamma'/Gamma_0 =
    lifts of U, that is g-stable. Lifts w_i = u_i + p y_i with characters c_j = (u_i . y_j)_i:
    integrality and evenness fix C + C^T, and the antisymmetric part (p^{d(d-1)/2} choices)
    labels the Lagrangian complements; g-stability is checked on each."""
    pt = point()
    gm, g = pt["gm"], pt["g"]
    n = gm.shape[0]
    ub = np.array(ub, dtype=np.int64)
    d = len(ub)
    # z_k in Gamma with u_i . z_k = delta_ik mod p
    du = (ub @ gm) % p                              # d x n
    z = []
    for k in range(d):
        rhs = np.zeros(d, dtype=np.int64)
        rhs[k] = 1
        z.append(_solve_mod(du, rhs, p))
    z = np.array(z, dtype=np.int64)
    s = ub @ gm @ ub.T
    ker = _left_kernel_mod(du.T, p)                # x with x . u_i = 0 mod p
    g0 = np.vstack([ker, p * np.eye(n, dtype=np.int64)])
    out = []
    pairs = [(i, j) for i in range(d) for j in range(i + 1, d)]
    for anti in itertools.product(range(p), repeat=len(pairs)):
        c = np.zeros((d, d), dtype=np.int64)        # c[i, j] = u_i . y_j
        for (i, j), v in zip(pairs, anti, strict=True):
            c[i, j] = (-(s[i, j] // p) - v) % p
            c[j, i] = v % p
        for i in range(d):
            if p == 2:
                c[i, i] = (-(s[i, i] // 4)) % 2
            else:
                c[i, i] = (-(s[i, i] // p) * pow(2, -1, p)) % p
        w = ub + p * ((c.T @ z) % p)                # y_j = sum_k c[k, j] z_k
        ww = w @ gm @ w.T
        if np.any(ww % (p * p)) or np.any(np.diag(ww) % (2 * p * p)):
            continue
        # g-stability: w_i g = sum_j s_ij w_j + p y_i with y_i in Gamma_0 (y_i . u_k = 0 mod p)
        stable = True
        for wi in w:
            y = wi @ g - _coords_mod(ub, wi @ g, p) @ w
            assert np.all(y % p == 0)
            if np.any(((y // p) @ gm @ ub.T) % p):
                stable = False
                break
        if (not stable and not keep_unstable) or not build:
            out.append({"anti": anti, "w": w, "g_stable": stable})
            continue
        h = _hnf_rows(np.vstack([p * g0, w]))
        assert len(h) == n
        b = np.array([[F(int(x), p) for x in row] for row in h], dtype=object)
        gram = b.dot(gm.astype(object)).dot(b.T)
        bi = np.array(sp.Matrix(b.tolist()).inv().tolist(), dtype=object)
        gg = b.dot(g.astype(object)).dot(bi)
        assert (_int(gg) is not None) == stable
        out.append({"anti": anti, "w": w, "basis": b, "binv": bi, "gram": gram, "g": gg,
                    "g_stable": stable})
    return out


def _coords_mod(ub: np.ndarray, x: np.ndarray, p: int) -> np.ndarray:
    """c with x = c . ub mod p (x in the span of the rows ub mod p)."""
    return _solve_mod(np.array(ub, dtype=np.int64).T % p, np.array(x, dtype=np.int64) % p, p)


def _solve_mod(a: np.ndarray, rhs: np.ndarray, p: int) -> np.ndarray:
    """x with a x = rhs mod p (a: d x n of full rank d)."""
    d, n = a.shape
    m = np.hstack([a % p, (rhs % p)[:, None]])
    piv, r = [], 0
    for col in range(n):
        h = next((i for i in range(r, d) if m[i, col] % p), None)
        if h is None:
            continue
        m[[r, h]] = m[[h, r]]
        m[r] = (m[r] * pow(int(m[r, col]), -1, p)) % p
        for i in range(d):
            if i != r and m[i, col]:
                m[i] = (m[i] - m[i, col] * m[r]) % p
        piv.append(col)
        r += 1
        if r == d:
            break
    x = np.zeros(n, dtype=np.int64)
    for i, col in enumerate(piv):
        x[col] = m[i, -1]
    assert np.all((a @ x - rhs) % p == 0)
    return x


def _int(m) -> np.ndarray | None:
    m = np.array(m, dtype=object)
    if all(F(x).denominator == 1 for x in m.flat):
        return np.array([[int(x) for x in r] for r in m], dtype=np.int64)
    return None


def _dual_basis(gram: sp.Matrix, rows: sp.Matrix) -> sp.Matrix:
    """Basis of the dual of the lattice spanned by rows (in the ambient coordinates)."""
    gr = rows * gram * rows.T
    return gr.inv() * rows


def consistency(nb: dict) -> dict:
    """Even / unimodular / g-stable, order of the standard lift, and level matching in every
    twisted sector (see the module docstring). Also the same numbers for Gamma itself."""
    from strings4d.lattice_lift import integer_kernel

    gi = _int(nb["gram"])
    gg = _int(nb["g"])
    out = {"integral": gi is not None, "g_integral": gg is not None}
    if gi is None or gg is None:
        out["ok"] = False
        return out
    out["even"] = bool(np.all(np.diag(gi) % 2 == 0))
    out["det"] = int(round(np.linalg.det(gi.astype(float))))
    out["g_isometry"] = bool(np.array_equal(gg @ gi @ gg.T, gi))
    g3 = np.linalg.matrix_power(gg, 3)
    out["lift_order6"] = bool(np.all(np.diag(g3 @ gi) % 2 == 0))   # x . x g^3 is additive mod 2
    gs, lm = sp.Matrix(gi.tolist()), {}
    for k in range(1, 6):
        gk = sp.Matrix(np.linalg.matrix_power(gg, k).tolist())
        nk = 6 // math.gcd(6, k)
        fix = integer_kernel(gk - sp.eye(28))
        dual = _dual_basis(gs, fix)
        q = dual * gs * dual.T
        ok = all((nk * q[i, i] / 2).is_integer for i in range(q.shape[0])) and \
            all((nk * q[i, j]).is_integer for i in range(q.shape[0]) for j in range(q.shape[0]))
        lm[k] = {"rank": fix.shape[0], "det": int((fix * gs * fix.T).det()), "ok": bool(ok)}
    out["level_matching"] = lm
    out["ok"] = bool(out["even"] and abs(out["det"]) == 1 and out["g_isometry"]
                     and out["lift_order6"] and all(v["ok"] for v in lm.values()))
    return out


def gamma_consistency() -> dict:
    pt = point()
    nb = {"gram": pt["gm"].astype(object), "g": pt["g"].astype(object)}
    return consistency(nb)


# ------------------------------------------------------- private modules at a neighbour


def modules(nb: dict, tag: str) -> dict:
    """Private copies of core_twelve / core_twentysix / core_twentyone whose model_basis is
    Gamma' (block coordinates: B . basis_Gamma) and whose right planes are those of D4 + E8^2."""
    from strings4d import core_thirtysix as c36
    from strings4d import core_twelve as ct

    mb0 = ct.model_basis(K)
    bas0 = mb0["basis"]
    b = sp.Matrix(nb["basis"].tolist())
    newbasis = b * bas0
    gtot, rtot = mb0["block_gram"], mb0["block_g"]
    gram = newbasis * gtot * newbasis.T
    gnew = newbasis * rtot * newbasis.inv()
    assert all(x.is_integer for x in gram) and all(x.is_integer for x in gnew)
    mbn = {**mb0, "basis": newbasis, "gram": gram, "g": gnew}
    rows0 = c26.plane_rows(c36.planes(NAME), K)           # Gamma coordinates
    rows = sp.Matrix(rows0.tolist()) * sp.Matrix(nb["binv"].tolist())
    den = 1
    for x in rows:
        den = math.lcm(den, int(sp.Rational(x).q))
    rows = rows * den
    m12 = c26._fresh("strings4d.core_twelve")
    m12.model_basis = cache(lambda key=K: mbn)
    m12.gepner_planes = cache(lambda key=K: rows)
    m26 = c26._fresh("strings4d.core_twentysix")
    m26.ct = m12
    gmi = np.array(gram.tolist(), dtype=np.int64)
    gni = np.array(gnew.tolist(), dtype=np.int64)
    m26._gm = cache(lambda key=K: gmi)
    m26._g = cache(lambda key=K: gni)
    m21 = c26._fresh("strings4d.core_twentyone")
    m21.ct = m12
    return {"ct": m12, "c26": m26, "c21": m21, "rows": np.array(rows.tolist(), dtype=np.int64),
            "tag": tag}


def g0_of(mods: dict) -> dict:
    """Root system of Gamma'_L and g0 with levels (core_twentysix.g0_levels on Gamma')."""
    m26 = mods["c26"]
    lr = m26.left_roots(mods["rows"], K)
    return {"roots": m26.root_name(lr), "nroots": len(lr["roots"]), "g0": m26.g0_levels(lr, K),
            "lr": lr}


def to_json(x):
    if isinstance(x, dict):
        return {str(k): to_json(v) for k, v in x.items()}
    if isinstance(x, list | tuple):
        return [to_json(v) for v in x]
    if isinstance(x, np.ndarray):
        return to_json(x.tolist())
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        return float(x)
    if isinstance(x, F):
        return str(x)
    return x


def load() -> dict:
    return json.loads(DATA.read_text())


# ------------------------------------- all Wilson-line groups with the same spectator action


def _space(p: int, f: tuple) -> dict:
    """V = F_p a + C (C as in `completions`): basis rows in Gamma, sigma on V (rows, mod p),
    Gram mod p and the norms mod 4 (p = 2)."""
    pt = point()
    gm, g = pt["gm"], pt["g"]
    a = np.array(f, dtype=np.int64) @ pt["fund"]
    r = np.vstack([pt["others"]["E8"], pt["others"]["D4"]])
    cb = (_left_kernel_mod(pt["M"] @ gm @ r.T, p) % p) @ pt["M"]
    vb = np.vstack([a[None, :], cb])
    sig = np.array([_coords_mod(vb, x @ g, p) for x in vb], dtype=np.int64) % p
    assert np.all((sig @ vb - vb @ g) % p == 0)
    return {"basis": vb, "sigma": sig, "gram": vb @ gm @ vb.T}


def isotropic_submodules(p: int, f: tuple) -> list:
    """All sigma-stable totally isotropic subspaces U of V = F_p a + C that contain a vector
    with a nonzero a-coordinate (so their action on the spectator E8 is exactly the line W),
    as RREF bases in V coordinates. Built as sums of mutually orthogonal isotropic cyclic
    submodules (every submodule is a sum of cyclic ones)."""
    sp_ = _space(p, f)
    sig, gr = sp_["sigma"], sp_["gram"]
    dim = len(sig)

    def iso(rows):
        m = np.array(rows, dtype=np.int64)
        q = m @ gr @ m.T
        return not np.any(q % p) and not (p == 2 and np.any(np.diag(q) % 4))

    cyc = set()
    for v in itertools.product(range(p), repeat=dim):
        if not any(v):
            continue
        orb = [np.array(v)]
        for _ in range(5):
            orb.append((orb[-1] @ sig) % p)
        b = _rref_mod(orb, p)
        if iso(b):
            cyc.add(b)
    subs, frontier = set(cyc), set(cyc)
    while frontier:
        nf = set()
        for x in frontier:
            for y in cyc:
                s = _rref_mod(list(x) + list(y), p)
                if len(s) > len(x) and s not in subs and iso(s):
                    subs.add(s)
                    nf.add(s)
        frontier = nf
    return sorted((s for s in subs if any(row[0] % p for row in s)), key=lambda s: (len(s), s))


def full_space(p: int, f: tuple) -> dict:
    """V = F_p a + (M / p M)^ss: the m-part restricted to the eigenspace of the semisimple part of
    sigma that contains a (sigma^3 = -1 for p = 3, sigma^2 = 1 for p = 2). Since that semisimple
    part is in F_p[sigma] and orthogonally splits Gamma / p Gamma and the discriminant of Gamma_0,
    a consistent group U has a consistent component U^ss in V with the same action on E8_s;
    so searching V is exhaustive for the existence question."""
    pt = point()
    gm, g = pt["gm"], pt["g"]
    a = np.array(f, dtype=np.int64) @ pt["fund"]
    i20 = np.eye(20, dtype=np.int64)
    k = 3 if p == 3 else 2                     # sigma^k: the semisimple part mod p
    ev = next(x for x in range(1, p) if np.all((a @ np.linalg.matrix_power(g, k) - x * a) % p
                                                  == 0))
    e = _left_kernel_mod(np.linalg.matrix_power(pt["gM"], k) - ev * i20, p)
    vb = np.vstack([a[None, :], (e % p) @ pt["M"]])
    sig = np.array([_coords_mod(vb, x @ g, p) for x in vb], dtype=np.int64) % p
    assert np.all((sig @ vb - vb @ g) % p == 0)
    return {"basis": vb, "sigma": sig, "gram": vb @ gm @ vb.T}


def full_scan(p: int, f: tuple) -> dict:
    """Exhaustive existence test (R761). Lemma: if U has a sigma-stable neighbour, so does every
    sigma-stable subgroup U' of U (Gamma_0(U') + lifts of U' inside Gamma' is one). Every
    candidate U with E8_s action W contains e.u = a + e.m (e the semisimple idempotent of
    full_space) and hence the cyclic module F_p[sigma](a + e.m). So: every isotropic cyclic
    module generated by a + m, m in (M / p M)^ss, is tested; if none has a sigma-stable
    neighbour, no Wilson-line group with this spectator action gives a consistent model."""
    sp_ = full_space(p, f)
    s, gr, vb = sp_["sigma"], sp_["gram"], sp_["basis"]
    dim = len(s)
    rest = np.array(list(itertools.product(range(p), repeat=dim - 1)), dtype=np.int64)
    allv = np.hstack([np.ones((len(rest), 1), dtype=np.int64), rest])
    ok, x = np.ones(len(allv), bool), allv.copy()
    for k in range(4):
        q = np.einsum("ij,jk,ik->i", allv, gr, x)
        ok &= q % p == 0
        if k == 0 and p == 2:
            ok &= q % 4 == 0
        x = (x @ s) % p
    mods = set()
    for v in allv[ok]:
        orb = [v]
        for _ in range(5):
            orb.append((orb[-1] @ s) % p)
        mods.add(_rref_mod(orb, p))
    res = {"generators": int(len(allv)), "isotropic_generators": int(ok.sum()),
           "modules": len(mods), "by_dim": {}, "stable": [], "b1": 0}
    pt = point()
    for mo in sorted(mods):
        ub = (np.array(mo, dtype=np.int64) @ vb)
        d = len(mo)
        res["by_dim"][d] = res["by_dim"].get(d, 0) + 1
        if np.any((pt["B1"] @ pt["gm"] @ ub.T) % p):
            res["b1"] += 1
        for nb in neighbours(ub, p, build=False):
            if nb["g_stable"]:
                res["stable"].append({"U": mo, "anti": nb["anti"]})
    return res


# ------------------------------------------------------- explanations and the fast test


def sigma_on_complements(ub: np.ndarray, p: int) -> list[int]:
    """The permutation of the Lagrangian complements (neighbours of U, in the order of
    `neighbours`) induced by sigma: entry i is the index of g(Gamma'_i). Uses the lifts only
    (no HNF): g(Gamma'_i) = Gamma'_j iff every w g / p lies in Gamma'_j, i.e. w g - sum c w'_j
    is in p Gamma_0(U)."""
    pt = point()
    gm, g = pt["gm"], pt["g"]
    nbs = neighbours(ub, p, keep_unstable=True)
    out = []
    for nb in nbs:
        hit = []
        for j, nb2 in enumerate(nbs):
            ok = True
            for wi in nb["w"]:
                y = wi @ g - _coords_mod(ub, wi @ g, p) @ nb2["w"]
                if np.any(y % p) or np.any(((y // p) @ gm @ np.array(ub).T) % p):
                    ok = False
                    break
            if ok:
                hit.append(j)
        assert len(hit) == 1
        out.append(hit[0])
    return out


def b1_after(ub: np.ndarray, p: int) -> dict:
    """Gamma_0(U) ∩ B1 (= the g-fixed lattice of any neighbour: a vector of Gamma' outside Gamma
    has an E8_s component a/p + E8_s, so it is not in B1), its index in B1 = A2(2), and the
    level-matching test of the theta sector on it: lambda^2 / 2 in (1/6) Z for every lambda in
    its dual (the theta momenta)."""
    pt = point()
    gs = sp.Matrix(pt["gm"].tolist())
    b1 = pt["B1"]
    ch = (b1 @ pt["gm"] @ np.array(ub).T) % p                 # characters of U on B1
    ker = _left_kernel_mod(ch, p)
    sub = _lattice_basis(sp.Matrix(np.vstack([ker @ b1, p * b1]).tolist()))
    g2 = sub * gs * sub.T
    g1 = sp.Matrix(b1.tolist()) * gs * sp.Matrix(b1.tolist()).T
    dual = g2.inv()
    ok = all((6 * dual[i, i] / 2).is_integer for i in range(2)) and (6 * dual[0, 1]).is_integer
    return {"index": int(sp.sqrt(g2.det() / g1.det())), "det": int(g2.det()),
            "theta_level_matching": bool(ok),
            "min_dual_h": str(min(dual[0, 0], dual[1, 1], dual[0, 0] + dual[1, 1] - 2 * dual[0, 1],
                                  dual[0, 0] + dual[1, 1] + 2 * dual[0, 1]) / 2)}


def _lattice_basis(rows: sp.Matrix) -> sp.Matrix:
    """A Z-basis of the lattice spanned by integer rows (Hermite form, nonzero rows)."""
    h = _hnf_rows(np.array(rows.tolist(), dtype=object))
    return sp.Matrix([list(r) for r in h if any(r)])
