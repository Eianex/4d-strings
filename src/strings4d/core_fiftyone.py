"""core-51: superpotential of P47 beyond term-by-term flatness (R860-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-51.md. Only the primes 2 and 3.

core-48 (R830-R835) built the vacua of P47 (Spin(32)/Z2 on T6/Z6-II, level-2 diagonal SU(5),
three families) term by term: no allowed monomial made only of vevs. Here the superpotential is
written out explicitly and F = 0 is allowed to hold by cancellation between terms.

Variables. The vev candidates are the components (field, weight) of
* the SU(5)_a x SU(5)_b x SU(3) singlets (U1, theta, theta^3; core_fortyeight.singlet_candidates);
* optionally the hidden SU(3) (anti)triplets (U2, theta^3), one weight component at a time;
* the bifundamentals Phi = (5, 5b), Phibar = (5b, 5) of U3. Without epsilon tensors (det Phi
  appears only at order >= 11 together with six singlets, core-48) every SU(5)_a x SU(5)_b
  invariant of Phi, Phibar is a polynomial in the power sums p_k = Tr (Phi Phibar)^k, and on the
  diagonal vevs phi_i = phibar_i (D-flatness) p_k = sum_i a_i^k with a_i = phi_i phibar_i.

Superpotential. W = sum over allowed singlet monomials M of
    M(s) [c0_M + c1_M p1 + c2_M p2 + c2'_M p1^2 + c3_M p3 + c3'_M p1 p2 + c3''_M p1^3],
truncated at a total order (fields counted one by one, Phi Phibar = 2). A term enters if the
fields pass the selection rules of core_fortyeight.rules_ok (gauge, Z6, H-momentum, gamma,
space group). The coefficients are unknown string correlators: they are drawn O(1) random
complex (fixed seeds), the standard proxy.

Results (each with its status in notes/core-51.md):
* R860 the catalogue: no allowed pure-vev monomial below degree 5; the 54 of degree 5 are all
  U1 x S0 x (theta theta theta) (S0 the FI singlet); every allowed M allows (Phi Phibar)^p,
  p = 0..3;
* R861 the Phi sector: F_{phi_i} = phibar_i Q(a_i) with Q(x) = dW/da_i a polynomial in x whose
  degree is (highest k with p_k present) - 1; below order 11 Q is linear in x, so a heavy adjoint
  forces a_3 = a_2 (SU(5)_2 unbroken) and the 24 direction (SU(3) x SU(2) x U(1)) needs
  Tr (Phi Phibar)^3 x (degree-5 M): order 11;
* R862 adjoint masses: m_8 = 2 |a_3 Q'(a_3)|, m_3 = 2 |a_2 Q'(a_2)| (canonical normalisation);
* R863 numerical F- and D-flat vacua by cancellation (log-coordinate Levenberg-Marquardt, several
  seeds) for the singlet sector, with the masses;
* R864 doublet-triplet: generic corank of the 5-5b doublet matrix vs the triplet matrix;
* R865 one-loop unification with the resulting spectrum (SUSY and non-SUSY).
"""

from __future__ import annotations

import itertools
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path

import numpy as np

from strings4d import core_fortyeight as c48

Fr = Fraction
ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "local" / "core51"


# ------------------------------------------------------------------ variables

@cache
def fields() -> tuple:
    return c48.fields()


@cache
def byf() -> dict:
    return {f.idx: f for f in fields()}


@cache
def variables(triplets: bool = False) -> tuple:
    """Vev-candidate components: [(field idx, weight tuple)] for the singlets (one weight each)
    and, with triplets=True, every weight of the hidden SU(3) (anti)triplets of U2 and theta^3
    (fields with rep 1x3x1 / 1x3bx1)."""
    out = []
    for f in fields():
        if f.k == 0 and f.plane == 3:
            continue
        if f.rep == "1x1x1" and any(f.weights[0]):
            out.append((f.idx, f.weights[0]))
        elif triplets and f.rep in ("1x3x1", "1x3bx1"):
            for w in f.weights:
                out.append((f.idx, w))
    return tuple(out)


def _w12(w) -> tuple:
    return tuple(int(x * 12) for x in w)


def _field_list(comp_ids, var):
    b = byf()
    return [b[var[i][0]] for i in comp_ids]


def zero_weight_multisets(var, dmax: int) -> dict:
    """{degree: [sorted tuples of variable indices]} with total weight zero, degree 2..dmax
    (meet in the middle on the 16-dim weights)."""
    W = [_w12(w) for _, w in var]
    n = len(W)
    half: dict = {}
    for d in range((dmax + 1) // 2 + 1):
        tab = defaultdict(list)
        for t in itertools.combinations_with_replacement(range(n), d):
            tab[tuple(sum(W[j][i] for j in t) for i in range(16))].append(t)
        half[d] = tab
    out = {}
    for d in range(2, dmax + 1):
        d1 = (d + 1) // 2
        d2 = d - d1
        res = []
        for wa, As in half[d1].items():
            for B in half[d2].get(tuple(-x for x in wa), []):
                for A in As:
                    if d2 == 0 or B[0] >= A[-1]:
                        res.append(A + B)
        out[d] = sorted(res)
    return out


def catalogue(dmax: int = 7, triplets: bool = False, pmax: int = 3, use_cache: bool = True):
    """Allowed pure-vev monomials M (degree 3..dmax in the vev candidates), each with the list of
    p in 0..pmax for which M (Phi Phibar)^p passes core_fortyeight.rules_ok.
    Returns {"var": variables, "terms": [(tuple of variable indices, [p...])]}. Weight-zero is
    exact gauge invariance under the Cartan torus; for the triplet components it is the diagonal
    part of an SU(3) invariant contraction (an assumption: such a contraction exists for every
    weight-zero product of 3's and 3b's, which holds for products of one 3 and one 3b and for
    the epsilon contraction of three distinct weights)."""
    var = variables(triplets)
    path = CACHE / f"cat_d{dmax}_t{int(triplets)}_p{pmax}.json"
    if use_cache and path.exists():
        data = json.loads(path.read_text())
        return {"var": var, "terms": [(tuple(t), ps) for t, ps in data]}
    vf = c48.vev_fields()
    phi, phib = vf["Phi"], vf["Phibar"]
    b = byf()
    terms = []
    for d, lst in zero_weight_multisets(var, dmax).items():
        if d < 2:
            continue
        for t in lst:
            fs = [b[var[i][0]] for i in t]
            ps = [p for p in range(pmax + 1)
                  if d + 2 * p >= 3 and c48.rules_ok(fs + [phi] * p + [phib] * p)]
            if ps:
                terms.append((t, ps))
    if use_cache:
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps([[list(t), ps] for t, ps in terms]))
    return {"var": var, "terms": terms}


def catalogue_summary(cat) -> dict:
    """R860: counts by degree, the lowest degree, the fields of the lowest-degree monomials and
    whether the allowed Phi Phibar dressings coincide with the bare monomial (p = 0)."""
    var = cat["var"]
    by_d = Counter(len(t) for t, _ in cat["terms"])
    dmin = min(by_d) if by_d else None
    low = [tuple(sorted(var[i][0] for i in t)) for t, _ in cat["terms"] if len(t) == dmin]
    p_sets = Counter(tuple(ps) for _, ps in cat["terms"])
    return {"by_degree": dict(sorted(by_d.items())), "min_degree": dmin,
            "lowest_fields": sorted(Counter(i for t in low for i in set(t)).items()),
            "lowest": sorted(set(low)), "p_sets": dict(p_sets)}


# ------------------------------------------------------------------ the Phi sector (R861, R862)

# Phi-structures of a term M x (structure): exponents (k1, k2, k3) of p1^k1 p2^k2 p3^k3, by the
# number p of Phi Phibar pairs
STRUCTURES = {0: [(0, 0, 0)], 1: [(1, 0, 0)], 2: [(0, 1, 0), (2, 0, 0)],
              3: [(0, 0, 1), (1, 1, 0), (3, 0, 0)]}


def q_polynomial_degree(pmax: int) -> int:
    """Degree in x = a_i of Q(x) = dW/da_i for W a polynomial in p_1..p_pmax (p_k = sum a^k):
    d p_k / d a_i = k a_i^(k-1), so deg Q = pmax - 1 (R861)."""
    return max(pmax - 1, 0)


def phi_sector_groebner(pmax: int) -> dict:
    """R861, symbolic: generic W = sum_{structures with p <= pmax} f_s p1^k1 p2^k2 p3^k3 restricted
    to a_1 = a_2 = a_3 = A, a_4 = a_5 = B (the 24 direction). F-flatness with all phi_i != 0 is
    dW/da_i = 0 for every i, i.e. Q(A) = Q(B) = 0 with the p_k evaluated at (A, B). Returns the
    Groebner basis of {Q(A), Q(B), (A - B) t - 1} over Q(f) (generic numeric f, fixed rational
    values): [1] means no solution with A != B."""
    import sympy as sp
    A, B, t = sp.symbols("A B t")
    a = sp.symbols("a1:6")
    p = {k: sum(x**k for x in a) for k in (1, 2, 3)}
    rng = np.random.default_rng(860 + pmax)
    W = 0
    for pp in range(1, pmax + 1):
        for k in STRUCTURES[pp]:
            f = sp.Rational(int(rng.integers(1, 97)), int(rng.integers(1, 89)))
            W += f * p[1]**k[0] * p[2]**k[1] * p[3]**k[2]
    sub = {a[0]: A, a[1]: A, a[2]: A, a[3]: B, a[4]: B}
    qa = sp.expand(sp.diff(W, a[0]).subs(sub))
    qb = sp.expand(sp.diff(W, a[3]).subs(sub))
    G = sp.groebner([qa, qb, (A - B) * t - 1], t, A, B, order="lex")
    sols = sp.solve([qa, qb], [A, B], dict=True)
    split = [s for s in sols if sp.simplify(s[A] - s[B]) != 0]
    return {"basis": [str(g) for g in G.exprs], "no_split": list(G.exprs) == [1],
            "n_solutions": len(sols), "n_split": len(split)}


def adjoint_masses(dW_dp: dict, a3: complex, a2: complex) -> tuple:
    """R862: masses of the physical (8, 1) and (1, 3) of Phi, Phibar (canonical fields, |phi_i| =
    |phibar_i|): within a block of equal eigenvalues a the off-diagonal Hessian of W(a_1..a_5) is
    d^2W/da_i^2 - d^2W/da_i da_j = sum_k dW/dp_k k (k - 1) a^(k - 2) and m = 2 |a| |that|.
    dW_dp = {k: dW/dp_k at the vacuum}."""
    out = []
    for a in (a3, a2):
        c = sum(v * k * (k - 1) * a ** (k - 2) for k, v in dW_dp.items() if k >= 2)
        out.append(2 * abs(a) * abs(c))
    return tuple(out)


# ------------------------------------------------------------------ the explicit superpotential

def _coef(seed: int, key: tuple) -> complex:
    """O(1) random complex coefficient, reproducible per (seed, term)."""
    r = np.random.default_rng([seed % (2**32), *[int(k) % (2**32) for k in key]])
    x = r.normal(size=2)
    return complex(x[0], x[1]) / math.sqrt(2)


def _expand_structure(k: tuple) -> dict:
    """p1^k1 p2^k2 p3^k3 on the 24 direction (a_1..a_3 = A, a_4, a_5 = B) as {(eA, eB): coeff}."""
    poly = {(0, 0): 1.0}
    for kk, e in ((1, k[0]), (2, k[1]), (3, k[2])):
        for _ in range(e):
            new: dict = defaultdict(float)
            for (x, y), v in poly.items():
                new[(x + kk, y)] += 3 * v
                new[(x, y + kk)] += 2 * v
            poly = dict(new)
    return poly


def superpotential(support, cat, seed: int = 0, pmax: int = 3, nmax: int = 99) -> dict:
    """Explicit W restricted to the vev fields `support` (variable indices of cat["var"]) plus the
    two eigenvalues A = a_3, B = a_2 of Phi Phibar, and the terms linear in every other singlet
    (their F-terms). Each allowed (monomial M, structure) gets one coefficient c = _coef(seed,
    (M, structure)), so different supports share coefficients. Truncation: singlet degree as in
    the catalogue, p <= pmax pairs and total order deg M + 2 p <= nmax.
    Returns exponent matrices over the columns [support..., A, B] and the coefficients."""
    sup = list(support)
    col = {v: j for j, v in enumerate(sup)}
    n = len(sup)
    rows, coefs, struct = [], [], []
    lin: dict = defaultdict(lambda: ([], []))
    for t, ps in cat["terms"]:
        cnt = Counter(t)
        out = [v for v in cnt if v not in col]
        if len(out) > 1 or (out and cnt[out[0]] > 1):
            continue
        for p in ps:
            if p > pmax or len(t) + 2 * p > nmax:
                continue
            for k in STRUCTURES[p]:
                c = _coef(seed, (*t, 1000 + 100 * k[0] + 10 * k[1] + k[2]))
                for (eA, eB), v in _expand_structure(k).items():
                    e = np.zeros(n + 2, dtype=np.int64)
                    for vv, mm in cnt.items():
                        if vv in col:
                            e[col[vv]] = mm
                    e[n], e[n + 1] = eA, eB
                    if out:
                        lin[out[0]][0].append(e)
                        lin[out[0]][1].append(c * v)
                    else:
                        rows.append(e)
                        coefs.append(c * v)
                        struct.append((t, k, c))
    E, C = _merge(rows, coefs, n + 2)
    lin_out = {x: _merge(es, cs, n + 2) for x, (es, cs) in lin.items()}
    return {"support": sup, "E": E, "C": C, "lin": lin_out,
            "struct": struct, "seed": seed, "pmax": pmax, "nmax": nmax}


def _merge(rows, coefs, ncol):
    """Sum the coefficients of identical exponent rows."""
    acc: dict = defaultdict(complex)
    for e, c in zip(rows, coefs, strict=True):
        acc[e.tobytes()] += c
    keys = list(acc)
    E = np.array([np.frombuffer(k, dtype=np.int64) for k in keys], dtype=np.int64).reshape(-1, ncol)
    return E, np.array([acc[k] for k in keys], dtype=complex)


def charges(support, cat) -> np.ndarray:
    """16-dim weights (x12, float) of the support components (rows)."""
    return np.array([[float(x) for x in cat["var"][v][1]] for v in support])


def _norm_block(E, m, wts, jac: bool = True):
    """Normalised sums R_j = N_j / S_j, N_j = sum_t wts_tj m_t, S_j = sqrt(sum_t |wts_tj m_t|^2),
    and their derivatives with respect to x = Re u and y = Im u (m_t = C_t exp(E_t . u))."""
    N = wts.T @ m
    a2 = np.abs(m) ** 2
    S = np.sqrt((wts ** 2).T @ a2) + 1e-300
    if not jac:
        return N / S, None, None
    dN = (wts * m[:, None]).T @ E                     # dN_j / du_k (holomorphic)
    dS = ((wts ** 2) * a2[:, None]).T @ E / S[:, None]  # dS_j / dx_k
    R = N / S
    Jx = dN / S[:, None] - (N / S ** 2)[:, None] * dS
    Jy = 1j * dN / S[:, None]
    return R, Jx, Jy


@cache
def _dterm_data(support: tuple, triplets: bool):
    vf = c48.vev_fields()
    T = np.array([float(x) for x in vf["T"]])
    w = np.array([float(sum(x[j] for x in vf["x"])) for j in range(16)])
    var = variables(triplets)
    q = np.array([[float(x) for x in var[v][1]] for v in support])
    return T, w, q


def _system(z, W, cat, xi: float, jac: bool = True):
    n2 = W["E"].shape[1]
    u = z[:n2] + 1j * z[n2:2 * n2]
    E = W.setdefault("_Ef", W["E"].astype(float))
    m = W["C"] * np.exp(E @ u)
    cols = W.setdefault("_cols", [j for j in range(n2) if (W["E"][:, j] != 0).any()])
    R, Jx, Jy = _norm_block(E, m, E[:, cols], jac)
    Rs, Jxs, Jys = [R], [Jx], [Jy]
    for _, (Ex, Cx) in sorted(W["lin"].items()):
        Exf = Ex.astype(float)
        mx = Cx * np.exp(Exf @ u)
        r, jx, jy = _norm_block(Exf, mx, np.ones((len(mx), 1)), jac)
        Rs.append(r)
        Jxs.append(jx)
        Jys.append(jy)
    R = np.concatenate(Rs)
    T, w, q = _dterm_data(tuple(W["support"]), len(cat["var"]) > 43)
    s2 = np.exp(2 * z[:n2 - 2])
    D = (q.T @ s2 + z[-1] * w + xi * T) / xi
    res = np.concatenate([R.real, R.imag, D])
    if not jac:
        return res, None
    Jx = np.vstack(Jxs)
    Jy = np.vstack(Jys)
    JD = np.zeros((16, 2 * n2 + 1))
    JD[:, :n2 - 2] = (2 * q * s2[:, None]).T / xi
    JD[:, -1] = w / xi
    nr = len(R)
    J = np.zeros((2 * nr + 16, 2 * n2 + 1))
    J[:nr, :n2] = Jx.real
    J[:nr, n2:2 * n2] = Jy.real
    J[nr:2 * nr, :n2] = Jx.imag
    J[nr:2 * nr, n2:2 * n2] = Jy.imag
    J[2 * nr:] = JD
    return res, J


def residuals(z, W, cat, xi: float) -> np.ndarray:
    """Normalised F-terms (s_v dW/ds_v, A dW/dA, B dW/dB and F_X for the singlets without vev,
    each divided by the root-sum-square of its terms: zero only by cancellation) and D-terms
    (sum_v w_v |s_v|^2 + d w + xi T = 0, divided by xi). z = [Re u, Im u, d], u = log of the
    support vevs and of A, B."""
    return _system(z, W, cat, xi, jac=False)[0]


def jacobian(z, W, cat, xi: float) -> np.ndarray:
    return _system(z, W, cat, xi)[1]


def solve(W, cat, eps_fi: float = 0.2, seed: int = 0, a_scale: float | None = None,
          tries: int = 1, tol: float = 1e-9, max_nfev: int = 4000) -> list:
    """Levenberg-Marquardt / trust-region least squares of `residuals` from random starts
    (log|s| around log eps_fi, random phases; A, B around a_scale, default eps_fi^2).
    xi = eps_fi^2 / 12: the minimal vacuum (S0 alone) has |S0| = eps_fi (core-48: n(S0) = 12).
    Returns the converged solutions (max |residual| < tol) as dicts."""
    from scipy.optimize import least_squares
    xi = eps_fi ** 2 / 12
    n2 = W["E"].shape[1]
    rng = np.random.default_rng(seed)
    a0 = a_scale if a_scale is not None else eps_fi ** 2
    sols = []
    for _ in range(tries):
        re = np.log(eps_fi) + rng.normal(scale=0.7, size=n2)
        re[-2:] = np.log(a0) + rng.normal(scale=0.5, size=2)
        im = rng.uniform(-math.pi, math.pi, size=n2)
        z0 = np.concatenate([re, im, [0.0]])
        r = least_squares(residuals, z0, jac=jacobian, args=(W, cat, xi), method="trf",
                          xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=max_nfev)
        mx = float(np.abs(r.fun).max())
        if mx < tol:
            sols.append(vacuum_data(r.x, W, cat, eps_fi, mx))
    return sols


def vacuum_data(z, W, cat, eps_fi, resid) -> dict:
    n2 = W["E"].shape[1]
    u = z[:n2] + 1j * z[n2:2 * n2]
    vals = np.exp(u)
    s = {W["support"][j]: complex(vals[j]) for j in range(n2 - 2)}
    A, B = complex(vals[-2]), complex(vals[-1])
    # dW/dp_k from the p-form terms
    dWdp = {1: 0j, 2: 0j, 3: 0j}
    p = {k: 3 * A ** k + 2 * B ** k for k in (1, 2, 3)}
    for t, k, c in W["struct"]:
        mono = c * np.prod([s[v] for v in t])
        for kk in (1, 2, 3):
            if k[kk - 1]:
                e = list(k)
                e[kk - 1] -= 1
                dWdp[kk] += mono * k[kk - 1] * p[1] ** e[0] * p[2] ** e[1] * p[3] ** e[2]
    m8, m3 = adjoint_masses(dWdp, A, B)
    return {"s": s, "A": A, "B": B, "imbalance": float(z[-1]), "resid": resid,
            "max_abs_s": max(abs(x) for x in s.values()),
            "min_abs_s": min(abs(x) for x in s.values()),
            "m8": m8, "m3": m3, "split": abs(A - B) / max(abs(A), abs(B)), "eps_fi": eps_fi,
            "dWdp": dWdp}


# ------------------------------------------------------------------ vector-like masses (R863, R864)

def pair_terms(fa, wa, fb, wb, vev_fields_idx, dmax: int = 4, pmax: int = 1,
               rules: str = "H") -> list:
    """All allowed terms fa(wa) fb(wb) M Phi^.. Phibar^.. with M a multiset of at most dmax vev
    singlets (field indices in vev_fields_idx): [(monomial tuple, cvec, p)] with cvec the Phi_i
    minus Phibar_i counts (core_fortyeight._phi_split, no det shift) and p extra Phi Phibar pairs
    (the lowest allowed p for each monomial, at most pmax)."""
    vf = c48.vev_fields()
    b = byf()
    target = tuple(-x - y for x, y in zip(wa, wb, strict=True))
    sp = c48._phi_split(target, vf)
    if sp is None:
        return []
    c0, _ = sp
    r = tuple(target[j] - sum(c0[i] * vf["x"][i][j] for i in range(5)) for j in range(16))
    nphi = sum(x for x in c0 if x > 0)
    vs = sorted(vev_fields_idx)
    r12 = _w12(r)
    out = []
    for d in range(dmax + 1):
        for mono in itertools.combinations_with_replacement(vs, d):
            if tuple(sum(_w12(b[v].weights[0])[j] for v in mono) for j in range(16)) != r12:
                continue
            for p in range(pmax + 1):
                fs = [fa, fb] + [vf["Phi"]] * (nphi + p) + [vf["Phibar"]] * p + [b[v] for v in mono]
                if len(fs) >= 3 and c48.rules_ok(fs, rules):
                    out.append((mono, tuple(c0), p))
                    break
    return out


def _index_of(w, d) -> int:
    """SU(5)_2 index i of a 5 / 5b component weight w (charge under diag(e_i))."""
    ch = [c48.dot(w, d.vector([1 if j == i else 0 for j in range(5)])) for i in range(5)]
    common = Counter(ch).most_common(1)[0][0]
    nz = [i for i, x in enumerate(ch) if x != common]
    assert len(nz) == 1, ch
    return nz[0]


def pair_mass_matrices(vac: dict, dmax: int = 4, seed: int = 0) -> dict:
    """Mass matrices of the vector-like 5 - 5b pairs at a vacuum (vac["s"]: {variable index: vev};
    singlet variables are field indices via cat["var"]), the triplet entries (component i = 0,
    a_i = A) and the doublet entries (i = 3, a_i = B), and of the 10 - 10b pairs (component
    (3, 2): indices 0 and 3). Entry = sum over terms c M(s) prod_i sqrt(a_i)^|c_i| abar^p with
    one coefficient per term shared by all SU(5)_2 components (so doublet and triplet differ only
    through A vs B). Returns the matrices and the structural patterns."""
    d = c48.vev_fields()["d"]
    var = variables(False)
    svals = {var[k][0]: v for k, v in vac["s"].items()}
    A, B = vac["A"], vac["B"]
    abar = (3 * A + 2 * B) / 5
    fs = fields()
    out = {}
    for rep, rbar, comps in (("5", "5b", {"T": (0,), "D": (3,)}),
                             ("10", "10b", {"Q": (0, 3)})):
        Aset = [f for f in fs if f.su5 == Counter({rep: 1})]
        Bset = [f for f in fs if f.su5 == Counter({rbar: 1})]
        for name, idx in comps.items():
            M = np.zeros((len(Aset), len(Bset)), dtype=complex)
            P = np.zeros((len(Aset), len(Bset)), dtype=bool)
            for ia, fa in enumerate(Aset):
                for ib, fb in enumerate(Bset):
                    for wa in fa.weights:
                        if rep == "5":
                            if _index_of(wa, d) != idx[0]:
                                continue
                        else:
                            ch = [c48.dot(wa, d.vector([1 if j == i else 0 for j in range(5)]))
                                  for i in range(5)]
                            common = Counter(ch).most_common(1)[0][0]
                            if sorted(i for i, x in enumerate(ch) if x != common) != list(idx):
                                continue
                        la = d.labels(wa)
                        wbs = [w for w in fb.weights if d.labels(w) == tuple(-x for x in la)]
                        if not wbs:
                            continue
                        for mono, cvec, p in pair_terms(fa, wa, fb, wbs[0], svals, dmax):
                            c = _coef(seed, (fa.idx, fb.idx, *mono, p, 4242))
                            val = c * np.prod([svals[v] for v in mono]) * abar ** p
                            for i, ci in enumerate(cvec):
                                val *= np.sqrt(A if i < 3 else B) ** abs(ci)
                            M[ia, ib] += val
                            P[ia, ib] = True
                        break
            out[name] = {"M": M, "pattern": P, "rows": [f.idx for f in Aset],
                         "cols": [f.idx for f in Bset]}
    return out


def hall_surplus(P: np.ndarray) -> tuple:
    """Structural (generic) rank of a pattern P (rows x cols) and its Hall surplus
    sigma = min over nonempty column sets C of |N(C)| - |C| (N(C): rows adjacent to C), computed
    exactly: sigma >= k iff, for every column j, the pattern with k extra copies of column j still
    has a matching saturating all columns. For a generic matrix with this pattern the locus where
    the column rank drops by one has codimension sigma + 1 in the space of nonzero entries
    (sigma + 1 = rows - cols + 1 for a full matrix); returns (rank, sigma)."""
    rows, cols = P.shape
    g = {i: [j for j in range(cols) if P[i, j]] for i in range(rows)}
    rank = c48._matching(g, list(range(rows)), list(range(cols)))
    if rank < cols:
        return rank, -1
    colsets = {j: [i for i in range(rows) if P[i, j]] for j in range(cols)}

    def saturates(extra_col, k):
        cl = {**{("c", j): colsets[j] for j in range(cols)},
              **{("x", t): colsets[extra_col] for t in range(k)}}
        e = defaultdict(list)
        for cname, rs in cl.items():
            for r in rs:
                e[cname].append(r)
        return c48._matching(e, list(cl), list(range(rows))) == len(cl)

    k = 0
    while k < rows and all(saturates(j, k + 1) for j in range(cols)):
        k += 1
    return rank, k


# ------------------------------------------------------------------ supports (R863)

def support_terms(support_fields, cat, dmax: int = 7) -> tuple:
    """Pure-singlet terms (p = 0) among the fields of `support_fields` (variable indices of
    cat["var"]) up to degree dmax, and the linear terms X M for every other singlet X:
    returns (terms, {X: [M...]}) as tuples of variable indices."""
    sset = set(support_fields)
    terms, lin = [], defaultdict(list)
    for t, ps in cat["terms"]:
        if 0 not in ps or len(t) > dmax:
            continue
        out = [v for v in t if v not in sset]
        if not out:
            terms.append(t)
        elif len(out) == 1:
            lin[out[0]].append(tuple(v for v in t if v in sset))
    return terms, dict(lin)


def gale_screen(support_fields, cat, dmax: int = 7) -> dict:
    """Necessary condition for an F-flat point with every support vev nonzero (Gale duality):
    the values m_t = c_t M_t(s) of the pure terms satisfy N^T m = 0 (N: exponent matrix,
    s_v dW/ds_v = sum_t N_tv m_t), so a nonzero term must not be a coloop: some kernel vector of
    N^T is nonzero on it. Terms that are coloops force a vev to vanish. Also reports, for every
    non-vev singlet X, the number of linear terms X M (F_X = sum c M must cancel: one term alone
    is impossible)."""
    terms, lin = support_terms(support_fields, cat, dmax)
    sup = list(support_fields)
    col = {v: j for j, v in enumerate(sup)}
    if not terms:
        return {"n_terms": 0, "kernel_dim": 0, "coloops": [], "single_linear": [],
                "lin_counts": {x: len(v) for x, v in lin.items()}}
    N = np.zeros((len(terms), len(sup)))
    for i, t in enumerate(terms):
        for v in t:
            N[i, col[v]] += 1
    u, sv, vt = np.linalg.svd(N.T)
    rank = int((sv > 1e-9).sum())
    ker = vt[rank:].T if rank < len(terms) else np.zeros((len(terms), 0))
    coloops = [terms[i] for i in range(len(terms)) if ker.shape[1] == 0 or
               np.abs(ker[i]).max() < 1e-9]
    single = [x for x, v in lin.items() if len(set(v)) == 1]
    return {"n_terms": len(terms), "rank": rank, "kernel_dim": len(terms) - rank,
            "coloops": coloops, "single_linear": single,
            "lin_counts": {x: len(v) for x, v in lin.items()}}


def r_symmetry(support_fields, cat, dmax: int = 7) -> dict:
    """Accidental R-symmetry of the truncated W on a support: a rational vector r (one entry per
    support field and per non-vev singlet X with linear terms) with r . n_t = 1 for every pure
    term and every linear term X M (n_t its exponents). If it exists, the F-equations are
    covariant under s_v -> lambda^(r_v) s_v and W -> lambda W, the Gale system loses one
    degree of freedom and, for generic coefficients, there is no F-flat point with all support
    vevs nonzero (Nelson-Seiberg, hep-ph/9309299). Returns {"exists": bool, "residual": ...}."""
    terms, lin = support_terms(support_fields, cat, dmax)
    cols = list(support_fields) + sorted(lin)
    ci = {v: j for j, v in enumerate(cols)}
    rows = []
    for t in terms:
        rows.append(Counter(t))
    for x, ms in lin.items():
        for mm in ms:
            cc = Counter(mm)
            cc[x] += 1
            rows.append(cc)
    if not rows:
        return {"exists": True, "residual": 0.0, "n_rows": 0}
    N = np.zeros((len(rows), len(cols)))
    for i, cc in enumerate(rows):
        for v, k in cc.items():
            N[i, ci[v]] = k
    r, *_ = np.linalg.lstsq(N, np.ones(len(rows)), rcond=None)
    res = float(np.abs(N @ r - 1).max())
    return {"exists": res < 1e-9, "residual": res, "n_rows": len(rows)}


def d_flat(support, cat, delta: float = 1e-3) -> bool:
    """Cartan D-flatness with the FI term for vevs on the components `support` (variable indices,
    triplet components carry their own weight) plus a Phi / Phibar imbalance: LP for
    n_v >= delta with sum_v n_v w_v + d w = -T (as core_fortyeight.d_flat)."""
    from scipy.optimize import linprog
    T, w, q = _dterm_data(tuple(support), len(cat["var"]) > 43)
    a = np.vstack([q, w, -w]).T
    nv = len(support)
    res = linprog(np.r_[np.ones(nv), 0, 0], A_eq=a, b_eq=-T,
                  bounds=[(delta, None)] * nv + [(0, None)] * 2, method="highs")
    return res.status == 0


def plane2_r_sums(cat) -> Counter:
    """R860: distribution of the plane-2 R-charge sum (H-momentum) over the catalogue terms,
    keyed by (sum, degree). A single value 1 means R_2 is an exact R-symmetry of the truncated W."""
    b = byf()
    out = Counter()
    for t, _ in cat["terms"]:
        out[(float(sum(b[cat["var"][v][0]].R[1] for v in t)), len(t))] += 1
    return out


# ------------------------------------------------------------------ unification (R865)

# one chiral pair (R + Rbar) or one real chiral adjoint: (b1, b2, b3), U(1) GUT-normalised
SUSY_PIECES = {"G": (0.0, 0.0, 3.0), "T": (0.0, 2.0, 0.0),
               "D": (2 / 5, 0.0, 1.0), "L": (3 / 5, 1.0, 0.0),
               "Q": (1 / 5, 3.0, 2.0), "U": (8 / 5, 0.0, 1.0), "E": (6 / 5, 0.0, 0.0)}
M_SUSY = 1.0e3


def unify_susy(thresholds=(), m_susy: float = M_SUSY) -> dict:
    """One loop: SM below m_susy, MSSM above, plus SUSY pieces [(name, n, mass)] running above their
    mass (SUSY_PIECES: the physical adjoint is G = (8, 1, 0) + T = (1, 3, 0)). M_X from
    alpha_1 = alpha_2, then alpha_s(M_Z) predicted (alpha_3 = alpha_X at M_X), with the measured
    alpha_em and sin^2 of core_fortynine."""
    from strings4d import core_fortynine as c49
    a = c49.low_couplings()
    lz = math.log(c49.M_Z)

    def B(lmx):
        tot = [c49.SM_B[i] * (lmx - lz) for i in range(3)]
        ls = math.log(m_susy)
        for i in range(3):
            tot[i] += (c49.MSSM_B[i] - c49.SM_B[i]) * max(lmx - ls, 0.0)
        for name, n, mass in thresholds:
            lm = math.log(mass)
            if lm < lmx:
                for i in range(3):
                    tot[i] += n * SUSY_PIECES[name][i] * (lmx - max(lm, lz))
        return tot

    def g12(lmx):
        b = B(lmx)
        return (a[0] - a[1]) - (b[0] - b[1]) / (2 * math.pi)

    lo, hi = math.log(1e10), math.log(1e19)
    if g12(lo) * g12(hi) > 0:
        return {"M_X": None}
    for _ in range(100):
        mid = (lo + hi) / 2
        if g12(lo) * g12(mid) <= 0:
            hi = mid
        else:
            lo = mid
    b = B(lo)
    ax = a[0] - b[0] / (2 * math.pi)
    a3 = ax + b[2] / (2 * math.pi)
    return {"M_X": math.exp(lo), "alpha_X_inv": ax, "alpha_s": 1 / a3 if a3 > 0 else None}


def adjoint_scale_for(alpha_s: float = 0.1180) -> float:
    """Common adjoint mass m_8 = m_3 for which one-loop SUSY unification gives alpha_s."""
    def f(lm):
        r = unify_susy([("G", 1, math.exp(lm)), ("T", 1, math.exp(lm))])
        return r["alpha_s"] - alpha_s if r.get("alpha_s") else float("nan")
    lo, hi = math.log(1e12), math.log(1e17)
    if not f(lo) * f(hi) < 0:
        return float("nan")
    for _ in range(80):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return math.exp(lo)


M_STRING = 5.0e17   # GeV, the repository's heterotic string scale (core_fortynine.su5_above)


def adjoint_mass_bound(v: float, f3: float, mx: float = 2.0e16, g: float = 0.7) -> dict:
    """R862/R863 power counting (string units, M_s = 5e17 GeV). SU(5)_2 -> SM needs a_3 != a_2,
    possible only through Tr (Phi Phibar)^3 x M (R861), Q(x) = 3 f3 (x - A)(x - B):
    m_8 = 6 |f3| |A| |A - B|, m_3 = 6 |f3| |B| |A - B|. The X, Y bosons of SU(5)_2 have
    M_X^2 = 2 g^2 |sqrt A - sqrt B|^2 M_s^2 (phi_i = phibar_i = sqrt a_i). For |A| ~ |B| ~ v^2
    and M_X fixed: |A - B| ~ 2 v |sqrt A - sqrt B|, so m_8 ~ 6 |f3| v^3 sqrt(2) M_X / g."""
    d = mx / (math.sqrt(2) * g * M_STRING)
    m8 = 6 * abs(f3) * v ** 2 * (2 * v * d) * M_STRING
    return {"sqrtA_minus_sqrtB": d, "m8_GeV": m8, "ratio_to_MX": m8 / mx}
