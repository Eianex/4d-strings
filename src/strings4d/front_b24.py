"""Front B-24: the non-supersymmetric Leech model (6A | Z6-II) x Z2 and the one-loop potential of
the 1/3-plane torus modulus T (notes/front-b-24.md, R1380-R1386).

Author: opus-5.5-high (2026-12-17). Issue #606.

Setting as in strings4d.front_b12 / front_b21: Gamma = glue(Lambda ∩ F^perp, (A2 + D4)(-1)),
theta = g (6A on the 24 Leech coordinates, with the order-6 chiral shift h0 of front_b12) x the
Z6-II rotation of N = A2 + D4. L_omega (theta = omega) contains, at a det-432 cusp, the Narain
lattice H = Gamma^{2,2} of the Z3-symmetric torus (front_b17, R1342), and Gamma = H ⊕ Gamma'
(R1365). The Wilson-line-free sub-ball is the family of points whose right-moving 2-plane inside
L_omega ⊗ R lies in H ⊗ R; its only modulus is T (U = rho is fixed by the Z3).

What is computed here:

* R1380 (correction to R1505). Every spinor lift of Z6-II keeps a 4D supercharge
  (nosusy_tachyon.all_lifts_supersymmetric, R365): the "other lift" g (-1)^F is again N = 1.
* R1381. No Scherk-Schwarz breaking along the 1/3-plane torus: det(1 - theta) on H is 9 (odd), so
  the only theta-compatible translations of H are the 9 family translations (order 3); no Z2
  translation, hence no (-1)^F x half-shift on that torus. The theta-compatible 2-torsion
  translations of Gamma all live in Gamma'.
* R1382. The non-supersymmetric model G = Z6 x Z2 = <theta> x <h>, h = (-1)^F e(p.delta),
  2 delta in Gamma^theta: 63 classes, all level matched in the h sector (delta^2 in Z); 21 obey the
  mixed condition 2 h0.delta in Z; no gravitino; tachyons only possible in the sectors h, theta^2 h,
  theta^4 h (the others have no negative right-moving level), and the check of those three sectors
  does not depend on T.
* R1383. The T-dependent part of the one-loop vacuum energy comes only from the 16 pairs (a, b) of
  H2 = <sigma, h>, sigma = theta^3 (sigma = +1 on H). 7 vanish identically (common supercharge);
  the other 9 form two SL(2, Z) orbits, {(1,h), (h,1), (h,h)} and the 6 pairs generating H2 (with
  the discrete-torsion sign eps). Built from small lattices:
  Gamma' ⊃ A2(2)^3 (= Gamma^theta) ⊕ A2 ⊕ A2(2)^2 (= K) ⊕ E8(2) ⊕ D4(-1) with a glue group of
  order 27648; checked for closure under S and T numerically.
* R1384-R1385. V(T) = -(1/24) int_F d^2tau/tau2^3 |eta|^-4 Z_{2,2}(T, rho) sum_9 Z'(a, b) and its
  linear coefficient (zero orbit of Gamma^{2,2}) c_lin = -(1/24) int_F d^2tau/tau2^4 |eta|^-8
  sum_9 Z'.

Conventions: light cone, D = 4; Z(a, b) = Tr_a (b (-1)^{F_s} q^L0 qbar^Lbar0), so a massless boson
counts +1; V = (4 pi^2 alpha')^-2 v with v as above (negative for an excess of massless bosons).
Right-moving fermions bosonised: weights r in V ∪ S (integer with odd sum, or half-integer with an
odd number of minus signs), statistics sign e(r0), an element with fermion vector B acts by e(B.r);
sigma has B = 3u, u = (0, 1/6, 1/3, -1/2), and h has B = w = (1, 0, 0, 0).
"""

from __future__ import annotations

import cmath
import itertools
import math
from fractions import Fraction as Fr
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_b12 as f12
from strings4d import nosusy_tachyon as nt
from strings4d import z6ii_chirality as zc
from strings4d.front_b7 import _left_kernel
from strings4d.front_b11 import lll_gram
from strings4d.leech import short_vectors

U_LIFT = nt.lift(nt.PLANES["Z6II"])                 # (0, 1/6, 1/3, -1/2)
W_F = (Fr(1), Fr(0), Fr(0), Fr(0))                    # (-1)^F
U_SIGMA = tuple(3 * x for x in U_LIFT)                # (0, 1/2, 1, -3/2)
RHO = complex(-0.5, math.sqrt(3) / 2)

# ================================================================ exact lattice data


def _sat_in(rows_span: sp.Matrix, zero_cols: list[int]) -> sp.Matrix:
    """Gamma ∩ span(rows_span) ∩ {ambient coordinates in zero_cols = 0} (ambient rows)."""
    m = f12.leech_model(f12.CHIRAL)
    cons = sp.Matrix.hstack(*rows_span.nullspace())
    e = sp.zeros(30, len(zero_cols))
    for j, c in enumerate(zero_cols):
        e[c, j] = 1
    return _left_kernel(m.coords * sp.Matrix.hstack(cons, e)) * m.coords


def _components(gram: sp.Matrix) -> list[list[int]]:
    """Connected components of the non-orthogonality graph of a basis."""
    n = gram.rows
    seen, out = set(), []
    for i in range(n):
        if i in seen:
            continue
        comp, stack = [], [i]
        seen.add(i)
        while stack:
            a = stack.pop()
            comp.append(a)
            for b in range(n):
                if b not in seen and gram[a, b] != 0:
                    seen.add(b)
                    stack.append(b)
        out.append(sorted(comp))
    return out


@cache
def setup() -> dict:
    """Exact data: H (det-432 cusp), Gamma' = Gamma ∩ H^perp and its orthogonal pieces.

    Pieces (ambient rows, LLL-reduced, Euclidean Gram, chirality, sign of sigma = theta^3):
    the three A2(2) of B1 = Gamma^theta, the three summands A2, A2(2), A2(2) of
    K = L_omega ∩ H^perp,
    the left parts of the theta = -1 and theta = zeta6 blocks (rank 4 each; together they span an
    E8(2)) and W_R = D4(-1) (the right-moving D4 coordinates of N: the 1/6- and 1/2-planes)."""
    from strings4d import front_b21 as b21

    m = f12.leech_model(f12.CHIRAL)
    form = m.form
    th = m.action(1)
    split = b21.cusp_split()
    h_rows = split["H"]
    gp = _left_kernel(m.coords * form * h_rows.T) * m.coords
    b1, _ = zc.invariant_basis(m, 1)
    eye = sp.eye(30)
    span_m1 = sp.Matrix.hstack(*((th + eye).T).nullspace()).T
    span_6 = sp.Matrix.hstack(*((th * th - th + eye).T).nullspace()).T
    wl1 = _sat_in(span_m1, list(range(24, 30)))
    wl6 = _sat_in(span_6, list(range(24, 30)))
    wr = _sat_in(sp.Matrix.vstack(span_m1, span_6), list(range(24)))
    pieces = []
    for name, rows, chi in (("B1", b1, 1), ("K", split["K"], 1), ("WLm", wl1, 1),
                            ("WL6", wl6, 1), ("WR", wr, -1)):
        g = chi * rows * form * rows.T
        t = sp.Matrix(lll_gram(g))
        rows = t * rows
        g = chi * rows * form * rows.T
        comps = _components(g) if name in ("B1", "K") else [list(range(rows.rows))]
        for j, comp in enumerate(comps):
            r = sp.Matrix([list(rows.row(i)) for i in comp])
            pieces.append({"name": f"{name}{j}", "rows": r, "gram": chi * r * form * r.T,
                           "chi": chi, "sigma": 1 if name in ("B1", "K") else -1,
                           "b1": name == "B1"})
    a0 = f12.chiral_shift()
    h0 = sp.Matrix([a0]) * b1 / 6
    return {"m": m, "form": form, "theta": th, "H": h_rows, "Gp": gp, "b1": b1, "h0": h0,
            "s0": 3 * h0, "pieces": pieces}


def piece_coefficients(v: sp.Matrix) -> list[sp.Matrix]:
    """Coefficients of an ambient vector of Gamma' ⊗ Q on the basis of each piece."""
    d = setup()
    out = []
    for p in d["pieces"]:
        r = p["rows"]
        out.append((v * d["form"] * r.T) * (r * d["form"] * r.T).inv())
    return out


def lattice_summary() -> dict:
    d = setup()
    f = d["form"]
    gp, h = d["Gp"], d["H"]
    dets = {p["name"]: int(p["gram"].det()) for p in d["pieces"]}
    full = sp.Matrix.vstack(*[p["rows"] for p in d["pieces"]])
    index2 = (full * f * full.T).det() / (gp * f * gp.T).det()
    return {"det_H": int((h * f * h.T).det()), "det_Gp": int((gp * f * gp.T).det()),
            "rank_Gp": gp.rows, "dets": dets, "glue_order": int(sp.sqrt(abs(index2))),
            "ranks": {p["name"]: p["rows"].rows for p in d["pieces"]}}


# ---------------------------------------------------------------- R1381: no SS shift on H

def theta_compatible_two_torsion() -> dict:
    """theta-compatible translations of order 2: s in (1/2) Gamma with (theta - 1) s in Gamma,
    i.e. the F2-kernel of theta - 1 on Gamma / 2 Gamma; split along Gamma = H ⊕ Gamma'."""
    d = setup()
    m, f, th = d["m"], d["form"], d["theta"]

    def kernel_dim_mod2(rows: sp.Matrix) -> int:
        a = (rows * th) * f * rows.T * (rows * f * rows.T).inv()     # theta on the lattice
        assert all(x.is_integer for x in a)
        mm = np.array((a - sp.eye(rows.rows)).tolist(), dtype=np.int64) % 2
        return rows.rows - _rank_mod2(mm)

    h = d["H"]
    th_h = (h * th) * f * h.T * (h * f * h.T).inv()
    return {"Gamma": kernel_dim_mod2(m.coords), "H": kernel_dim_mod2(h),
            "Gamma_prime": kernel_dim_mod2(d["Gp"]),
            "det_one_minus_theta_H": int((sp.eye(4) - th_h).det())}


def _rank_mod2(a: np.ndarray) -> int:
    a = a.copy() % 2
    r = 0
    rows, cols = a.shape
    for c in range(cols):
        piv = next((i for i in range(r, rows) if a[i, c]), None)
        if piv is None:
            continue
        a[[r, piv]] = a[[piv, r]]
        for i in range(rows):
            if i != r and a[i, c]:
                a[i] ^= a[r]
        r += 1
    return r


# ---------------------------------------------------------------- R1382: the Z2 shifts


@cache
def shift_classes() -> tuple:
    """The 63 classes delta = c.b1/2 (c in {0,1}^6 \\ 0) mod Gamma^theta, with delta^2, the mixed
    condition 2 h0.delta in Z and whether delta is in (Gamma^theta)*."""
    d = setup()
    f, b1, h0 = d["form"], d["b1"], d["h0"]
    g1 = b1 * f * b1.T
    out = []
    for c in itertools.product(range(2), repeat=6):
        if not any(c):
            continue
        dl = sp.Matrix([c]) * b1 / 2
        out.append({"c": c, "delta": dl, "delta2": (dl * f * dl.T)[0],
                    "mixed": (2 * (h0 * f * dl.T)[0]).is_integer,
                    "in_dual": all(x.is_integer for x in sp.Matrix([c]) * g1 / 2)})
    return tuple(out)


def good_shift_classes() -> list[dict]:
    return [s for s in shift_classes() if s["mixed"] and s["delta2"].is_integer]


def negative_right_levels() -> dict[int, dict]:
    """Negative right-moving levels of the sectors theta^k h (k = 0..5), with the number of
    supercharges kept by theta^k h."""
    out = {}
    for k in range(6):
        uk = tuple(k * a + b for a, b in zip(U_LIFT, W_F, strict=True))
        lev = nt.right_levels(uk, 1, Fr(1, 2))
        out[k] = {"susy": nt.surviving_supercharges(uk),
                  "negative": {x: y for x, y in lev.items() if x < 0}}
    return out


def _left_right_grams(rows: sp.Matrix) -> tuple[sp.Matrix, sp.Matrix]:
    d = setup()
    f = d["form"]
    lmask = sp.diag(sp.eye(24), sp.zeros(6, 6))
    rmask = sp.diag(sp.zeros(24, 24), sp.eye(6))
    return rows * lmask * f * rows.T, -(rows * rmask * f * rows.T)


def tachyon_scan(rows: sp.Matrix, shift: sp.Matrix, x2: Fr, xr2_max: Fr) -> list[tuple]:
    """Vectors x in (lattice spanned by rows) + shift with x_L^2 - x_R^2 = x2 and x_R^2 < xr2_max,
    with the right-moving plane at its Leech-point value (the D4 coordinates of N)."""
    gl, gr = _left_right_grams(rows)
    mj = gl + gr
    c = (shift * setup()["form"] * rows.T) * (rows * setup()["form"] * rows.T).inv()
    cc = np.array([float(t) for t in c])
    gln = np.array(gl.tolist(), dtype=float)
    grn = np.array(gr.tolist(), dtype=float)
    bound = float(x2) + 2 * float(xr2_max) + 1e-9
    out = []
    for z in short_vectors(np.array(mj.tolist(), dtype=float).tolist(), bound,
                           center=[-t for t in cc]):
        y = np.array(z, dtype=float) + cc
        xl, xr = float(y @ gln @ y), float(y @ grn @ y)
        if abs(xl - xr - float(x2)) < 1e-7 and xr < float(xr2_max) - 1e-9:
            out.append((round(xl, 6), round(xr, 6)))
    return out


def _reduced(rows: sp.Matrix) -> sp.Matrix:
    gl, gr = _left_right_grams(rows)
    return sp.Matrix(lll_gram(gl + gr)) * rows


def h_sector_tachyons(delta: sp.Matrix) -> list[tuple]:
    """h sector: right NS ground state at -1/2, left vacuum -1, momenta Gamma + delta. A tachyon
    needs x in Gamma + delta with x^2 = 1 and x_R^2 < 1; since H is a direct summand and delta is
    orthogonal to H, it needs such an x in Gamma' + delta (x_H isotropic only raises x_R^2, other
    x_H give E_R >= 0), for every T."""
    return tachyon_scan(_reduced(setup()["Gp"]), delta, Fr(1), Fr(1))


@cache
def theta2_dual_rows() -> sp.Matrix:
    """(Gamma^{theta^2})*: the projection of Gamma on the theta^2-fixed space (rank 12, signature
    (10, 2)), as ambient rows (LLL-reduced for the Leech-point majorant)."""
    d = setup()
    m = d["m"]
    b2, g2 = zc.invariant_basis(m, 2)
    dual = g2.inv() * b2
    return _reduced(dual)


def theta2h_tachyons(delta: sp.Matrix) -> list[tuple]:
    """theta^2 h sector: right NS level -1/6 (one state), left vacuum -1/3 (frame 1^6 3^6) with
    lowest twisted oscillator 1/3, momenta (Gamma^{theta^2})* + 2 h0 + delta. A tachyon needs
    x^2 = 1/3 with x_R^2 < 1/3. theta^2 is omega^2 on H, so H does not enter: T-independent.
    theta^4 h is its conjugate."""
    d = setup()
    return tachyon_scan(theta2_dual_rows(), 2 * d["h0"] + delta, Fr(1, 3), Fr(1, 3))


# ================================================================ numerics: theta functions

DEN = 72          # common denominator of piece coefficients (checked in glue_data)


def _key(y) -> tuple[int, ...]:
    out = []
    for t in y:
        t = sp.Rational(t) * DEN
        assert t.is_integer, "denominator"
        out.append(int(t) % DEN)
    return tuple(out)


@cache
def glue_data() -> dict:
    """The glue group Gamma' / (sum of pieces) as integer vectors mod DEN (concatenated piece
    coefficients), and per piece the offsets in the concatenation."""
    d = setup()
    gens = []
    for i in range(d["Gp"].rows):
        cs = piece_coefficients(d["Gp"].row(i))
        gens.append(sum((list(_key(c)) for c in cs), []))
    sizes = [p["rows"].rows for p in d["pieces"]]
    offs = np.cumsum([0, *sizes]).tolist()
    grp = np.zeros((1, offs[-1]), dtype=np.int64)
    for gvec in gens:
        g = np.array(gvec, dtype=np.int64)
        seen = {row.tobytes() for row in grp}
        k, cur = 1, g % DEN
        while cur.tobytes() not in seen:
            k += 1
            cur = (cur + g) % DEN
        grp = np.unique(np.concatenate([(grp + j * g) % DEN for j in range(k)]), axis=0)
    return {"group": grp, "offsets": offs, "sizes": sizes}


def _box_vectors(gram: np.ndarray, center: np.ndarray, nmax: float) -> np.ndarray:
    """All y = z + center (z integer) with y.G.y <= nmax (rank <= 8, small boxes)."""
    r = gram.shape[0]
    gi = np.linalg.inv(gram)
    lim = [int(math.floor(math.sqrt(nmax * gi[i, i]) + abs(center[i]))) + 1 for i in range(r)]
    axes = [np.arange(-lim[i] - 1, lim[i] + 2) for i in range(r)]
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, r)
    y = grid + center
    n = np.einsum("ij,jk,ik->i", y, gram, y)
    keep = n <= nmax + 1e-9
    return y[keep]


class PieceThetas:
    """Coset theta functions of one piece (rank <= 4), sum_{y in P + c} e(y.G.nu)
    e^{i pi tau y.G.y}, from the vectors of norm <= nmax."""

    def __init__(self, gram: sp.Matrix, nmax: float):
        self.g = np.array(gram.tolist(), dtype=float)
        self.nmax = nmax
        self.cache: dict = {}

    def table(self, center_key: tuple[int, ...]):
        if center_key not in self.cache:
            c = np.array(center_key, dtype=float) / DEN
            c = c - np.round(c)
            y = _box_vectors(self.g, c, self.nmax)
            self.cache[center_key] = (y, np.einsum("ij,jk,ik->i", y, self.g, y))
        return self.cache[center_key]

    def value(self, center_key, nu, tau: complex) -> complex:
        y, n = self.table(center_key)
        ph = 0.0 if nu is None else 2 * np.pi * (y @ self.g @ nu)
        return complex(np.sum(np.exp(1j * (np.pi * tau * n + ph))))


# ---------------------------------------------------------------- one-dimensional factors


def _q(tau: complex, a: float = 1.0) -> complex:
    return cmath.exp(2j * math.pi * tau * a)


def eta(tau: complex, nmax: int = 400) -> complex:
    q = _q(tau)
    p = _q(tau, 1 / 24)
    qn = 1
    for _ in range(1, nmax):
        qn *= q
        p *= 1 - qn
        if abs(qn) < 1e-18:
            break
    return p


def _prod(tau: complex, sign: int, offset: float, nmax: int = 400) -> complex:
    """prod_{n >= 1} (1 + sign q^{n - offset})."""
    p = 1 + 0j
    for n in range(1, nmax):
        t = _q(tau, n - offset)
        p *= 1 + sign * t
        if abs(t) < 1e-18:
            break
    return p


def boson_factor(tau: complex, twisted: bool, inserted: bool, nreal: int) -> complex:
    """Holomorphic trace of nreal real bosons with sigma = -1: untwisted with sigma inserted, or
    sigma-twisted (with or without sigma inserted)."""
    if not twisted:
        if not inserted:
            return eta(tau) ** (-nreal)
        return (_q(tau, -1 / 24) / _prod(tau, 1, 0.0)) ** nreal
    s = -1 if not inserted else 1
    return (_q(tau, 1 / 48) / _prod(tau, s, 0.5)) ** nreal


@cache
def _fermion_weights(a: tuple, rmax: float = 12.0) -> tuple[np.ndarray, np.ndarray]:
    """Weights r in (V ∪ S) + a (V: integer, odd sum; S: half-integer, odd number of minus signs)
    with r^2 <= rmax."""
    av = np.array([float(x) for x in a])
    box = np.arange(-5, 6)
    z = np.stack(np.meshgrid(box, box, box, box, indexing="ij"), axis=-1).reshape(-1, 4)
    vv = z[z.sum(axis=1) % 2 == 1].astype(float)
    zs = z.astype(float) + 0.5
    # for half-integer r, an odd number of minus signs <=> an odd coordinate sum
    ss = zs[(np.round(zs.sum(axis=1)) % 2) == 1]
    r = np.concatenate([vv, ss]) + av
    n2 = (r * r).sum(axis=1)
    keep = n2 <= rmax + 1e-9
    return r[keep], n2[keep]


def fermions(tau: complex, a: tuple, b: tuple) -> complex:
    """Right-moving fermion trace (as a function of q-bar): sum_{r in (V ∪ S) + a} e(r0) e(b.r)
    qbar^{r^2/2} / eta-bar^4. Returns its value at tau (q-bar = conj(q))."""
    r, n2 = _fermion_weights(tuple(Fr(x) for x in a))
    bv = np.array([float(x) for x in b])
    ph = np.exp(2j * np.pi * (r[:, 0] + r @ bv))
    qb = np.exp(-1j * np.pi * np.conj(tau) * n2)
    return complex(np.sum(ph * qb)) / np.conj(eta(tau)) ** 4


# ================================================================ the H2 = <sigma, h> sub-orbifold


class H2Model:
    """The 16 pair functions Z'(a, b), a, b in H2 = <sigma, h> (elements (i, j) = sigma^i h^j),
    without the spacetime factor tau2^-1 |eta|^-4 and the torus factor Gamma_{2,2}/|eta|^4.

    Element (i, j): left shift x = i s0 + j delta (in B1), rotation R^i (-1 on W_L ⊕ W_R),
    fermion vector A = i U_SIGMA + j w. Direct formulas per type (constants fixed by S from the
    untwisted traces and from the torsion seed Z(h, sigma) = eps x direct)."""

    def __init__(self, delta: sp.Matrix, eps: int = 1, nmax2: float = 40.0, nmax4: float = 26.0):
        d = setup()
        self.eps = eps
        self.pieces = d["pieces"]
        self.th = [PieceThetas(p["gram"], nmax2 if p["rows"].rows == 2 else nmax4)
                   for p in self.pieces]
        gd = glue_data()
        self.grp, self.offs = gd["group"], gd["offsets"]
        self.npc = len(self.pieces)
        self.fixed = [i for i, p in enumerate(self.pieces) if p["sigma"] == 1]
        self.moved = [i for i, p in enumerate(self.pieces) if p["sigma"] == -1]
        self.right = [i for i, p in enumerate(self.pieces) if p["chi"] == -1]
        cs = piece_coefficients(d["s0"])
        cd = piece_coefficients(delta)
        self.shift_keys = {}
        self.shift_vecs = {}
        for i, j in itertools.product(range(2), repeat=2):
            self.shift_keys[(i, j)] = [_key(i * a + j * b) for a, b in zip(cs, cd, strict=True)]
            self.shift_vecs[(i, j)] = [np.array([float(t) for t in (i * a + j * b)])
                                       for a, b in zip(cs, cd, strict=True)]
        self.blocks = [self.grp[:, self.offs[k]:self.offs[k + 1]] for k in range(self.npc)]
        mask = np.ones(len(self.grp), dtype=bool)
        for k in self.moved:
            mask &= ~self.blocks[k].any(axis=1)
        self.fixed_rows = mask
        fixed_part = np.concatenate([self.blocks[k] for k in self.fixed], axis=1)
        self.proj_rows = np.unique(fixed_part, axis=0)
        det_i = round(math.prod(float(self.pieces[k]["gram"].det()) for k in self.fixed)
                      / int(mask.sum()) ** 2)
        self.det_fixed = det_i
        self.degeneracy = 2 ** 6 / math.sqrt(det_i)
        self.consts: dict = {}
        self._uniq: dict = {}

    # ---------------------------------------------------------------- lattice sums
    def _piece_values(self, k: int, keys: np.ndarray, x_key, nu, tau: complex, tag=None):
        ck = (tag, k)
        if ck not in self._uniq:
            uk, inv = np.unique(keys, axis=0, return_inverse=True)
            self._uniq[ck] = (uk, inv.reshape(-1))
        uk, inv = self._uniq[ck]
        vals = np.empty(len(uk), dtype=complex)
        for n, key in enumerate(uk):
            kk = tuple(int((a + b) % DEN) for a, b in zip(key, x_key, strict=True))
            v = self.th[k].value(kk, nu, tau)
            vals[n] = np.conj(v) if self.pieces[k]["chi"] == -1 else v
        return vals[inv]

    def lattice(self, kind: str, x: tuple, y: tuple, tau: complex) -> complex:
        """kind '00': sum over Gamma' + x; '01': over the sigma-fixed I' + x; '10': over I'* + x;
        characteristic e(p.y); x, y element labels (i, j)."""
        xk = self.shift_keys[x]
        yv = self.shift_vecs[y]
        if kind == "00":
            rows, ks = self.grp, range(self.npc)
            blocks = self.blocks
        elif kind == "01":
            rows = self.grp[self.fixed_rows]
            ks = self.fixed
            blocks = [b[self.fixed_rows] for b in self.blocks]
        else:
            ks = self.fixed
            widths = np.cumsum([0] + [self.blocks[k].shape[1] for k in ks])
            blocks = {k: self.proj_rows[:, widths[n]:widths[n + 1]] for n, k in enumerate(ks)}
            rows = self.proj_rows
        tot = np.ones(len(rows), dtype=complex)
        for k in ks:
            nu = yv[k] if self.pieces[k]["b1"] and np.any(yv[k]) else None
            tot *= self._piece_values(k, blocks[k], xk[k], nu, tau, kind)
        return complex(tot.sum())

    # ---------------------------------------------------------------- pair functions
    @staticmethod
    def fermion_vector(e: tuple) -> tuple:
        i, j = e
        return tuple(i * a + j * b for a, b in zip(U_SIGMA, W_F, strict=True))

    def direct(self, a: tuple, b: tuple, tau: complex) -> complex:
        """Direct formula (constant not included) for a = (i, j) twisted, b inserted, with
        i_b = 0 when a is sigma-twisted (type 10) or any b when a is untwisted."""
        fa, fb = self.fermion_vector(a), self.fermion_vector(b)
        ferm = fermions(tau, fa, fb)
        x = (a[0], a[1])
        y = (b[0], b[1])
        nl = 8                     # moved left real bosons (W_L)
        nr = 4                     # moved right real bosons (W_R)
        if a[0] == 0 and b[0] == 0:
            lat = self.lattice("00", x, y, tau)
            bos = eta(tau) ** (-20) * np.conj(eta(tau)) ** (-4)
        elif a[0] == 0:
            lat = self.lattice("01", x, y, tau)
            bos = (eta(tau) ** (-12) * boson_factor(tau, False, True, nl)
                   * np.conj(boson_factor(tau, False, True, nr)))
        elif b[0] == 0:
            lat = self.degeneracy * self.lattice("10", x, y, tau)
            bos = (eta(tau) ** (-12) * boson_factor(tau, True, False, nl)
                   * np.conj(boson_factor(tau, True, False, nr)))
        else:
            raise ValueError("use Z for sigma-twisted sectors with sigma inserted")
        return lat * bos * ferm

    def Z(self, a: tuple, b: tuple, tau: complex) -> complex:
        """Z'(a, b) with the fixed constants (fit_constants must have run)."""
        if a[0] == 1 and b[0] == 1:          # T: Z(a, ab)(tau) = Z(a, b)(tau + 1)
            c = (0, (b[1] - a[1]) % 2)
            return self.Z(a, c, tau + 1)
        key = (a, b)
        if a[0] == 0:
            if a == (0, 0):
                return self.direct(a, b, tau)
            if b[0] == 1:                    # h-twisted with sigma or sigma h inserted
                if b == (1, 0):
                    return self.eps * self.direct(a, b, tau)
                return self.Z(a, (1, 0), tau + 1)     # (h, sigma h) = T (h, sigma)
            if b == (0, 1):                  # (h, h) = T (h, 1)
                return self.Z(a, (0, 0), tau + 1)
        return self.consts.get(key, 1.0) * self.direct(a, b, tau)

    def fit_constants(self, taus=(complex(0.13, 1.07), complex(-0.21, 0.93))) -> dict:
        """Constants of the S-images: (h,1) from (1,h); (sigma,h) from (h,sigma); (sigma h, h) from
        (h, sigma h); (sigma, 1), (sigma h, 1) from (1, sigma), (1, sigma h) (these vanish).
        Returns the constants and the spread of the ratio over the test points."""
        out = {}
        jobs = [(((0, 1), (0, 0)), ((0, 0), (0, 1))),
                (((1, 0), (0, 1)), ((0, 1), (1, 0))),
                (((1, 1), (0, 1)), ((0, 1), (1, 1)))]
        for (a, b), (sa, sb) in jobs:
            ratios = []
            for t in taus:
                lhs = self.Z(sa, sb, -1 / t)
                rhs = self.direct(a, b, t)
                ratios.append(lhs / rhs)
            out[(a, b)] = (ratios[0], max(abs(r - ratios[0]) for r in ratios))
            self.consts[(a, b)] = ratios[0]
        return out

    def closure_defects(self, tau: complex = complex(0.17, 1.11)) -> dict:
        """Independent S and T relations (not used in fitting); relative defects."""
        def rel(x, y):
            return abs(x - y) / max(abs(x), abs(y), 1e-300)
        z = self.Z
        h, s, sh, one = (0, 1), (1, 0), (1, 1), (0, 0)
        return {
            "S(h,h)": rel(z(h, h, -1 / tau), z(h, h, tau)),
            "S(s,sh)": rel(z(s, sh, -1 / tau), z(sh, s, tau)),
            "S(sh,s)": rel(z(sh, s, -1 / tau), z(s, sh, tau)),
            "T(h,sh)": rel(z(h, sh, tau + 1), z(h, s, tau)),
            "T2(s,h)": rel(z(s, h, tau + 2), z(s, h, tau)),
            "T2(sh,h)": rel(z(sh, h, tau + 2), z(sh, h, tau)),
            "S(h,1)": rel(z(h, one, -1 / tau), z(one, h, tau)),
            "S(s,h)": rel(z(s, h, -1 / tau), z(h, s, tau)),
        }

    def vanishing(self, tau: complex = complex(0.17, 1.11)) -> dict:
        """The 7 pairs inside <sigma> or <sigma h> (common supercharge): absolute values."""
        one, s, sh = (0, 0), (1, 0), (1, 1)
        pairs = [(one, one), (one, s), (s, one), (s, s), (one, sh), (sh, one), (sh, sh)]
        return {p: abs(self.Z(*p, tau)) for p in pairs}

    NINE = (((0, 0), (0, 1)), ((0, 1), (0, 0)), ((0, 1), (0, 1)),
            ((1, 0), (0, 1)), ((0, 1), (1, 0)), ((1, 0), (1, 1)),
            ((1, 1), (1, 0)), ((0, 1), (1, 1)), ((1, 1), (0, 1)))

    def psi(self, tau: complex) -> complex:
        """sum of the 9 non-vanishing Z'(a, b) (the T-independent factor of the potential)."""
        return sum(self.Z(a, b, tau) for a, b in self.NINE)

    def psi_orbits(self, tau: complex) -> tuple[complex, complex]:
        """(untwisted-shift orbit {(1,h),(h,1),(h,h)}, torsion orbit of the 6 generating pairs)."""
        za = sum(self.Z(a, b, tau) for a, b in self.NINE[:3])
        zb = sum(self.Z(a, b, tau) for a, b in self.NINE[3:])
        return za, zb


def tachyon_free_classes() -> list[dict]:
    """Good classes (level matched, mixed condition) with no tachyon candidate in h, theta^2 h,
    theta^4 h at the sub-ball points (other moduli at their Leech-point values)."""
    return [s for s in good_shift_classes()
            if not h_sector_tachyons(s["delta"]) and not theta2h_tachyons(s["delta"])]


# ================================================================ the potential V(T)


def gamma22(t: complex, u: complex, tau: complex, nmax: int = 7) -> complex:
    """Narain theta sum_{m, n} q^{p_L^2/2} qbar^{p_R^2/2} of the torus (T, U):
    p_R^2 = |m2 - U m1 + T n1 + T U n2|^2 / (2 T2 U2), p_L^2 = p_R^2 + 2 (m1 n1 + m2 n2)."""
    r = np.arange(-nmax, nmax + 1)
    m1, m2, n1, n2 = (a.reshape(-1) for a in np.meshgrid(r, r, r, r, indexing="ij"))
    pr2 = np.abs(m2 - u * m1 + t * n1 + t * u * n2) ** 2 / (2 * t.imag * u.imag)
    pl2 = pr2 + 2 * (m1 * n1 + m2 * n2)
    return complex(np.sum(np.exp(1j * np.pi * tau * pl2 - 1j * np.pi * np.conj(tau) * pr2)))


# ---------------------------------------------------------------- exact strip integration


def _left_by_right_coset(model: H2Model, x: tuple, y: tuple, tau: complex) -> dict:
    """{W_R coset key: sum over glue rows with that W_R coset of the product of the LEFT piece
    thetas of Gamma' + x with characteristic y} (holomorphic in tau)."""
    kr = model.right[0]
    xk, yv = model.shift_keys[x], model.shift_vecs[y]
    tot = np.ones(len(model.grp), dtype=complex)
    for k in range(model.npc):
        if k == kr:
            continue
        nu = yv[k] if model.pieces[k]["b1"] and np.any(yv[k]) else None
        tot *= model._piece_values(k, model.blocks[k], xk[k], nu, tau, "00")
    rk = model.blocks[kr]
    if "rkeys" not in model._uniq:
        uk, inv = np.unique(rk, axis=0, return_inverse=True)
        model._uniq["rkeys"] = (uk, inv.reshape(-1))
    uk, inv = model._uniq["rkeys"]
    sums = np.bincount(inv, weights=tot.real, minlength=len(uk)) \
        + 1j * np.bincount(inv, weights=tot.imag, minlength=len(uk))
    return {tuple(int(t) for t in key): sums[n] for n, key in enumerate(uk)}


def holomorphic_factors(model: H2Model, tau: complex) -> list[tuple[complex, complex]]:
    """Psi_h-orbit(tau) |eta|^-8 = sum_k A_k(tau) conj(B_k(tau)) (A_k, B_k holomorphic), for the
    pairs (1, h) and (h, 1); (h, h) is (h, 1) at tau + 1. Returns [(A_k, B_k)] for (1,h), (h,1)."""
    kr = model.right[0]
    out = []
    e = eta(tau)
    c_h1 = model.consts[((0, 1), (0, 0))]
    for (a, b), const in ((((0, 0), (0, 1)), 1.0), (((0, 1), (0, 0)), c_h1)):
        lam = _left_by_right_coset(model, a, b, tau)
        fa, fb = model.fermion_vector(a), model.fermion_vector(b)
        g = np.conj(fermions(tau, fa, fb)) * np.conj(np.conj(eta(tau)) ** 4) / e ** 4
        # g = sum conj(phase) q^{r^2/2} / eta^4  (holomorphic)
        for key, val in lam.items():
            th_r = model.th[kr].value(key, None, tau)
            out.append((const * val / e ** 24, th_r * g / e ** 8))
    return out


def q_expansion(values: np.ndarray, period: int, y0: float, emin: float) -> tuple:
    """Coefficients c_E of f(tau) = sum_E c_E q^E, E in (1/period) Z, E >= emin, from samples
    f(t_j + i y0), t_j = j period / N (N = len(values))."""
    n = len(values)
    fft = np.fft.fft(values) / n
    m0 = int(round(emin * period))
    ms = np.arange(m0, m0 + n)
    e = ms / period
    coef = fft[np.mod(ms, n)] * np.exp(2 * np.pi * e * y0)
    return e, coef


class StripExpansion:
    """q-expansions of the 8 holomorphic factor pairs of the h-orbit (4 W_R cosets x (1,h), (h,1))
    on the line Im tau = y0, with exponents in (1/period) Z from -1 (A) or -1/2 - 1/3 (B)."""

    def __init__(self, model: H2Model, period: int = 24, y0: float = 0.8, n: int = 384):
        self.period = period
        ts = np.arange(n) * period / n
        samples = [holomorphic_factors(model, complex(t, y0)) for t in ts]
        k = len(samples[0])
        self.ea, self.eb, self.a, self.b = [], [], [], []
        for j in range(k):
            ea, ca = q_expansion(np.array([s[j][0] for s in samples]), period, y0, -1.0)
            eb, cb = q_expansion(np.array([s[j][1] for s in samples]), period, y0, -1.0)
            self.ea.append(ea)
            self.a.append(ca)
            self.eb.append(eb)
            self.b.append(cb)
        self.k = k
        self.check = (holomorphic_factors(model, complex(0.123, 1.3)), complex(0.123, 1.3))

    def reconstruct_error(self) -> float:
        vals, tau = self.check
        err = 0.0
        for j, (va, vb) in enumerate(vals):
            ra = np.sum(self.a[j] * np.exp(2j * np.pi * tau * self.ea[j]))
            rb = np.sum(self.b[j] * np.exp(2j * np.pi * tau * self.eb[j]))
            err = max(err, abs(ra - va) / max(abs(va), 1e-300), abs(rb - vb) / max(abs(vb), 1e-300))
        return err

    def matched_terms(self, emax: float = 8.0, tol: float = 1e-9) -> dict:
        """sum over the (1,h), (h,1), (h,h) factor pairs of a_{E_L} conj(b_{E_R}) for E_R - E_L = k
        integer: {(E_L, E_R): coefficient} (the (h, h) copy multiplies by e(E_L - E_R) = 1 for
        integer differences and doubles the (h,1) terms; half-integer differences cancel)."""
        out: dict = {}
        half = self.k // 2
        for j in range(self.k):
            w = 1.0 if j < half else 2.0
            for il, el in enumerate(self.ea[j]):
                if el > emax or abs(self.a[j][il]) < tol:
                    continue
                for ir, er in enumerate(self.eb[j]):
                    if er > emax or abs(self.b[j][ir]) < tol:
                        continue
                    d = er - el
                    if abs(d - round(d)) > 1e-9:
                        continue
                    key = (round(el * self.period), round(er * self.period))
                    out[key] = out.get(key, 0) + w * self.a[j][il] * np.conj(self.b[j][ir])
        return {(kl / self.period, kr / self.period): v for (kl, kr), v in out.items()
                if abs(v) > tol}


def bottom_grid(n1: int = 16, n2: int = 12) -> tuple:
    """Nodes/weights for the part of F below tau2 = 1 (tau1 in [0, 1/2], doubled), measure
    d^2tau / tau2^2."""
    x1, w1 = np.polynomial.legendre.leggauss(n1)
    x2, w2 = np.polynomial.legendre.leggauss(n2)
    taus, wts = [], []
    for a, wa in zip(x1, w1, strict=True):
        t1 = 0.25 * (a + 1)
        lo = math.sqrt(1 - t1 * t1)
        for bb, wb in zip(x2, w2, strict=True):
            t2 = 0.5 * (1 - lo) * (bb + 1) + lo
            taus.append(complex(t1, t2))
            wts.append(0.25 * wa * 2 * 0.5 * (1 - lo) * wb / t2 ** 2)
    return np.array(taus), np.array(wts)


class Potential:
    """v(T) and c_lin for one shift class: bottom of F by quadrature, strip tau2 >= 1 exactly
    from the level-matched expansion (StripExpansion)."""

    def __init__(self, delta: sp.Matrix, n1: int = 16, n2: int = 12, emax: float = 8.0):
        self.model = H2Model(delta)
        self.model.fit_constants()
        self.strip = StripExpansion(self.model)
        self.terms = self.strip.matched_terms(emax)
        self.taus, self.wts = bottom_grid(n1, n2)
        self.f = np.array([(self.model.psi_orbits(t)[0] * abs(eta(t)) ** (-8)).real
                           * t.imag ** (-2) for t in self.taus])

    def spectrum(self) -> dict:
        """level-matched (E, coefficient) of the h-orbit with |eta|^-8: E = mass level."""
        return {el: v.real for (el, er), v in sorted(self.terms.items()) if el == er}

    def c_lin(self) -> float:
        import mpmath as mp
        strip = 0.0
        for e, d in self.spectrum().items():
            strip += d * (1 / 3 if e == 0 else float(mp.expint(4, 4 * math.pi * e)))
        return -(float(np.sum(self.wts * self.f)) + strip) / 24

    def v(self, t: complex, nmax: int = 9) -> float:
        import mpmath as mp
        g = np.array([tau.imag * gamma22(t, RHO, tau).real for tau in self.taus])
        bottom = float(np.sum(self.wts * self.f * g))
        r = np.arange(-nmax, nmax + 1)
        m1, m2, n1, n2 = (a.reshape(-1) for a in np.meshgrid(r, r, r, r, indexing="ij"))
        pr2 = np.abs(m2 - RHO * m1 + t * n1 + t * RHO * n2) ** 2 / (2 * t.imag * RHO.imag)
        mn = m1 * n1 + m2 * n2
        strip = 0.0
        for (el, er), c in self.terms.items():
            k = round(er - el)
            sel = pr2[mn == k]
            x = 2 * er + sel
            x = x[x < 12]
            if len(x) == 0:
                continue
            assert x.min() > -1e-9, "tachyonic term"
            vals = [0.5 if xx < 1e-12 else float(mp.expint(3, 2 * math.pi * xx)) for xx in x]
            strip += (c * sum(vals)).real
        return -(bottom + strip) / 24
