"""Front B-15: the centralizer of 6A in Co0, the left avatar of the family Z3, the D4 frame of the
chiral plane, and why 8A cannot do what 6A does.

Author: opus-5.5-high (2026-12-17). Note: notes/front-b-15.md (R1410-R1417). Issue #606.

1. Centralizer (R1410-R1411). For g = 6A acting on the Leech lattice, every one of the 6912
   automorphisms of Lambda^g = A2 (x) D4 extends to an element of Co0 commuting with g, and the
   extension is unique up to <g>: C_Co0(g) / <g> = O(A2 (x) D4), |C_Co0(g)| = 6 * 6912 = 41472.
   Method: h in C(g) is fixed by the images of ten norm-4 vectors whose Z[g]-span is Leech; we
   backtrack over the 196560 norm-4 vectors, imposing <g^j h v_i, h v_l> = <g^j v_i, v_l> and the
   projection condition sum_j g^j h v_i = phi(sum_j g^j v_i) for a prescribed phi in O(Lambda^g).
   It suffices to extend a set of generators of O(Lambda^g). In particular omega (x) 1 extends
   (front-b-13's open question): R1404 failed only because the monomial subgroup is too small.
   But omega (x) 1 has no fixed vector in Lambda^g, so it moves the spacetime plane: it is not an
   internal symmetry of the 4D model. On a 3-dim Heisenberg module an operator lifting A in
   SL(2, F3) can have trace 0 only if A fixes a line of F3^2 (heisenberg_trace_table).
2. The left avatar of the family Z3 (R1412). In the chiral Leech model (front-b-12) the right
   translation T_w equals a purely left translation T_{delta_L}, delta_L in (1 - g)^{-1} Lambda_g,
   times a U(1)^6 gauge rotation; delta_L is unique mod Lambda_g among the 1296 left translations,
   and its Leech glue partner in A(Lambda^g) is w (x) alpha, with w the A2 fixed-point generator and
   alpha the D4 root of the spacetime plane: the 3-torsion of K itself.
3. The D4 frame (R1413). The 144 chiral norm-4 pairs of front-b-7/leech_plane are exactly the
   12 planes A2 (x) alpha, alpha a root of D4 (12 pairs each); then Lambda^g ∩ K^perp =
   A2 (x) alpha^perp = A2(2)^3 (det 1728), alpha, beta1, beta2, beta3 a frame of four orthogonal
   roots. The chiral planes are also exactly the omega-stable ones (complex lines Z[omega] alpha).
4. 8A (R1415-R1417). Lambda^{8A} has rank 6, det 512. Gluing lemma: the right lattice M and the
   spacetime plane K = Lambda ∩ F glue into E8, and the right twist theta (trivial on A_M) extends
   by 1 on K to W(E8) = O(E8); by Steinberg's theorem it lies in W(R_M), R_M the roots of M, of
   full rank 6 and det >= det K >= 12. No such root system has an element of order 8 (D5 + A1,
   D6 and E6 have det 8, 4, 3), so no Z8 right twist glues to any plane of Leech. And for any
   element of 2-power order the Narain-Sarmadi-Vafa degeneracies are powers of 2.
"""

from __future__ import annotations

import itertools
from collections import defaultdict
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_b13 as b13
from strings4d import leech as lch

ORDER_6A = 6
# Ten norm-4 vectors (indices into leech_min_vectors()) whose Z[g]-span is the Leech lattice for
# g = ELEMENT_6A (found by a random greedy search, seed 1; re-checked by generators_span_leech).
GENS_6A = (93109, 100048, 146370, 186118, 7999, 31831, 159615, 51646, 63358, 725)
# An element of M24 with cycle shape 1^2 2 4 8^2 (class 8A), found by a random walk (seed 8) in
# m24_generators(); membership re-checked in the tests (preserves the Golay code).
ELEMENT_8A: tuple[int, ...] = (23, 18, 0, 19, 15, 16, 3, 13, 14, 2, 17, 10, 1, 9, 8, 7, 11, 6, 21,
                               5, 20, 12, 22, 4)


# ================================================================ 1. the centralizer of 6A in Co0

@cache
def _golay_words() -> np.ndarray:
    code = lch.golay_basis()
    return np.array([np.array(b).dot(code) % 2 for b in itertools.product((0, 1), repeat=12)],
                    dtype=np.int64)


@cache
def leech_min_vectors() -> np.ndarray:
    """The 196560 norm-4 Leech vectors in scaled coordinates (x.x = 32): (+-4, +-4, 0^22),
    (+-2^8 on an octad, even number of minus signs), (-+3, +-1^23) from a Golay word."""
    out = []
    for i, j in itertools.combinations(range(24), 2):
        for si, sj in itertools.product((4, -4), repeat=2):
            v = np.zeros(24, np.int64)
            v[i], v[j] = si, sj
            out.append(v)
    words = _golay_words()
    for o in words[words.sum(1) == 8]:
        pos = np.nonzero(o)[0]
        for signs in itertools.product((1, -1), repeat=7):
            s = [*signs, int(np.prod(signs))]
            v = np.zeros(24, np.int64)
            v[pos] = 2 * np.array(s)
            out.append(v)
    for i in range(24):
        for c in words:
            v = 1 - 2 * c
            v[i] = 3 if c[i] else -3
            out.append(v)
    return np.array(out, dtype=np.int64)


def _act(v: np.ndarray, ginv: np.ndarray, j: int) -> np.ndarray:
    """g^j applied to rows v (scaled coordinates; (g v)[g(i)] = v[i])."""
    for _ in range(j):
        v = v[..., ginv]
    return v


class Centralizer:
    """Backtracking engine for C_Co0(g), g a coordinate permutation of order n."""

    def __init__(self, perm=lch.ELEMENT_6A, gens=GENS_6A):
        self.perm = np.array(perm)
        self.n = int(np.lcm.reduce(list(lch.cycle_shape(tuple(perm)).keys())))
        self.ginv = np.argsort(self.perm)
        self.m = leech_min_vectors()
        orbit = [_act(self.m, self.ginv, j) for j in range(self.n)]
        self.s = sum(orbit)                       # n * (projection onto the fixed space)
        sig = np.stack([(self.m * orbit[j]).sum(1) // 8 for j in range(1, self.n)], 1)
        _, inv = np.unique(sig, axis=0, return_inverse=True)
        self.cls = inv.ravel()
        self.gens = list(gens)
        self.v = [self.m[i] for i in self.gens]
        index = defaultdict(list)
        for i in range(len(self.m)):
            index[(int(self.cls[i]), self.s[i].tobytes())].append(i)
        self.index = {k: np.array(x) for k, x in index.items()}
        basis = lch.leech_basis()
        f = lch.fixed_sublattice(basis, tuple(int(x) for x in self.perm))
        t, _ = lch.lll_gram(lch.gram(f).tolist())
        self.fixed = np.array(np.array(t, dtype=object).dot(f), dtype=np.int64)   # r x 24
        self.gram_fixed = (self.fixed @ self.fixed.T) // 8
        self.fixed_pinv = np.linalg.pinv(self.fixed.astype(float))

    def generators_span_leech(self) -> bool:
        rows = [_act(v, self.ginv, j) for v in self.v for j in range(self.n)]
        h, _, r = lch._int_row_reduce(np.array(rows, dtype=object))
        if r != 24:
            return False
        return abs(sp.Matrix(np.array(h[:24]).tolist()).det()) == 8 ** 12

    def extensions(self, c: np.ndarray, limit: int | None = None) -> list[list[np.ndarray]]:
        """All h in C_Co0(g) restricting to c on Lambda^g (c: rows = images of the fixed basis
        in fixed-basis coordinates), as lists of images of the generators; at most `limit`."""
        tgt = []
        for i in self.gens:
            x = np.rint(self.s[i] @ self.fixed_pinv).astype(np.int64)
            assert (x @ self.fixed == self.s[i]).all()
            tgt.append((x @ c @ self.fixed).astype(np.int64))
        sols: list = []

        def rec(k: int, imgs: list) -> None:
            if limit and len(sols) >= limit:
                return
            if k == len(self.v):
                sols.append(list(imgs))
                return
            cand = self.index.get((int(self.cls[self.gens[k]]), tgt[k].tobytes()))
            if cand is None:
                return
            for lev in range(k):
                for j in range(self.n):
                    gv = _act(self.v[lev], self.ginv, j)
                    gi = _act(imgs[lev], self.ginv, j)
                    cand = cand[(self.m[cand] @ gi) == (self.v[k] @ gv)]
                    if len(cand) == 0:
                        return
            for u in cand:
                imgs.append(self.m[u])
                rec(k + 1, imgs)
                imgs.pop()

        rec(0, [])
        return sols

    def matrix(self, imgs: list[np.ndarray]) -> sp.Matrix:
        """The 24 x 24 matrix H (row action x -> x H, scaled coordinates) of an extension;
        checked exactly: orthogonal, preserves Leech, commutes with g."""
        a = np.array([_act(v, self.ginv, j) for v in self.v for j in range(self.n)], dtype=float)
        b = np.array([_act(v, self.ginv, j) for v in imgs for j in range(self.n)], dtype=float)
        h, *_ = np.linalg.lstsq(a, b, rcond=None)
        h8 = np.rint(8 * h).astype(np.int64)
        hm = sp.Matrix(h8.tolist()) / 8
        assert hm * hm.T == sp.eye(24)
        leech = sp.Matrix(lch.leech_basis().tolist())
        coeffs = leech * hm * leech.inv()
        assert all(x.is_integer for x in coeffs), "does not preserve Leech"
        p = sp.Matrix(lch._perm_matrix(tuple(int(x) for x in self.perm)).tolist())
        assert hm * p == p * hm
        return hm


@cache
def centralizer_6a() -> Centralizer:
    return Centralizer()


def fixed_automorphisms(gram) -> list[np.ndarray]:
    """All automorphisms of a positive definite lattice (rows = images of the basis vectors in
    basis coordinates), by backtracking over vectors of the basis norms."""
    g = np.array(gram, dtype=np.int64)
    r = len(g)
    bn = b13.vectors_by_norm(g.tolist(), int(max(np.diag(g))))
    out: list = []

    def rec(i: int, ch: list) -> None:
        if i == r:
            out.append(np.array(ch))
            return
        for z in bn.get(int(g[i, i]), []):
            v = np.array(z)
            if all(int(c @ g @ v) == g[i, j] for j, c in enumerate(ch)):
                ch.append(v)
                rec(i + 1, ch)
                ch.pop()

    rec(0, [])
    return out


def _closure_size(gens: list[np.ndarray], bound: int) -> int:
    seen = {np.eye(len(gens[0]), dtype=np.int64).tobytes()}
    frontier = [np.eye(len(gens[0]), dtype=np.int64)]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = x @ g
                key = y.tobytes()
                if key not in seen:
                    seen.add(key)
                    new.append(y)
                    if len(seen) > bound:
                        return len(seen)
        frontier = new
    return len(seen)


def generating_set(auts: list[np.ndarray]) -> list[np.ndarray]:
    """A few elements of the list that generate the whole group (greedy, deterministic)."""
    gens: list = []
    size = 1
    for a in auts:
        s = _closure_size([*gens, a], len(auts))
        if s > size:
            gens.append(a)
            size = s
            if size == len(auts):
                break
    assert size == len(auts)
    return gens


def order_of(c) -> int:
    c = np.array(c, dtype=np.int64)
    k, p = 1, c.copy()
    while not (p == np.eye(len(c), dtype=np.int64)).all():
        p, k = p @ c, k + 1
    return k


@cache
def tensor_frame() -> sp.Matrix:
    """X: rows = the tensor basis e_i (x) f_j (i = A2 index, j = D4 index, order 4 i + j) of
    Lambda^g in the coordinates of Centralizer.fixed (an explicit isometry to A2 (x) D4)."""
    c = centralizer_6a()
    return sp.Matrix(b13.find_isometry(c.gram_fixed.tolist(), b13.a2_tensor_d4()))


A2_ROTATION = sp.Matrix([[0, 1], [-1, -1]])     # alpha1 -> alpha2 -> -alpha1 - alpha2 (order 3)


def omega_tensor_one() -> np.ndarray:
    """omega (x) 1 on Lambda^g in fixed-basis coordinates (rows = images)."""
    x = tensor_frame()
    t = sp.kronecker_product(A2_ROTATION, sp.eye(4))
    c = x.inv() * t * x
    assert all(v.is_integer for v in c)
    return np.array(c.tolist(), dtype=np.int64)


def char_poly_factors(h: sp.Matrix) -> dict[int, int]:
    """{n: multiplicity of the cyclotomic factor Phi_n} of the characteristic polynomial."""
    t = sp.symbols("t")
    p = sp.Poly(h.charpoly(t).as_expr(), t)
    out: dict[int, int] = {}
    for n in range(1, 25):
        phi = sp.Poly(sp.cyclotomic_poly(n, t), t)
        while p.degree() > 0:
            q, r = sp.div(p, phi)
            if r.is_zero:
                p = q
                out[n] = out.get(n, 0) + 1
            else:
                break
    assert p.degree() == 0
    return out


def frame_shape(phis: dict[int, int]) -> dict[int, int]:
    """Frame shape prod l^{a_l} from the cyclotomic factors (Moebius inversion of x^l - 1)."""
    from sympy import mobius
    ns = sorted(phis)
    top = max(ns)
    out = {}
    for ln in range(1, top + 1):
        if any(n % ln == 0 for n in ns):
            a = sum(mobius(m) * phis.get(ln * m, 0) for m in range(1, top // ln + 1))
            if a:
                out[ln] = int(a)
    # x^l - 1 = prod_{d | l} Phi_d: check
    t = sp.symbols("t")
    lhs = sp.prod([sp.cyclotomic_poly(n, t) ** k for n, k in phis.items()])
    rhs = sp.prod([(t ** ln - 1) ** a for ln, a in out.items()])
    assert sp.simplify(lhs - rhs) == 0
    return out


def heisenberg_trace_table() -> set[tuple[int, int]]:
    """For every A in SL(2, F3) and every operator U on the 3-dim irreducible module of the
    order-27 Heisenberg group with U X U^-1 ~ X^a Z^b, U Z U^-1 ~ X^c Z^d (A = [[a, b], [c, d]],
    '~' up to a cube root of unity: all lifts of A, i.e. U_A times Heisenberg elements), the
    pairs (|tr U|^2 for det U = 1 normalisation, number of fixed vectors of A on F3^2).
    Result: A without fixed vector (fix = 1) always has |tr|^2 = 1 (never free); A with a fixed
    line has lifts with |tr|^2 = 0 or 3; A = 1 gives 0 (non-central Heisenberg element) or 9."""
    w = np.exp(2j * np.pi / 3)
    x = np.roll(np.eye(3), 1, axis=0)
    z = np.diag([1, w, w * w])

    def op(a: int, b: int) -> np.ndarray:
        return np.linalg.matrix_power(x, a % 3) @ np.linalg.matrix_power(z, b % 3)

    out = set()
    for m in itertools.product(range(3), repeat=4):
        a = np.array(m).reshape(2, 2)
        if round(np.linalg.det(a)) % 3 != 1:
            continue
        tx, tz = op(*a[0]), op(*a[1])
        fix = sum(1 for v in itertools.product(range(3), repeat=2)
                  if ((np.array(v) @ a) % 3 == np.array(v)).all())
        for ph1, ph2 in itertools.product(range(3), repeat=2):
            # U src = phase tgt U  <->  (src^T (x) 1 - phase 1 (x) tgt) vec(U) = 0 (column-major)
            mm = np.vstack([np.kron(x.T, np.eye(3)) - w ** ph1 * np.kron(np.eye(3), tx),
                            np.kron(z.T, np.eye(3)) - w ** ph2 * np.kron(np.eye(3), tz)])
            _, sv, vh = np.linalg.svd(mm)
            assert sv[-1] < 1e-9                      # Stone-von Neumann: always solvable
            u = vh[-1].conj().reshape(3, 3, order="F")
            u = u / abs(np.linalg.det(u)) ** (1 / 3)
            out.add((int(round(abs(np.trace(u)) ** 2)), fix))
    return out


# ================================================================ 2. the left avatar of T_w

def _sympy_leech_pieces(m):
    leech = sp.Matrix(lch.leech_basis().tolist())
    gl = m.action(1)[:24, :24]
    avg = sum((gl ** j for j in range(ORDER_6A)), sp.zeros(24, 24))
    arr = np.array([[int(x) for x in r] for r in (leech * avg).tolist()], dtype=object)
    _, u, r = lch._int_row_reduce(arr)
    lg = sp.Matrix(u[r:]) * leech                                  # Lambda_g, 16 x 24
    mv = lg - lg * gl
    coeff = lg * mv.T * (mv * mv.T).inv()                          # delta_i = coeff_i . lg
    deltas = coeff * lg
    assert deltas - deltas * gl == lg
    return leech, gl, avg / ORDER_6A, lg, coeff, deltas


def left_translation_group(coeff: sp.Matrix) -> list[tuple]:
    """(1 - g)^{-1} Lambda_g / Lambda_g as coefficient tuples (mod 1) in the Lambda_g basis."""
    den = int(sp.ilcm(*[sp.Rational(t).q for t in coeff]))
    gens = [tuple(int(t * den) % den for t in coeff.row(i)) for i in range(coeff.rows)]
    grp = {tuple([0] * coeff.cols)}
    frontier = list(grp)
    while frontier:
        new = []
        for s in frontier:
            for g in gens:
                t = tuple((p + q) % den for p, q in zip(s, g, strict=True))
                if t not in grp:
                    grp.add(t)
                    new.append(t)
        frontier = new
    return [tuple(sp.Rational(t, den) for t in s) for s in grp]


def left_avatar(det_class: int) -> dict:
    """Left translations T_{delta_L}, delta_L in (1 - g)^{-1} Lambda_g, of the Leech model of the
    given plane class (front_b12.leech_model): the size of their image on the twisted-sector
    lattices Gamma_k (k = 1, 2, 3; pairings mod 1), whether T_w acts the same way, and the
    delta_L (mod Lambda_g) with T_w = T_{delta_L} x (U(1)^6 rotation), i.e. delta_w - delta_L
    in Gamma + fixed space."""
    from strings4d import front_b12 as b12
    m = b12.leech_model(det_class)
    _, _, avg, lg, coeff, _ = _sympy_leech_pieces(m)
    afull = sum((m.action(j) for j in range(ORDER_6A)), sp.zeros(30, 30)) / ORDER_6A
    qs = sp.Matrix.vstack(*[b12.moving_lattice(det_class, k) for k in (1, 2, 3)])
    grp = left_translation_group(coeff)
    dw = b12.delta_w()
    target = tuple(x % 1 for x in dw * m.form * qs.T)
    images, same, gauge = set(), [], []
    for s in grp:
        dl = sp.Matrix.hstack(sp.Matrix([list(s)]) * lg, sp.zeros(1, 6))
        img = tuple(x % 1 for x in dl * m.form * qs.T)
        images.add(img)
        if img == target:
            same.append(dl)
            x = dw - dl
            if b12.in_gamma(m, x - x * afull):
                gauge.append(dl)
    return {"group": len(grp), "image": len(images), "tw_in_image": target in images,
            "same_action": len(same), "gauge_equivalent": gauge}


def glue_partner_in_tensor_coords(delta_l: sp.Matrix) -> sp.Matrix:
    """For delta_L in Lambda_g^* (24 left coordinates), the class y in A(Lambda^g) with
    y + delta_L in Leech, in the coordinates of the tensor basis e_i (x) f_j (A2 (x) D4)."""
    c = centralizer_6a()
    leech = sp.Matrix(lch.leech_basis().tolist())
    gl = sp.Matrix(lch._perm_matrix(lch.ELEMENT_6A).tolist())
    avg = sum((gl ** j for j in range(ORDER_6A)), sp.zeros(24, 24)) / ORDER_6A
    lg_rows = _sympy_leech_pieces_plain()
    pg, pf = leech * (sp.eye(24) - avg), leech * avg
    gram_inv = (lg_rows * lg_rows.T).inv()

    def key(v):
        return tuple(x % 1 for x in v * lg_rows.T * gram_inv)

    target = key(delta_l[:, :24])
    seen = {key(sp.zeros(1, 24))}
    frontier = [(sp.zeros(1, 24), sp.zeros(1, 24))]
    y = None
    while frontier and y is None:
        new = []
        for vg, vf in frontier:
            for i in range(24):
                ng, nf = vg + pg.row(i), vf + pf.row(i)
                k = key(ng)
                if k not in seen:
                    seen.add(k)
                    new.append((ng, nf))
                    if k == target:
                        y = nf
                        break
            if y is not None:
                break
        frontier = new
    assert y is not None
    t = tensor_frame() * sp.Matrix(c.fixed.tolist())
    g = sp.Matrix(b13.a2_tensor_d4())
    return (y * t.T / 8) * g.inv()


@cache
def _sympy_leech_pieces_plain() -> sp.Matrix:
    leech = sp.Matrix(lch.leech_basis().tolist())
    gl = sp.Matrix(lch._perm_matrix(lch.ELEMENT_6A).tolist())
    avg = sum((gl ** j for j in range(ORDER_6A)), sp.zeros(24, 24))
    arr = np.array([[int(x) for x in r] for r in (leech * avg).tolist()], dtype=object)
    _, u, r = lch._int_row_reduce(arr)
    return sp.Matrix(u[r:]) * leech


def reduce_mod_tensor(cy: sp.Matrix) -> sp.Matrix:
    """2 x 4 matrix of fractional parts (in [0, 1)) of tensor coordinates."""
    return sp.Matrix(2, 4, [x % 1 for x in cy])


# ================================================================ 3. the D4 frame of the plane

D4_GRAM = sp.Matrix(b13.D4)
HIGHEST_ROOT = sp.Matrix([[1, 2, 1, 1]])          # f1 + 2 f2 + f3 + f4


def d4_roots() -> list[sp.Matrix]:
    vs = b13.vectors_by_norm(b13.D4, 2)[2]
    return [sp.Matrix([v]) for v in vs]


def plane_tensor_type(det_class: int) -> dict:
    """For every norm-4 pair (u, w) of the class (leech_plane.a2_2_planes), write u, w in the
    tensor basis and test whether the plane is A2 (x) alpha for a D4 root alpha (both vectors
    rank-one 2 x 4 matrices with the same D4 factor, a root), and whether the plane is stable
    under omega (x) 1 (a complex line of the Eisenstein lattice D4 (x) Z[omega]). Returns counts."""
    from strings4d.leech_plane import a2_2_planes, fixed_lattice
    b8, _ = fixed_lattice()
    c = centralizer_6a()
    t = tensor_frame() * sp.Matrix(c.fixed.tolist())
    g = sp.Matrix(b13.a2_tensor_d4())
    tinv = g.inv()
    roots = {tuple(r) for r in d4_roots()}
    pairs = a2_2_planes()[det_class]
    planes, tensor_pairs, stable = set(), 0, 0
    b8m = sp.Matrix(b8.tolist())
    om = sp.kronecker_product(A2_ROTATION, sp.eye(4))
    for u, w in pairs:
        vu = sp.Matrix([u]) * b8m
        vw = sp.Matrix([w]) * b8m
        cu = sp.Matrix(2, 4, list((vu * t.T / 8) * tinv))
        cw = sp.Matrix(2, 4, list((vw * t.T / 8) * tinv))
        span = sp.Matrix.vstack(cu, cw)
        flat = sp.Matrix([list(cu), list(cw)])
        rot = flat * om
        if sp.Matrix.vstack(flat, rot).rank() == 2:
            stable += 1
        if span.rank() == 1:
            # common D4 factor: a primitive row of the stacked matrix
            row = next(span.row(i) for i in range(4) if any(span.row(i)))
            gg = sp.gcd(list(row))
            alpha = tuple(x / gg for x in row)
            if alpha in roots or tuple(-x for x in alpha) in roots:
                tensor_pairs += 1
                planes.add(min(alpha, tuple(-x for x in alpha)))
    return {"pairs": len(pairs), "tensor_pairs": tensor_pairs, "tensor_planes": len(planes),
            "omega_stable_pairs": stable}


def frame_of(alpha: sp.Matrix) -> list[sp.Matrix]:
    """The three roots beta orthogonal to the root alpha (up to sign): with alpha, a frame of
    four mutually orthogonal roots of D4."""
    out = []
    for r in d4_roots():
        if (r * D4_GRAM * alpha.T)[0] == 0 and not any(r == -b for b in out) and r != alpha:
            out.append(r)
    return out


# ================================================================ 4. 8A

def fixed_lattice_8a() -> sp.Matrix:
    basis = lch.leech_basis()
    f = lch.fixed_sublattice(basis, ELEMENT_8A)
    t, _ = lch.lll_gram(lch.gram(f).tolist())
    b = np.array(t, dtype=object).dot(f)
    return sp.Matrix(lch.gram(b).tolist())


def is_n_modular(gram: sp.Matrix, n: int) -> bool:
    """sqrt(n) L^* isometric to L (Gram n G^{-1} integral and isometric to G)."""
    dual = n * gram.inv()
    if not all(x.is_integer for x in dual):
        return False
    _, red = lch.lll_gram(dual.tolist())
    red = [[int(x) for x in r] for r in red]
    return b13.find_isometry(gram.tolist(), red) is not None


def orthogonal_norm4_planes(gram: sp.Matrix) -> int:
    """Number of unordered orthogonal pairs {u, w} of norm-4 vectors (up to signs) spanning a
    primitive plane <4> + <4>."""
    g = np.array(gram.tolist(), dtype=np.int64)
    vs = [np.array(v) for v in b13.vectors_by_norm(g.tolist(), 4).get(4, [])]
    vs = [v for v in vs if next(x for x in v if x) > 0]           # one of each +- pair
    count = 0
    for i, u in enumerate(vs):
        for w in vs[i + 1:]:
            if int(u @ g @ w) == 0:
                d = sp.Matrix([list(u), list(w)])
                from sympy.matrices.normalforms import smith_normal_form
                s = smith_normal_form(d, domain=sp.ZZ)
                if abs(s[0, 0]) == 1 and abs(s[1, 1]) == 1:
                    count += 1
    return count


# ADE components: (name, rank, det, has an element with a primitive 8th root of unity as
# eigenvalue). A_n: an 8-cycle needs n + 1 >= 8; D_n: the factor t^4 + 1 of D_n(a_k) =
# (t^a + 1)(t^b + 1), a + b = n, needs a = 4, b >= 1 (D5 Coxeter is (t^4 + 1)(t + 1)); E6: the
# class D5 of W(E6); E7, E8 have rank > 6.
def _components(max_rank: int = 6) -> list[tuple[str, int, int, bool]]:
    out = [(f"A{n}", n, n + 1, n + 1 >= 8) for n in range(1, max_rank + 1)]
    out += [(f"D{n}", n, 4, n >= 5) for n in range(4, max_rank + 1)]
    out += [("E6", 6, 3, True)]
    return out


def rank6_root_systems() -> list[tuple[tuple[str, ...], int, bool]]:
    """All simply-laced root systems of rank exactly 6 (multisets of ADE components), with
    det and whether the Weyl group has an element with eigenvalue e^{2 pi i/8}."""
    comps = _components()
    out = []

    def rec(start: int, rank: int, chosen: list) -> None:
        if rank == 6:
            det = int(np.prod([c[2] for c in chosen]))
            out.append((tuple(c[0] for c in chosen), det, any(c[3] for c in chosen)))
            return
        for i in range(start, len(comps)):
            if rank + comps[i][1] <= 6:
                rec(i, rank + comps[i][1], [*chosen, comps[i]])

    rec(0, 0, [])
    return out


def min_det_rootless_binary(bound: int = 40) -> int:
    """Smallest det of an even positive binary form [[a, b], [b, c]] with no vector of norm 2
    (reduced: 4 <= a <= c, |2b| <= a)."""
    best = None
    for a in range(4, bound, 2):
        for c in range(a, bound, 2):
            for b in range(-a // 2, a // 2 + 1):
                d = a * c - b * b
                if d > 0 and (best is None or d < best):
                    best = d
    return best


def det_prime(phis: dict[int, int]) -> int:
    """det'(1 - theta) over the moving directions = prod Phi_n(1)^{mult} (n >= 2)."""
    t = sp.symbols("t")
    return int(sp.prod([sp.cyclotomic_poly(n, t).subs(t, 1) ** k for n, k in phis.items()
                        if n > 1]))


def phis_of_shape(shape: dict[int, int]) -> dict[int, int]:
    """Cyclotomic multiplicities of a permutation with the given cycle shape."""
    out: dict[int, int] = {}
    for ln, mult in shape.items():
        for d in sp.divisors(ln):
            out[d] = out.get(d, 0) + mult
    return out


# Right N = 1 twists of order dividing 8 (v vectors, front_b46 tables): eigen-phases -> Phi_n.
Z8_RIGHT = {"Z8-I": {8: 1, 4: 1}, "Z8-II": {8: 1, 2: 2}, "Z4": {4: 2, 2: 2}}


def frac(x) -> Fraction:
    return Fraction(int(sp.Rational(x).p), int(sp.Rational(x).q))
