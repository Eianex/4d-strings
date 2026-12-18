"""Front B-19: the flavour symmetry of the chiral Leech model, and a Z6-I model on N(E6^4).

Author: opus-5.5-high (2026-12-17). Note: notes/front-b-19.md (R1430-R1437). Issue #606.
Builds on front_b12 (chiral Leech model, shift h, family charges, Heisenberg pairing), front_b15
(C_Co0(6A)/<g> = O(A2 (x) D4), R1410), front_b18 (K = A2 (x) alpha, the (3,3,3) planes) and
front_a7 / niemeier_e6 (N(E6^4) with 6A-shaped Weyl elements).

1. Flavour (R1430-R1434). The internal symmetries of the chiral Leech model that come from Co0 are
   pairs phi = (c, psi): c in C_Co0(6A) preserving the spacetime plane F (so it restricts to
   L = Lambda ∩ F^perp), psi in O(N) (N = A2 + D4 the right lattice) commuting with theta_R, with
   compatible actions on the glue. On Lambda^g, c is an element a of O(A2 (x) D4) with a(K) = K,
   K = A2 (x) alpha: 576 of them. Every one extends to Gamma, with 18 choices of psi (a coset of
   the 18 purely right-moving symmetries C0), and det psi = det(a|K) always. phi commutes with the
   orbifold iff it fixes the shift h mod I* (det psi = +1), or sends h to -h mod I* (det psi = -1:
   an internal reflection of the right-moving fermions, which flips 4D helicity, i.e. a
   generalized CP). On I = A2(2)^3 the symmetries form S3 x S3 (order 36): S3_perm (a fixes K
   pointwise: it permutes the three internal complex lines A2 (x) beta_i) times S3' = <Z3_omega,
   CP> (Z3_omega = omega (x) 1 up to an element fixing K: it rotates the three triangles at once).
   On the Heisenberg quotient A_1 = F3^2 of the 1/6 sector (the 3 fixed points) S3_perm and
   Z3_omega act trivially (up to the shears of C0), CP and the charge-blind s_alpha act as -1:
   with the translations they give Delta(27) and Delta(54).
2. Z6-I (R1435-R1437). GeneralGluedModel glues L = N ∩ F^perp to any right lattice M(-1) with any
   right twist. With N = N(E6^4), w a 6A-shaped Weyl element, K = N ∩ F = A2 (roots) and
   M = E6 with the Weyl class C3C6C6 (charpoly Phi3 Phi6^2: Z6-I), Gamma is even unimodular,
   theta preserves it, H1 holds, every sector is spin quantised, D_1 = 12 (element I) or 6 (IV),
   and the 1/6 sector is chiral in the invariant charges, with no other sector able to cancel it.
"""

from __future__ import annotations

import itertools
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_b12 as b12
from strings4d import front_b15 as b15
from strings4d import front_b18 as b18
from strings4d import z6ii_chirality as zc
from strings4d.leech import _int_row_reduce, short_vectors
from strings4d.leech_plane import GluedModel, _primitive, find_anti_isometry, right_lattice

# ================================================================ 1. flavour of the Leech model


def _int(m) -> np.ndarray:
    return np.array([[int(x) for x in r] for r in sp.Matrix(m).tolist()], dtype=np.int64)


@cache
def leech_frame() -> dict:
    """The chiral Leech model in the tensor frame A2 (x) D4 of Lambda^g: K and the basis of
    I = Gamma^theta as rows in tensor coordinates, with the tensor Gram."""
    c = b15.centralizer_6a()
    x = b15.tensor_frame()                           # rows: tensor basis in fixed coordinates
    m = b12.leech_model(b12.CHIRAL)
    b1, g1 = zc.invariant_basis(m, 1)

    def to_tensor(rows24: sp.Matrix) -> sp.Matrix:
        f = np.rint(np.array(rows24.tolist(), dtype=float) @ c.fixed_pinv).astype(np.int64)
        fm = sp.Matrix(f.tolist())
        assert fm * sp.Matrix(c.fixed.tolist()) == rows24
        return fm * x.inv()

    kt = to_tensor(sp.Matrix.vstack(m.ku, m.kw))
    bt = to_tensor(b1[:, :24])
    gt = b18.tensor_gram()
    return {"K": kt, "I": bt, "gram": gt, "gK": kt * gt * kt.T, "gI": bt * gt * bt.T,
            "g1": g1, "b1": b1, "model": m, "X": x, "cent": c}


def alpha_of_plane() -> tuple[int, ...]:
    """The D4 factor alpha of K = A2 (x) alpha (front-b-18: the chiral plane is a complex line)."""
    k = leech_frame()["K"]
    out = set()
    for r in range(2):
        fac = b18.pure_tensor_factors(k.row(r))
        if fac is None:
            fac = b18.pure_tensor_factors(k.row(1) - k.row(0))
        out.add(min(fac[1], tuple(-t for t in fac[1])))
    assert len(out) == 1
    return out.pop()


@cache
def plane_stabiliser() -> tuple[np.ndarray, ...]:
    """The elements a of O(A2 (x) D4) (rows = images, tensor coordinates) with a(K) = K."""
    k = _int(leech_frame()["K"])
    return tuple(a for a in b18.tensor_automorphisms()
                 if np.linalg.matrix_rank(np.vstack([k, k @ a])) == 2)


def on_plane(a) -> sp.Matrix:
    """kappa = a restricted to K (2 x 2, rows = images in the basis of K)."""
    fr = leech_frame()
    return (fr["K"] * sp.Matrix(a.tolist())) * fr["gram"] * fr["K"].T * fr["gK"].inv()


def on_invariant(a) -> sp.Matrix:
    """a restricted to I = Gamma^theta (6 x 6 integer matrix in the basis of I)."""
    fr = leech_frame()
    r = (fr["I"] * sp.Matrix(a.tolist())) * fr["gram"] * fr["I"].T * fr["gI"].inv()
    assert all(x.is_integer for x in r)
    return r


def kappa_type(kappa: sp.Matrix) -> str:
    """'reflection', or 'rotN' (a rotation of order N) for the action on the plane K."""
    if kappa.det() == -1:
        return "reflection"
    return f"rot{next(n for n in range(1, 7) if kappa ** n == sp.eye(2))}"


def shift_vector() -> sp.Matrix:
    """h in the basis of I (a / 6 with a = front_b12.chiral_shift())."""
    return sp.Matrix([b12.chiral_shift()]) / 6


def shift_class(x: sp.Matrix) -> str:
    """'+h' if x h = h mod I*, '-h' if x h = -h mod I*, else 'other'."""
    g1, h = leech_frame()["g1"], shift_vector()
    v = h * x
    if all(t.is_integer for t in (v - h) * g1):
        return "+h"
    if all(t.is_integer for t in (v + h) * g1):
        return "-h"
    return "other"


def stabiliser_census() -> Counter:
    """{(kappa type, shift class): count} over the 576 elements with a(K) = K."""
    return Counter((kappa_type(on_plane(a)), shift_class(on_invariant(a)))
                   for a in plane_stabiliser())


@cache
def right_centraliser() -> tuple[np.ndarray, ...]:
    """C_{O(N)}(theta_R), N = A2 + D4 (rows = images, N coordinates): 216 elements."""
    gn, th = right_lattice()
    t = _int(th)
    auts = b15.fixed_automorphisms(_int(gn).tolist())
    return tuple(p for p in auts if (p @ t == t @ p).all())


class _GammaTest:
    """Fast exact test of 'diag(H, psi) preserves Gamma' for many psi (integer arithmetic)."""

    def __init__(self) -> None:
        m = leech_frame()["model"]
        mx = m.form * m.coords.T * m.gram.inv()                 # gamma coefficients = v mx
        self.cl, self.cr = m.coords[:, :24], m.coords[:, 24:]
        self.mxl, self.mxr = mx[:24, :], mx[24:, :]
        self.den = int(sp.ilcm(*[sp.Rational(x).q for x in self.cr],
                               *[sp.Rational(x).q for x in self.mxr]))
        self.cri = _int(self.cr * self.den)
        self.mxri = _int(self.mxr * self.den)

    def psis(self, h: sp.Matrix, cands) -> list[int]:
        left = (self.cl * h) * self.mxl * self.den ** 2
        if not all(x.is_integer for x in left):
            return []
        li = _int(left)
        mod = self.den ** 2
        return [i for i, p in enumerate(cands)
                if ((li + self.cri @ p @ self.mxri) % mod == 0).all()]


@cache
def _gamma_test() -> _GammaTest:
    return _GammaTest()


def leech_lift(a) -> sp.Matrix:
    """An element H of C_Co0(6A) (24 x 24, scaled coordinates, row action) restricting to a."""
    fr = leech_frame()
    x, c = fr["X"], fr["cent"]
    cf = x.inv() * sp.Matrix(a.tolist()) * x
    sols = c.extensions(np.array(cf.tolist(), dtype=np.int64), limit=1)
    return c.matrix(sols[0])


def right_partners(a) -> list[np.ndarray]:
    """All psi in C(theta_R) with diag(H, psi) in O(Gamma), H a lift of a (18 or none)."""
    cent = right_centraliser()
    return [cent[i] for i in _gamma_test().psis(leech_lift(a), cent)]


def pure_right_symmetries() -> list[np.ndarray]:
    """C0: the psi with diag(1, psi) in O(Gamma) (purely right-moving symmetries)."""
    cent = right_centraliser()
    return [cent[i] for i in _gamma_test().psis(sp.eye(24), cent)]


@cache
def stabiliser_generators() -> tuple[np.ndarray, ...]:
    return tuple(b15.generating_set(list(plane_stabiliser())))


def pair_group_census() -> tuple[int, Counter]:
    """Close the pairs (a, psi) of the generators (one partner each) and C0; returns the order
    and {(kappa type, shift class, det psi): count}."""
    gens = [(a, right_partners(a)[0]) for a in stabiliser_generators()]
    gens += [(np.eye(8, dtype=np.int64), p) for p in pure_right_symmetries()]
    one = (np.eye(8, dtype=np.int64), np.eye(6, dtype=np.int64))
    seen = {(one[0].tobytes(), one[1].tobytes()): one}
    front = [one]
    while front:
        new = []
        for a, p in front:
            for ga, gp in gens:
                y = (a @ ga, p @ gp)
                k = (y[0].tobytes(), y[1].tobytes())
                if k not in seen:
                    seen[k] = y
                    new.append(y)
        front = new
    types = {}
    out = Counter()
    for a, p in seen.values():
        key = a.tobytes()
        if key not in types:
            types[key] = (kappa_type(on_plane(a)), shift_class(on_invariant(a)))
        out[(*types[key], round(float(np.linalg.det(p))))] += 1
    return len(seen), out


def symmetry_group_on_charges() -> dict:
    """The images in O(I) of the elements that fix h (S), split as S3_perm x S3'."""
    s: dict = {}
    for a in plane_stabiliser():
        x = on_invariant(a)
        if shift_class(x) == "+h":
            s.setdefault(tuple(x), set()).add(kappa_type(on_plane(a)))
    mats = {k: sp.Matrix(6, 6, list(k)) for k in s}
    perm = [mats[k] for k, t in s.items() if t <= {"rot1", "rot2"}]
    cen = [mats[k] for k in s if all(mats[k] * p == p * mats[k] for p in perm)]
    return {"S": s, "perm": perm, "centraliser": cen,
            "product": len({tuple(p * c) for p in perm for c in cen})}


def order(x: sp.Matrix) -> int:
    n, y = 1, x
    while y != sp.eye(x.rows):
        y, n = y * x, n + 1
    return n


def charge_permutations(mats) -> list[tuple[int, ...]]:
    """Each x in O(I) as a permutation of the 27 family charges (p -> p x)."""
    g1 = leech_frame()["g1"]
    ch = [sp.Matrix([c]) for c in b12.family_charges()]
    idx = {tuple(c): i for i, c in enumerate(ch)}
    return [tuple(idx[tuple(c * g1.inv() * x * g1)] for c in ch) for x in mats]


def charge_orbits(perms) -> list[int]:
    parent = list(range(27))

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i
    for p in perms:
        for i, j in enumerate(p):
            parent[find(i)] = find(j)
    return sorted(Counter(find(i) for i in range(27)).values())


@cache
def internal_lines() -> tuple[sp.Matrix, ...]:
    """The three internal complex lines A2 (x) beta_i of I (front-b-18, R1422), each as a 2 x 6
    basis in the coordinates of I (spanned by the norm-4 vectors of I)."""
    from strings4d.leech import lll_gram
    g1 = leech_frame()["g1"]
    t, red = lll_gram([[int(x) for x in r] for r in g1.tolist()])
    t = sp.Matrix(t)
    planes: list[list[sp.Matrix]] = []
    for v in (u * t for u in b18._vectors(sp.Matrix(red), 4)):
        for p in planes:
            if (v * g1 * p[0].T)[0] != 0:
                p.append(v)
                break
        else:
            planes.append([v])
    out = []
    for p in planes:
        x = p[0]
        out.append(sp.Matrix.vstack(x, next(q for q in p if abs((q * g1 * x.T)[0]) == 2)))
    return tuple(out)


def permutes_lines(x: sp.Matrix) -> tuple[int, ...] | None:
    """If x maps each internal complex line onto one of them, the permutation of the three."""
    lines = internal_lines()
    out = []
    for b in lines:
        hit = [j for j, c in enumerate(lines) if sp.Matrix.vstack(c, b * x).rank() == 2]
        if len(hit) != 1:
            return None
        out.append(hit[0])
    return tuple(out)


# ---------------------------------------------------------------- action on the fixed points

@cache
def heisenberg_frame() -> dict:
    """A_1 = Gamma_1 / rad(c_1) (Gamma_1 the theta-moving lattice, c_1 the Heisenberg pairing of
    front_b12): basis u, v with c_1(u, v) = 1/3, and the table class -> (a, b) of a u + b v."""
    m = leech_frame()["model"]
    q = b12.moving_lattice(b12.CHIRAL, 1)
    c = b12.heisenberg_pairing(b12.CHIRAL, 1)
    n = q.rows
    e = sp.eye(n)

    def cls(x):
        return tuple(t % 1 for t in x * c)
    u = next(e.row(i) for i in range(n) if any(cls(e.row(i))))
    v = next(e.row(i) for i in range(n) if (u * c * e.row(i).T)[0] % 1 != 0)
    table = {cls(a * u + b * v): (a, b) for a in range(3) for b in range(3)}
    assert len(table) == 9
    gq = b12.gamma_coeffs(m, q)
    return {"q": q, "c": c, "u": u, "v": v, "table": table, "cls": cls,
            "proj": gq.T * (gq * gq.T).inv(), "cuv": (u * c * v.T)[0] % 1}


def on_fixed_points(phi: sp.Matrix) -> tuple[tuple[int, int], tuple[int, int]]:
    """The F3-matrix of phi (30 x 30 ambient, preserving Gamma and commuting with theta) on A_1:
    images of u and v as (a, b)."""
    hf = heisenberg_frame()
    m = leech_frame()["model"]
    mm = b12.gamma_coeffs(m, hf["q"] * phi) * hf["proj"]
    assert all(x.is_integer for x in mm)
    return (hf["table"][hf["cls"](hf["u"] * mm)], hf["table"][hf["cls"](hf["v"] * mm)])


def named_elements() -> dict[str, np.ndarray]:
    """Representatives a: 'perm' (fixes K pointwise, moves I, fixes h), 'omega' (kappa of order 3,
    in the centraliser of S3_perm, fixes h), 'cp' (reflection on K, sends h to -h), 's_alpha'
    (kappa = -1, trivial on I)."""
    sym = symmetry_group_on_charges()
    cen = {tuple(x) for x in sym["centraliser"]}
    out: dict = {}
    for a in plane_stabiliser():
        t = kappa_type(on_plane(a))
        x = on_invariant(a)
        hc = shift_class(x)
        name = None
        if t == "rot1" and hc == "+h" and x != sp.eye(6) and order(x) == 2:
            name = "perm"
        elif t == "rot3" and hc == "+h" and tuple(x) in cen:
            name = "omega"
        elif t == "reflection" and hc == "-h":
            name = "cp"
        elif t == "rot2" and x == sp.eye(6):
            name = "s_alpha"
        if name and name not in out:
            out[name] = a
    return out


def fixed_point_actions(a) -> set[tuple]:
    """The F3-matrices on A_1 of all 18 extensions diag(H, psi) of a."""
    h = leech_lift(a)
    return {on_fixed_points(sp.diag(h, sp.Matrix(p.tolist()))) for p in right_partners(a)}


def theta_eigenangles(psi) -> tuple:
    """psi in C(theta_R) on the three eigenplanes of theta_R: (angle on the 1/6 line, angle on the
    1/3 line) in sixths of a turn, and (det, angle) on the 1/2 plane (angle None if det = -1)."""
    _, th = right_lattice()
    t = np.array(th.tolist(), dtype=float)
    w, vl = np.linalg.eig(t.T)
    p = np.array(psi, dtype=float)
    out = []
    for target in (np.exp(2j * np.pi / 6), np.exp(2j * np.pi / 3)):
        v = vl[:, int(np.argmin(abs(w - target)))]
        j = int(np.argmax(abs(v)))
        out.append(round(float(np.angle((v @ p)[j] / v[j]) / (2 * np.pi) * 6)) % 6)
    idx = [i for i in range(6) if abs(w[i] + 1) < 1e-8]
    vv = np.real(vl[:, idx]).T
    r = np.linalg.lstsq(vv.T, (vv @ p).T, rcond=None)[0].T
    d = round(float(np.linalg.det(r)))
    ang = (round(float(np.arctan2(r[0, 1] - r[1, 0], r[0, 0] + r[1, 1]) / (2 * np.pi) * 6)) % 6
           if d == 1 else None)
    return (*out, (d, ang))


# ================================================================ 2. Z6-I on N(E6^4)


class GeneralGluedModel(GluedModel):
    """Gamma = glue(L, M(-1)), L = N ∩ F^perp for an even unimodular left lattice N (basis rows,
    form) with a left element fixing F pointwise, K = N ∩ F of any binary Gram, and any right
    lattice M (Gram gn) with any right twist theta (rows = images)."""

    def __init__(self, basis, form, element, ku, kw, gn, theta):
        self.element, self.left_form = element, form
        assert element * form * element.T == form
        assert ku * element == ku and kw * element == kw
        self.ku, self.kw = ku, kw
        kb = sp.Matrix.vstack(ku, kw)
        self.gk = kb * form * kb.T
        self.gn, self.theta = gn, theta
        self.chi = find_anti_isometry(self.gk, gn)
        assert self.chi is not None, "the discriminant forms do not glue"
        gki = self.gk.inv()
        n, d = gn.rows, basis.cols
        gens = []
        for i in range(basis.rows):
            lam = basis.row(i)
            c = (lam * form * kb.T) * gki
            cd = c * self.gk
            y = sum((cd[j] * self.chi[j] for j in range(2)), sp.zeros(1, n))
            gens.append(list(lam - c * kb) + list(y))
        for j in range(n):
            gens.append([0] * d + list(sp.eye(n).row(j)))
        den = sp.ilcm(*[sp.Rational(x).q for row in gens for x in row])
        h, _, r = _int_row_reduce(
            np.array([[int(x * den) for x in row] for row in gens], dtype=object))
        self.rank = r
        self.coords = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in h[:r]])
        self.form = sp.diag(form, -gn)
        self.gram = self.coords * self.form * self.coords.T

    def action(self, k: int = 1) -> sp.Matrix:
        return sp.diag(self.element ** k, self.theta ** k)

    def is_even_unimodular(self) -> bool:
        return abs(self.gram.det()) == 1 and all(self.gram[i, i] % 2 == 0
                                                 for i in range(self.gram.rows))

    def preserved(self) -> bool:
        return all(x.is_integer for x in self.action_in_basis(1))


def det_prime(a: sp.Matrix) -> int:
    """|prod (1 - lambda)| over the eigenvalues lambda != 1 of a."""
    t = sp.symbols("t")
    p = sp.Poly(a.charpoly(t).as_expr(), t)
    while p.eval(1) == 0:
        p = sp.Poly(sp.quo(p.as_expr(), t - 1), t)
    return int(abs(p.eval(1)))


def nsv(m: GluedModel, k: int) -> sp.Expr:
    """D_k = sqrt(det'(1 - theta^k) / |disc Gamma^{theta^k}|) (Narain-Sarmadi-Vafa)."""
    _, gk = zc.invariant_basis(m, k)
    return sp.sqrt(sp.Rational(det_prime(m.action_in_basis(k)), abs(gk.det())))


Z6I_CLASS = "C3C6C6"                    # W(E6) class with charpoly Phi3 Phi6^2


@cache
def z6i_twist() -> sp.Matrix:
    from strings4d import niemeier_e6 as ne
    return ne.weyl_class(Z6I_CLASS)


def a2_planes(element: str) -> list[tuple[sp.Matrix, sp.Matrix]]:
    """One root basis (u, v), u.v = -1, of every primitive A2 plane of N^w in N(E6^4)."""
    from strings4d import niemeier_e6 as ne
    f, gf = ne.fixed_lattice(ne.element(element))
    gq = [[Fraction(int(x)) for x in r] for r in gf.tolist()]
    n2 = [tuple(v) for v in short_vectors(gq, 2.5)
          if any(v) and (sp.Matrix([v]) * gf * sp.Matrix(v))[0] == 2]
    seen, out = set(), []
    for i, x in enumerate(n2):
        for y in n2[i + 1:]:
            if (sp.Matrix([x]) * gf * sp.Matrix(y))[0] == -1 and _primitive(x, y):
                xa, ya = np.array(x), np.array(y)
                six = frozenset(tuple(int(t) for t in v)
                                for v in (xa, ya, -xa, -ya, xa + ya, -xa - ya))
                if six not in seen:
                    seen.add(six)
                    out.append((sp.Matrix([x]) * f, sp.Matrix([y]) * f))
    return out


def z6i_model(element: str = "I", plane: int = 0) -> GeneralGluedModel:
    from strings4d import niemeier_e6 as ne
    ku, kw = a2_planes(element)[plane]
    return GeneralGluedModel(ne.niemeier_e6_basis(), ne.LEFT_FORM, ne.element(element), ku, kw,
                             ne.E6_CARTAN, z6i_twist())


@dataclass
class Z6IData:
    even_unimodular: bool
    preserved: bool
    h1: bool
    spin: tuple
    d: tuple
    det_i: int
    roots_in_i: int
    cosets: int
    profile: dict


def z6i_data(m: GeneralGluedModel) -> Z6IData:
    _, g1 = zc.invariant_basis(m, 1)
    gq = [[Fraction(str(x)) for x in r] for r in g1.tolist()]
    roots = sum(1 for v in short_vectors(gq, 2.5)
                if any(v) and (sp.Matrix([v]) * g1 * sp.Matrix(v))[0] == 2)
    prof = Counter()
    sh = zc.shift_cosets(m)
    for a in sh.values():
        ch = zc.g_sector_charges(m, a)
        s = set(ch)
        prof[(len(ch), sum(1 for c in ch if tuple(-t for t in c) not in s))] += 1
    return Z6IData(m.is_even_unimodular(), m.preserved(), m.g_cubed_even(),
                   tuple(m.spin_quantised(k) for k in (1, 2, 3)),
                   tuple(nsv(m, k) for k in (1, 2, 3)), int(abs(g1.det())), roots,
                   len(sh), dict(prof))


LEFT_VACUUM = {0: sp.Integer(-1), 1: sp.Rational(-1, 6), 2: sp.Rational(-1, 3),
               3: sp.Rational(-1, 2)}


def sector_charges(m: GluedModel, a, k: int) -> set[tuple]:
    """I-charges (p . b_i) of every massless left momentum (any oscillator level) of sector k:
    k = 0: p in L = {p in Gamma : p_R = 0} with p^2 <= 2; k = 2, 3: p in P_k + k h with
    p^2 / 2 <= -E_L(k), P_k = {p in (Gamma^{theta^k})* : p_R = 0} (massless needs p_R = 0)."""
    from strings4d.front_b7 import _left_kernel
    f = m.form
    d = m.coords.cols - m.gn.rows
    b1, _ = zc.invariant_basis(m, 1)
    h = sp.Matrix([a]) * b1 / 6
    if k == 0:
        p = _left_kernel(m.coords[:, d:]) * m.coords
    else:
        b, _ = zc.invariant_basis(m, k)
        lb = b.copy()
        lb[:, d:] = sp.zeros(b.rows, m.gn.rows)
        den = sp.ilcm(*[sp.Rational(x).q for x in lb])
        hh, _, r = _int_row_reduce(
            np.array([[int(x * den) for x in row] for row in lb.tolist()], dtype=object))
        lb = sp.Matrix(hh[:r]) / den
        p = (lb * f * lb.T).inv() * lb
    gp = p * f * p.T
    cen = (k * h) * f * p.T * gp.inv()
    return {tuple((c * p) * f * b1.T) for c, _ in zc.shifted_vectors(gp, cen, -2 * LEFT_VACUUM[k])}


def protected_chirality(m: GluedModel, a) -> tuple[int, int]:
    """(number of unpaired 1/6-sector charges, number of them that also occur, with either sign,
    as the I-charge of a massless state of sector 0, 2 or 3). If the second is 0, no other sector
    can cancel their net chirality, which is then D_1 per charge."""
    ch = set(zc.g_sector_charges(m, a))
    unp = {c for c in ch if tuple(-t for t in c) not in ch}
    other: set = set()
    for k in (0, 2, 3):
        other |= sector_charges(m, a, k)
    other |= {tuple(-t for t in c) for c in other}
    return len(unp), len(unp & other)


def ramond_helicities(v, k: int) -> list:
    """Helicities q_0 of the massless right Ramond states of sector k for the fermion twist v
    (helicity first), as in front_b11.ramond_weights."""
    half = Fraction(1, 2)
    w = [(k * t) % 1 for t in v[1:]]
    dc = sum(t * (1 - t) for t in w) / 2
    out = []
    for r in itertools.product([Fraction(n, 2) for n in range(-7, 8, 2)], repeat=4):
        if sum(r) % 2 != 1:
            continue
        q = tuple(x + k * c for x, c in zip(r, v, strict=True))
        if sum(t * t for t in q) / 2 - half + dc == 0:
            out.append(q[0])
    return sorted(out)


Z6I_V = (Fraction(0), Fraction(1, 6), Fraction(1, 6), Fraction(-1, 3))
Z6II_V = (Fraction(0), Fraction(1, 6), Fraction(1, 3), Fraction(-1, 2))
