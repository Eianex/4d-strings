"""Front B-29: the last spacetime plane with roots (K = A1 + <6>) and the full Z6-I census.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-29.md (R1490-). Issue #606.
Continues front_b25 (R1450-R1454) and front_b22 (R1440-R1445).

1. The plane K = A1 + <6>. In the Weyl census of front-b-22 a Z6-II right twist sits on a
   spacetime plane K = N ∩ F with roots only if K = A2 (right lattice E6, R1452) or K = A1 + <6>
   (Gram diag(2, 6), one root pair; its discriminant form glues only to M = A1 + A5, front_b25).
   On M the Z6-II twist is the Coxeter element of A5 times -1 on A1 (Phi2^2 Phi3 Phi6,
   det'(1 - theta_R) = 6 * 2 = 12). With I = K' = N^w ∩ F^perp, i = [N^w : K + K'] and
   det K det K' = det N^w i^2,
       D_1^2 = 1296 * 12 / det K' = 144 D_L^2 / i^2,   so   D_1 = 12 D_L / i,
   where i is the order of the image of N^w in K*/K = Z2 x Z6 under x -> (x.r mod 2, x.s mod 6)
   (r the root, s the norm-6 vector), hence i in {1, 2, 3, 4, 6, 12}. D_1 = 3 needs
   (D_L, i) = (1, 4) or (3, 12), i.e. det N^w = 1296 or 144. In every case D_1 = 3 iff
   det I = 15552 / 9 = 1728.
2. The census (``a1_six_census``): every 6A-shaped Weyl element of every Niemeier lattice with
   roots except N(A5^4 D4) (per-component representatives as in front_b22, refined by cycle type
   for A_n, D_n and by cheap conjugacy invariants for E_n), N^w computed exactly, every primitive
   plane A1 + <6> of N^w enumerated, (D_L, i, D_1) recorded.
3. ``z6ii_on_a1_six``: the glued model (front_b19.GeneralGluedModel) and its consistency checks
   (Gamma even unimodular and preserved, H1 = g^3 even, spin quantisation in every sector).

Conventions: root coordinates, block Cartan form, row vectors, x -> x w (as niemeier_glue).
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import gcd, isqrt

import numpy as np
import sympy as sp

from strings4d import front_b22 as f22
from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
from strings4d.niemeier_glue import GLUE, niemeier

K_A1_SIX = sp.Matrix([[2, 0], [0, 6]])
DET_PRIME_LEFT = 1296
DET_PRIME_RIGHT_Z6II = 12
D1_SQUARED_TIMES_DET_I = DET_PRIME_LEFT * DET_PRIME_RIGHT_Z6II          # 15552


def d1_on_a1_six(d_l: int, i: int) -> Fraction:
    """D_1 = 12 D_L / i for Z6-II with K = A1 + <6>."""
    return Fraction(12 * d_l, i)


def d1_three_solutions(max_dl: int = 36) -> list[tuple[int, int]]:
    """(D_L, i) with i | 12 (subgroup orders of Z2 x Z6) and D_1 = 12 D_L / i = 3."""
    return [(dl, i) for dl in range(1, max_dl + 1) for i in (1, 2, 3, 4, 6, 12)
            if d1_on_a1_six(dl, i) == 3]


# ================================================================ per-component representatives

@cache
def component_reps(kind: str, n: int) -> tuple[f22.ClassData, ...]:
    """Representatives of the Weyl elements of one component with w^6 = 1 fitting the 6A
    budget. A_n, D_n: one per signed cycle type (exact conjugacy classes, plus the D_n flip);
    E_n: front_b22's representatives, deduplicated by (ClassData key, cheap invariants)."""
    if kind in ("A", "D"):
        dim = n + 1 if kind == "A" else n
        types = f22._perm_classes(dim) if kind == "A" else f22._signed_classes(dim)
        out = []
        for parts in types:
            flips = [False, True] if kind == "D" and all(p > 0 and p % 2 == 0 for p in parts) \
                else [False]
            for fl in flips:
                w = f22.ad_element(kind, n, parts, 0, fl)
                d = f22.class_data(kind, n, w, False, f"{kind}{n}:{parts}{'*' if fl else ''}")
                if d is not None and f22._fits(d.mults):
                    out.append(d)
        return tuple(out)
    if n in (7, 8):
        ws = f22.big_e_representatives(n)
    else:
        c = f22._mat(f22.cartan(kind, n))
        gens = [f22.reflection(c, tuple(int(i == j) for j in range(n))) for i in range(n)]
        ws = [[list(t[i * n:(i + 1) * n]) for i in range(n)] for t in f22.generate_group(gens, n)]
    seen: dict = {}
    for w in ws:
        d = f22.class_data(kind, n, w, False, f"{kind}{n}")
        if d is None or not f22._fits(d.mults):
            continue
        key = (d.mults, d.det_fixed, d.cosets, f22._cheap_key(np.array(w, dtype=np.int64)))
        seen.setdefault(key, d)
    return tuple(seen.values())


@dataclass(frozen=True)
class Product:
    lattice: str
    labels: tuple[str, ...]
    matrices: tuple
    det_fixed: int                       # det N^w

    @property
    def d_l(self) -> int:
        q = Fraction(DET_PRIME_LEFT, self.det_fixed)
        assert q.denominator == 1 and isqrt(q.numerator) ** 2 == q.numerator
        return isqrt(q.numerator)

    def element(self) -> sp.Matrix:
        return sp.diag(*[sp.Matrix(m) for m in self.matrices])


def products(name: str, dets=None) -> list[Product]:
    """Every product of per-component representatives with the 6A frame shape (and, if given,
    det N^w in dets), det N^w = prod det Q_j^w / |G_w|^2 (front_b22, R1440)."""
    comps = GLUE[name][0]
    words = sorted(f22.code(name))
    lists = [component_reps(k, n) for k, n in comps]
    order = sorted(range(len(comps)), key=lambda j: len(lists[j]))
    out: list[Product] = []

    def rec(pos, acc, chosen):
        if pos == len(order):
            if acc != f22.FRAME_6A:
                return
            ds = [chosen[j] for j in range(len(comps))]
            gw = [c for c in words if all(c[j] in ds[j].cosets for j in range(len(comps)))]
            prod = 1
            for d in ds:
                prod *= d.det_fixed
            det = Fraction(prod, len(gw) ** 2)
            assert det.denominator == 1
            if dets is None or det in dets:
                out.append(Product(name, tuple(d.label for d in ds),
                                   tuple(d.matrix for d in ds), int(det)))
            return
        j = order[pos]
        for d in lists[j]:
            nxt = tuple(a + b for a, b in zip(acc, d.mults, strict=True))
            if f22._fits(nxt):
                chosen[j] = d
                rec(pos + 1, nxt, chosen)
        chosen.pop(j, None)

    rec(0, (0, 0, 0, 0), {})
    return out


# ================================================================ the planes A1 + <6> of N^w

def fixed_lattice(name: str, w: sp.Matrix) -> tuple[np.ndarray, np.ndarray, sp.Matrix]:
    """(integer LLL basis T of N^w in N-basis coordinates, its Gram, N basis rows in root
    coordinates)."""
    basis, form = niemeier(name)
    gram = basis * form * basis.T
    coef = basis * w * form * basis.T * gram.inv()
    assert all(x.is_integer for x in coef), "w does not preserve N"
    mm = [[int(x) for x in row] for row in (coef - sp.eye(24)).tolist()]
    _, u, r = _int_row_reduce(np.array(mm, dtype=object))
    f = np.array(u[r:], dtype=object)
    g = f @ np.array(f22._mat(gram), dtype=object) @ f.T
    t, _ = lll_gram([[Fraction(int(x)) for x in row] for row in g])
    t = np.array([[int(x) for x in row] for row in t], dtype=object)
    f = t @ f
    g = f @ np.array(f22._mat(gram), dtype=object) @ f.T
    return f, g, basis


def _gcd_minors(a, b) -> int:
    g = 0
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            g = gcd(g, a[i] * b[j] - a[j] * b[i])
    return g


@dataclass(frozen=True)
class Plane:
    r: tuple[int, ...]                   # N^w coordinates
    s: tuple[int, ...]
    i: int
    det_kp: int
    level_matched: bool                  # x.r = x.s mod 2 for all x in N^w (see level_matched)


def level_matched(image) -> bool:
    """Spin quantisation of the 1/6 sector on K = A1 + <6>. For x in N^w with a = x.r, b = x.s,
    x' = x - (a/2) r - (b/6) s lies in I* = K'* and x'^2 = x^2 - (3 a^2 + b^2)/6; level matching
    needs x'^2 in Z/3 for every x' in I* (spin in Z/6), i.e. 3 a^2 + b^2 even, i.e. a = b mod 2.
    No shift can repair it: (g, h)^6 = 1 on Gamma forces 6 h in I, so x'.h is in Z/6. The
    admissible images lie in the kernel of (a, b) -> a - b mod 2, of order 6, so i | 6."""
    return all((a - b) % 2 == 0 for a, b in image)


def a1_six_planes(g: np.ndarray, det_fixed: int, one_per_type: bool = True) -> list[Plane]:
    """Every primitive plane Z r + Z s of N^w (Gram g) with r.r = 2, s.s = 6, r.s = 0, up to the
    signs of r and s. i = |image of N^w in Z2 x Z6| under x -> (x.r mod 2, x.s mod 6);
    det K' = det N^w i^2 / 12. one_per_type: keep one plane per (i, level_matched)."""
    gq = [[Fraction(int(x)) for x in row] for row in g]
    vs = [np.array(v, dtype=object) for v in short_vectors(gq, 6.5) if any(v)]
    gi = np.array(g, dtype=object)
    norms = [int(v @ gi @ v) for v in vs]
    roots = [v for v, nn in zip(vs, norms, strict=True) if nn == 2]
    sixes = [v for v, nn in zip(vs, norms, strict=True) if nn == 6]
    roots = _half(roots)
    sixes = _half(sixes)
    out, seen_i = [], set()
    for r in roots:
        gr = gi @ r
        for s in sixes:
            if s @ gr:
                continue
            if _gcd_minors(list(r), list(s)) != 1:
                continue
            gs = gi @ s
            img = {(int(a) % 2, int(b) % 6) for a, b in zip(gr, gs, strict=True)}
            i = _subgroup_order(img)
            lm = level_matched(img)
            if one_per_type and (i, lm) in seen_i:
                continue
            seen_i.add((i, lm))
            dk = Fraction(det_fixed * i * i, 12)
            assert dk.denominator == 1
            assert det_k_prime(gi, gr, gs) == dk          # det K det K' = det N^w i^2, directly
            out.append(Plane(tuple(int(x) for x in r), tuple(int(x) for x in s), i,
                             int(dk), lm))
    return out


def det_k_prime(g: np.ndarray, gr: np.ndarray, gs: np.ndarray) -> int:
    """det of K' = {x in N^w : x.r = x.s = 0} (saturated integer kernel), Gram g of N^w."""
    a = [[int(x), int(y)] for x, y in zip(gr, gs, strict=True)]
    kp = np.array(f22.left_kernel(a), dtype=object)
    return int(sp.Matrix((kp @ g @ kp.T).tolist()).det())


def _half(vs):
    out, seen = [], set()
    for v in vs:
        t = tuple(int(x) for x in v)
        if tuple(-x for x in t) in seen:
            continue
        seen.add(t)
        out.append(v)
    return out


def _subgroup_order(gens) -> int:
    """Order of the subgroup of Z2 x Z6 generated by gens."""
    grp = {(0, 0)}
    front = [(0, 0)]
    while front:
        nxt = []
        for x in front:
            for g in gens:
                y = ((x[0] + g[0]) % 2, (x[1] + g[1]) % 6)
                if y not in grp:
                    grp.add(y)
                    nxt.append(y)
        front = nxt
    return len(grp)


def plane_rows(f: np.ndarray, basis: sp.Matrix, p: Plane) -> tuple[sp.Matrix, sp.Matrix]:
    """Root-coordinate rows of r and s."""
    rr = sp.Matrix([list(np.array(p.r, dtype=object) @ f)]) * basis
    ss = sp.Matrix([list(np.array(p.s, dtype=object) @ f)]) * basis
    return rr, ss


@dataclass(frozen=True)
class CensusRow:
    product: Product
    planes: tuple[Plane, ...]            # one per value of i


def a1_six_census(name: str, dets=None) -> list[CensusRow]:
    """For every 6A-shaped product (det N^w in dets if given): its primitive A1 + <6> planes, one
    kept per (i, level_matched)."""
    out = []
    for p in products(name, dets):
        f, g, _ = fixed_lattice(name, p.element())
        assert sp.Matrix(g.tolist()).det() == p.det_fixed
        out.append(CensusRow(p, tuple(a1_six_planes(g, p.det_fixed))))
    return out


# ================================================================ the Z6-II model on A1 + <6>

def a1_a5_right() -> tuple[sp.Matrix, sp.Matrix]:
    """M = A1 + A5 (positive definite Gram; the lattice is M(-1)) and theta_R = (-1 on A1) +
    (Coxeter element s1 s2 s3 s4 s5 of A5), rows = images: charpoly Phi2^2 Phi3 Phi6, Z6-II."""
    from strings4d import front_b18 as b18
    gn = b18.cartan((("A", 1), ("A", 5)))
    c5 = f22._mat(f22.cartan("A", 5))
    cox = f22._eye(5)
    for k in range(5):
        cox = f22._mul(cox, f22.reflection(c5, tuple(int(k == j) for j in range(5))))
    return gn, sp.diag(sp.Matrix([[-1]]), sp.Matrix(cox))


def z6ii_on_a1_six(name: str, w: sp.Matrix, r: sp.Matrix, s: sp.Matrix):
    """GeneralGluedModel: Gamma = glue(N ∩ F^perp, (A1 + A5)(-1)), F = span(r, s)."""
    from strings4d.front_b19 import GeneralGluedModel
    basis, form = niemeier(name)
    gn, theta = a1_a5_right()
    return GeneralGluedModel(basis, form, w, r, s, gn, theta)


def consistent(m) -> bool:
    """Gamma even unimodular and preserved, H1 (g^3 even), spin quantisation k = 1, 2, 3."""
    return (m.is_even_unimodular() and m.preserved() and m.g_cubed_even()
            and all(m.spin_quantised(k) for k in (1, 2, 3)))


# ================================================================ the Z6-I census, every coset

def z6i_coset_nets(m) -> list[tuple[tuple, dict[int, int]]]:
    """[(shift key, {net per family charge: number of charges})] for every chiral shift coset of
    a Z6-I model, in shift_cosets order, by front_b22.net_chirality_theta2: net = D_1 + D_2 k
    with k from the theta^2-sector momenta (sectors 0 and 3 carry no family charge). That counter
    assumed theta^2 trivial on its own level-matched sector; the exact engine (front_b25)
    confirms it coset by coset where both were run (R1450, R1453, R1492)."""
    from strings4d import front_b25 as f25
    out = []
    for key, a in f25.chiral_shifts(m).items():
        nets = f22.net_chirality_theta2(m, a)
        c: dict[int, int] = {}
        for v in nets.values():
            c[int(v)] = c.get(int(v), 0) + 1
        out.append((key, dict(sorted(c.items()))))
    return out
