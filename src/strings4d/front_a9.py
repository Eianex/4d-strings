"""Front A-9: visible colour in N(D4^6) ("Leech with roots"), and which Niemeier lattices carry
the mechanism.

Author: opus-5.5-high (2026-12-17). Note: notes/front-a-9.md (R1510-...). Issue #605.

Setting (front_a7): N = N(D4^6), w the 6A-shaped Weyl element (two D4 Coxeter elements on the
components 4, 5 and four A2 Coxeter elements on 0-3), F the w-fixed A2(2) plane of component 0
(det K' = 1728, D_1 = 3, I = A2(2)^3, H1). Shift frame: theta = exp(2 pi i V.p) (+) Z6-II with
V = V_K + mu, mu = a.K'/6 (a in (Z/6)^6, a G' a = 0 mod 12; 15552 lifts, mu mod K').

``ShiftEngine`` (``d46_engine``, ``d83_engine``) precomputes everything that does not depend on
mu (the Narain lattice, the projected lattices P_k and their LLL bases, the roots of L) once;
``spectrum(a)`` then gives the unbroken roots and the per-sector net chiral index (R1303 + R1304
sign rules of front_b11) in orthonormal coordinates (scaled by SCALE, integers) in about 0.3 s.

Also here: the colour budget (R1510, ``colour_budget_bound``), the census of 6A-shaped Weyl
elements in the A/D Niemeier lattices with their plane classes (R1513, ``six_a_weyl_types``,
``survey_element``) and the full colour scans (R1511, R1514, ``colour_scan``).

``su3_content`` classifies the states of a sector under an SU(3) (any A2 subsystem of the
unbroken roots): for a norm-2 momentum the SU(3) weight has norm 0, 2/3 or 2, so the only
representations are 1, 3, 3bar and 8; triality p + 2q mod 3 of the Dynkin labels separates 3
from 3bar.
"""

from __future__ import annotations

import itertools
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from strings4d import front_a7 as a7
from strings4d import front_b11 as b11
from strings4d.front_a3 import _short_shifted
from strings4d.niemeier_completion import GluedModelNiemeier, simple_roots_orthonormal
from strings4d.niemeier_glue import niemeier

SCALE = 144                                    # ortho coordinates and x.V in units of 1/144
SECTORS = ((0, 0), (1, -1), (2, 2), (3, 3))    # (k, mult) as in front_b11.ShiftModel.net_index


def _f(m) -> np.ndarray:
    return np.array([[float(x) for x in row] for row in sp.Matrix(m).tolist()], dtype=float)


@dataclass
class Spectrum:
    a: tuple
    roots: np.ndarray                          # unbroken roots of L (ortho coords, integers)
    net: dict                                  # k -> Counter {label (ortho x 36): net n > 0}
    v: np.ndarray                              # V in ortho coords (float)


class ShiftEngine:
    """Cached shift-frame engine for (exp(2 pi i V.p) | Z6-II) on the Niemeier lattice `name`
    with the A2(2) plane (ku, kw), the 6A-type Weyl element w and its Kostant vector vk_root
    (root coordinates). Lifts V = V_K + a.K'/6, K' = N^w ∩ F^perp."""

    def __init__(self, name: str, w: sp.Matrix, ku: sp.Matrix, kw: sp.Matrix,
                 vk_root: sp.Matrix):
        from strings4d.niemeier_glue import GLUE
        self.name, self.w, self.ku, self.kw, self.vk_root = name, w, ku, kw, vk_root
        self.basis, self.form = niemeier(name)
        self.kb, self.gk = a7.kprime(name, w, ku, kw)
        base = GluedModelNiemeier(name, ku, kw, sp.eye(24))
        sm = b11.from_glued(base, list(vk_root))
        self.sm = sm
        comps = GLUE[name][0]
        self.root_to_ortho = sp.diag(*[simple_roots_orthonormal(k, n) for k, n in comps])
        self.blocks = []                                   # ortho coordinate range per component
        c = 0
        for k, n in comps:
            d = n + 1 if k == "A" else n
            self.blocks.append((c, c + d))
            c += d
        co, form = base.coords, base.form
        p = sp.eye(24).row_join(sp.zeros(24, 6))
        self.h_map = _f(p * form * co.T * base.gram.inv())          # V (root) -> h (Gamma)
        self.gl = _f(sm.gram_l)
        self.amb = _f(sm.ambient * self.root_to_ortho)              # Gamma -> ortho
        self.pre = {}
        for k, _ in SECTORS:
            q = sm.projected_lattice(k)
            q = DomainMatrix.from_Matrix(q).convert_to(ZZ).lll().to_Matrix()
            g = q * sm.gram_l * q.T
            u = sp.Matrix(b11.lll_gram(g))
            q = u * q
            g = q * sm.gram_l * q.T
            self.pre[k] = (_f(q), _f(g), _f(g.inv()), _f(q * sm.gram_l))
        r2o = _f(self.root_to_ortho)
        self.roots = roots_perp(name, ku, kw)
        self.kb_o = _f(self.kb) @ r2o
        self.vk_o = _f(vk_root)[0] @ r2o
        self.admissible = self._admissible()

    def unbroken(self, a) -> np.ndarray:
        v = self.vk_o + np.asarray(a, dtype=float) @ self.kb_o / 6
        x = self.roots @ v
        return self.roots[np.abs(x - np.rint(x)) < 1e-9]

    def _admissible(self) -> np.ndarray:
        gi = np.array(self.gk.tolist(), dtype=np.int64)
        aa = np.array(list(itertools.product(range(6), repeat=6)), dtype=np.int64)
        return aa[np.einsum("ij,ij->i", aa @ gi, aa) % 12 == 0]

    def v_root(self, a) -> sp.Matrix:
        return self.vk_root + sp.Matrix([[int(x) for x in a]]) * self.kb / 6

    def spectrum(self, a, sectors=SECTORS) -> Spectrum:
        vr = self.v_root(a)
        v_o = _f(vr * self.root_to_ortho)[0]
        h = _f(vr)[0] @ self.h_map
        net = {}
        for k, mult in sectors:
            q, g, gi, qgl = self.pre[k]
            y = mult * (h @ qgl.T) @ gi
            n: Counter = Counter()
            for c in _short_shifted(g, y, 2.0 + 1e-6):
                z = np.array(c, dtype=float) + y
                if abs(z @ g @ z - 2) > 1e-7:
                    continue
                xg = z @ q
                lab = xg @ self.amb * SCALE
                labi = tuple(int(round(t)) for t in lab)
                assert max(abs(lab - labi)) < 1e-6
                xv = xg @ self.gl @ h
                xvi = round(xv * SCALE)
                assert abs(xv * SCALE - xvi) < 1e-6
                sgn = b11.sector_sign(k, Fr(xvi % SCALE, SCALE))
                if sgn == 0 or (k in (0, 3) and sgn < 0):
                    continue
                n[labi] += sgn
                n[tuple(-t for t in labi)] -= sgn
            net[k] = +n
        unb = np.array([r for r in self.roots
                        if abs(r @ v_o - round(r @ v_o)) < 1e-9])
        return Spectrum(tuple(int(x) for x in a), unb, net, v_o)


def roots_perp(name: str, ku: sp.Matrix, kw: sp.Matrix) -> np.ndarray:
    """Roots of L = N ∩ F^perp in orthonormal coordinates (A_n in R^(n+1), D_n in R^n)."""
    from strings4d.niemeier_completion import component_roots
    from strings4d.niemeier_glue import GLUE
    comps = GLUE[name][0]
    r2o = _f(sp.diag(*[simple_roots_orthonormal(k, n) for k, n in comps]))
    ku_o, kw_o = _f(ku)[0] @ r2o, _f(kw)[0] @ r2o
    rts, c0 = [], 0
    for k, n in comps:
        for r in component_roots(k, n):
            v = np.zeros(24)
            v[c0:c0 + n] = r
            o = v @ r2o
            if abs(o @ ku_o) < 1e-9 and abs(o @ kw_o) < 1e-9:
                rts.append(o)
        c0 += n
    return np.array(rts)


def d46_engine(cox=(4, 5)) -> ShiftEngine:
    """The det-1728 (D_1 = 3) class of N(D4^6) of front_a7."""
    ku, kw = a7.d4_6_plane()
    return ShiftEngine("D4^6", a7.d4_6_element(cox), ku, kw,
                       a7.to_root_row("D4^6", a7.d4_6_kostant(cox)))


# ================================================================ group theory on root lists


def components(roots: np.ndarray) -> list[np.ndarray]:
    """Simple components of a simply-laced root system given by its roots (connected components
    of the graph 'non-orthogonal')."""
    n = len(roots)
    if n == 0:
        return []
    ip = np.rint(roots @ roots.T).astype(int)
    seen, out = [False] * n, []
    for s in range(n):
        if seen[s]:
            continue
        comp, stack = [], [s]
        seen[s] = True
        while stack:
            i = stack.pop()
            comp.append(i)
            for j in np.nonzero(ip[i])[0]:
                if not seen[j]:
                    seen[j] = True
                    stack.append(j)
        out.append(roots[sorted(comp)])
    return out


def component_type(rs: np.ndarray) -> str:
    """Type of a simple simply-laced root system from (rank, number of roots)."""
    rank = np.linalg.matrix_rank(rs)
    nr = len(rs)
    table = {(n, n * (n + 1)): f"A{n}" for n in range(1, 20)}
    table.update({(n, 2 * n * (n - 1)): f"D{n}" for n in range(4, 20)})
    table.update({(6, 72): "E6", (7, 126): "E7", (8, 240): "E8"})
    return table[(rank, nr)]


def gauge_group(roots: np.ndarray) -> Counter:
    return Counter(component_type(c) for c in components(roots))


def a2_subsystems(roots: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    """Simple-root pairs (alpha1, alpha2), alpha1.alpha2 = -1, one per A2 subsystem."""
    if len(roots) == 0:
        return []
    ip = np.rint(roots @ roots.T).astype(int)
    seen, out = set(), []
    for i, j in zip(*np.nonzero(ip == -1), strict=True):
        if i >= j:
            continue
        sub = frozenset(tuple(int(t) for t in s * x) for x in (roots[i], roots[j],
                                                              roots[i] + roots[j])
                        for s in (1, -1))
        if sub not in seen:
            seen.add(sub)
            out.append((roots[i], roots[j]))
    return out


def su3_content(states: Counter, a1: np.ndarray, a2: np.ndarray) -> Counter:
    """{'3', '3b', '8', '1'} net multiplicities (in multiplets, not states) of the left-handed
    states {label (x36): n} under the SU(3) with simple roots a1, a2. Weights of 8 with norm 0
    (2 per octet) and singlets are separated by counting the root-type weights (6 per octet)."""
    w3 = Counter()
    for lab, n in states.items():
        x = np.array(lab, dtype=float) / SCALE
        p, q = round(x @ a1), round(x @ a2)
        tri = (p + 2 * q) % 3
        nrm = Fr(2 * (p * p + p * q + q * q), 3)
        if tri == 1:
            w3["3"] += n
        elif tri == 2:
            w3["3b"] += n
        elif nrm == 2:
            w3["8r"] += n
        else:
            w3["0"] += n
    out = Counter()
    assert w3["3"] % 3 == 0 and w3["3b"] % 3 == 0 and w3["8r"] % 6 == 0
    out["3"], out["3b"], out["8"] = w3["3"] // 3, w3["3b"] // 3, w3["8r"] // 6
    out["1"] = w3["0"] - 2 * out["8"]
    return +out


# ================================================================ R1513: the Niemeier survey

# cyclotomic exponents (Phi1, Phi2, Phi3, Phi6) of the characteristic polynomial of a signed
# cycle: 'p' + l = positive l-cycle (x^l - 1), 'n' + l = negative l-cycle (x^l + 1)
_CYC = {"p1": (1, 0, 0, 0), "p2": (1, 1, 0, 0), "p3": (1, 0, 1, 0), "p6": (1, 1, 1, 1),
        "n1": (0, 1, 0, 0), "n3": (0, 1, 0, 1)}
_LEN = {"p1": 1, "p2": 2, "p3": 3, "p6": 6, "n1": 1, "n3": 3}
SIX_A_CYCLOTOMIC = (8, 4, 4, 2)      # (x-1)^2 (x^2-1)^2 (x^3-1)^2 (x^6-1)^2


def _multisets(n: int, kinds) -> list[tuple[str, ...]]:
    out = []

    def rec(i, rem, cur):
        if rem == 0:
            out.append(tuple(cur))
            return
        if i == len(kinds):
            return
        k = kinds[i]
        for m in range(rem // _LEN[k] + 1):
            rec(i + 1, rem - m * _LEN[k], cur + [k] * m)
    rec(0, n, [])
    return out


def weyl_classes_236(kind: str, n: int) -> list[tuple[tuple[int, ...], tuple[str, ...]]]:
    """Signed cycle types of W(A_n) (cycles of S_(n+1)) and W(D_n) (signed cycles, an even number
    of negative ones) whose eigenvalues have order 1, 2, 3 or 6 (positive cycles of length 1, 2,
    3, 6; negative cycles of length 1, 3: x^2 + 1 and x^6 + 1 bring order 4 and 12), with their
    cyclotomic exponents on the n-dimensional root space."""
    out = []
    if kind == "A":
        for p in _multisets(n + 1, ["p1", "p2", "p3", "p6"]):
            v = [sum(_CYC[c][j] for c in p) for j in range(4)]
            v[0] -= 1
            out.append((tuple(v), p))
    elif kind == "D":
        for p in _multisets(n, ["p1", "p2", "p3", "p6", "n1", "n3"]):
            if sum(1 for c in p if c[0] == "n") % 2 == 0:
                out.append((tuple(sum(_CYC[c][j] for c in p) for j in range(4)), p))
    return out


def six_a_weyl_types(name: str) -> list[tuple[tuple[str, ...], ...]]:
    """All ordered assignments (one signed cycle type per component) of Weyl elements of the
    root system of the Niemeier lattice `name` (A and D components only) with the cyclotomic
    content of 6A. Raises for lattices with E components."""
    from strings4d.niemeier_glue import GLUE
    comps = GLUE[name][0]
    if any(k == "E" for k, _ in comps):
        raise ValueError("E components are not covered")
    cl = [weyl_classes_236(k, n) for k, n in comps]
    sols = []

    def rec(i, acc, pick):
        if any(x > t for x, t in zip(acc, SIX_A_CYCLOTOMIC, strict=True)):
            return
        if i == len(cl):
            if acc == SIX_A_CYCLOTOMIC:
                sols.append(tuple(pick))
            return
        for v, p in cl[i]:
            rec(i + 1, tuple(x + y for x, y in zip(acc, v, strict=True)), pick + [p])
    rec(0, (0, 0, 0, 0), [])
    return sols


def weyl_element(name: str, types) -> sp.Matrix:
    """Root-coordinate matrix of the Weyl element with the given signed cycle type per component
    (cycles on consecutive coordinates, the sign of a negative cycle on its first entry)."""
    from strings4d.niemeier_completion import weyl_from_signed_permutation
    from strings4d.niemeier_glue import GLUE
    blocks = []
    for (kind, n), cyc in zip(GLUE[name][0], types, strict=True):
        dim = n + 1 if kind == "A" else n
        perm, signs, s = list(range(dim)), [1] * dim, 0
        for c in cyc:
            ln = _LEN[c]
            for i in range(ln):
                perm[s + i] = s + (i + 1) % ln
            if c[0] == "n":
                signs[s] = -1
            s += ln
        assert s == dim
        blocks.append(weyl_from_signed_permutation(kind, n, perm, signs))
    return sp.diag(*blocks)


def plane_classes(name: str, w: sp.Matrix) -> dict[int, tuple]:
    """{det K': [planes (ku, kw) in root coordinates]} over all A2(2) planes of N^w
    (deduplicated by their six minimal vectors). D_1 = sqrt(15552 / det K') (NSV)."""
    from strings4d.leech_plane import _perp_det, _primitive
    f, gf = a7.fixed_sublattice(name, w)
    gi = np.array(gf.tolist(), dtype=np.int64)
    from strings4d.leech import short_vectors
    vs = [np.array(v, dtype=np.int64) for v in short_vectors(a7._to_frac(gf), 4.5) if any(v)]
    n4 = [v for v in vs if v @ gi @ v == 4]
    seen, out = set(), {}
    for i, u in enumerate(n4):
        for v in n4[i + 1:]:
            if u @ gi @ v != -2:
                continue
            key = frozenset(tuple(int(t) for t in s * x) for x in (u, v, u + v) for s in (1, -1))
            if key in seen or not _primitive(list(u), list(v)):
                continue
            seen.add(key)
            d = int(abs(_perp_det(gf, list(u), list(v))))
            out.setdefault(d, []).append((sp.Matrix([list(u)]) * f, sp.Matrix([list(v)]) * f))
    return out


_LIFT_CACHE: dict = {}


def liftable_roots(name: str, types, ku: sp.Matrix, kw: sp.Matrix) -> np.ndarray:
    """Roots of L that some lift V = V_K + mu can leave unbroken: those with alpha.V_K in Z, or
    with a component along the w-fixed space (where mu lives). Roots inside the moved space of
    the Coxeter pieces with alpha.V_K not in Z are broken by every lift."""
    from strings4d.niemeier_glue import GLUE
    key = (name, tuple(types))
    _cache = _LIFT_CACHE
    if key not in _cache:
        comps = GLUE[name][0]
        r2o = _f(sp.diag(*[simple_roots_orthonormal(k, n) for k, n in comps]))
        fx, _ = a7.fixed_sublattice(name, weyl_element(name, types))
        _cache[key] = (_f(fx) @ r2o, _f(kostant_vector(name, types))[0] @ r2o)
    fo, vk = _cache[key]
    out = []
    for r in roots_perp(name, ku, kw):
        t = r @ vk
        if abs(t - round(t)) < 1e-9 or np.abs(fo @ r).max() > 1e-9:
            out.append(r)
    return np.array(out).reshape(-1, fo.shape[1])


def survey_element(name: str, types) -> dict:
    """For one 6A-type Weyl element: det N^w, and per plane class det K' the number of planes,
    D_1 (rotation frame, NSV) and H1 (the standard lift of theta has order 6). For the classes
    with 3 | D_1 and H1: the largest colour budget (colour_budget_bound) over the A2 subsystems
    of liftable roots, maximised over every plane of the class (planes with the same det K'
    need not be equivalent); None if V_K is not of Coxeter type. H1 is tested on the first
    plane of each class and on the plane with the largest budget."""
    w = weyl_element(name, types)
    assert a7.cyclotomic_frame(w) == a7.SIX_A
    _, gf = a7.fixed_sublattice(name, w)
    out = {"det_fixed": int(gf.det()), "classes": {}}
    for d, planes in sorted(plane_classes(name, w).items()):
        d1sq = Fr(15552, d)
        d1 = int(round(float(d1sq) ** 0.5))
        d1 = d1 if d1 * d1 == d1sq else None
        ku, kw = planes[0]
        h1 = GluedModelNiemeier(name, ku, kw, w).g_cubed_even()
        cl = {"planes": len(planes), "d1": d1, "h1": h1}
        if h1 and d1 is not None and d1 % 3 == 0:
            try:
                cmap = cycle_map(name, types)
                best, arg = Fr(-1), None
                for i, (ku, kw) in enumerate(planes):
                    rs = liftable_roots(name, types, ku, kw)
                    b = max([colour_budget_bound(np.array(pr), cmap)
                             for pr in a2_subsystems(rs)], default=Fr(0))
                    if b > best:
                        best, arg = b, i
                cl["budget"] = best
                ku, kw = planes[arg]
                cl["h1_best"] = GluedModelNiemeier(name, ku, kw, w).g_cubed_even()
            except ValueError:
                cl["budget"] = None
        out["classes"][d] = cl
    return out


def kostant_vector(name: str, types) -> sp.Matrix:
    """V_K (root coordinates) of the Weyl element weyl_element(name, types) when it is a product
    of Coxeter elements: a positive l-cycle is the Coxeter element of A_(l-1) (rho / l on its
    coordinates); in D_n the negative cycles must pair as (n1, n3) (a D4 Coxeter element,
    (3, 2, 1, 0) / 6) or (n1, n1) (A1 x A1, (1/2, 0))."""
    from strings4d.niemeier_completion import to_root_coordinates
    from strings4d.niemeier_glue import GLUE
    row = sp.zeros(1, 0)
    for (kind, n), cyc in zip(GLUE[name][0], types, strict=True):
        dim = n + 1 if kind == "A" else n
        v = [Fr(0)] * dim
        s = 0
        negs = []
        for c in cyc:
            ln = _LEN[c]
            if c[0] == "p":
                for i in range(ln):
                    v[s + i] = Fr(ln - 1 - 2 * i, 2 * ln)
            else:
                negs.append((c, s))
            s += ln
        ones = [st for c, st in negs if c == "n1"]
        threes = [st for c, st in negs if c == "n3"]
        if len(threes) > len(ones) or (len(ones) - len(threes)) % 2:
            raise ValueError("negative cycles not of Coxeter type")
        for t in threes:                                   # D4 Coxeter on (n1, n3)
            o = ones.pop()
            v[o] = Fr(1, 2)
            for i, x in enumerate((Fr(1, 3), Fr(1, 6), Fr(0))):
                v[t + i] = x
        while ones:                                        # A1 x A1 on (n1, n1)
            o1, _ = ones.pop(), ones.pop()
            v[o1] = Fr(1, 2)
        row = row.row_join(to_root_coordinates(kind, n, v))
    return row


# ================================================================ the colour budget


def piece_kappa(cycle: str) -> Fr:
    """Kostant norm (= twice the twisted vacuum energy) of one signed cycle: (d - 1/d)/12 per
    frame factor d; x^l - 1 is the frame l^1, x + 1 is 2^1 1^-1 and x^3 + 1 is 6^1 3^-1."""
    frame = {"p1": {1: 1}, "p2": {2: 1}, "p3": {3: 1}, "p6": {6: 1},
             "n1": {2: 1, 1: -1}, "n3": {6: 1, 3: -1}}[cycle]
    return a7.kostant_norm(frame)


def cycle_map(name: str, types) -> list[tuple[int, Fr]]:
    """For every orthonormal coordinate: (Coxeter piece id, Kostant norm of that piece). A positive
    cycle is its own piece; the negative cycles of a D_n component pair into Coxeter pieces as in
    kostant_vector: (n1, n3) is one D4 piece (7/18) and (n1, n1) one A1 x A1 piece (1/4)."""
    from strings4d.niemeier_glue import GLUE
    out, pid = [], 0
    for (_kind, _n), cyc in zip(GLUE[name][0], types, strict=True):
        ones = [i for i, c in enumerate(cyc) if c == "n1"]
        threes = [i for i, c in enumerate(cyc) if c == "n3"]
        if len(threes) > len(ones) or (len(ones) - len(threes)) % 2:
            raise ValueError("negative cycles not of Coxeter type")
        partner = {}
        for t in threes:
            partner[t] = ones.pop()
        while ones:
            o1, o2 = ones.pop(), ones.pop()
            partner[o1] = o2
        owner = {}
        for i in range(len(cyc)):
            j = partner.get(i)
            if j is not None:
                owner[j] = i
        ids = {}
        for i in range(len(cyc)):
            root = owner.get(i, i)
            if root not in ids:
                ids[root] = pid
                pid += 1
        for i, c in enumerate(cyc):
            out += [ids[owner.get(i, i)]] * _LEN[c]
    return _with_kappa(out, name, types)


def _with_kappa(ids: list[int], name: str, types):
    from strings4d.niemeier_glue import GLUE
    kap: dict[int, Fr] = {}
    pos = 0
    for (_kind, _n), cyc in zip(GLUE[name][0], types, strict=True):
        for c in cyc:
            i = ids[pos]
            kap[i] = kap.get(i, Fr(0)) + piece_kappa(c)
            pos += _LEN[c]
    return [(i, kap[i]) for i in ids]


def support_kappa(rs: np.ndarray, cmap) -> Fr:
    """Sum of the Kostant norms of the cycles met by the roots rs (ortho coordinates)."""
    cyc = {cmap[i] for r in rs for i in np.nonzero(np.abs(r) > 1e-9)[0]}
    return sum((k for _, k in cyc), Fr(0))


def colour_budget_bound(rs: np.ndarray, cmap) -> Fr:
    """Upper bound on the SU(3)-weight norm of a massless 1/6-sector state: 1/3 plus the Kostant
    norm of the cycles the SU(3) roots meet (the other cycles each cost at least their own
    Kostant norm out of x^2 = 2 = 5/3 + 1/3). A triplet needs 2/3."""
    return Fr(1, 3) + support_kappa(rs, cmap)


def kostant_voronoi_gap(kind: str, n: int) -> tuple[Fr, Fr]:
    """(min over the weight lattice P of |lambda - rho/h|^2, |rho/h|^2) for the Coxeter piece
    A_n (in R^(n+1)) or D_n: the colour budget uses that the two agree (rho/h lies on the
    boundary of the Voronoi cell of 0 in P), so the moved part of a cycle never costs less than
    its Kostant norm. Brute force over a box of radius 2."""
    if kind == "A":
        d, h = n + 1, n + 1
        rho = [Fr(n - 2 * i, 2) for i in range(d)]
    else:
        d, h = n, 2 * n - 2
        rho = [Fr(n - 1 - i) for i in range(d)]
    v = [x / h for x in rho]
    best = None
    rng = range(-2, 3)
    shifts = [Fr(0)] if kind == "A" else [Fr(0), Fr(1, 2)]
    for z in itertools.product(rng, repeat=d):
        for s in shifts:
            lam = [Fr(t) + s for t in z]
            if kind == "A":
                m = sum(lam, Fr(0)) / d
                lam = [t - m for t in lam]
            nrm = sum(((a - b) ** 2 for a, b in zip(lam, v, strict=True)), Fr(0))
            best = nrm if best is None else min(best, nrm)
    return best, sum((x * x for x in v), Fr(0))


# ================================================================ full colour scans (slow)

D8_3_TYPES = (("p1", "p1", "p3", "p3"), ("p1", "p3", "n1", "n3"), ("p1", "p3", "n1", "n3"))


def d83_engine() -> ShiftEngine:
    """N(D8^3), the 6A type p1^2 p3^2 + (p1 p3 n1 n3)^2, first plane of its det-1728 class
    (D_1 = 3, H1)."""
    w = weyl_element("D8^3", D8_3_TYPES)
    ku, kw = plane_classes("D8^3", w)[1728][0]
    return ShiftEngine("D8^3", w, ku, kw, kostant_vector("D8^3", D8_3_TYPES))


def colour_scan(e: ShiftEngine, lifts=None) -> tuple[Counter, int]:
    """Over the lifts (default: all admissible), the 1/6 sector under every SU(3) subgroup of
    the unbroken roots: Counter {(gauge group, 1/6-sector states, sorted Counter of
    (min(#3, #3bar), max(#3, #3bar)) over the A2 subsystems): lifts}, and the number of lifts
    with both triplets and antitriplets (visible colour in the sense of R1285)."""
    res: Counter = Counter()
    both = 0
    for a in (e.admissible if lifts is None else lifts):
        s = e.spectrum(tuple(a), sectors=((1, -1),))
        st = s.net[1]
        prof: Counter = Counter()
        hit = False
        for a1, a2 in a2_subsystems(s.roots):
            c = su3_content(st, a1, a2)
            n3, n3b = c.get("3", 0), c.get("3b", 0)
            prof[(min(n3, n3b), max(n3, n3b))] += 1
            hit = hit or (n3 > 0 and n3b > 0)
        both += hit
        res[(tuple(sorted(gauge_group(s.roots).items())), sum(st.values()),
             tuple(sorted(prof.items())))] += 1
    return res, both
