"""Front A-12: why the families at the bottom of the shift coset are colour singlets, and the
lattices with E components.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-12.md (R1520-...). Issue #605.

Setting as in front_a9: N a Niemeier lattice, w a 6A-shaped Weyl element, F an A2(2) plane of
N^w, L = N ∩ F^perp, Z6-II on the right, shift frame theta = exp(2 pi i V.p) with V = V_K + mu.
A massless 1/6-sector state is a vector x of the coset C = L* - V with x^2 = 2.

Pieces:

* ``GenericEngine``: front_a9.ShiftEngine for lattices with E components. The only change is
  the "orthonormal" embedding of the simple roots: E_n uses the Bourbaki simple roots in R^8
  (``simple_roots_any``), so the label space has 24 + 2 (#E6) + (#E7) coordinates. Inner
  products, and hence every su3_content, are unchanged.
* ``coset_shell``: the norms of the coset vectors up to 2 (R1521: a lift is chiral exactly when
  the coset minimum is 2, so the families are the ground states of the coset).
* ``ties``: the roots alpha with x.alpha = +-1 on the massless states (R1520: at the coset
  minimum |x.alpha| <= 1 for every root, and a triplet needs such ties).
* ``half_coordinate_blocks``: in a D_n block of orthonormal coordinates, ties only happen on
  coordinates with |x_i| = 1/2, i.e. where V_i = 1/2 (vector class) or V_i = 0 (spinor class)
  mod 1 (R1522).
* ``regular_shift``: the shift vector of a power c^k of a Coxeter element (k rho / h, reduced),
  used for E6(a2) = c^2 in the N(E6^4) element V (R1523 does not need it: classes I and IV).
* ``e_component_elements`` / ``census`` (R1524): elements of W(E_n) with w^6 = 1 (products of
  Coxeter elements of orthogonal A1, A2, A5, D4 subsystems, -1 on a D4, and the regular
  powers E6(a2), E7(a4), E8(a8) and D6(a2)), combined over the components of E8^3, D16E8,
  A17E7, D10E7^2 and A11D7E6 into 6A-shaped elements; A2(2) planes, D_1 and H1 for each
  (``plane_classes_fast``, ``survey_matrix``). ``leech_recipe_engine``: the three D_1 = 3, H1
  elements found, all with Coxeter pieces D4^2 A2^4.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from strings4d import front_a7 as a7
from strings4d import front_a9 as a9
from strings4d import front_b11 as b11
from strings4d.front_a3 import _short_shifted
from strings4d.niemeier_completion import GluedModelNiemeier, simple_roots_orthonormal
from strings4d.niemeier_glue import GLUE, niemeier

SCALE = a9.SCALE

# Bourbaki simple roots of E8 in R^8; E7 and E6 are the first 7 and 6 rows (same node order as
# strings4d.rigid_wilson_lines.cartan: 1-3-4-5-6-7-8 chain, 2 attached to 4).
_H = Fr(1, 2)
E8_SIMPLE = [
    [_H, -_H, -_H, -_H, -_H, -_H, -_H, _H],
    [1, 1, 0, 0, 0, 0, 0, 0],
    [-1, 1, 0, 0, 0, 0, 0, 0],
    [0, -1, 1, 0, 0, 0, 0, 0],
    [0, 0, -1, 1, 0, 0, 0, 0],
    [0, 0, 0, -1, 1, 0, 0, 0],
    [0, 0, 0, 0, -1, 1, 0, 0],
    [0, 0, 0, 0, 0, -1, 1, 0],
]


def simple_roots_any(kind: str, n: int) -> sp.Matrix:
    """Rows: simple roots of A_n (R^(n+1)), D_n (R^n) or E_n (R^8, Bourbaki), with Gram matrix
    the Cartan matrix of niemeier_glue."""
    if kind in ("A", "D"):
        return simple_roots_orthonormal(kind, n)
    return sp.Matrix([[sp.Rational(x.numerator, x.denominator) if isinstance(x, Fr) else x
                       for x in row] for row in E8_SIMPLE[:n]])


def r2o_matrix(name: str) -> sp.Matrix:
    return sp.diag(*[simple_roots_any(k, n) for k, n in GLUE[name][0]])


def roots_perp_any(name: str, ku: sp.Matrix, kw: sp.Matrix) -> np.ndarray:
    """Roots of L = N ∩ F^perp in the label coordinates of r2o_matrix (any Niemeier lattice)."""
    from strings4d.niemeier_completion import component_roots
    comps = GLUE[name][0]
    r2o = a9._f(r2o_matrix(name))
    ku_o, kw_o = a9._f(ku)[0] @ r2o, a9._f(kw)[0] @ r2o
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


class GenericEngine(a9.ShiftEngine):
    """front_a9.ShiftEngine for any Niemeier lattice (E components allowed)."""

    def __init__(self, name: str, w: sp.Matrix, ku: sp.Matrix, kw: sp.Matrix,
                 vk_root: sp.Matrix):
        self.name, self.w, self.ku, self.kw, self.vk_root = name, w, ku, kw, vk_root
        self.basis, self.form = niemeier(name)
        self.kb, self.gk = a7.kprime(name, w, ku, kw)
        base = GluedModelNiemeier(name, ku, kw, sp.eye(24))
        sm = b11.from_glued(base, list(vk_root))
        self.sm = sm
        self.root_to_ortho = r2o_matrix(name)
        self.blocks, self.kinds, c = [], [], 0
        for k, n in GLUE[name][0]:
            d = {"A": n + 1, "D": n, "E": 8}[k]
            self.blocks.append((c, c + d))
            self.kinds.append(k)
            c += d
        co, form = base.coords, base.form
        p = sp.eye(24).row_join(sp.zeros(24, 6))
        self.h_map = a9._f(p * form * co.T * base.gram.inv())
        self.gl = a9._f(sm.gram_l)
        self.amb = a9._f(sm.ambient * self.root_to_ortho)
        self.pre = {}
        for k, _ in a9.SECTORS:
            q = sm.projected_lattice(k)
            q = DomainMatrix.from_Matrix(q).convert_to(ZZ).lll().to_Matrix()
            g = q * sm.gram_l * q.T
            u = sp.Matrix(b11.lll_gram(g))
            q = u * q
            g = q * sm.gram_l * q.T
            self.pre[k] = (a9._f(q), a9._f(g), a9._f(g.inv()), a9._f(q * sm.gram_l))
        r2o = a9._f(self.root_to_ortho)
        self.roots = roots_perp_any(name, ku, kw)
        self.kb_o = a9._f(self.kb) @ r2o
        self.vk_o = a9._f(vk_root)[0] @ r2o
        self.admissible = self._admissible()


# ================================================================ R1521: the coset minimum


def coset_shell(e: a9.ShiftEngine, a, bound: float = 2.0) -> Counter:
    """{36 x^2: count} for the vectors x of the 1/6-sector coset with x^2 <= bound."""
    q, g, gi, qgl = e.pre[1]
    h = a9._f(e.v_root(tuple(a)))[0] @ e.h_map
    y = -1 * (h @ qgl.T) @ gi
    out: Counter = Counter()
    for c in _short_shifted(g, y, bound + 1e-6):
        z = np.array(c, dtype=float) + y
        out[round(float(z @ g @ z) * 36)] += 1
    return out


def chirality_vs_minimum(e: a9.ShiftEngine, lifts) -> Counter:
    """Counter {(net 1/6-sector states, coset shell below norm 2 as sorted (36 x^2, count)):
    number of lifts}."""
    out: Counter = Counter()
    for a in lifts:
        s = e.spectrum(tuple(a), sectors=((1, -1),))
        sh = coset_shell(e, a)
        below = tuple(sorted((k, v) for k, v in sh.items() if k < 72))
        out[(sum(s.net[1].values()), below)] += 1
    return out


# ================================================================ R1520 / R1522: ties


def states(s: a9.Spectrum) -> np.ndarray:
    return np.array([np.array(lab, dtype=float) / SCALE for lab in s.net[1]])


def ties(x: np.ndarray, roots: np.ndarray) -> Counter:
    """Counter of x.alpha over all states x and roots alpha (the Voronoi lemma says the values
    lie in {-1, 0, 1} at the coset minimum)."""
    if len(roots) == 0 or len(x) == 0:
        return Counter()
    return Counter(np.rint(x @ roots.T).astype(int).ravel().tolist())


def half_coordinates(x: np.ndarray, blocks: list[tuple[int, int]]) -> list[set[int]]:
    """Per block (coordinate range), the coordinates where some state has |x_i| = 1/2."""
    h = np.abs(np.abs(x) - 0.5) < 1e-9
    return [set(np.nonzero(h[:, lo:hi].any(axis=0))[0] + lo) for lo, hi in blocks]


def tie_supports(x: np.ndarray, roots: np.ndarray) -> set[frozenset]:
    """Coordinate supports of the roots on which some state has x.alpha = +-1."""
    out = set()
    for r in roots:
        if np.any(np.abs(np.abs(x @ r) - 1) < 1e-9):
            out.add(frozenset(np.nonzero(np.abs(r) > 1e-9)[0].tolist()))
    return out


def max_same_class_half_coords(v: np.ndarray, blocks, kinds) -> list[int]:
    """For each D block: the largest number of coordinates on which V is congruent to 1/2 mod 1
    or to 0 mod 1 (the only places where a box state can have |x_i| = 1/2; R1522). A colour
    SU(3) inside a D block needs three of them. Non-D blocks give -1."""
    out = []
    for (lo, hi), k in zip(blocks, kinds, strict=True):
        if k != "D":
            out.append(-1)
            continue
        f = (v[lo:hi] % 1 + 1e-9) % 1
        out.append(max(int(np.sum(np.abs(f - 0.5) < 1e-6)), int(np.sum(f < 1e-6))))
    return out


def box_violations(x: np.ndarray, blocks, kinds) -> int:
    """Number of (state, D-coordinate) pairs with |x_i| > 1/2."""
    n = 0
    for (lo, hi), k in zip(blocks, kinds, strict=True):
        if k == "D":
            n += int(np.sum(np.abs(x[:, lo:hi]) > 0.5 + 1e-9))
    return n


# ================================================================ E components


def regular_shift(kind: str, n: int, k: int) -> sp.Matrix:
    """Root coordinates (of the component) of the minimal-norm vector of k rho / h + Q (Q the
    root lattice): a shift vector of the power c^k of a Coxeter element of the component (an
    elliptic element: all its lifts are conjugate, Kostant). Found by a closest-vector search."""
    from strings4d.leech import short_vectors
    from strings4d.rigid_wilson_lines import cartan
    c = cartan(kind, n)
    h = {"A": n + 1, "D": 2 * n - 2, "E": {6: 12, 7: 18, 8: 30}.get(n)}[kind]
    rho = sp.Matrix([[1] * n]) * c.inv()                 # rho in root coordinates
    t = k * rho / h
    t = t.applyfunc(lambda z: z - sp.floor(z))           # reduce mod Q coefficient-wise
    best, arg = None, None
    gq = [[Fr(int(x)) for x in row] for row in c.tolist()]
    for v in short_vectors(gq, 2.5 * n):
        y = t - sp.Matrix([list(v)])
        nn = (y * c * y.T)[0]
        if best is None or nn < best:
            best, arg = nn, y
    return arg


def e6_kostant_any(name: str) -> sp.Matrix:
    """V (24 root coordinates) for strings4d.niemeier_e6.ELEMENTS[name], with the class C3C6C6
    (E6(a2), charpoly Phi3 Phi6^2) given the regular shift of c^2."""
    from strings4d.niemeier_e6 import E6_CARTAN, ELEMENTS
    pieces = a7.e6_pieces()
    v = sp.zeros(1, 0)
    for cls in ELEMENTS[name]:
        if cls == "C3C6C6":
            part = regular_shift("E", 6, 2)
        else:
            part = sp.zeros(1, 6)
            for simple, h in pieces[cls]:
                part += a7.rho_over_h(E6_CARTAN, simple, h)
        v = v.row_join(part)
    return v


def e6_4_engine(el: str, det: int, plane_index: int = 0) -> GenericEngine:
    w = a7.e6_4_element(el)
    ku, kw = a9.plane_classes("E6^4", w)[det][plane_index]
    return GenericEngine("E6^4", w, ku, kw, e6_kostant_any(el))


def sample(e: a9.ShiftEngine, n: int, seed: int = 0) -> np.ndarray:
    """n admissible lifts, chosen by a seeded shuffle (the trivial lift a = 0 first)."""
    import random
    idx = list(range(len(e.admissible)))
    random.Random(seed).shuffle(idx)
    zero = [i for i, a in enumerate(e.admissible) if not any(a)]
    return e.admissible[(zero + idx)[:n]]


# ================================================================ R1524: W(E_n) elements, w^6 = 1


def _e_roots_amb(n: int) -> np.ndarray:
    """Roots of E_n in the R^8 coordinates of simple_roots_any (float, exact halves)."""
    from strings4d.niemeier_completion import component_roots
    s = a9._f(simple_roots_any("E", n))
    return np.array([np.array(r, dtype=float) @ s for r in component_roots("E", n)])


def _refl(r: np.ndarray) -> np.ndarray:
    return np.eye(len(r)) - 2 * np.outer(r, r) / (r @ r)


def _coxeter(simple: list[np.ndarray]) -> np.ndarray:
    m = np.eye(len(simple[0]))
    for r in simple:
        m = m @ _refl(r)
    return m


def _simple_system(roots: np.ndarray, rng) -> list[np.ndarray]:
    """Simple roots of the root system `roots` for a random generic functional."""
    f = rng.normal(size=roots.shape[1])
    pos = [r for r in roots if r @ f > 0]
    ps = {tuple(np.round(r * 2).astype(int)) for r in pos}
    out = []
    for r in pos:
        if not any(tuple(np.round((r - s) * 2).astype(int)) in ps for s in pos):
            out.append(r)
    return out


def _cyc_exps(m: np.ndarray) -> tuple[int, int, int, int]:
    """(Phi1, Phi2, Phi3, Phi6) exponents of the charpoly of m restricted to its span, from the
    traces of m^k (k = 1..6): the eigenvalues must have order 1, 2, 3 or 6."""
    ev = np.linalg.eigvals(m)
    out = [0, 0, 0, 0]
    for z in ev:
        ang = (np.angle(z) / (2 * np.pi)) % 1
        k = round(ang * 6) % 6
        assert abs(ang * 6 - round(ang * 6)) < 1e-6 and abs(abs(z) - 1) < 1e-6
        out[{0: 0, 3: 1, 2: 2, 4: 2, 1: 3, 5: 3}[k]] += 1
    return out[0], out[1], out[2] // 2, out[3] // 2


_PIECES = {"A1": 1, "A2": 2, "A5": 5, "D4": 4, "D4m": 4, "3A1in": 4}


def _find_piece(kind: str, roots: np.ndarray, used: np.ndarray, rng) -> list[np.ndarray] | None:
    """Random simple roots of a sub-root system of type kind (A1, A2, A5, D4) inside `roots`,
    orthogonal to every row of `used`."""
    ok = roots if len(used) == 0 else roots[np.all(np.abs(roots @ used.T) < 1e-9, axis=1)]
    if len(ok) == 0:
        return None
    ip = np.rint(ok @ ok.T).astype(int)
    idx = list(range(len(ok)))
    for _ in range(60):
        rng.shuffle(idx)
        if kind in ("A1", "A2", "A5"):
            k = _PIECES[kind]
            chain = [idx[0]]
            while len(chain) < k:
                last = chain[-1]
                cand = [j for j in range(len(ok)) if ip[last, j] == -1
                        and all(ip[c, j] == 0 for c in chain[:-1])]
                if not cand:
                    break
                chain.append(cand[rng.integers(len(cand))])
            if len(chain) == k:
                return [ok[c] for c in chain]
        else:                                   # D4 diagram: b1 - c - b3, c - b4
            c = idx[0]
            nb = [j for j in range(len(ok)) if ip[c, j] == -1]
            rng.shuffle(nb)
            for t in itertools.combinations(nb, 3):
                if all(ip[i, j] == 0 for i, j in itertools.combinations(t, 2)):
                    return [ok[t[0]], ok[c], ok[t[1]], ok[t[2]]]
    return None


def _regular(n: int, roots_sub: np.ndarray, rng) -> tuple[np.ndarray, int]:
    """(c^k, h) for the regular power of a Coxeter element of an E_n (sub)system: E6 c^2, E7 c^3,
    E8 c^5 (orders 6)."""
    s = _simple_system(roots_sub, rng)
    c = _coxeter(s)
    k = {6: 2, 7: 3, 8: 5}[n]
    return np.linalg.matrix_power(c, k), k


def _d6a2(roots_sub: np.ndarray) -> np.ndarray:
    """The element (n3, n3) of W(D6) (D6(a2), charpoly (x^3 + 1)^2) on a D6 subsystem: builds an
    orthonormal frame e_1..e_6 of the D6 from its simple roots and acts by the signed
    permutation e1 -> e2 -> e3 -> -e1, e4 -> e5 -> e6 -> -e4."""
    rng = np.random.default_rng(1)
    s = _simple_system(roots_sub, rng)
    ip = np.rint(np.array(s) @ np.array(s).T).astype(int)
    deg = [(ip[i] == -1).sum() for i in range(6)]
    br = deg.index(3)
    leaves = [i for i in range(6) if deg[i] == 1]
    # the long leg: the leaf whose distance to the branch node is 3
    def path(a, b):
        prev, todo = {a: None}, [a]
        while todo:
            u = todo.pop(0)
            for v in range(6):
                if ip[u, v] == -1 and v not in prev:
                    prev[v] = u
                    todo.append(v)
        p, u = [], b
        while u is not None:
            p.append(u)
            u = prev[u]
        return p[::-1]
    longleaf = max(leaves, key=lambda leaf: len(path(leaf, br)))
    chain = path(longleaf, br)                       # beta_1 .. beta_4 (branch node last)
    short = [leaf for leaf in leaves if leaf != longleaf]
    b = [s[i] for i in chain] + [s[short[0]], s[short[1]]]
    e = [None] * 6
    e[4] = (b[4] + b[5]) / 2
    e[5] = (b[5] - b[4]) / 2
    for i in (3, 2, 1, 0):
        e[i] = b[i] + e[i + 1]
    e = np.array(e)
    perm = {0: (1, 1), 1: (2, 1), 2: (0, -1), 3: (4, 1), 4: (5, 1), 5: (3, -1)}
    m = np.eye(e.shape[1]) - e.T @ e / 1.0      # identity off the D6 span (e_i orthonormal)
    for i, (j, sg) in perm.items():
        m += sg * np.outer(e[i], e[j])
    return m


def _rho_over_h(simple: list[np.ndarray], kind: str) -> np.ndarray:
    """Sum of rho/h over the Coxeter pieces: one piece of type kind (A1, A2, A5, D4), or, for
    D4m / 3A1in, one A1 piece (alpha/4) per orthogonal root."""
    if kind in ("D4m", "3A1in"):
        return sum((r / 4 for r in simple), np.zeros(8))
    b = np.array(simple)
    c = b @ b.T
    h = {"A1": 2, "A2": 3, "A5": 6, "D4": 6}[kind]
    return np.ones(len(simple)) @ np.linalg.inv(c) @ b / h


def e_component_elements(n: int, trials: int = 4000, seed: int = 0) -> dict:
    """Elements w of W(E_n) with w^6 = 1, built as (i) products of Coxeter elements of random
    orthogonal subsystems of types A1, A2, A5, D4, and (ii) a regular power (E6(a2), E7(a4),
    E8(a8)) or D6(a2) on a random E_k / D6 subsystem times (i) on its orthogonal complement.
    Deduplicated by the invariant `e_class_key`. Returns {key: (root-coordinate matrix,
    ambient description)}."""
    rng = np.random.default_rng(seed)
    roots = _e_roots_amb(n)
    s = a9._f(simple_roots_any("E", n))
    pinv = s.T @ np.linalg.inv(s @ s.T)
    out: dict = {}

    def add(m, desc, vk):
        wr = s @ m @ pinv
        wi = np.rint(wr)
        if np.abs(wr - wi).max() > 1e-6:
            return
        wi = wi.astype(int)
        if not np.array_equal(np.linalg.matrix_power(wi, 6), np.eye(n, dtype=int)):
            return
        key = e_class_key(n, wi)
        if key not in out:
            vr = None
            if vk is not None:                    # Kostant vector in root coordinates
                vr = sp.Matrix([[sp.Rational(round(t * 72), 72) for t in vk @ pinv]])
                assert np.abs(vk @ pinv * 72 - np.rint(vk @ pinv * 72)).max() < 1e-6
            out[key] = (sp.Matrix(wi.tolist()), desc, vr)

    for _ in range(trials):
        m = np.eye(8)
        used: list = []
        desc = []
        vk = np.zeros(8)
        mode = rng.integers(5)
        if mode >= 3:                                         # non-Coxeter piece first
            opts = [k for k in (6, 7, 8) if k <= n] + (["D6"] if n >= 7 else [])
            pick = opts[rng.integers(len(opts))]
            if pick == "D6":
                # D6 = roots orthogonal to an A1 (in E7) or to two orthogonal roots (in E8)
                sub = roots
                for _ in range(n - 6):
                    r = sub[rng.integers(len(sub))]
                    used_r = r
                    sub = sub[np.abs(sub @ used_r) < 1e-9]
                if len(sub) != 60:
                    continue
                m = m @ _d6a2(sub)
                vk = None
                used += list(_simple_system(sub, rng))
                desc.append("D6(a2)")
            else:
                sub = roots
                if pick < n:
                    cut = _find_piece({1: "A1", 2: "A2"}[n - pick], roots, np.zeros((0, 8)), rng)
                    if cut is None:
                        continue
                    cut = np.array(cut)
                    sub = roots[np.all(np.abs(roots @ cut.T) < 1e-9, axis=1)]
                if len(sub) != {6: 72, 7: 126, 8: 240}[pick]:
                    continue
                reg, _ = _regular(pick, sub, rng)
                m = m @ reg
                vk = None
                used += list(_simple_system(sub, rng))
                desc.append(f"E{pick}reg")
        kinds = list(_PIECES)
        for _ in range(rng.integers(0, 9)):
            kind = kinds[rng.integers(len(kinds))]
            p = _find_piece(kind, roots, np.array(used).reshape(-1, 8), rng)
            if p is None:
                continue
            if kind == "D4m":                        # -1 on the D4: four orthogonal roots
                hi = p[0] + 2 * p[1] + p[2] + p[3]
                refl = [p[0], p[2], p[3], hi]
            elif kind == "3A1in":                    # three orthogonal roots inside a D4
                refl = [p[0], p[2], p[3]]
            else:
                refl = p
            m = m @ _coxeter(refl)
            if vk is not None:
                vk = vk + _rho_over_h(refl if kind in ("D4m", "3A1in") else p, kind)
            used += p
            desc.append(kind)
        add(m, tuple(sorted(desc)), vk)
    return out


def e_class_key(n: int, w: np.ndarray) -> tuple:
    """Conjugacy invariants of w in W(E_n) (root coordinates): cyclotomic exponents, number of
    roots fixed and negated by w, w^2, w^3, and det of the fixed lattice."""
    from strings4d.niemeier_completion import component_roots
    from strings4d.rigid_wilson_lines import cartan
    c = np.array(cartan("E", n).tolist(), dtype=int)
    rs = np.array(component_roots("E", n), dtype=int)
    ex = _cyc_exps(w.astype(float))
    stats = []
    for k in (1, 2, 3):
        wk = np.linalg.matrix_power(w, k)
        img = rs @ wk
        stats.append(int(np.all(img == rs, axis=1).sum()))
        stats.append(int(np.all(img == -rs, axis=1).sum()))
    wm = sp.Matrix(w.tolist())
    ns = (wm - sp.eye(n)).T.nullspace()
    if ns:
        b = sp.Matrix.hstack(*ns).T
        b = b * sp.ilcm(*[x.q for x in b])
        from sympy.matrices.normalforms import smith_normal_decomp
        _, _, v = smith_normal_decomp(b, domain=sp.ZZ)
        sat = v.inv()[:b.rows, :]
        det = int((sat * sp.Matrix(c.tolist()) * sat.T).det())
    else:
        det = 1
    return ex, tuple(stats), det


# ================================================================ R1524: the census with E blocks


def component_options(kind: str, n: int, e_reps: dict | None = None) -> list[tuple]:
    """[(cyclotomic exponents, label, root-coordinate block)] of the Weyl elements with w^6 = 1
    of one component: signed cycle types for A/D (front_a9), the e_component_elements
    representatives for E."""
    out = []
    if kind in ("A", "D"):
        for v, p in a9.weyl_classes_236(kind, n):
            out.append((tuple(v), p, None, _ad_kostant(kind, n, p)))
        return out
    reps = e_reps if e_reps is not None else e_component_elements(n)
    for i, (key, val) in enumerate(sorted(reps.items())):
        out.append((tuple(key[0]), val[1] + (f"#{i}",), val[0], val[2]))
    return out


def _ad_kostant(kind: str, n: int, cyc) -> sp.Matrix | None:
    """Kostant vector (component root coordinates) of a signed cycle type, as in
    front_a9.kostant_vector; None when the negative cycles are not of Coxeter type."""
    from strings4d.niemeier_completion import to_root_coordinates
    dim = n + 1 if kind == "A" else n
    v, s, negs = [Fr(0)] * dim, 0, []
    for c in cyc:
        ln = a9._LEN[c]
        if c[0] == "p":
            for i in range(ln):
                v[s + i] = Fr(ln - 1 - 2 * i, 2 * ln)
        else:
            negs.append((c, s))
        s += ln
    ones = [st for c, st in negs if c == "n1"]
    threes = [st for c, st in negs if c == "n3"]
    if len(threes) > len(ones) or (len(ones) - len(threes)) % 2:
        return None
    for t in threes:
        o = ones.pop()
        v[o] = Fr(1, 2)
        for i, x in enumerate((Fr(1, 3), Fr(1, 6), Fr(0))):
            v[t + i] = x
    while ones:
        o1, _ = ones.pop(), ones.pop()
        v[o1] = Fr(1, 2)
    return to_root_coordinates(kind, n, v)


def _block(kind: str, n: int, label, m) -> sp.Matrix:
    if m is not None:
        return m
    from strings4d.niemeier_completion import weyl_from_signed_permutation
    dim = n + 1 if kind == "A" else n
    perm, signs, s = list(range(dim)), [1] * dim, 0
    for c in label:
        ln = a9._LEN[c]
        for i in range(ln):
            perm[s + i] = s + (i + 1) % ln
        if c[0] == "n":
            signs[s] = -1
        s += ln
    return weyl_from_signed_permutation(kind, n, perm, signs)


def six_a_combinations(name: str, e_reps: dict[int, dict]) -> list[tuple]:
    """Every choice of one option per component (unordered over identical components that the
    lattice automorphisms permute: all components of E8^3 and E6^4, the two E7 of D10E7^2)
    whose cyclotomic exponents add up to 6A's (8, 4, 4, 2)."""
    comps = GLUE[name][0]
    opts = [component_options(k, n, e_reps.get(n) if k == "E" else None) for k, n in comps]
    sym = {"E8^3": [(0, 1, 2)], "E6^4": [(0, 1, 2, 3)], "D10E7^2": [(1, 2)]}.get(name, [])
    sols = []

    def rec(i, acc, pick):
        if any(x > t for x, t in zip(acc, a9.SIX_A_CYCLOTOMIC, strict=True)):
            return
        if i == len(opts):
            if acc == a9.SIX_A_CYCLOTOMIC:
                sols.append(tuple(pick))
            return
        lo = 0
        for grp in sym:
            if i in grp and grp.index(i) > 0:
                lo = pick[grp[grp.index(i) - 1]]
        for j in range(lo, len(opts[i])):
            v = opts[i][j][0]
            rec(i + 1, tuple(x + y for x, y in zip(acc, v, strict=True)), pick + [j])
    rec(0, (0, 0, 0, 0), [])
    return [tuple((opts[i][j][1], _block(comps[i][0], comps[i][1], opts[i][j][1],
                                         opts[i][j][2]), opts[i][j][3]) for i, j in enumerate(s))
            for s in sols]


def combo_kostant(combo) -> sp.Matrix | None:
    """V_K (24 root coordinates) of a six_a_combinations entry, None if some piece is not of
    Coxeter type."""
    if any(x[2] is None for x in combo):
        return None
    return sp.Matrix.hstack(*[x[2] for x in combo])


_ANTI: dict = {}


def _h1(name: str, ku: sp.Matrix, kw: sp.Matrix, w: sp.Matrix) -> bool:
    """H1 (GluedModelNiemeier.g_cubed_even) with the anti-isometry F -> right lattice computed
    once: it only depends on the Gram matrices, which are the same for every A2(2) plane."""
    from strings4d import niemeier_completion as nc
    orig = nc.find_anti_isometry

    def cached(gk, gn):
        key = (tuple(gk), tuple(gn))
        if key not in _ANTI:
            _ANTI[key] = orig(gk, gn)
        return _ANTI[key]
    nc.find_anti_isometry = cached
    try:
        return GluedModelNiemeier(name, ku, kw, w).g_cubed_even()
    finally:
        nc.find_anti_isometry = orig


def survey_matrix(name: str, w: sp.Matrix, h1_all_d1_three: bool = True) -> dict:
    """det N^w and, per det K' class of A2(2) planes: number of planes, D_1, H1 on the first
    plane, and for D_1 = 3 the number of plane types (planes grouped by the per-component
    norms of their six minimal vectors) on whose first plane H1 holds, out of all types."""
    assert a7.cyclotomic_frame(w) == a7.SIX_A
    _, gf = a7.fixed_sublattice(name, w)
    out = {"det_fixed": int(gf.det()), "classes": {}}
    for d, planes in sorted(plane_classes_fast(name, w).items()):
        d1sq = Fr(15552, d)
        d1 = int(round(float(d1sq) ** 0.5))
        d1 = d1 if d1 * d1 == d1sq else None
        ku, kw = planes[0]
        h1 = _h1(name, ku, kw, w)
        cl = {"planes": len(planes), "d1": d1, "h1": h1}
        if d1 == 3 and h1_all_d1_three:
            types = {}
            for u, v in planes:
                types.setdefault(_plane_type(name, u, v), (u, v))
            cl["types"] = len(types)
            cl["h1_planes"] = sum(_h1(name, u, v, w) for u, v in types.values())
        out["classes"][d] = cl
    return out


def _plane_type(name: str, u: sp.Matrix, v: sp.Matrix) -> tuple:
    """Sorted per-component norms (x 36) of the three vectors u, v, u + v of a plane."""
    from strings4d.rigid_wilson_lines import cartan
    comps = GLUE[name][0]
    norms = []
    for x in (u, v, u + v):
        y0, prof, c0 = a9._f(x)[0], [], 0
        for k, n in comps:
            y = y0[c0:c0 + n]
            prof.append(round(float(y @ a9._f(cartan(k, n)) @ y) * 36))
            c0 += n
        norms.append(tuple(prof))
    return tuple(sorted(norms))


def e_reps_default() -> dict:
    return {n: e_component_elements(n, trials={6: 1500, 7: 3000, 8: 4000}[n]) for n in (6, 7, 8)}


E_LATTICES = ("E8^3", "D16E8", "A17E7", "D10E7^2", "A11D7E6")


def census(names=E_LATTICES, reps: dict | None = None, log=None) -> dict:
    """{(lattice, per-component labels): survey_matrix} over six_a_combinations."""
    reps = reps or e_reps_default()
    res = {}
    for name in names:
        for c in six_a_combinations(name, reps):
            labels = tuple(x[0] for x in c)
            res[(name, labels)] = survey_matrix(name, sp.diag(*[x[1] for x in c]))
            if log:
                log(name, labels, res[(name, labels)])
    return res


def leech_recipe_engines(name: str, labels, reps: dict | None = None) -> list[GenericEngine]:
    """GenericEngine for every D_1 = 3 plane type of the element `labels` of `name` on whose
    first plane H1 holds."""
    reps = reps or e_reps_default()
    combo = [c for c in six_a_combinations(name, reps)
             if tuple(x[0] for x in c) == tuple(labels)][0]
    w = sp.diag(*[x[1] for x in combo])
    vk = combo_kostant(combo)
    out = []
    for d, planes in plane_classes_fast(name, w).items():
        if d != 1728:
            continue
        types = {}
        for u, v in planes:
            types.setdefault(_plane_type(name, u, v), (u, v))
        for u, v in types.values():
            if _h1(name, u, v, w):
                out.append(GenericEngine(name, w, u, v, vk))
    return out


def census_summary(res: dict | None = None) -> dict:
    """The census reduced to: number of elements per lattice, elements with a D_1 = 3 class, and
    those where some D_1 = 3 plane satisfies H1."""
    res = res if res is not None else census()
    out = {"elements": Counter(n for n, _ in res), "d1_three": [], "d1_three_h1": [],
           "three_divides_h1": []}
    for (n, lab), s in sorted(res.items(), key=str):
        for d, cl in s["classes"].items():
            if cl["d1"] == 3:
                out["d1_three"].append((n, lab, d))
                if cl.get("h1_planes", int(cl["h1"])):
                    out["d1_three_h1"].append((n, lab, d))
            if cl["d1"] is not None and cl["d1"] % 3 == 0 and cl["h1"]:
                out["three_divides_h1"].append((n, lab, d, cl["d1"]))
    return out


def _gcd_minors(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """gcd over i < j of the 2x2 minors a_i b_j - a_j b_i, row-wise (integer arrays (m, n))."""
    g = np.zeros(len(a), dtype=np.int64)
    n = a.shape[1]
    for i in range(n):
        for j in range(i + 1, n):
            g = np.gcd(g, a[:, i] * b[:, j] - a[:, j] * b[:, i])
    return g


def plane_classes_fast(name: str, w: sp.Matrix) -> dict[int, list]:
    """front_a9.plane_classes with det K' from det K' = det(F) det(N^w) / g^2, g the gcd of the
    2x2 minors of the pairings (b_i.u, b_i.w) with a basis b_i of N^w (K' = N^w ∩ F^perp is
    dual to the projection of (N^w)* on F^perp, and det of the projection of N^w on F is
    g^2 / det F); primitivity is the gcd of the 2x2 minors of the coordinates of (u, w)."""
    from strings4d.leech import short_vectors
    f, gf = a7.fixed_sublattice(name, w)
    gi = np.array(gf.tolist(), dtype=np.int64)
    detm = int(gf.det())
    vs = np.array([v for v in short_vectors(a7._to_frac(gf), 4.5) if any(v)], dtype=np.int64)
    n4 = vs[np.einsum("ij,jk,ik->i", vs, gi, vs) == 4]
    p4 = n4 @ gi                                   # pairings of each norm-4 vector with the basis
    ip = n4 @ gi @ n4.T
    seen, out = set(), {}
    for i in range(len(n4)):
        js = np.nonzero(ip[i, i + 1:] == -2)[0] + i + 1
        if len(js) == 0:
            continue
        u = np.broadcast_to(n4[i], (len(js), n4.shape[1]))
        prim = _gcd_minors(u, n4[js]) == 1
        g = _gcd_minors(np.broadcast_to(p4[i], (len(js), n4.shape[1])), p4[js])
        for j, ok, gg in zip(js, prim, g, strict=True):
            if not ok:
                continue
            uu, ww = n4[i], n4[j]
            key = frozenset(tuple(int(t) for t in s * x) for x in (uu, ww, uu + ww)
                            for s in (1, -1))
            if key in seen:
                continue
            seen.add(key)
            d = Fr(12 * detm, int(gg) ** 2)
            assert d.denominator == 1
            out.setdefault(int(d), []).append((sp.Matrix([uu.tolist()]) * f,
                                               sp.Matrix([ww.tolist()]) * f))
    return out


def lift_profile(e: a9.ShiftEngine, a) -> tuple[int, tuple]:
    """(net number of 1/6-sector states, sorted ((36 x^2, count) for x^2 < 2)) of one lift, from
    one enumeration of the coset vectors with x^2 <= 2 (in the 1/6 sector every state counts +1
    and its negative -1, so the net states are the norm-2 vectors whose negative is absent)."""
    q, g, gi, qgl = e.pre[1]
    h = a9._f(e.v_root(tuple(a)))[0] @ e.h_map
    y = -1 * (h @ qgl.T) @ gi
    below: Counter = Counter()
    labs = set()
    for c in _short_shifted(g, y, 2.0 + 1e-6):
        z = np.array(c, dtype=float) + y
        n = round(float(z @ g @ z) * 36)
        if n < 72:
            below[n] += 1
        else:
            lab = z @ q @ e.amb * SCALE
            labs.add(tuple(int(round(t)) for t in lab))
    net = sum(1 for lab in labs if tuple(-t for t in lab) not in labs)
    return net, tuple(sorted(below.items()))


def half_class_counts(e: a9.ShiftEngine, a) -> list[int]:
    """max_same_class_half_coords for the lift a (a statement about V only)."""
    v = e.vk_o + np.asarray(a, dtype=float) @ e.kb_o / 6
    kinds = getattr(e, "kinds", None) or [k for k, _ in GLUE[e.name][0]]
    return max_same_class_half_coords(v, e.blocks, kinds)


def e_element(n: int, kinds, seed: int = 0) -> tuple[sp.Matrix, sp.Matrix]:
    """(root-coordinate matrix, Kostant vector) of the product of Coxeter elements of orthogonal
    subsystems of E_n of the given kinds (A1, A2, A5, D4), found with a seeded search. For the
    kinds used in the census hits (3A2 and D4 in E7; 3A2, A2 + D4, D4, 2A2 in E8) the class is
    the only one with its invariants in e_component_elements."""
    rng = np.random.default_rng(seed)
    roots = _e_roots_amb(n)
    s = a9._f(simple_roots_any("E", n))
    pinv = s.T @ np.linalg.inv(s @ s.T)
    for _ in range(200):
        m, vk, used = np.eye(8), np.zeros(8), []
        for kind in kinds:
            p = _find_piece(kind, roots, np.array(used).reshape(-1, 8), rng)
            if p is None:
                break
            m = m @ _coxeter(p)
            vk = vk + _rho_over_h(p, kind)
            used += p
        else:
            wr = np.rint(s @ m @ pinv).astype(int)
            vr = sp.Matrix([[sp.Rational(round(t * 72), 72) for t in vk @ pinv]])
            return sp.Matrix(wr.tolist()), vr
    raise ValueError("no such subsystem found")


# The three D_1 = 3, H1 elements of the census (R1524), as (lattice, per-component pieces):
# A/D components by signed cycle type, E components by Coxeter pieces.
LEECH_RECIPE_E = {
    "D10E7^2/a": ("D10E7^2", [("p1", "p1", "p1", "p3", "n1", "n3"), ("A2", "A2", "A2"), ("D4",)]),
    "E8^3/a": ("E8^3", [("A2", "A2", "A2"), ("A2", "D4"), ("D4",)]),
    "E8^3/b": ("E8^3", [("A2", "D4"), ("A2", "D4"), ("A2", "A2")]),
}


def leech_recipe_engine(key: str) -> GenericEngine:
    """GenericEngine on the (unique) D_1 = 3 plane type with H1 of a LEECH_RECIPE_E element."""
    name, pieces = LEECH_RECIPE_E[key]
    blocks, vks = [], []
    for (kind, n), p in zip(GLUE[name][0], pieces, strict=True):
        if kind == "E":
            m, v = e_element(n, p)
        else:
            m, v = _block(kind, n, p, None), _ad_kostant(kind, n, p)
        blocks.append(m)
        vks.append(v)
    w = sp.diag(*blocks)
    vk = sp.Matrix.hstack(*vks)
    types = {}
    for u, v in plane_classes_fast(name, w)[1728]:
        types.setdefault(_plane_type(name, u, v), (u, v))
    good = [(u, v) for u, v in types.values() if _h1(name, u, v, w)]
    assert len(good) == 1
    return GenericEngine(name, w, good[0][0], good[0][1], vk)
