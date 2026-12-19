"""Front B-43: the 3^3 family pattern derived from D_1 = 3, and the four Eisenstein lines of the
fixed lattice (spacetime plane + three family lines).

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-43.md (R2080-R2089). Issue #606.
Removes the assumption of front-b-41 (R2020: the 3^3 pattern was observed, not derived).

1. Gauge lattice (R2080). Gamma is even unimodular and I = Gamma^g is purely left-moving (the
   Z6-II right twist fixes no vector), so the projection of Gamma on I (x) R is I* and
   sum_k g^k gamma = 6 p_I(gamma) lies in I: 6 I* is in I. NSV gives D_1^2 det I = 15552, so
   D_1 = 3 <=> det I = 1728 = 2^6 3^3; with exponent 6 and rank 6 the discriminant group is
   (Z/2)^6 + (Z/3)^3, hence I = I'(2) with I' integral of det 27. H1 (x . g^3 x even) makes the
   2-torsion values integral, so I' is even. Milgram fixes the 3-adic form, and the genus of A2^3
   has one class (2-neighbour closure; paper: glue to E6^3, only N(E8^3) fits). So I = A2(2)^3.
2. Families (R2081). (1/6) I / I* = (Z/3)^3: every shift has order 1 or 3 modulo I* (no order 2
   or 6 at all). Level matching 3 h^2 in Z holds exactly on the classes with 0 or 3 non-zero
   entries; the 8 order-3 classes (+-1, +-1, +-1) are the chiral ones and each carries exactly
   3 x 3 x 3 = 27 vectors of norm 1/3: the 3^3 pattern, now a theorem.
3. The four planes (R2083-R2085). The fixed lattice S = N^w contains K + L1 + L2 + L3 = A2(2)^4
   with index 4 D_L; the 2-part of the glue is the graph of a map from disc_2(K) = F4 into the
   three lines. Three glue types: repetition (all words of weight 4: S = A2 x D4 = D4 x Z[omega],
   the Leech 6A lattice, no roots), one-line (all of weight 2, 12 roots) and mixed (4 roots).
   The plane permutations realised by O(S) are S4, (pair) x (pair), or less; D_1 with a plane P as
   spacetime plane is 3 |H_P| (H_P the glue words vanishing on P).
"""

from __future__ import annotations

import itertools
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

A2 = sp.Matrix([[2, -1], [-1, 2]])
A2_2 = 2 * A2
D4 = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
NSV_15552 = 15552            # D_1^2 det I for the 6A shape with the Z6-II right twist (R1490)


def a2_2_cubed() -> sp.Matrix:
    return sp.diag(A2_2, A2_2, A2_2)


# ================================================================ 1. the gauge lattice


def smith(gram: sp.Matrix) -> list[int]:
    """Invariant factors of an integral Gram matrix: the discriminant group I*/I."""
    from sympy.matrices.normalforms import smith_normal_form
    s = smith_normal_form(sp.Matrix(gram), domain=sp.ZZ)
    return sorted(abs(int(s[i, i])) for i in range(s.rows))


def six_dual_in_lattice(gram: sp.Matrix) -> bool:
    """6 I* is in I: 6 G^{-1} is integral."""
    return all(x.is_integer for x in 6 * sp.Matrix(gram).inv())


def half_is_even(gram: sp.Matrix) -> bool:
    """I = I'(2) with I' even: every entry of G even and every diagonal entry divisible by 4."""
    g = sp.Matrix(gram)
    return all(x % 2 == 0 for x in g) and all(g[i, i] % 4 == 0 for i in range(g.rows))


def det_from_d1(d1: int) -> Fr:
    return Fr(NSV_15552, d1 * d1)


def gauss_signature_mod8(diag3: tuple[int, ...]) -> int:
    """Signature mod 8 of a 3-elementary quadratic form sum a_i x_i^2 / 3 (q values a/3 mod 1):
    each a = 1 (the A2 class) contributes 2 and each a = 2 contributes 6 (Milgram)."""
    return sum(2 if a == 1 else 6 for a in diag3) % 8


def three_adic_forms(rank: int = 3, signature: int = 6) -> set[int]:
    """Determinant classes (prod a_i mod 3, i.e. the isometry class of the form on F_3^rank) of
    the diagonal 3-elementary forms with the given Milgram signature. A single class means the
    discriminant form, hence (Nikulin) the genus of an even lattice, is fixed."""
    out = set()
    for a in itertools.product((1, 2), repeat=rank):
        if gauss_signature_mod8(a) == signature % 8:
            out.add(int(np.prod(a)) % 3)
    return out


def _vecs_of_norm(gram: sp.Matrix, norm: int) -> list[tuple]:
    from strings4d.leech import short_vectors
    gq = [[Fr(int(x)) for x in row] for row in sp.Matrix(gram).tolist()]
    g = sp.Matrix(gram)
    return [tuple(v) for v in short_vectors(gq, norm + 0.5)
            if any(v) and (sp.Matrix([v]) * g * sp.Matrix(v))[0] == norm]


def is_a2_cubed_like(gram: sp.Matrix, root_norm: int = 2) -> bool:
    """The vectors of norm `root_norm` number 18, fall into three mutually orthogonal groups of 6
    (A2 root systems) and span a sublattice of full determinant: the lattice is A2^3 scaled so
    that its roots have norm root_norm (A2(2)^3 for root_norm = 4)."""
    g = sp.Matrix(gram)
    vs = _vecs_of_norm(g, root_norm)
    if len(vs) != 18:
        return False
    groups: list[list] = []
    for v in vs:
        mv = sp.Matrix([v])
        for gr in groups:
            if (mv * g * sp.Matrix(gr[0]))[0] != 0:
                gr.append(v)
                break
        else:
            groups.append([v])
    if sorted(len(x) for x in groups) != [6, 6, 6]:
        return False
    span = sp.Matrix([list(v) for v in vs])
    from sympy.matrices.normalforms import smith_normal_form
    s = smith_normal_form(span, domain=sp.ZZ)
    index = int(sp.prod([s[i, i] for i in range(g.rows)]))
    return index == 1


def even_two_neighbours(gram: sp.Matrix) -> list[sp.Matrix]:
    """Gram matrices of the even 2-neighbours L_v = {x : x.v even} + Z v/2 (v in L - 2L,
    v^2 = 0 mod 8) of an even lattice of odd determinant, one per isotropic class of L/2L.
    For odd determinant they stay in the genus, and their closure is the whole genus."""
    from strings4d.leech import _int_row_reduce
    g = sp.Matrix(gram)
    n = g.rows
    eye = sp.eye(n)
    out = []
    for c in itertools.product(range(2), repeat=n):
        if not any(c):
            continue
        v = sp.Matrix([c])
        nv = (v * g * v.T)[0]
        if nv % 4:
            continue
        if nv % 8:
            k = next((i for i in range(n) if (v * g * eye.row(i).T)[0] % 2), None)
            if k is None:
                continue
            v = v + 2 * eye.row(k)
        gens = [eye.row(i) for i in range(n)]
        lin = [int((eye.row(i) * g * v.T)[0]) % 2 for i in range(n)]
        piv = lin.index(1)
        rows = [2 * eye.row(i) if i == piv else
                (eye.row(i) - eye.row(piv) if lin[i] else gens[i]) for i in range(n)]
        rows.append(v / 2)
        mat = np.array([[int(2 * x) for x in r] for r in rows], dtype=object)
        h, _, r = _int_row_reduce(mat)
        b = sp.Matrix(h[:r]) / 2
        gb = b * g * b.T
        assert gb.det() == g.det()
        assert all(x.is_integer for x in gb) and all(gb[i, i] % 2 == 0 for i in range(n))
        out.append(gb)
    return out


def genus_a2_cubed_closed() -> tuple[int, bool]:
    """(number of even 2-neighbours of A2^3, all of them isometric to A2^3)."""
    nb = even_two_neighbours(sp.diag(A2, A2, A2))
    return len(nb), all(is_a2_cubed_like(x) for x in nb)


# ================================================================ 2. shifts and families


def shift_classes(gram: sp.Matrix | None = None) -> dict:
    """For h = a . b / 6 (a in (Z/6)^6, b a basis of I = A2(2)^3): {(order of h mod I*,
    level matched 3 h^2 in Z): number of a}. Order n: n a G = 0 mod 6."""
    g = np.array((gram if gram is not None else a2_2_cubed()).tolist(), dtype=np.int64)
    a = np.array(list(itertools.product(range(6), repeat=6)), dtype=np.int64)
    ag = a @ g
    quad = np.einsum("ij,ij->i", ag, a)
    out: dict = {}
    for n in (1, 2, 3, 6):
        is_n = np.all((n * ag) % 6 == 0, axis=1)
        for d in (1, 2, 3):
            if d < n and n % d == 0:
                is_n &= ~np.all((d * ag) % 6 == 0, axis=1)
        for lm in (True, False):
            sel = is_n & ((quad % 12 == 0) == lm)
            if sel.any():
                out[(n, lm)] = int(sel.sum())
    return out


def families_of_shift(a: tuple, gram: sp.Matrix | None = None) -> list[tuple]:
    """Vectors of I* + h of norm 1/3 (dual coordinates)."""
    from strings4d.z6ii_chirality import shifted_vectors
    g = gram if gram is not None else a2_2_cubed()
    h = sp.Matrix([list(a)]) * g / 6
    return [tuple(c) for c, nn in shifted_vectors(g.inv(), h, sp.Rational(1, 3))
            if nn == sp.Rational(1, 3)]


def chiral_shift_summary(gram: sp.Matrix | None = None) -> dict:
    """For every level-matched shift of order 3: its (Z/3)^3 class pattern (number of non-zero
    entries), the number of family charges and whether they have the 3^3 pattern."""
    from strings4d import front_b41 as f41
    g = gram if gram is not None else a2_2_cubed()
    gi = np.array(g.tolist(), dtype=np.int64)
    out: dict = {}
    for a in itertools.product(range(6), repeat=6):
        av = np.array(a, dtype=np.int64)
        ag = av @ gi
        if np.all(ag % 6 == 0) or int(ag @ av) % 12:
            continue
        cls = tuple(np.any((ag[2 * k:2 * k + 2] * 1) % 6 != 0) for k in range(3))
        key = sum(cls)
        if key in out:
            continue
        fam = families_of_shift(a, g)
        out[int(key)] = (len(fam), len(fam) == 27 and f41.Lines(fam, g.tolist()).is_pattern())
    return out


# ================================================================ 3. the four planes of S


def glue_group(coeffs: sp.Matrix) -> list[tuple]:
    """The group S / (P1 + ... + P4) as tuples of 8 rationals mod 1 (coefficients of the generators
    of S on the plane bases)."""
    gens = [tuple(sp.Rational(x) % 1 for x in coeffs.row(i)) for i in range(coeffs.rows)]
    grp = {tuple([sp.Integer(0)] * coeffs.cols)}
    frontier = list(grp)
    while frontier:
        new = []
        for g in frontier:
            for h in gens:
                s = tuple((x + y) % 1 for x, y in zip(g, h, strict=True))
                if s not in grp:
                    grp.add(s)
                    new.append(s)
        frontier = new
    return sorted(grp)


def support(word: tuple) -> tuple[int, ...]:
    return tuple(int(any(x != 0 for x in word[2 * i:2 * i + 2])) for i in range(len(word) // 2))


def two_part(word: tuple) -> tuple:
    return tuple((3 * x) % 1 for x in word)


def glue_type(words: list[tuple]) -> str:
    """'repetition' (every non-zero 2-part word has weight 4), 'one-line' (all weight 2) or
    'mixed', from the 2-parts of the glue words."""
    w2 = {support(two_part(w)) for w in words} - {(0, 0, 0, 0)}
    weights = sorted({sum(s) for s in w2})
    return {(4,): "repetition", (2,): "one-line"}.get(tuple(weights), "mixed")


def d1_with_plane(words: list[tuple], plane: int) -> int:
    """D_1 if plane `plane` were the spacetime plane: 3 |H_P|, H_P = words vanishing on it
    (det of the other three planes' saturation is 1728 / |H_P|^2; D_1^2 det = 15552)."""
    return 3 * sum(1 for w in words if not support(w)[plane])


# automorphisms of A2(2) in a basis (u, v) with u.u = v.v = 4, u.v = -2 (rows = images)
_ROT = sp.Matrix([[0, 1], [-1, -1]])
_REF = sp.Matrix([[0, 1], [1, 0]])


def aut_a2() -> list[sp.Matrix]:
    """The 12 automorphisms of the hexagonal lattice (row action on coefficients)."""
    out = []
    for k in range(3):
        for r in (sp.eye(2), _REF):
            for s in (1, -1):
                out.append(s * r * _ROT ** k)
    assert len({tuple(m) for m in out}) == 12
    assert all(m * A2 * m.T == A2 for m in out)
    return out


def _int_words(words: list[tuple]) -> list[tuple[int, ...]]:
    return [tuple(int(6 * x) % 6 for x in w) for w in words]


def plane_permutations(words: list[tuple]) -> list[tuple[int, ...]]:
    """Permutations pi of the four planes realised by isometries of S that permute them: some
    (a_1, ..., a_4) in Aut(A2(2))^4 with x -> (x_{pi(i)} a_i)_i mapping the glue group onto
    itself. Such an isometry preserves P1 + ... + P4, so this is exactly the image in S4 of the
    subgroup of O(S) permuting the four planes. Backtracking over the planes (partial images
    must match the projections of the glue group)."""
    auts = [[[int(x) for x in m.row(r)] for r in range(2)] for m in aut_a2()]
    iw = _int_words(words)
    target = set(iw)

    def act(c, a):
        return ((c[0] * a[0][0] + c[1] * a[1][0]) % 6, (c[0] * a[0][1] + c[1] * a[1][1]) % 6)

    def proj(ws, k):
        return {w[:2 * k] for w in ws}

    real = []
    for perm in itertools.permutations(range(4)):
        def search(k, partial, perm=perm):
            if k == 4:
                return {tuple(p) for p in partial} == target
            src = perm[k]
            for a in auts:
                new = [p + act((w[2 * src], w[2 * src + 1]), a) for p, w in zip(partial, iw,
                                                                             strict=True)]
                if proj([tuple(x) for x in new], k + 1) == proj(target, k + 1) and \
                        search(k + 1, new):
                    return True
            return False
        if search(0, [() for _ in iw]):
            real.append(perm)
    return real


def eisenstein_orientations(words: list[tuple]) -> list[tuple[int, ...]]:
    """Orientations (e_1, ..., e_4) in {1, 2}^4 (rotation by 120 degrees or its inverse on each
    plane) for which the block rotation preserves S: the Z[omega]-structures in which the four
    planes are Z[omega]-lines."""
    target = set(words)
    out = []
    for e in itertools.product((1, 2), repeat=4):
        img = set()
        for w in words:
            parts = []
            for i in range(4):
                x = sp.Matrix([[w[2 * i], w[2 * i + 1]]]) * _ROT ** e[i]
                parts += [x[0] % 1, x[1] % 1]
            img.add(tuple(parts))
        if img == target:
            out.append(e)
    return out


def a2_tensor_d4() -> sp.Matrix:
    """Gram of A2 x D4 = D4 x Z[omega] (rank 8, det 3^4 4^2 = 1296), the 6A-fixed Leech lattice."""
    return sp.Matrix(np.kron(np.array(A2.tolist()), np.array(D4.tolist())).tolist())


def a2_tensor_frame_glue() -> list[tuple]:
    """The glue of A2 x D4 over A2 x A1^4 (the Z[omega]-span of the D4 frame
    e1 + e2, e1 - e2, e3 + e4, e3 - e4), in the format of glue_group."""
    # D4 in coordinates; frame roots r_i, D4 generated by the frame and (e1 + e3) = (r1+r2+r3+r4)/2
    frame = sp.Matrix([[1, 1, 0, 0], [1, -1, 0, 0], [0, 0, 1, 1], [0, 0, 1, -1]])
    d4 = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
    c = d4 * frame.inv()                     # D4 basis on the frame (rational)
    # tensor with A2: coefficient of (a2 basis j) x (D4 basis i) on (a2 basis j) x (frame k)
    rows = []
    for i in range(4):
        for j in range(2):
            row = [sp.Integer(0)] * 8
            for k in range(4):
                row[2 * k + j] = c[i, k]
            rows.append(row)
    return glue_group(sp.Matrix(rows))


# ================================================================ 4. model data


def ambient(m):
    """(basis rows, Gram form, element rows = images) of the left lattice N of a glued model."""
    from strings4d.leech import _perm_matrix, leech_basis
    from strings4d.leech_plane import ELEMENT_6A
    from strings4d.niemeier_glue import niemeier
    if hasattr(m, "element"):
        basis, form = niemeier(m.name)
        return sp.Matrix(basis), sp.Matrix(form), sp.Matrix(m.element)
    return (sp.Matrix(leech_basis().tolist()), sp.eye(24) / 8,
            sp.Matrix(_perm_matrix(ELEMENT_6A).tolist()))


def fixed_lattice(m) -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows in ambient coordinates, Gram) of S = N^w."""
    from strings4d.leech import _int_row_reduce
    b, f, e = ambient(m)
    den = sp.ilcm(*[sp.Rational(x).q for x in b])
    mm = np.array([[int(x) for x in r] for r in ((b * e - b) * den).tolist()], dtype=object)
    _, u, r = _int_row_reduce(mm)
    s = sp.Matrix(u[r:]) * b
    return s, s * f * s.T


def planes(m) -> list[sp.Matrix]:
    """[K, L1, L2, L3]: 2 x 24 ambient bases with Gram [[4, -2], [-2, 4]] (the lines are the planes
    spanned by the 18 norm-4 vectors of I, grouped by non-orthogonality)."""
    from strings4d import z6ii_chirality as zc
    b1, g1 = zc.invariant_basis(m, 1)
    ib = b1[:, :24]
    _, f, _ = ambient(m)
    v4 = [sp.Matrix([v]) for v in _vecs_of_norm(g1, 4)]
    lines: list[list] = []
    for v in v4:
        for ln in lines:
            if (v * g1 * ln[0].T)[0] != 0:
                ln.append(v)
                break
        else:
            lines.append([v])
    out = [sp.Matrix.vstack(m.ku, m.kw)]
    for ln in lines:
        a = ln[0]
        b = next(x for x in ln if (a * g1 * x.T)[0] == -2)
        out.append(sp.Matrix.vstack(a * ib, b * ib))
    fixed = []
    for p in out:
        u, v = p.row(0), p.row(1)
        if (u * f * v.T)[0] > 0:
            v = -v
        fixed.append(sp.Matrix.vstack(u, v))
    return fixed


def model_glue(m) -> dict:
    """Glue data of S over K + L1 + L2 + L3 for a model."""
    s, gs = fixed_lattice(m)
    _, f, _ = ambient(m)
    p = sp.Matrix.vstack(*planes(m))
    gp = p * f * p.T
    coeffs = s * f * p.T * gp.inv()
    words = glue_group(coeffs)
    return {"det_S": gs.det(), "det_planes": gp.det(), "index": len(words), "words": words,
            "type": glue_type(words), "roots_S": len(_vecs_of_norm(gs, 2)),
            "norm4_S": len(_vecs_of_norm(gs, 4))}


# ================================================================ 5. swapping spacetime and a line


def plane_model(m, plane: int):
    """The glued model of m rebuilt with plane `plane` of planes(m) (0 = K, 1-3 = the lines) as
    the spacetime plane: same lattice N, same twist w, same right-moving side."""
    from strings4d.leech import _int_row_reduce
    from strings4d.leech_plane import GluedModel, find_anti_isometry, right_lattice

    basis, form, element = ambient(m)
    p = planes(m)[plane]
    ku, kw = p.row(0), p.row(1)

    class PlaneModel(GluedModel):
        def __init__(self):
            self.element, self.left_form = element, form
            self.ku, self.kw = ku, kw
            kb = sp.Matrix.vstack(ku, kw)
            self.gk = kb * form * kb.T
            assert self.gk == sp.Matrix([[4, -2], [-2, 4]])
            self.gn, self.theta = right_lattice()
            self.chi = find_anti_isometry(self.gk, self.gn)
            gki = self.gk.inv()
            gens = []
            for i in range(24):
                lam = basis.row(i)
                c = (lam * form * kb.T) * gki
                cd = c * self.gk
                y = sum((cd[j] * self.chi[j] for j in range(2)), sp.zeros(1, 6))
                gens.append(list(lam - c * kb) + list(y))
            for j in range(6):
                gens.append([0] * 24 + list(sp.eye(6).row(j)))
            den = sp.ilcm(*[sp.Rational(x).q for row in gens for x in row])
            h, _, r = _int_row_reduce(
                np.array([[int(x * den) for x in row] for row in gens], dtype=object))
            assert r == 28
            self.coords = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in h[:r]])
            self.form = sp.diag(form, -self.gn)
            self.gram = self.coords * self.form * self.coords.T

        def action(self, k: int = 1) -> sp.Matrix:
            return sp.diag(self.element ** k, self.theta ** k)

    return PlaneModel()


def plane_model_summary(pm) -> dict:
    """H1, det I, (D_1^2, D_2^2, D_3^2), number of admissible shifts, invariant factors of I."""
    from strings4d import leech_plane as lp
    from strings4d import z6ii_chirality as zc
    _, g1 = zc.invariant_basis(pm, 1)
    return {"H1": pm.g_cubed_even(), "det_I": g1.det(),
            "D2": tuple(lp.nsv_degeneracy(pm, k) for k in (1, 2, 3)),
            "admissible": len(zc.admissible_shifts(pm)), "smith": smith(g1),
            "a2_2_cubed": g1.det() == 1728 and is_a2_cubed_like(g1, 4)}


def spectrum_invariant(pm) -> tuple:
    """Basis-free summary of the exact-engine massless spectrum in the first chiral coset:
    sorted (sector, helicity, charge norm, multiplicity), with the number of chiral cosets."""
    from collections import Counter

    from strings4d import front_a3 as fa
    from strings4d import front_b25 as f25
    cs = f25.chiral_shifts(pm)
    orb = f25.orbifold(pm, sorted(cs.values())[0], "Z6-II")
    spec = fa.spectrum(orb)
    gi = sp.Matrix(orb.I.G.tolist()).inv()
    inv: Counter = Counter()
    for k, st in spec.items():
        for (ch, r, _), n in st.items():
            c = sp.Matrix([[sp.Rational(str(t)) for t in ch]])
            inv[(k, str(r[0]), str((c * gi * c.T)[0]))] += n
    return len(cs), tuple(sorted(inv.items()))


# ================================================================ 6. explicit symmetries


def aut_d4_orthonormal() -> list[sp.Matrix]:
    """Aut(D4) = W(F4), order 1152, as orthonormal row-action matrices (generated by a
    transposition, a 4-cycle, a sign change and the Hadamard matrix / 2)."""
    h = sp.Matrix([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]) / 2
    gens = [sp.Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]),
            sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0]]),
            sp.diag(-1, 1, 1, 1), h]
    grp = {tuple(sp.eye(4)): sp.eye(4)}
    frontier = [sp.eye(4)]
    while frontier:
        new = []
        for g in frontier:
            for x in gens:
                y = g * x
                if tuple(y) not in grp:
                    grp[tuple(y)] = y
                    new.append(y)
        frontier = new
    return list(grp.values())


_D4_REPS = (sp.Matrix([[0, 0, 0, 0]]), sp.Matrix([[1, 0, 0, 0]]),
            sp.Matrix([[1, 1, 1, 1]]) / 2, sp.Matrix([[1, 1, 1, -1]]) / 2)   # 0, v, s, c


def d4_class(y: sp.Matrix) -> int:
    for i, r in enumerate(_D4_REPS):
        d = y - r
        if all(x.is_integer for x in d) and sum(d) % 2 == 0:
            return i
    raise ValueError(y)


def d4_6_plane_symmetries(no_triality: bool = False) -> dict:
    """{permutation of (K, L1, L2, L3): sigma} with sigma an automorphism of N(D4^6) commuting
    with w (checked exactly: form, lattice, sigma w = w sigma) that maps the four planes (the
    w-fixed planes of the D4 components 0-3) as the permutation says. Search: component
    permutations preserving {0-3} and {4, 5}, dressed per component by elements of the
    centraliser of w's block in Aut(D4); only their action on D4*/D4 = F4 matters for the
    hexacode glue, so the search runs over the (at most 6) induced actions per component.
    no_triality: only dressings fixing the vector class v of D4*/D4 (elements of W(B4), no
    triality)."""
    from collections import defaultdict

    from strings4d import front_a7 as a7
    from strings4d.niemeier_completion import simple_roots_orthonormal
    from strings4d.niemeier_glue import niemeier

    r = simple_roots_orthonormal("D", 4)
    ri = r.inv()
    autr = [r * a * ri for a in aut_d4_orthonormal()]
    el = a7.d4_6_element()
    blocks = [el[4 * i:4 * i + 4, 4 * i:4 * i + 4] for i in range(6)]
    basis, form = niemeier("D4^6")
    gi = (basis * form * basis.T).inv()

    def induced(a):
        m = ri * a * r
        return tuple(d4_class(x * m) for x in _D4_REPS)

    cents = []
    for i in range(6):
        by = defaultdict(list)
        for a in autr:
            if a * blocks[i] == blocks[i] * a:
                ind = induced(a)
                if not no_triality or ind[1] == 1:
                    by[ind].append(a)
        cents.append(by)
    rows = [tuple(d4_class(basis.row(k)[0, 4 * c:4 * c + 4] * r) for c in range(6))
            for k in range(24)]

    def add(i, j):
        return d4_class(_D4_REPS[i] + _D4_REPS[j])
    code = {(0,) * 6}
    frontier = list(code)
    while frontier:
        new = []
        for c in frontier:
            for g in rows:
                x = tuple(add(a, b) for a, b in zip(c, g, strict=True))
                if x not in code:
                    code.add(x)
                    new.append(x)
        frontier = new
    words = np.array(sorted(code))
    weights = 4 ** np.arange(6)
    target = np.sort(words @ weights)
    keys = [list(c) for c in cents]
    found = {}
    for perm4 in itertools.permutations(range(4)):
        for p45 in ((4, 5), (5, 4)):
            perm = perm4 + p45
            if any(blocks[i] != blocks[perm[i]] for i in range(6)):
                continue
            choice = np.array(list(itertools.product(*[range(len(k)) for k in keys])))
            img = np.zeros((len(choice), len(words)), dtype=np.int64)
            for i in range(6):
                maps = np.array(keys[i])
                img += maps[choice[:, i]][:, words[:, i]] * 4 ** perm[i]
            img.sort(axis=1)
            ok = np.where(np.all(img == target, axis=1))[0]
            if not len(ok):
                continue
            ch = choice[ok[0]]
            sig = sp.zeros(24, 24)
            for i in range(6):
                j = perm[i]
                sig[4 * i:4 * i + 4, 4 * j:4 * j + 4] = cents[i][keys[i][ch[i]]][0]
            assert sig * form * sig.T == form
            assert all(x.is_integer for x in basis * sig * form * basis.T * gi)
            assert sig * el == el * sig
            found[perm4] = sig
            break
    return found


def _closure_mod2(gens: list[tuple]) -> set[tuple]:
    code = {(0,) * len(gens[0])}
    frontier = list(code)
    while frontier:
        new = []
        for c in frontier:
            for g in gens:
                x = tuple((a + b) % 2 for a, b in zip(c, g, strict=True))
                if x not in code:
                    code.add(x)
                    new.append(x)
        frontier = new
    return code


def _cycles(w) -> list[list[int]]:
    cycles, seen = [], set()
    for i in range(len(w)):
        if i in seen:
            continue
        c, j = [i], w[i]
        seen.add(i)
        while j != i:
            c.append(j)
            seen.add(j)
            j = w[j]
        cycles.append(c)
    return cycles


def _monomial_plane_images(w, code_gens, code, sign_words, pl) -> set[tuple]:
    """Plane permutations induced by eps pi (pi a coordinate permutation commuting with w that
    preserves the binary code, eps a sign vector from sign_words); None = image outside the
    frame."""
    cycles = _cycles(w)
    by_len: dict = {}
    for c in cycles:
        by_len.setdefault(len(c), []).append(c)
    groups = list(by_len.items())
    opts = [[(o, s) for o in itertools.permutations(range(len(cs)))
             for s in itertools.product(range(n), repeat=len(cs))] for n, cs in groups]

    def preserves(p):
        for g in code_gens:
            img = [0] * 24
            for i in range(24):
                img[p[i]] = g[i]
            if tuple(img) not in code:
                return False
        return True

    cent = []
    for combo in itertools.product(*opts):
        p = [0] * 24
        for (order, shifts), (n, cs) in zip(combo, groups, strict=True):
            for a, b in enumerate(order):
                for k in range(n):
                    p[cs[a][k]] = cs[b][(k + shifts[a]) % n]
        if preserves(p):
            cent.append(p)
    pl = [np.array(x.tolist(), dtype=object) for x in pl]
    out = set()
    for p in cent:
        for c in sign_words:
            images = []
            for a in pl:
                b = np.zeros_like(a)
                for i in range(24):
                    b[:, p[i]] = -a[:, i] if c[i] else a[:, i]
                images.append(next((j for j in range(4) if sp.Matrix(
                    np.vstack([b, pl[j]]).tolist()).rank() == 2), None))
            out.add(tuple(images))
    return out


def leech_monomial_plane_images() -> set[tuple]:
    """Plane permutations (of K, L1, L2, L3 of the Leech model) induced by the monomial
    automorphisms eps_c pi of Leech commuting with w: pi in the centraliser of w in M24 (the
    permutations commuting with w that preserve the Golay code, 24 of them), c one of the 16
    w-invariant Golay words."""
    from strings4d import front_b12 as f12
    from strings4d.leech import ELEMENT_6A, golay_basis

    w = ELEMENT_6A
    gb = [tuple(int(x) % 2 for x in row) for row in golay_basis()]
    code = _closure_mod2(gb)
    inv_words = [c for c in code if all(c[i] == c[w[i]] for i in range(24))]
    return _monomial_plane_images(w, gb, code, inv_words,
                                  planes(f12.leech_model(f12.CHIRAL)))


def m24_plane_images() -> set[tuple]:
    """The same for the M24 model on N(A1^24), where Aut(N) = 2^24 : M24 is entirely monomial
    (root coordinates, one per A1): the full centraliser of w (24 permutations x 2^8 signs
    constant on the w-cycles)."""
    from strings4d import front_b37 as f37
    from strings4d.niemeier_glue import niemeier

    e = f37.a1_element(f37.M24_6A)
    w = [next(j for j in range(24) if e[i, j] != 0) for i in range(24)]
    basis, _ = niemeier("A1^24")
    gens = [tuple(int(2 * x) % 2 for x in basis.row(r)) for r in range(24)]
    code = _closure_mod2(gens)
    cycles = _cycles(w)
    signs = []
    for bits in itertools.product((0, 1), repeat=len(cycles)):
        c = [0] * 24
        for b, cyc in zip(bits, cycles, strict=True):
            for i in cyc:
                c[i] = b
        signs.append(tuple(c))
    return _monomial_plane_images(w, gens, code, signs, planes(f37.a1_model()))



def untwisted_root_planes(m) -> set[tuple]:
    """For every massless untwisted root of a Niemeier model (orthogonal to K): (orbit length,
    squared norms of its projections on K, L1, L2, L3). In the M24 model the SU(2)_L and SU(2)_R
    roots project on L2 and L3, so L1 (the line glued to K) is the flavour line."""
    from strings4d.niemeier_completion import massless_untwisted_roots
    _, form, _ = ambient(m)
    pl = planes(m)
    out = set()
    for a, d in massless_untwisted_roots(m):
        a = a if isinstance(a, sp.MatrixBase) else sp.Matrix([list(a)])
        comps = []
        for p in pl:
            gp = p * form * p.T
            c = a * form * p.T * gp.inv()
            comps.append((c * gp * c.T)[0])
        out.add((d, tuple(comps)))
    return out

__all__ = ["A2", "A2_2", "D4", "NSV_15552", "a2_2_cubed", "a2_tensor_d4", "a2_tensor_frame_glue",
           "ambient", "aut_a2", "aut_d4_orthonormal", "chiral_shift_summary", "d1_with_plane",
           "d4_6_plane_symmetries", "d4_class", "det_from_d1", "eisenstein_orientations",
           "even_two_neighbours", "families_of_shift", "fixed_lattice", "gauss_signature_mod8",
           "genus_a2_cubed_closed", "glue_group", "glue_type", "half_is_even", "is_a2_cubed_like",
           "leech_monomial_plane_images", "m24_plane_images", "model_glue", "plane_model",
           "plane_model_summary",
           "plane_permutations", "planes", "shift_classes", "six_dual_in_lattice", "smith",
           "spectrum_invariant", "support", "three_adic_forms", "two_part",
           "untwisted_root_planes"]
