"""Front B-41: shared triality, forced B - L / Y and equal levels from the 3^3 pattern alone.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-41.md (R2020-R2029). Issue #606.
Generalises front_b40 (R2002-R2004, the M24 model) to every rank-24 lattice with a 6A-shaped
twist, a rootless A2(2) plane, D_1 = 3, H1 and Z6-II whose 27 family charges have the 3^3 pattern
(q = u1 + u2 + u3, u_i one of three weights of norm 1/9 in mutually orthogonal planes P_i).

1. Line lattice (R2020). The one-line differences u - u' are differences of family charges, so
   they lie in I*; they span R = R1 + R2 + R3, each R_i an A2 root lattice with roots of norm 1/3
   (det 3 / 36 = 1/12). det R = 1/1728 = det I* when D_1 = 3 (D_1^2 det I = 15552), hence
   I* = R and I = R* = A2(2)^3: the gauge lattice is three copies of the spacetime plane lattice.
2. Shared triality (R2021). Sector k has charges in I* + k h with h = any family charge, so the
   projection on P_i lies in R_i + k u_i: line triality k mod 3 on every line. For any charge Z
   integral on I*, Z = k Z(h) mod 1 in sector k and 3 Z(h) is an integer.
3. Forced B - L and Y (R2022), two readings. Commuting with SU(2) on line 1 and line 2 (and with
   the flavour or colour line 3) leaves Z = b1 t1 + b2 t2 (t_i the lambda_8 of line i): two
   unknowns, fixed by two assignments. Lepton reading (line 3 = flavour): B - L = (t2 - t1)/3,
   Y = T3_R + (t2 - t1)/6, all charges integral. Colour reading (line 3 = SU(3)_C):
   B - L = -(t1 + t2)/3, Y = T3_R - (t1 + t2)/6, Q = 2 k / 3 mod 1 in sector k (the Standard
   Model correlation; no fractionally charged colour singlet, massive or massless).
4. Equal levels (R2023). Every root acting on the families is a one-line root (R2006), norm 1/3,
   level 2 / c^2 = 6: k_2 = k_3 = 6 forced; k_Y = 10 in both readings, k_Y / k_2 = 5/3 for any
   scale of the lines.
5. Couplings (R2024). One-loop running with measured couplings; alpha_string = 6 alpha_U;
   Kaplunovsky's string scale; massless representations allowed at level 6.
6. Model checks (R2025-R2026): the line lattice and triality on the M24, N(D4^6), N(A2^12) (both
   classes) and Leech models, and the frame count in the abelian ones.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction as Fr

import sympy as sp

# ================================================================ abstract 3^3 configuration

A2 = sp.Matrix([[2, -1], [-1, 2]])
WEIGHTS = ((1, 0), (0, 1), (-1, -1))          # the three weights of a line (coordinates)


def config_gram(scale=1) -> sp.Matrix:
    """Gram of the 6-dim space P1 + P2 + P3: each line A2 / 18 (weights of norm 1/9) times
    `scale` (any positive number; the forced charges and level ratios do not depend on it)."""
    g = A2 * sp.nsimplify(scale) / 18
    return sp.diag(g, g, g)


def family(a: int, b: int, c: int) -> sp.Matrix:
    """The family charge u1[a] + u2[b] + u3[c] as a row vector."""
    return sp.Matrix([[*WEIGHTS[a], *WEIGHTS[b], *WEIGHTS[c]]])


def line_root(line: int, a: int, b: int) -> sp.Matrix:
    """The one-line root u_line[a] - u_line[b]."""
    v = [0] * 6
    for j in range(2):
        v[2 * line + j] = WEIGHTS[a][j] - WEIGHTS[b][j]
    return sp.Matrix([v])


def dot(x: sp.Matrix, y: sp.Matrix, gram: sp.Matrix) -> sp.Expr:
    return sp.nsimplify((x * gram * y.T)[0])


class Reading:
    """SU(2)_L on line 0 with root u0[1] - u0[2] (doublet {1, 2}, singlet 0), SU(2)_R on line 1
    likewise; line 2 is the flavour line (lepton reading) or SU(3)_C (colour reading)."""

    DOUBLET, SINGLET = (1, 2), 0

    def __init__(self, scale=1):
        self.g = config_gram(scale)
        self.c_l, self.c_r = line_root(0, 1, 2), line_root(1, 1, 2)

    def functional(self, y: sp.Matrix):
        return lambda q: dot(q, y, self.g)

    def t3(self, line: int, q: sp.Matrix) -> sp.Expr:
        c = self.c_l if line == 0 else self.c_r
        return dot(q, c, self.g) / dot(c, c, self.g)

    def t(self, line: int, q: sp.Matrix) -> sp.Expr:
        """lambda_8 of the line: +1 on the doublet weights, -2 on the singlet."""
        s = sp.zeros(1, 6)
        s[2 * line], s[2 * line + 1] = WEIGHTS[self.SINGLET]
        return -2 * dot(q, s, self.g) / dot(s, s, self.g)

    def level(self, func) -> sp.Expr:
        """k = 2 |y|^2 for the generator q -> func(q) = q G y^T."""
        e = [sp.Matrix([[int(i == j) for j in range(6)]]) for i in range(6)]
        vals = sp.Matrix([[func(v) for v in e]])
        y = vals * self.g.inv()
        return sp.nsimplify(2 * (y * self.g * y.T)[0])

    # ---------------------------------------------- solving for B - L and Y
    def _solve(self, eqs_of) -> list[sp.Matrix]:
        ys = sp.symbols("y0:6")
        yv = sp.Matrix([ys])
        sol = sp.solve(eqs_of(self.functional(yv)), ys, dict=True)
        return [sp.Matrix([[s.get(v, v) for v in ys]]) for s in sol]

    def solve_bl(self, colour: bool, with_bidoublet: bool = False) -> list[sp.Matrix]:
        """All functionals z commuting with SU(2)_L, SU(2)_R and (colour reading) the three
        roots of line 2, flavour-blind on line 2 (lepton reading), with z = value_L on every
        family (2,1) and value_R on every (1,2): lepton reading -1 / +1 (L and L^c), colour
        reading +1/3 / +1/3 (Q_L and the right-handed quark doublet, both triplets)."""
        vl, vr = (Fr(1, 3), Fr(1, 3)) if colour else (-1, 1)

        def eqs(z):
            out = [z(self.c_l), z(self.c_r)]
            if colour:
                out += [z(line_root(2, a, b)) for a, b in ((0, 1), (1, 2))]
            for a, b, c in itertools.product(range(3), repeat=3):
                q = family(a, b, c)
                dl, dr = a in self.DOUBLET, b in self.DOUBLET
                if dl and not dr:
                    out.append(z(q) - vl)
                elif dr and not dl:
                    out.append(z(q) - vr)
                elif dl and dr and with_bidoublet:
                    out.append(z(q))
            return out
        return self._solve(eqs)

    def solve_y(self, colour: bool) -> list[sp.Matrix]:
        """All functionals commuting with SU(2)_L (and SU(3)_C in the colour reading),
        flavour-blind, with Y(L) = -1/2, Y(up, down of L^c) = (+1, 0) (lepton reading) or
        Y(Q_L) = 1/6, Y(up, down of the (3,1,2)) = (2/3, -1/3) (colour reading); 'up' is the
        T3_R = +1/2 component."""
        yl, up, dn = (Fr(1, 6), Fr(2, 3), Fr(-1, 3)) if colour else (Fr(-1, 2), 1, 0)

        def eqs(z):
            out = [z(self.c_l)]
            if colour:
                out += [z(line_root(2, a, b)) for a, b in ((0, 1), (1, 2))]
            for a, b, c in itertools.product(range(3), repeat=3):
                q = family(a, b, c)
                dl, dr = a in self.DOUBLET, b in self.DOUBLET
                if dl and not dr:
                    out.append(z(q) - yl)
                elif dr and not dl:
                    out.append(z(q) - (up if self.t3(1, q) > 0 else dn))
            return out
        return self._solve(eqs)

    # ---------------------------------------------- the closed forms
    def bl(self, colour: bool):
        if colour:
            return lambda q: -(self.t(0, q) + self.t(1, q)) / 3
        return lambda q: (self.t(1, q) - self.t(0, q)) / 3

    def y(self, colour: bool):
        bl = self.bl(colour)
        return lambda q: self.t3(1, q) + bl(q) / 2

    def q_em(self, colour: bool):
        y = self.y(colour)
        return lambda q: self.t3(0, q) + y(q)

    def closed_form_vector(self, func) -> sp.Matrix:
        e = [sp.Matrix([[int(i == j) for j in range(6)]]) for i in range(6)]
        return sp.Matrix([[func(v) for v in e]]) * self.g.inv()

    def family_charges(self, colour: bool) -> Counter:
        """Counter((multiplet type, B - L, Q)) over the 27 family charges."""
        bl, qe = self.bl(colour), self.q_em(colour)
        out = Counter()
        for a, b, c in itertools.product(range(3), repeat=3):
            q = family(a, b, c)
            kind = (2 if a in self.DOUBLET else 1, 2 if b in self.DOUBLET else 1)
            out[(kind, sp.nsimplify(bl(q)), sp.nsimplify(qe(q)))] += 1
        return out

    def fractional_parts(self, colour: bool) -> dict:
        """{name: (values mod 1 on the generators of R = I*, value mod 1 on h = u1+u2+u3)}."""
        roots = [line_root(i, a, b) for i in range(3) for a, b in ((0, 1), (1, 2))]
        h = family(0, 0, 0)
        out = {}
        for name, z in (("BL", self.bl(colour)), ("Q", self.q_em(colour))):
            out[name] = ({sp.nsimplify(z(r)) % 1 for r in roots}, sp.nsimplify(z(h)) % 1)
        return out


# ================================================================ levels and couplings

def level_from_norm(c2: Fr) -> Fr:
    """Level of a simple factor whose roots have I-charge norm c^2 with the Cartan along c:
    J3 = (c / c^2) . dX, J3 J3 ~ (k/2) / z^2, so k = 2 |c / c^2|^2 = 2 / c^2."""
    return Fr(2) / c2


# measured inputs at M_Z (PDG 2024 central values, MS-bar)
MZ = 91.1876
ALPHA_EM_INV_MZ = 127.951
SIN2_MZ = 0.23122
ALPHA_S_MZ = 0.1180
B_SM = (Fr(41, 10), Fr(-19, 6), Fr(-7))
B_MSSM = (Fr(33, 5), Fr(1), Fr(-3))


def alpha_inv_mz() -> tuple[float, float, float]:
    """(alpha_1^-1 GUT-normalised, alpha_2^-1, alpha_3^-1) at M_Z."""
    return (0.6 * (1 - SIN2_MZ) * ALPHA_EM_INV_MZ, SIN2_MZ * ALPHA_EM_INV_MZ, 1 / ALPHA_S_MZ)


def run(a_inv: tuple, b: tuple, t: float) -> tuple:
    """One loop: alpha_i^-1(mu) = alpha_i^-1(M_Z) - b_i t / (2 pi), t = ln(mu / M_Z)."""
    return tuple(x - float(bi) * t / (2 * math.pi) for x, bi in zip(a_inv, b, strict=True))


def meeting(i: int, j: int, b: tuple) -> tuple[float, float]:
    """(scale in GeV, common alpha^-1) where alpha_i = alpha_j at one loop."""
    a = alpha_inv_mz()
    t = 2 * math.pi * (a[i] - a[j]) / float(b[i] - b[j])
    return MZ * math.exp(t), run(a, b, t)[i]


def predicted_alpha_s(b: tuple) -> float:
    """alpha_s(M_Z) predicted from alpha_1 = alpha_2 = alpha_3 at the alpha_1-alpha_2 meeting."""
    mu, ainv = meeting(0, 1, b)
    t = math.log(mu / MZ)
    return 1 / (ainv + float(b[2]) * t / (2 * math.pi))


def string_side(alpha_u_inv: float, level: int = 6) -> dict:
    """alpha_string = k alpha_U (1/g_a^2 = k_a / g_string^2), g_string, and Kaplunovsky's
    M_string = g_string x 5.27e17 GeV (weakly coupled heterotic string, MS-bar)."""
    a_str = level / alpha_u_inv
    g = math.sqrt(4 * math.pi * a_str)
    return {"alpha_string": a_str, "g_string": g, "M_string": g * 5.27e17}


def extra_generations_landau(b: tuple, n_max: int = 12, m_extra: float = 1e3) -> int:
    """Largest number n of extra complete generations (each adds 2 to every b_i) at m_extra GeV
    that keeps every alpha_i^-1 positive up to the alpha_1-alpha_2 meeting scale."""
    a0 = alpha_inv_mz()
    t0 = math.log(m_extra / MZ)
    mu, _ = meeting(0, 1, b)
    t1 = math.log(mu / m_extra)
    best = -1
    for n in range(n_max + 1):
        a1 = run(a0, b, t0)
        a2 = run(a1, tuple(x + 2 * n for x in b), t1)
        if min(a2) > 0:
            best = n
    return best


def casimir_su2(j: Fr) -> Fr:
    return j * (j + 1)


SU3_REPS = {"1": (0, 0), "3": (1, 0), "6": (2, 0), "8": (1, 1), "10": (3, 0), "15": (2, 1),
            "15'": (4, 0), "21": (5, 0), "24": (3, 1), "27": (2, 2)}


def casimir_su3(p: int, q: int) -> Fr:
    """C2 of the SU(3) irrep with Dynkin labels (p, q), long roots of norm 2: (p^2 + q^2 + pq +
    3p + 3q) / 3 (C2(3) = 4/3, C2(8) = 3)."""
    return Fr(p * p + q * q + p * q + 3 * p + 3 * q, 3)


def conformal_weight(c2: Fr, k: int, dual_coxeter: int) -> Fr:
    """h = C2(R) / (k + h^v): the left-moving weight a level-k representation costs."""
    return c2 / (k + dual_coxeter)


def allowed_su2(k: int) -> list[Fr]:
    """Isospins j <= k/2 (integrability) with h = j (j + 1) / (k + 2) <= 1 (masslessness)."""
    return [j for j in (Fr(n, 2) for n in range(k + 1))
            if conformal_weight(casimir_su2(j), k, 2) <= 1]


def allowed_su3(k: int) -> list[str]:
    """SU(3) irreps (from SU3_REPS) with p + q <= k and h = C2 / (k + 3) <= 1."""
    return [n for n, (p, q) in SU3_REPS.items()
            if p + q <= k and conformal_weight(casimir_su3(p, q), k, 3) <= 1]


# ================================================================ model checks

class Lines:
    """The line structure of 27 family charges (coordinates q_i = p . b_i, Gram G of I)."""

    def __init__(self, charges, gram):
        self.gi = sp.Matrix(gram).inv()
        self.fam = [sp.Matrix([list(c)]) for c in charges]
        assert len(self.fam) == 27
        diffs = {tuple(p - q) for p in self.fam for q in self.fam if p != q}
        d13 = [sp.Matrix([v]) for v in diffs if self.dot(v, v) == sp.Rational(1, 3)]
        lines: list[list] = []
        for v in d13:
            for ln in lines:
                if self.dot(v, ln[0]) != 0:
                    ln.append(v)
                    break
            else:
                lines.append([v])
        self.lines = lines
        self.diffs = [sp.Matrix([v]) for v in diffs]
        # the three weights of each line: projections of the family charges on its plane
        self.weights = [self._weights(ln) for ln in lines]

    def dot(self, x, y) -> sp.Expr:
        x = x if isinstance(x, sp.MatrixBase) else sp.Matrix([list(x)])
        y = y if isinstance(y, sp.MatrixBase) else sp.Matrix([list(y)])
        return (x * self.gi * y.T)[0]

    def _weights(self, ln) -> list[sp.Matrix]:
        u, v = next((a, b) for a, b in itertools.combinations(ln, 2)
                    if sp.Matrix.vstack(a, b).rank() == 2)
        g = sp.Matrix([[self.dot(u, u), self.dot(u, v)], [self.dot(v, u), self.dot(v, v)]])
        out = set()
        for q in self.fam:
            x = g.inv() * sp.Matrix([self.dot(q, u), self.dot(q, v)])
            out.add(tuple(x[0] * u + x[1] * v))
        return [sp.Matrix([w]) for w in sorted(out)]

    def is_pattern(self) -> bool:
        """Three lines of six roots of norm 1/3, mutually orthogonal, three weights of norm 1/9
        per line, and every family charge the sum of one weight per line."""
        if sorted(len(x) for x in self.lines) != [6, 6, 6]:
            return False
        orth = all(self.dot(x, y) == 0 for i, j in itertools.combinations(range(3), 2)
                   for x in self.lines[i] for y in self.lines[j])
        norms = all(len(w) == 3 and all(self.dot(u, u) == sp.Rational(1, 9) for u in w)
                    for w in self.weights)
        sums = {tuple(a + b + c) for a in self.weights[0] for b in self.weights[1]
                for c in self.weights[2]}
        return orth and norms and sums == {tuple(q) for q in self.fam}

    def root_lattice_index(self) -> int:
        """Index of R = Z-span of the family differences in I* (= Z^6 in these coordinates):
        the product of the Smith invariants. 1 means I* = R1 + R2 + R3."""
        from sympy.matrices.normalforms import smith_normal_form
        snf = smith_normal_form(sp.Matrix.vstack(*self.diffs), domain=sp.ZZ)
        return int(sp.prod([snf[i, i] for i in range(6)]))

    def line_gram_dets(self) -> list:
        """det of each R_i (A2 with roots of norm 1/3: 1/12)."""
        out = []
        for ln in self.lines:
            u, v = next((a, b) for a, b in itertools.combinations(ln, 2)
                        if self.dot(a, b) == -sp.Rational(1, 6))
            out.append(sp.Matrix([[self.dot(u, u), self.dot(u, v)],
                                  [self.dot(v, u), self.dot(v, v)]]).det())
        return out

    def t(self, i: int, q, singlet: int = 0) -> sp.Expr:
        """lambda_8 of line i with weights[i][singlet] as the singlet: t = -18 q . s."""
        return -18 * self.dot(q, self.weights[i][singlet])

    def triality(self, q) -> tuple[int, int, int]:
        """(t_1, t_2, t_3) mod 3: the centre Z3 of each line; families give (1, 1, 1)."""
        out = []
        for i in range(3):
            x = self.t(i, q)
            assert x.is_integer, x
            out.append(int(x) % 3)
        return tuple(out)

    def lepton_frames(self) -> list[tuple]:
        """All (ordered pair of lines (L, R), singlet weight on each): the choices of a
        left-right frame when no SU(2) singles one out (abelian models): 6 x 3 x 3 = 54."""
        return [(i, j, a, b) for i, j in itertools.permutations(range(3), 2)
                for a in range(3) for b in range(3)]

    def frame_charges(self, frame) -> dict:
        """B - L = (t_R - t_L)/3, T3 along the line root of the doublet, Y = T3_R + (B - L)/2
        and Q for one frame, as functions; with their levels k = 2|y|^2."""
        i, j, a, b = frame
        others = [[w for n, w in enumerate(self.weights[x]) if n != s]
                  for x, s in ((i, a), (j, b))]
        cl, cr = (o[0] - o[1] for o in others)

        def t3(c):
            return lambda q: self.dot(q, c) / self.dot(c, c)

        def bl(q):
            return (self.t(j, q, b) - self.t(i, q, a)) / 3

        def y(q):
            return t3(cr)(q) + bl(q) / 2

        def qem(q):
            return t3(cl)(q) + y(q)
        return {"T3L": t3(cl), "T3R": t3(cr), "BL": bl, "Y": y, "Q": qem}

    def level(self, func) -> sp.Expr:
        e = [sp.Matrix([[int(i == j) for j in range(6)]]) for i in range(6)]
        y = sp.Matrix([[func(v) for v in e]]) * self.gi.inv()
        return 2 * (y * self.gi * y.T)[0]

    def integral_on_cosets(self, func) -> bool:
        """func integral on I* (= Z^6) and on one family charge, hence on every I* + k h."""
        e = [sp.Matrix([[int(i == j) for j in range(6)]]) for i in range(6)]
        return all(sp.nsimplify(func(v)).is_integer for v in (*e, self.fam[0]))


def model_lines(m, a) -> Lines:
    """Lines of the 27 sector-1 charges of model m with shift a (lattice level, no engine)."""
    from strings4d import z6ii_chirality as zc
    _, g1 = zc.invariant_basis(m, 1)
    return Lines(zc.g_sector_charges(m, a), g1)


def models() -> dict:
    """The five D_1 = 3 models: name -> GluedModel."""
    from strings4d import front_b12 as f12
    from strings4d import front_b25 as f25
    from strings4d import front_b37 as f37
    return {"Leech": f12.leech_model(f12.CHIRAL), "M24 on N(A1^24)": f37.a1_model(),
            "N(D4^6)": f25.d4_6_model(), "N(A2^12) D_L = 1": f37.a2_model(0),
            "N(A2^12) D_L = 3": f37.a2_dl3_model()}


def engine_trialities(orb, spec) -> dict[int, set]:
    """{sector: set of line trialities} over every massless state of the exact engine (lines from
    the sector-1 left-handed charges)."""
    fam = sorted({ch for (ch, r, _), n in spec[1].items() if r[0] == -Fr(1, 2)})
    ln = Lines(fam, orb.I.G.tolist())
    out: dict = {}
    for s, st in spec.items():
        out[s] = {ln.triality(ch) for (ch, _r, _), _n in st.items()}
    return out


__all__ = ["A2", "ALPHA_EM_INV_MZ", "ALPHA_S_MZ", "B_MSSM", "B_SM", "Lines", "MZ", "Reading",
           "SIN2_MZ", "SU3_REPS", "WEIGHTS", "allowed_su2", "allowed_su3", "alpha_inv_mz",
           "casimir_su2", "casimir_su3", "config_gram", "conformal_weight", "dot",
           "engine_trialities", "extra_generations_landau", "family", "level_from_norm",
           "line_root", "meeting", "model_lines", "models", "predicted_alpha_s", "run",
           "string_side"]
