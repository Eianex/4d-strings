"""Front B-40: the complete spectrum of the M24 model and its left-right (lepton) reading.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-40.md (R2000-R2009). Issue #606.
Continues front_b37 (R1843: N(A1^24), M24 6A, rootless A2(2) plane, D_1 = 3, Z6-II; gauge group
SU(2) x SU(2) x U(1)^4 at level 6, families 3 x [(2,2) + (2,1) + (1,2) + (1,1)]).

Pieces:

1. Chiral superfields of every sector from the exact engine (front_a3): each left-handed Weyl
   fermion (helicity -1/2) that is not a gaugino, with its scalar partner's right-moving
   H-momentum r_b = r_f + (1/2)(1, -1, -1, -1) (read off from the engine: sector 1 fermion
   (-1/2, 1/3, 1/6, 0), scalar (0, -1/6, -1/3, -1/2)).
2. The *line frame*: the 27 family charges are u1 + u2 + u3 with u_i one of the three weights of
   line i (an A2 weight system of norm 1/9, R1422). Line 1 carries SU(2)_L (root c_L), line 2
   SU(2)_R (root c_R), line 3 stays abelian. On line i the weight orthogonal to the root is the
   SU(2) singlet s_i; t_i(q) = -2 q.s_i / s_i^2 is the "lambda_8" of line i (+1 on the doublet,
   -2 on the singlet). The unique B - L that commutes with both SU(2)'s and gives L = (2,1)
   charge -1, L^c = (1,2) charge +1 and the bidoublet charge 0 is B - L = (t_2 - t_1) / 3;
   Y = T3_R + (B - L)/2, Q = T3_L + Y.
3. Multiplets: weights grouped by (sector, r_b, charge projected off the two SU(2) Cartans) and
   peeled into SU(2) x SU(2) irreps.
4. Breaking SU(2)_R x U(1)_{B-L} -> U(1)_Y: D-flat cone (the model is anomaly free, so no FI
   term) and the stringent cubic F-flatness test of front_a20 (no two vevs in one cubic term
   allowed by gauge charge, sector (sum = 0 mod 6) and H-momentum (sum r_b = (-1, -1, -1))
   selection rules), as one MILP.
5. The family-symmetry ceiling: on the 3^3 configuration only one-line differences (norm 1/3)
   give integral weights on all 27 charges, so the largest gauge algebra acting on the families
   is su(3) + su(3) + su(3) with 27 = (3, 3, 3); no SU(4) (Pati-Salam) and no colour + lepton
   in one family (diagonal triality).
"""

from __future__ import annotations

import functools
import itertools
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import front_b37 as f37

HALF = Fr(1, 2)
SUSY_SHIFT = (HALF, -HALF, -HALF, -HALF)          # r_b = r_f + SUSY_SHIFT
W_RB = (Fr(-1), Fr(-1), Fr(-1))                    # sum of r_b (internal) in a cubic W term


# ================================================================ engine data

@functools.cache
def m24_model():
    return f37.a1_model()


@functools.cache
def m24_shifts() -> tuple:
    """The 8 chiral shift cosets of the M24 model, in a fixed order."""
    return tuple(sorted(f25.chiral_shifts(m24_model()).values()))


@functools.cache
def m24_spectrum(index: int = 0):
    """(orbifold, spectrum) of the M24 model in chiral coset `index` (about 45 s)."""
    orb = f25.orbifold(m24_model(), m24_shifts()[index], "Z6-II")
    return orb, fa.spectrum(orb)


@dataclass(frozen=True)
class Field:
    sector: int
    charge: tuple                 # engine coordinates q_i = p . b_i
    rb: tuple                     # internal right-moving H-momenta of the scalar
    n: int                        # multiplicity (fixed points, oscillators)


def chiral_fields(spec: dict) -> list[Field]:
    """Every left-handed chiral superfield (helicity -1/2 fermion, gauginos removed). Gauginos:
    untwisted, charge 0 or a root, and r.v integral (front_a3.supersymmetries)."""
    roots = {ch for (ch, r, _), n in spec[0].items() if r[0] == 1 and not any(r[1:])}
    out = Counter()
    for s, st in spec.items():
        for (ch, r, _), n in st.items():
            if r[0] != -HALF:
                continue
            if s == 0 and ch in roots and sum(x * y for x, y in zip(r, fa.Z6II_V,
                                                                    strict=True)).denominator == 1:
                continue
            rb = tuple(x + y for x, y in zip(r, SUSY_SHIFT, strict=True))
            assert rb[0] == 0
            out[(s, ch, rb[1:])] += n
    return [Field(s, ch, rb, n) for (s, ch, rb), n in sorted(out.items())]


def scalar_partners_exist(spec: dict, fields: list[Field]) -> bool:
    """Every chiral fermion has its scalar (helicity 0, same charge, r_b) in the same sector."""
    sc = {(s, ch, r[1:]) for s, st in spec.items() for (ch, r, _), n in st.items() if r[0] == 0}
    return all((f.sector, f.charge, f.rb) in sc for f in fields)


# ================================================================ the line frame

class Frame:
    """SU(2)_L x SU(2)_R x U(1)^4 coordinates on I for one engine spectrum."""

    def __init__(self, orb, spec: dict):
        self.gi = sp.Matrix(orb.I.G.tolist()).inv()
        self.h = orb.h
        roots = sorted({ch for (ch, r, _), n in spec[0].items()
                        if r[0] == 1 and not any(r[1:]) and any(ch)})
        self.roots = roots
        fam = sorted({ch for (ch, r, _), n in spec[1].items() if r[0] == -HALF})
        self.families = fam
        diffs = {self._sub(p, q) for p in fam for q in fam if p != q}
        d13 = [v for v in diffs if self.dot(v, v) == Fr(1, 3)]
        lines: list[list] = []
        for v in d13:
            for ln in lines:
                if self.dot(v, ln[0]) != 0:
                    ln.append(v)
                    break
            else:
                lines.append([v])
        assert sorted(len(x) for x in lines) == [6, 6, 6]
        self.lines = lines
        pos = sorted((c for c in roots if c > tuple(-x for x in c)), reverse=True)
        assert len(pos) == 2
        idx = [next(i for i, ln in enumerate(lines) if c in ln) for c in pos]
        self.c_l, self.c_r = pos
        self.line_l, self.line_r = idx
        self.line_3 = 3 - sum(idx)
        self.w = [sorted({self.proj(q, i) for q in fam}) for i in range(3)]
        assert all(len(x) == 3 and all(self.dot(u, u) == Fr(1, 9) for u in x) for x in self.w)
        self.s_l = next(u for u in self.w[self.line_l] if self.dot(u, self.c_l) == 0)
        self.s_r = next(u for u in self.w[self.line_r] if self.dot(u, self.c_r) == 0)

    # -------------------------------------------------- linear algebra
    @staticmethod
    def _sub(p, q):
        return tuple(x - y for x, y in zip(p, q, strict=True))

    def dot(self, x, y) -> Fr:
        v = (sp.Matrix([[sp.Rational(str(t)) for t in x]]) * self.gi
             * sp.Matrix([sp.Rational(str(t)) for t in y]))[0]
        return Fr(int(v.p), int(v.q))

    def proj(self, q, i: int) -> tuple:
        """Projection of q on the span of line i."""
        u, v = next((a, b) for a, b in itertools.combinations(self.lines[i], 2)
                    if sp.Matrix([list(a), list(b)]).rank() == 2)
        g = sp.Matrix([[self.dot(u, u), self.dot(u, v)], [self.dot(v, u), self.dot(v, v)]])
        x = g.inv() * sp.Matrix([self.dot(q, u), self.dot(q, v)])
        a, b = Fr(str(x[0])), Fr(str(x[1]))
        return tuple(a * Fr(s) + b * Fr(t) for s, t in zip(u, v, strict=True))

    # -------------------------------------------------- charges
    def t3l(self, q) -> Fr:
        return self.dot(q, self.c_l) / self.dot(self.c_l, self.c_l)

    def t3r(self, q) -> Fr:
        return self.dot(q, self.c_r) / self.dot(self.c_r, self.c_r)

    def t1(self, q) -> Fr:
        return -2 * self.dot(q, self.s_l) / self.dot(self.s_l, self.s_l)

    def t2(self, q) -> Fr:
        return -2 * self.dot(q, self.s_r) / self.dot(self.s_r, self.s_r)

    def bl(self, q) -> Fr:
        return (self.t2(q) - self.t1(q)) / 3

    def x(self, q) -> Fr:
        """The other lambda_8 combination, t1 + t2 (commutes with SU(2)^2 and B - L)."""
        return self.t1(q) + self.t2(q)

    def y(self, q) -> Fr:
        return self.t3r(q) + self.bl(q) / 2

    def qem(self, q) -> Fr:
        return self.t3l(q) + self.y(q)

    def line3(self, q) -> tuple:
        """9 q.u for the three weights u of line 3 (the abelian flavour line)."""
        return tuple(9 * self.dot(q, u) for u in self.w[self.line_3])

    def key(self, q) -> tuple:
        """Charges commuting with SU(2)^2: (B - L, X, line-3 weights)."""
        return (self.bl(q), self.x(q), self.line3(q))

    def vector(self, functional) -> sp.Matrix:
        """The I (x) Q vector y (engine coordinates) with functional(q) = q G^-1 y^T."""
        e = [tuple(Fr(int(i == j)) for j in range(len(self.c_l))) for i in range(len(self.c_l))]
        vals = sp.Matrix([[sp.Rational(str(functional(v))) for v in e]])
        return vals * self.gi.inv()

    def level(self, functional) -> Fr:
        """Kac-Moody level k = 2 |y|^2 of the U(1) generator q -> functional(q) (k = 1 for the
        Cartan T3 of a level-1 su(2): T3 = p.alpha/2, |alpha/2|^2 = 1/2)."""
        y = self.vector(functional)
        v = (y * self.gi * y.T)[0]
        return 2 * Fr(int(v.p), int(v.q))


# ================================================================ multiplets

def su2_irreps(weights: Counter) -> Counter:
    """Decompose a multiset of SU(2)^2 weights (T3_L, T3_R) into irreps (dim_L, dim_R)."""
    w = Counter(weights)
    out = Counter()
    while +w:
        a = max(x for x, _ in +w)
        b = max(y for x, y in +w if x == a)
        n = w[(a, b)]
        for i in range(int(2 * a) + 1):
            for j in range(int(2 * b) + 1):
                w[(a - i, b - j)] -= n
                assert w[(a - i, b - j)] >= 0
        out[(int(2 * a) + 1, int(2 * b) + 1)] += n
    return out


def multiplets(fr: Frame, fields: list[Field]) -> Counter:
    """Counter((sector, dim_L, dim_R, B - L, X, line-3 weights)) of chiral multiplets."""
    groups: dict = {}
    for f in fields:
        k = (f.sector, f.rb, fr.key(f.charge))
        groups.setdefault(k, Counter())[(fr.t3l(f.charge), fr.t3r(f.charge))] += f.n
    out = Counter()
    for (s, _rb, key), wts in groups.items():
        for (dl, dr), n in su2_irreps(wts).items():
            out[(s, dl, dr, *key)] += n
    return out


def lr_table(mult: Counter) -> Counter:
    """Counter((sector, dim_L, dim_R, B - L)): the left-right view (X and line 3 summed)."""
    out = Counter()
    for (s, dl, dr, bl, _x, _l3), n in mult.items():
        out[(s, dl, dr, bl)] += n
    return out


def vector_like_pairs(mult: Counter) -> int:
    """Number of (R, conj R) pairs among the multiplets (all sectors pooled; SU(2) reps are
    self-conjugate, the U(1) charges flip)."""
    tot = Counter()
    for (_s, dl, dr, bl, x, l3), n in mult.items():
        tot[(dl, dr, bl, x, l3)] += n
    return sum(min(n, tot.get((dl, dr, -bl, -x, tuple(-t for t in l3)), 0))
               for (dl, dr, bl, x, l3), n in tot.items()) // 2


def net_multiplets(mult: Counter) -> Counter:
    """Chiral (net) multiplets after removing vector-like pairs, sectors pooled."""
    tot = Counter()
    for (_s, dl, dr, bl, x, l3), n in mult.items():
        tot[(dl, dr, bl, x, l3)] += n
    out = Counter()
    for k, n in tot.items():
        dl, dr, bl, x, l3 = k
        m = n - tot.get((dl, dr, -bl, -x, tuple(-t for t in l3)), 0)
        if m > 0:
            out[k] = m
    return out


def witten_doublets(mult: Counter) -> tuple[int, int]:
    """(sum over chiral multiplets of dim_R-weighted SU(2)_L doublet count, same for SU(2)_R):
    Witten's global anomaly needs both even (isospin 1/2 counts 1, 3/2 counts 10, integer 0 mod
    2; gauginos are adjoints)."""
    def odd(d):
        j = Fr(d - 1, 2)
        return int(Fr(2, 3) * j * (j + 1) * (2 * j + 1)) % 2
    a = sum(n * dr * odd(dl) for (_s, dl, dr, *_), n in mult.items())
    b = sum(n * dl * odd(dr) for (_s, dl, dr, *_), n in mult.items())
    return a, b


# ================================================================ B - L integrality (lattice level)

def bl_integral_on_lattice(fr: Frame) -> bool:
    """B - L and Q take integer values on the whole untwisted charge lattice (engine coordinates
    Z^6: the projection of Gamma on I (x) Q is I*) and on one family charge q0 (in I* + h), hence
    on every twisted coset I* + k h: every state of every sector has integral B - L and Q (no
    fractional exotics, but also no quark with B - L = 1/3)."""
    unit = [tuple(Fr(int(i == j)) for j in range(6)) for i in range(6)]
    q0 = fr.families[0]
    return all(fr.bl(v).denominator == 1 and fr.qem(v).denominator == 1 for v in (*unit, q0))


def bl_solutions(fr: Frame) -> list:
    """All linear functionals z on I (x) Q with z(c_L) = z(c_R) = 0 (commuting with both SU(2))
    and z = -1 on every family weight in a (2,1), +1 in a (1,2), 0 in a (2,2): returns the list
    of solution vectors (engine coordinates, z(q) = q G^-1 y^T). Unique solution = B - L is
    forced by the lepton reading."""
    y = sp.symbols("y0:6")
    yv = sp.Matrix([y])

    def z(q):
        return (sp.Matrix([[sp.Rational(str(t)) for t in q]]) * fr.gi * yv.T)[0]
    eqs = [z(fr.c_l), z(fr.c_r)]
    for q in fr.families:
        dl = fr.dot(q, fr.s_l) == Fr(1, 9)          # line-L weight is the singlet
        dr = fr.dot(q, fr.s_r) == Fr(1, 9)
        if not dl and dr:
            eqs.append(z(q) + 1)                     # (2,1): L
        elif dl and not dr:
            eqs.append(z(q) - 1)                     # (1,2): L^c
        elif not dl and not dr:
            eqs.append(z(q))                         # (2,2): bidoublet
    sol = sp.solve(eqs, y, dict=True)
    return [sp.Matrix([[s.get(v, v) for v in y]]) for s in sol]


def mixed_anomalies(fr: Frame, fields: list[Field]) -> dict:
    """SU(2)_L^2 x Z, SU(2)_R^2 x Z (as sum n T3^2 Z over weights, proportional to the Dynkin-
    index sum) and grav^2 x Z for Z = B - L, X, the line-3 weights and Y; Z^3 for B - L, X, Y."""
    out = {}
    zs = {"BL": fr.bl, "X": fr.x, "Y": fr.y,
          "L3a": lambda q: fr.line3(q)[0], "L3b": lambda q: fr.line3(q)[1]}
    for name, z in zs.items():
        out[("L", name)] = sum(f.n * fr.t3l(f.charge) ** 2 * z(f.charge) for f in fields)
        out[("R", name)] = sum(f.n * fr.t3r(f.charge) ** 2 * z(f.charge) for f in fields)
        out[("grav", name)] = sum(f.n * z(f.charge) for f in fields)
        out[("cubic", name)] = sum(f.n * z(f.charge) ** 3 for f in fields)
    return out


def triality(fr: Frame, q) -> tuple:
    """(t_1 mod 3, t_2 mod 3, line-3 triality) of a charge: the centre Z3 of each line's SU(3).
    Line 3: 3 q.u mod 1 scaled, using the same lambda_8 convention with the weight w[line3][0]."""
    u = fr.w[fr.line_3][0]
    t3 = -2 * fr.dot(q, u) / fr.dot(u, u)
    return (fr.t1(q) % 3, fr.t2(q) % 3, t3 % 3)


# ================================================================ family-symmetry ceiling

def hamming_configuration() -> tuple[sp.Matrix, list]:
    """The 3^3 configuration in 6 dimensions: Gram diag(g, g, g), g the A2 weight Gram scaled to
    norm 1/9, and the 27 vectors u1 + u2 + u3 (coordinates)."""
    g = sp.Matrix([[2, -1], [-1, 2]]) / 18
    gram = sp.diag(g, g, g)
    w = [(1, 0), (0, 1), (-1, -1)]
    return gram, [sp.Matrix([[*a, *b, *c]]) for a in w for b in w for c in w]


def admissible_roots() -> Counter:
    """Counter(number of lines moved) over the differences c of two configuration vectors for
    which 2 q.c / c^2 is an integer for all 27 q (necessary for c to be a root of a gauge algebra
    acting on the full set of families)."""
    gram, fam = hamming_configuration()
    out = Counter()
    for c in {tuple(q - p) for p in fam for q in fam if p != q}:
        cv = sp.Matrix([c])
        c2 = (cv * gram * cv.T)[0]
        if all(((2 * (q * gram * cv.T)[0]) / c2).is_integer for q in fam):
            out[sum(1 for i in range(3) if any(c[2 * i:2 * i + 2]))] += 1
    return out


# ================================================================ D- and F-flatness

def components(fr: Frame, fields: list[Field]) -> list[Field]:
    """Fields allowed to get a vev for SU(2)_R x U(1)_{B-L} -> U(1)_Y with SU(2)_L unbroken:
    weights with Y = 0 whose multiplet is an SU(2)_L singlet (no weight with T3_L != 0 shares its
    sector, r_b and commuting charges)."""
    nonsinglet = {(f.sector, f.rb, fr.key(f.charge), fr.t3r(f.charge))
                  for f in fields if fr.t3l(f.charge) != 0}
    out = []
    for f in fields:
        if fr.t3l(f.charge) != 0 or fr.y(f.charge) != 0:
            continue
        if (f.sector, f.rb, fr.key(f.charge), fr.t3r(f.charge)) in nonsinglet:
            continue
        out.append(f)
    return out


def cubic_terms(fields: list[Field]) -> list[tuple[int, int, int]]:
    """Index triples (i <= j <= l) of chiral superfields whose cubic coupling passes the
    necessary selection rules: charges add to 0, sectors to 0 mod 6, r_b to (-1, -1, -1)."""
    idx = {}
    for i, f in enumerate(fields):
        idx.setdefault((f.sector, f.charge, f.rb), []).append(i)
    out = []
    for i, j in itertools.combinations_with_replacement(range(len(fields)), 2):
        a, b = fields[i], fields[j]
        s = (-a.sector - b.sector) % 6
        ch = tuple(-x - y for x, y in zip(a.charge, b.charge, strict=True))
        rb = tuple(w - x - y for w, x, y in zip(W_RB, a.rb, b.rb, strict=True))
        for k in idx.get((s, ch, rb), []):
            if k >= j:
                out.append((i, j, k))
    return out


def f_monomials(fields: list[Field]) -> list[tuple[int, int, int]]:
    """(target l, a, b) with a <= b: the cubic term phi_a phi_b phi_l puts the monomial
    phi_a phi_b into F_l (field types; copies at different fixed points not distinguished)."""
    out = set()
    for t in cubic_terms(fields):
        for pos in range(3):
            a, b = sorted(t[:pos] + t[pos + 1:])
            out.add((t[pos], a, b))
    return sorted(out)


def breaking_milp(fr: Frame, fields: list[Field], f_flat: bool = True, weak: bool = False):
    """Find vevs (n_i >= 0 on `components`) with sum n_i q_i = 0 (D-flat, no FI term), some vev
    with B - L != 0 (so SU(2)_R x U(1)_{B-L} -> U(1)_Y), and, if f_flat, no two vevs in one
    allowed cubic term (stringent cubic F-flatness). With weak = True the F condition is only the
    necessary one for a cancellation: every F_l that receives a monomial of two vevs receives at
    least two distinct such monomials. Returns (feasible, support as list of Fields)."""
    if f_flat and weak:
        return _weak_milp(fr, fields)
    from scipy.optimize import Bounds, LinearConstraint, milp
    cand = components(fr, fields)
    pos = {(f.sector, f.charge, f.rb): i for i, f in enumerate(fields)}
    ci = [pos[(f.sector, f.charge, f.rb)] for f in cand]
    m = len(cand)
    if m == 0:
        return False, []
    nvar = 2 * m                                        # n_i (continuous), x_i (binary)
    rows, lb, ub = [], [], []
    q = np.array([[float(x) for x in f.charge] for f in cand]).T     # 6 x m
    for r in q:
        rows.append(np.concatenate([r, np.zeros(m)]))
        lb.append(0.0)
        ub.append(0.0)
    rows.append(np.concatenate([[1.0 if fr.bl(f.charge) else 0.0 for f in cand], np.zeros(m)]))
    lb.append(1.0)
    ub.append(np.inf)
    big = 1e3
    for i in range(m):                                  # eps x_i <= n_i <= big x_i
        r = np.zeros(nvar)
        r[i], r[m + i] = 1.0, -big
        rows.append(r)
        lb.append(-np.inf)
        ub.append(0.0)
        r = np.zeros(nvar)
        r[i], r[m + i] = 1.0, -1e-3
        rows.append(r)
        lb.append(0.0)
        ub.append(np.inf)
    if f_flat:
        where = {g: i for i, g in enumerate(ci)}
        bad = set()
        for t in cubic_terms(fields):
            inside = [where[g] for g in t if g in where]
            for a, b in itertools.combinations_with_replacement(sorted(set(inside)), 2):
                if a != b or inside.count(a) >= 2:
                    bad.add((a, b))
        for a, b in bad:
            r = np.zeros(nvar)
            if a == b:
                r[m + a] = 1.0
                rows.append(r)
                lb.append(-np.inf)
                ub.append(0.0)
            else:
                r[m + a] = r[m + b] = 1.0
                rows.append(r)
                lb.append(-np.inf)
                ub.append(1.0)
    cons = LinearConstraint(np.array(rows), lb, ub)
    integ = np.concatenate([np.zeros(m), np.ones(m)])
    bounds = Bounds(np.zeros(nvar), np.concatenate([np.full(m, big), np.ones(m)]))
    res = milp(np.concatenate([np.zeros(m), np.ones(m)]), constraints=cons, integrality=integ,
               bounds=bounds)
    if res.status != 0:
        return False, []
    sup = [cand[i] for i in range(m) if res.x[m + i] > 0.5 and res.x[i] > 1e-7]
    return True, sup


def _weak_milp(fr: Frame, fields: list[Field]):
    from scipy.optimize import Bounds, LinearConstraint, milp
    cand = components(fr, fields)
    pos = {(f.sector, f.charge, f.rb): i for i, f in enumerate(fields)}
    where = {pos[(f.sector, f.charge, f.rb)]: j for j, f in enumerate(cand)}
    m = len(cand)
    mons = [(t, where[a], where[b]) for t, a, b in f_monomials(fields)
            if a in where and b in where]
    k = len(mons)
    nvar = 2 * m + k                                     # n_i, x_i, monomial indicators
    rows, lb, ub = [], [], []

    def row():
        return np.zeros(nvar)
    q = np.array([[float(x) for x in f.charge] for f in cand]).T
    for r in q:
        rr = row()
        rr[:m] = r
        rows.append(rr)
        lb.append(0.0)
        ub.append(0.0)
    rr = row()
    rr[:m] = [1.0 if fr.bl(f.charge) else 0.0 for f in cand]
    rows.append(rr)
    lb.append(1.0)
    ub.append(np.inf)
    big = 1e3
    for i in range(m):                                  # eps x_i <= n_i <= big x_i
        rr = row()
        rr[i], rr[m + i] = 1.0, -big
        rows.append(rr)
        lb.append(-np.inf)
        ub.append(0.0)
        rr = row()
        rr[i], rr[m + i] = 1.0, -1e-3
        rows.append(rr)
        lb.append(0.0)
        ub.append(np.inf)
    for j, (_t, a, b) in enumerate(mons):               # y_j = x_a AND x_b
        rr = row()
        rr[2 * m + j] = 1.0
        rr[m + a] -= 1.0
        rr[m + b] -= 1.0
        rows.append(rr)
        lb.append(-1.0)
        ub.append(np.inf)
        for c in {a, b}:                                # y_j <= x_a, y_j <= x_b
            rr = row()
            rr[2 * m + j] = 1.0
            rr[m + c] = -1.0
            rows.append(rr)
            lb.append(-np.inf)
            ub.append(0.0)
    by_target: dict = {}
    for j, (t, _a, _b) in enumerate(mons):
        by_target.setdefault(t, []).append(j)
    for js in by_target.values():
        for j in js:                                    # y_j <= sum of the others
            rr = row()
            rr[2 * m + j] = 1.0
            for o in js:
                if o != j:
                    rr[2 * m + o] = -1.0
            rows.append(rr)
            lb.append(-np.inf)
            ub.append(0.0)
    cons = LinearConstraint(np.array(rows), lb, ub)
    integ = np.concatenate([np.zeros(m), np.ones(m + k)])
    bounds = Bounds(np.zeros(nvar), np.concatenate([np.full(m, big), np.ones(m + k)]))
    res = milp(np.concatenate([np.zeros(m), np.ones(m), np.zeros(k)]), constraints=cons,
               integrality=integ, bounds=bounds)
    if res.status != 0:
        return False, []
    return True, [cand[i] for i in range(m) if res.x[m + i] > 0.5 and res.x[i] > 1e-7]


def check_support(fr: Frame, sup: list[Field], weights: list[Fr]) -> bool:
    """Exact check of a D-flat solution: sum w_i q_i = 0, Y = 0 and T3_L = 0 on every vev, some
    B - L != 0."""
    tot = [sum(w * Fr(f.charge[k]) for w, f in zip(weights, sup, strict=True)) for k in range(6)]
    return (not any(tot) and all(fr.y(f.charge) == 0 and fr.t3l(f.charge) == 0 for f in sup)
            and any(fr.bl(f.charge) for f in sup) and all(w > 0 for w in weights))


__all__ = ["Field", "Frame", "admissible_roots", "bl_integral_on_lattice", "bl_solutions",
           "breaking_milp", "check_support", "chiral_fields", "components", "cubic_terms",
           "f_monomials", "hamming_configuration", "lr_table", "m24_model", "m24_shifts",
           "m24_spectrum", "mixed_anomalies", "multiplets", "net_multiplets",
           "scalar_partners_exist", "su2_irreps", "triality", "vector_like_pairs",
           "witten_doublets"]
