"""core-68 (R1030-R1037): 6A frames that mix geometry and gauge, and the honest family count.

Author: opus-5.5-high (2026-12-17), task #130 (Astra's review of core-61 / core-64 / core-66).
Note: notes/core-68.md. Only the primes 2 and 3.

Question. core-66 left 216 V* models (Spin(32)/Z2 on the Z6-II torus SU(3)^3 with discrete Wilson
lines W, W5, W6) open: they pass the invariant tests R960 and R960* but not the local 12/12
filter, so they could be 6A only in a frame that mixes gauge and torus bosons at an enhanced
point of moduli space. Here we build those points and decide.

Method (exact, rational arithmetic).

* Points. A theta-invariant enhanced point is described by the lattice Y_i of left momenta in each
  enhanced plane i (plane 1 has no Wilson line and is never enhanced with mixing). For plane 3
  (theta = -1, T3 and U3 free) Y_3 is spanned by one or two vectors of norm 1 or 2; for plane 2
  (theta = 120 degrees, U2 = omega fixed) Y_2 = Z[omega] y0 with y0^2 in {2/3, 4/3, 2}. Each
  vector y carries a glue label c(y) in the discriminant group Lambda_A*/Lambda_A (the gauge
  coset it is glued to), with q(c) = -y^2/2 and b(c, c') = -y.y' mod 1. `plane2_options`,
  `plane3_options` enumerate every consistent labelled configuration (a superset of the
  realisable ones, which is the safe direction for a "no frame" result).
* Roots. The left roots at the point are (x, y) with y in Y, x in Lambda_A + c(y) and
  x^2 + y^2 = 2: gauge roots (y = 0), pure torus roots (x = 0) and mixed roots. `Point.roots`.
* The twist. theta^ acts as the shift V on the gauge part and as the rotation rho on Y. If the
  pure torus roots contain an A1^2 (plane 3) or an A2 (plane 2), rho is a Weyl element and
  theta^ restricted to the left lattice L of the point is the torus element u0 = V + x_rho with
  x_rho = (b1 + b2)/4 (A1^2) or rho_A2 / 3 (A2) ("inner" points). Otherwise rho is outer.
* Equivalence. Torus translations of the planes outside E (the span of L) are fixed-point free,
  so theta^ is conjugate to theta^ e(gamma) for every gamma in L* = proj_E(Gamma): u0 matters
  modulo W(R) and L* (this is the frame-level content of R1010).
* Frames (inner points). A 6A frame is w' in W(R) whose shape on E completes 6A together with the
  planes outside E, with n_w' t conjugate to e(u0). Every element of W(R) of order dividing 6 is
  conjugate to a product of commuting "menu" pieces on orthogonal subsystems: Coxeter elements of
  A1, A2, A5, D4, the D6 class 3-bar 3-bar, and the regular elliptic classes E6(a2), E7(a4),
  E8(a8) (Carter 1972; regular elements: Springer 1974). The lift of each piece is conjugate to
  e(x) with x = rho/h (Kostant) or rho/6 (regular, order 6) or the D6 coordinates
  (0, 1/2, 1/3, 1/6, 1/3, 1/6) (core-56 dictionary). Then n_w' t ~ e(x + s), s in span(R')^perp,
  and the frame exists iff some embedding R' of the pieces has x - P(u0) in (L cap span R')*
  (`Search.run`). This is necessary and sufficient at an inner point.
* Outer points. Necessary tests only: the exact linear test (`outer_linear_test`: some rho' w,
  w in W(R), of the target shape, through the twisted Weyl cosets of the components), and the
  power test (rho^k is inner for k = 2 on plane 3, k = 3 on plane 2; a frame of shape S for
  theta^ gives one of shape S^k for theta^k). Points passing both are reported 'open'.
* Plane 1 never mixes; its frame shape is PHI6 (generic T1) or REFL (its SU(3) point, the outer
  flip class of su(3)_1), and both are tried (`PLANE1_SHAPES`).
* Families (R1036): `family_audit` separates gross multiplicities of (3, 2) and (3b, 2) from the
  net index, the only part every SU(3) x SU(2)-invariant mass or mixing leaves unchanged.

The same search at the generic point reproduces the exact conjugacy in G_A that core-66 left
unprogrammed (R1016): there u0 = V mod Lambda_A*.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction
from functools import cache, reduce
from math import gcd
from pathlib import Path

from strings4d import core_fiftysix as c56
from strings4d import core_fortyseven as c47
from strings4d import core_sixtysix as c66

Fr = Fraction
HALF = Fr(1, 2)
ROOT = Path(__file__).resolve().parents[2]
ZERO16 = tuple([Fr(0)] * 16)
INTERNAL_6A = c56.SIXA / c56.EXTERNAL          # 2^2 3^2 6^2 on the 22 internal left bosons
NEG1_LINE = c56.Shape.from_eig(0, 1, 0, 0)     # -1 on one real direction: 1^-1 2
# Plane 1 never mixes (no Wilson line), so a frame is a product (plane 1) x (the rest). At a
# generic T1 its shape is PHI6. At the SU(3) point the 60-degree rotation is an outer
# automorphism of su(3)_1, conjugate to sigma e(t) with sigma = -s_theta the diagram flip (shape
# REFL) and t on the theta line (Kac: every element of the outer component is), so REFL is also
# available. -1 (MINUS1) is not: its lifts n_{-1} t have t = 1 and order at most 4.
PLANE1_SHAPES = {"generic": c56.PHI6, "su3": c56.REFL}


def dot(a, b) -> Fraction:
    return sum((x * y for x, y in zip(a, b, strict=True)), Fr(0))


def frac(x: Fraction) -> Fraction:
    return x - (x.numerator // x.denominator)


# ------------------------------------------------------------------ integer lattice tools

def _lcm(a: int, b: int) -> int:
    return a * b // gcd(a, b)


def int_kernel(rows: list[list[int]], ncols: int) -> list[list[int]]:
    """Z-basis of {z in Z^ncols : A z = 0} for the integer matrix A (given by rows), by
    unimodular column reduction."""
    A = [list(r) for r in rows]
    U = [[int(i == j) for j in range(ncols)] for i in range(ncols)]   # columns = basis
    piv_col = 0
    for r in range(len(A)):
        if piv_col >= ncols:
            break
        while True:
            nz = [c for c in range(piv_col, ncols) if A[r][c] != 0]
            if not nz:
                break
            c0 = min(nz, key=lambda c: abs(A[r][c]))
            _swap_cols(A, U, piv_col, c0)
            done = True
            for c in range(piv_col + 1, ncols):
                if A[r][c]:
                    q = A[r][c] // A[r][piv_col]
                    _sub_col(A, U, c, piv_col, q)
                    if A[r][c]:
                        done = False
            if done:
                break
        if any(A[r][c] for c in range(piv_col, ncols)):
            piv_col += 1
    return [[U[i][c] for i in range(ncols)] for c in range(piv_col, ncols)]


def _swap_cols(A, U, a, b):
    if a == b:
        return
    for M in (A, U):
        for row in M:
            row[a], row[b] = row[b], row[a]


def _sub_col(A, U, c, p, q):
    for M in (A, U):
        for row in M:
            row[c] -= q * row[p]


def hnf_basis(gens: list[tuple]) -> list[tuple]:
    """A Z-basis of the lattice spanned by rational vectors `gens` (row reduction over Z)."""
    if not gens:
        return []
    den = reduce(_lcm, (x.denominator for g in gens for x in g), 1)
    M = [[int(x * den) for x in g] for g in gens]
    n = len(M[0])
    basis, row = [], 0
    M = [r for r in M if any(r)]
    for col in range(n):
        while True:
            nz = [i for i in range(row, len(M)) if M[i][col] != 0]
            if not nz:
                break
            i0 = min(nz, key=lambda i: abs(M[i][col]))
            M[row], M[i0] = M[i0], M[row]
            done = True
            for i in range(row + 1, len(M)):
                if M[i][col]:
                    q = M[i][col] // M[row][col]
                    M[i] = [a - q * b for a, b in zip(M[i], M[row], strict=True)]
                    if M[i][col]:
                        done = False
            if done:
                break
        if row < len(M) and M[row][col] != 0:
            basis.append(M[row])
            row += 1
        M = M[:row] + [r for r in M[row:] if any(r)]
    return [tuple(Fr(x, den) for x in r) for r in basis]


# ------------------------------------------------------------------ the gauge side

def d16p_generators() -> list[tuple]:
    out = []
    for i in range(15):
        v = [Fr(0)] * 16
        v[i], v[i + 1] = Fr(1), Fr(-1)
        out.append(tuple(v))
    v = [Fr(0)] * 16
    v[14] = v[15] = Fr(1)
    out.append(tuple(v))
    out.append(tuple([HALF] * 16))
    return out


def coset_short(lam: tuple, maxn: Fraction | None = None) -> list[tuple]:
    """Vectors x in D16+ + lam with 0 < x^2 < maxn (default 2)."""
    maxn = Fr(2) if maxn is None else maxn
    out: set = set()
    for half in (0, 1):
        _coset_half(lam, maxn, half, out)
    return sorted(out)


def _coset_half(lam: tuple, maxn: Fraction, half: int, out: set) -> None:
    base = [frac(t + (HALF if half else 0)) for t in lam]
    cands = [[n + b for n in range(-2, 3) if (n + b) ** 2 < maxn] for b in base]
    order = sorted(range(16), key=lambda i: len(cands[i]))
    acc = [Fr(0)] * 16

    def rec(k, nrm):
        if nrm >= maxn:
            return
        if k == 16:
            if nrm > 0 and c47.in_lattice(tuple(a - b for a, b in zip(acc, lam,
                                                                      strict=True))):
                out.add(tuple(acc))
            return
        i = order[k]
        for v in cands[i]:
            acc[i] = v
            rec(k + 1, nrm + v * v)
        acc[i] = Fr(0)
    rec(0, Fr(0))


class Gauge:
    """Lambda_A, its discriminant group (labels) and the short vectors of each coset."""

    def __init__(self, m: c47.Model):
        self.m = m
        self.lines = (m.W, m.W5, m.W6)
        self.lams = {}
        for j, a5, a6 in itertools.product(range(3), range(2), range(2)):
            self.lams[(j, a5, a6)] = c47.add(c47.scal(j, m.W), c47.scal(a5, m.W5),
                                             c47.scal(a6, m.W6))
        self.short: dict[tuple, list] = {}
        seen = set()
        for lam in self.lams.values():
            key = tuple(frac(t) for t in lam)
            if key in seen:
                continue
            seen.add(key)
            for x in coset_short(lam):
                self.short.setdefault(self.label(x), []).append(x)
        self.zero = self.label(ZERO16)
        self._addc: dict = {}
        self._mulc: dict = {}
        self._group()
        self.basis = self._lambda_a_basis()
        self.roots = [tuple(Fr(t) for t in r) for r in c66.lambda_a_roots(m)]

    def d16coset(self, x) -> tuple:
        for k in sorted(self.lams):
            if c47.in_lattice(tuple(a - b for a, b in zip(x, self.lams[k], strict=True))):
                return k
        raise ValueError("not in Lambda_A*")

    def label(self, x) -> tuple:
        return (self.d16coset(x),) + tuple(frac(dot(x, w)) for w in self.lines)

    def _group(self):
        gens = [self.m.W, self.m.W5, self.m.W6] + d16p_generators()
        reps = {self.zero: ZERO16}
        frontier = [ZERO16]
        while frontier:
            nf = []
            for x in frontier:
                for g in gens:
                    y = tuple(a + b for a, b in zip(x, g, strict=True))
                    lab = self.label(y)
                    if lab not in reps:
                        reps[lab] = y
                        nf.append(y)
            frontier = nf
        self.reps = reps

    def add(self, a, b) -> tuple:
        key = (a, b) if a <= b else (b, a)
        if key not in self._addc:
            self._addc[key] = self.label(tuple(x + y for x, y in
                                               zip(self.reps[a], self.reps[b], strict=True)))
        return self._addc[key]

    def mul(self, k: int, a) -> tuple:
        if (k, a) not in self._mulc:
            self._mulc[(k, a)] = self.label(tuple(k * x for x in self.reps[a]))
        return self._mulc[(k, a)]

    def q(self, a) -> Fraction:
        x = self.reps[a]
        return frac(dot(x, x) / 2)

    def b(self, a, c) -> Fraction:
        return frac(dot(self.reps[a], self.reps[c]))

    def part(self, order: int) -> list:
        return [c for c in self.reps if self.mul(order, c) == self.zero]

    def _lambda_a_basis(self) -> list[tuple]:
        """Z-basis of Lambda_A = {P in D16+ : P.W, P.W5, P.W6 in Z}."""
        B = hnf_basis(d16p_generators())
        rows = []
        dens = []
        for w in self.lines:
            c = [dot(b, w) for b in B]
            dens.append(reduce(_lcm, (t.denominator for t in c), 1))
            rows.append(c)
        N = reduce(_lcm, dens, 1)
        # z . (N c_a) = 0 mod N  <=>  z . (N c_a) + N t_a = 0
        A = []
        for a, c in enumerate(rows):
            A.append([int(N * t) for t in c] + [N * int(k == a) for k in range(3)])
        ker = int_kernel(A, 16 + 3)
        gens = [tuple(sum((z[i] * B[i][k] for i in range(16)), Fr(0)) for k in range(16))
                for z in ker]
        return hnf_basis(gens)


# ------------------------------------------------------------------ plane configurations

def plane2_options(g: Gauge) -> list[dict | None]:
    """Plane 2 (theta = 120 degrees): None (generic) or Y2 = Z[omega] y0, y0^2 = a, label c0
    (the label of omega y0 is c0 too), q(c0) = -a/2. a = 2 needs c0 = 0 (pure A2)."""
    out: list[dict | None] = [None]
    for a in (Fr(2, 3), Fr(4, 3), Fr(2)):
        for c in g.part(3):
            if g.q(c) != frac(-a / 2) or (a == 2 and c != g.zero):
                continue
            out.append({"plane": 2, "rank": 2, "gram": ((a, -a / 2), (-a / 2, a)),
                        "labels": (c, c), "a": a})
    return out


def plane3_options(g: Gauge) -> list[dict | None]:
    """Plane 3 (theta = -1): None, a line Z y1 (y1^2 in {1, 2}) or a lattice with reduced basis
    of norms in {1, 2} and y1.y2 in {0, 1/2, 1}; labels in the 2-part, consistent with q, b."""
    D2 = g.part(2)
    out: list[dict | None] = [None]
    for a in (Fr(1), Fr(2)):
        for c in D2:
            if g.q(c) == frac(-a / 2) and not (a == 2 and c != g.zero):
                out.append({"plane": 3, "rank": 1, "gram": ((a,),), "labels": (c,)})
    for a, b, h in ((1, 1, 0), (1, 1, HALF), (1, 2, 0), (1, 2, HALF), (2, 2, 0), (2, 2, HALF),
                    (2, 2, 1)):
        a, b, h = Fr(a), Fr(b), Fr(h)
        for c1 in D2:
            if g.q(c1) != frac(-a / 2):
                continue
            for c2 in D2:
                if g.q(c2) != frac(-b / 2) or g.b(c1, c2) != frac(-h):
                    continue
                out.append({"plane": 3, "rank": 2, "gram": ((a, h), (h, b)),
                            "labels": (c1, c2)})
    return out


def _plane_vectors(gram, rng: int = 3) -> list[tuple]:
    r = len(gram)
    out = []
    for n in itertools.product(range(-rng, rng + 1), repeat=r):
        if any(n):
            nn = sum(n[i] * n[j] * gram[i][j] for i in range(r) for j in range(r))
            if nn <= 2:
                out.append((n, nn))
    return out


# ------------------------------------------------------------------ the point

class Point:
    """Left lattice, roots and twist at one theta-invariant point (p2, p3)."""

    def __init__(self, g: Gauge, p2: dict | None, p3: dict | None):
        self.g, self.p2, self.p3 = g, p2, p3
        self.r2 = 2 if p2 else 0
        self.r3 = p3["rank"] if p3 else 0
        self.dim = 16 + self.r2 + self.r3
        G = [[Fr(int(i == j)) for j in range(self.dim)] for i in range(self.dim)]
        for blk, off in ((p2, 16), (p3, 16 + self.r2)):
            if blk:
                for i, row in enumerate(blk["gram"]):
                    for j, t in enumerate(row):
                        G[off + i][off + j] = t
        self.G = G
        self.s1 = c56.PHI6
        self.roots = self._roots()
        self.L = self._lattice()
        self.Ldual = self._dual()

    def _dual(self) -> list[tuple]:
        B = self.L
        r = len(B)
        M = [[self.ip(B[i], B[j]) for j in range(r)] for i in range(r)]
        inv = _inverse(M)
        return [tuple(sum((inv[i][j] * B[i][k] for i in range(r) if inv[i][j]), Fr(0))
                      for k in range(self.dim)) for j in range(r)]

    def int_gram(self, vecs: list[tuple]):
        """Exact Gram matrix of vectors with gauge part in Z/12 (numpy int64)."""
        import numpy as np
        A = np.array([[int(12 * t) for t in v[:16]] for v in vecs], dtype=np.int64)
        P = np.array([[int(t) for t in v[16:]] for v in vecs], dtype=np.int64).reshape(
            len(vecs), self.dim - 16)
        G6 = np.array([[int(6 * self.G[i][j]) for j in range(16, self.dim)]
                       for i in range(16, self.dim)], dtype=np.int64).reshape(
            self.dim - 16, self.dim - 16)
        tot = A @ A.T + 24 * (P @ G6 @ P.T)
        if np.any(tot % 144):
            raise ValueError("non-integral root Gram")
        return tot // 144

    def ip(self, u, v) -> Fraction:
        s = dot(u[:16], v[:16])
        for i in range(16, self.dim):
            if u[i]:
                for j in range(16, self.dim):
                    if v[j]:
                        s += u[i] * v[j] * self.G[i][j]
        return s

    def label_of(self, n2: tuple, n3: tuple) -> tuple:
        g, c = self.g, self.g.zero
        if self.r2:
            c = g.add(c, g.mul(sum(n2) % 3, self.p2["labels"][0]))
        for k in range(self.r3):
            if n3[k] % 2:
                c = g.add(c, self.p3["labels"][k])
        return c

    def _roots(self) -> list[tuple]:
        g = self.g
        z2, z3 = (Fr(0),) * self.r2, (Fr(0),) * self.r3
        R = [r + z2 + z3 for r in g.roots]
        v2 = [((0,) * self.r2, Fr(0))] + (_plane_vectors(self.p2["gram"]) if self.p2 else [])
        v3 = [((0,) * self.r3, Fr(0))] + (_plane_vectors(self.p3["gram"]) if self.p3 else [])
        for (n2, a), (n3, b) in itertools.product(v2, v3):
            yy = a + b
            if yy == 0 or yy > 2:
                continue
            c = self.label_of(n2, n3)
            tail = tuple(Fr(t) for t in n2) + tuple(Fr(t) for t in n3)
            if yy == 2:
                if c == g.zero:
                    R.append(ZERO16 + tail)
                continue
            for x in g.short.get(c, []):
                if dot(x, x) == 2 - yy:
                    R.append(tuple(x) + tail)
        return R

    def _lattice(self) -> list[tuple]:
        z = (Fr(0),) * (self.r2 + self.r3)
        gens = [b + z for b in self.g.basis]
        for k in range(self.r2 + self.r3):
            n = [0] * (self.r2 + self.r3)
            n[k] = 1
            n2, n3 = tuple(n[:self.r2]), tuple(n[self.r2:])
            c = self.label_of(n2, n3)
            gens.append(tuple(self.g.reps[c]) + tuple(Fr(t) for t in n))
        return hnf_basis(gens)

    # -- the rotation on the plane coordinates
    def rho(self, v: tuple) -> tuple:
        v = list(v)
        if self.r2:
            m1, m2 = v[16], v[17]
            v[16], v[17] = -m2, m1 - m2
        for k in range(16 + self.r2, self.dim):
            v[k] = -v[k]
        return tuple(v)

    def pure(self, plane: int) -> list[tuple]:
        lo = 16 if plane == 2 else 16 + self.r2
        hi = lo + (self.r2 if plane == 2 else self.r3)
        return [r for r in self.roots if not any(r[:16]) and
                all(r[k] == 0 for k in range(16, self.dim) if not lo <= k < hi)
                and any(r[lo:hi])]

    def inner_shift(self, plane: int) -> tuple | None:
        """x_rho for the rotation of one enhanced plane if it is a Weyl element of the pure
        torus roots (A1^2 or the line A1 for plane 3, A2 for plane 2); None if outer."""
        P = self.pure(plane)
        if plane == 3:
            if self.r3 == 1:
                return tuple(t / 4 for t in P[0]) if P else None
            for b1 in P:
                for b2 in P:
                    if self.ip(b1, b2) == 0 and b1 < b2:
                        return tuple((s + t) / 4 for s, t in zip(b1, b2, strict=True))
            return None
        for b1 in P:
            for b2 in P:
                if self.ip(b1, b2) == -1:
                    return tuple((s + t) / 3 for s, t in zip(b1, b2, strict=True))
        return None

    def mixed(self) -> bool:
        return any(any(r[:16]) and any(r[16:]) for r in self.roots)

    def outside_shape(self) -> c56.Shape:
        """Shape of theta^ outside E: plane 1 (s1: the 60-degree rotation PHI6, or at the SU(3)
        point of plane 1 the reflection shape REFL of the outer component, see PLANE1_SHAPES),
        and the planes 2, 3 where they are not enhanced."""
        sh = self.s1
        sh = sh * (c56.PHI3 if not self.p2 else c56.Shape())
        if not self.p3:
            sh = sh * c56.MINUS1
        elif self.r3 == 1:
            sh = sh * NEG1_LINE
        return sh

    def target(self, power: int = 1) -> c56.Shape:
        tot = INTERNAL_6A / self.outside_shape()
        return shape_power(tot, power) if power != 1 else tot


def shape_power(s: c56.Shape, k: int) -> c56.Shape:
    """Frame shape of sigma^k: a d-cycle becomes gcd(d, k) cycles of length d / gcd(d, k)."""
    m: Counter = Counter()
    for d in (1, 2, 3, 6):
        e = gcd(d, k)
        m[d // e] += s.m[d] * e
    return c56.Shape(dict(m))


# ------------------------------------------------------------------ the menu of Weyl pieces

D6A2_COORDS = (HALF, Fr(1, 3), Fr(1, 3), Fr(1, 6), Fr(1, 6), Fr(0))   # dominant order


def _d_values(u) -> list[Fraction]:
    """Values of a D_n coordinate vector on the simple roots e1-e2, ..., e_{n-1}+e_n."""
    n = len(u)
    return [u[i] - u[i + 1] for i in range(n - 1)] + [u[n - 2] + u[n - 1]]


# name: (Dynkin type, rank, char-poly exponents (n2, n3, n6) of Phi2, Phi3, Phi6, values)
MENU = {
    "A1": ("A", 1, (1, 0, 0), [HALF]),
    "A2": ("A", 2, (0, 1, 0), [Fr(1, 3)] * 2),
    "A5": ("A", 5, (1, 1, 1), [Fr(1, 6)] * 5),
    "D4": ("D", 4, (2, 0, 1), [Fr(1, 6)] * 4),
    "D6a2": ("D", 6, (2, 0, 2), _d_values(D6A2_COORDS)),
    "E6a2": ("E", 6, (0, 1, 2), [Fr(1, 6)] * 6),
    "E7a4": ("E", 7, (1, 0, 3), [Fr(1, 6)] * 7),
    "E8a8": ("E", 8, (0, 0, 4), [Fr(1, 6)] * 8),
}


def dynkin_edges(kind: str, n: int) -> list[tuple[int, int]]:
    """Edges of the Dynkin diagram (Bourbaki labels, 0-based)."""
    if kind == "A":
        return [(i, i + 1) for i in range(n - 1)]
    if kind == "D":
        return [(i, i + 1) for i in range(n - 2)] + [(n - 3, n - 1)]
    # E_n: chain 0-2-3-4-...-(n-1), node 1 attached to 3
    return [(0, 2), (1, 3)] + [(i, i + 1) for i in range(2, n - 1)]


def char_exponents(s: c56.Shape) -> tuple[int, int, int, int]:
    """(a1, n2, n3, n6): eigenvalue 1 count and exponents of Phi2, Phi3, Phi6 in det(x - w)."""
    a1, a2, a3, a6 = s.eig()
    return a1, a2, a3, a6


@cache
def menu_combos(n2: int, n3: int, n6: int) -> tuple[tuple[str, ...], ...]:
    """Multisets of menu pieces whose characteristic polynomials multiply to
    Phi2^n2 Phi3^n3 Phi6^n6."""
    names = sorted(MENU)
    out = []

    def rec(i, rest, acc):
        if rest == (0, 0, 0):
            out.append(tuple(acc))
            return
        if i == len(names):
            return
        nm = names[i]
        e = MENU[nm][2]
        k = 0
        r = rest
        while True:
            rec(i + 1, r, acc + [nm] * k)
            r = tuple(a - b for a, b in zip(r, e, strict=True))
            k += 1
            if min(r) < 0:
                break
    rec(0, (n2, n3, n6), [])
    return tuple(sorted(set(out)))


# ------------------------------------------------------------------ frame search

class Search:
    """Search for menu embeddings R' in R with x - P(u0) in (L cap span R')*, modulo the
    Weyl group W(R_0) of the roots with u0.alpha in Z (it fixes u0 mod L, so it maps
    solutions to solutions)."""

    def __init__(self, pt: Point, u0: tuple):
        self.pt, self.u0 = pt, u0
        self.R = list(pt.roots)
        n = len(self.R)
        self.idx = {r: i for i, r in enumerate(self.R)}
        self.gram = pt.int_gram(self.R).tolist() if n else []
        self.val = [frac(row[0]) for row in _ip_matrix(pt, self.R, [u0])] if n else []
        self.R0 = [i for i in range(n) if self.val[i] == 0]
        self._refl: dict[int, list[int]] = {}
        self._embcache: dict = {}
        self._rl: list | None = None
        self._uv: list = []
        self._int = None
        self._pg: dict = {}

    def refl(self, a: int) -> list[int]:
        """Permutation of root indices by the reflection in root a."""
        if a not in self._refl:
            import numpy as np
            if self._int is None:
                self._int = _int_rows(self.R)
                self._key = {row.tobytes(): i for i, row in enumerate(self._int)}
                self._G = np.array(self.gram, dtype=np.int64)
            img = self._int - np.outer(self._G[:, a], self._int[a])
            self._refl[a] = [self._key[row.tobytes()] for row in img]
        return self._refl[a]

    def stab_gens(self, chosen: list[int]) -> list[int]:
        """Reflections generating W(R_0 cap chosen^perp)."""
        cand = [a for a in self.R0 if all(self.gram[a][c] == 0 for c in chosen)]
        return cand

    def embeddings(self, name: str, allowed: list[int]) -> list[tuple]:
        kind, n, _, vals = MENU[name]
        E = dynkin_edges(kind, n)
        adj = {(a, b) for a, b in E} | {(b, a) for a, b in E}
        cand = [[i for i in allowed if self.val[i] == frac(v)] for v in vals]
        out = []
        acc: list[int] = []
        g = self.gram

        def rec(k):
            if k == n:
                out.append(tuple(acc))
                return
            for r in cand[k]:
                if all(g[r][s] == (-1 if (k, j) in adj else 0) for j, s in enumerate(acc)):
                    acc.append(r)
                    rec(k + 1)
                    acc.pop()
        rec(0)
        return out

    def orbit_reps(self, embs: list[tuple], gens: list[int]) -> list[tuple]:
        """One embedding per orbit of the group generated by the reflections `gens`."""
        todo = set(embs)
        reps = []
        perms = [self.refl(a) for a in gens]
        while todo:
            e = todo.pop()
            reps.append(e)
            stack = [e]
            seen = {e}
            while stack:
                f = stack.pop()
                for p in perms:
                    h = tuple(p[i] for i in f)
                    if h not in seen:
                        seen.add(h)
                        todo.discard(h)
                        stack.append(h)
        return reps

    def _coords(self) -> None:
        """Coordinates of every root in the basis of L (integers) and its exact value on u0,
        stored as integers: values times M, with M = 12 * (common denominator)."""
        if self._rl is None:
            import numpy as np
            pt = self.pt
            rl = _ip_matrix(pt, self.R, pt.Ldual)
            if any(t.denominator != 1 for row in rl for t in row):
                raise ValueError("root outside L")
            self._rl = np.array([[int(t) for t in row] for row in rl],
                                dtype=np.int64).reshape(len(self.R), len(pt.Ldual))
            uv = [row[0] for row in _ip_matrix(pt, self.R, [self.u0])]
            den = reduce(_lcm, (t.denominator for t in uv), 1)
            self._M = 12 * den
            self._uv = np.array([int(t * self._M) for t in uv], dtype=np.int64)

    def piece_gens(self, name: str, simple: tuple) -> list[tuple]:
        """For each generator v of P(R')/Q(R') of one piece: (12 * coordinates of v in the
        basis of L mod 12, M * (x - u0).v mod M, order). v and x are fixed rational
        combinations of the simple roots (inverse Cartan matrix), so both reduce to the
        precomputed root data."""
        key = (name, simple)
        if key in self._pg:
            return self._pg[key]
        self._coords()
        idx = list(simple)
        out = []
        for coef12, xv, order in _piece_data(name):
            lc = (coef12 @ self._rl[idx]) % 12
            uv = int(coef12 @ self._uv[idx])            # 12 * M * (u0.v)
            if uv % 12:
                raise ValueError("unexpected denominator")
            xm = xv * self._M
            out.append((lc, (int(xm) - uv // 12) % self._M, order))
            if xm.denominator != 1:
                raise ValueError("unexpected denominator")
        self._pg[key] = out
        return out

    def glue_ok(self, parts: list[tuple[str, tuple]]) -> bool:
        """x - P(u0) in (L cap span R')*. L cap span R' = Q(R') + (P(R') cap L), and x - u0 is
        integral on Q(R') by the value matching, so test d = x - u0 on the classes of
        P(R')/Q(R') that lie in L."""
        gens = [g for nm, f in parts for g in self.piece_gens(nm, f)]
        if not gens:
            return True
        for ks in itertools.product(*(range(o) for _, _, o in gens)):
            if not any(ks):
                continue
            tot = sum(k * g[0] for k, g in zip(ks, gens, strict=True) if k)
            if not (tot % 12).any():
                if sum(k * g[1] for k, g in zip(ks, gens, strict=True) if k) % self._M:
                    return False
        return True

    def root_orbit_reps(self, cand: list[int], gens: list[int]) -> list[int]:
        """One root per orbit of the reflection group generated by `gens` on `cand`."""
        todo = set(cand)
        perms = [self.refl(a) for a in gens]
        reps = []
        for c in cand:
            if c not in todo:
                continue
            reps.append(c)
            stack = [c]
            todo.discard(c)
            while stack:
                x = stack.pop()
                for p in perms:
                    y = p[x]
                    if y in todo:
                        todo.discard(y)
                        stack.append(y)
        return reps

    def run(self, combo: tuple[str, ...], first_only: bool = True) -> list:
        """Embeddings of the multiset `combo` on mutually orthogonal root sets passing glue.
        Simple roots are placed one at a time, each up to the reflections in roots of R_0
        orthogonal to everything placed so far (they fix u0 mod L and the placed roots)."""
        names = sorted(combo, key=lambda nm: (-MENU[nm][1], nm))
        found: list = []
        n = len(self.R)
        g = self.gram
        plan = []
        for i, nm in enumerate(names):
            kind, r, _, vals = MENU[nm]
            adj = {(a, b) for a, b in dynkin_edges(kind, r)}
            adj |= {(b, a) for a, b in adj}
            for k in range(r):
                plan.append((i, k, r, adj, frac(Fr(vals[k]))))

        import numpy as np
        G = np.array(g, dtype=np.int64).reshape(n, n)
        vals = {v for *_, v in plan}
        vmask = {v: np.array([self.val[x] == v for x in range(n)], dtype=bool) for v in vals}
        r0 = np.zeros(n, dtype=bool)
        r0[self.R0] = True
        perms = {}

        def perm(a):
            if a not in perms:
                perms[a] = np.array(self.refl(a), dtype=np.int64)
            return perms[a]

        def orbit_reps(cand_idx, gens_idx):
            if len(cand_idx) <= 1 or len(gens_idx) == 0:
                return list(cand_idx)
            lab = np.arange(n)
            P = np.stack([perm(int(a)) for a in gens_idx])
            while True:
                new = np.minimum(lab, lab[P].min(axis=0))
                if np.array_equal(new, lab):
                    break
                lab = new
            seen, reps = set(), []
            for c in cand_idx:
                if lab[c] not in seen:
                    seen.add(lab[c])
                    reps.append(int(c))
            return reps

        def rec(step, orth, chain, parts):
            if found and first_only:
                return
            if step == len(plan):
                if self.glue_ok(parts):
                    found.append(list(parts))
                return
            i, k, r, adj, v = plan[step]
            m = orth & vmask[v]
            fix = orth.copy()
            for j, y in enumerate(chain):
                m &= G[:, y] == (-1 if (k, j) in adj else 0)
                fix &= G[:, y] == 0
            cand = np.nonzero(m)[0]
            if len(cand) == 0:
                return
            gens = np.nonzero(fix & r0)[0]
            for x in orbit_reps(cand, gens):
                nchain = chain + [x]
                if k == r - 1:
                    piece = (names[i], tuple(nchain))
                    if self.glue_ok([piece]):
                        o2 = orth.copy()
                        for y in nchain:
                            o2 &= G[:, y] == 0
                        rec(step + 1, o2, [], parts + [piece])
                else:
                    rec(step + 1, orth, nchain, parts)
        rec(0, np.ones(n, dtype=bool), [], [])
        return found


@cache
def _piece_data(name: str) -> tuple:
    """(coefficients of a minuscule weight on the simple roots, x.weight, order) for the
    generators of P/Q of one menu piece; x is the piece's torus element (x.alpha_i = vals)."""
    import numpy as np
    kind, n, _, vals = MENU[name]
    C = [[Fr(2 if i == j else 0) for j in range(n)] for i in range(n)]
    for a, b in dynkin_edges(kind, n):
        C[a][b] = C[b][a] = Fr(-1)
    if kind == "A":
        nodes = [(0, n + 1)]
    elif kind == "D":
        nodes = [(n - 2, 2), (n - 1, 2)] if n % 2 == 0 else [(n - 1, 4)]
    else:
        nodes = {6: [(0, 3)], 7: [(6, 2)], 8: []}[n]
    out = []
    for node, order in nodes:
        coef = _solve(C, [Fr(int(i == node)) for i in range(n)])
        xv = sum((c * Fr(v) for c, v in zip(coef, vals, strict=True)), Fr(0))
        coef12 = np.array([int(12 * c) for c in coef], dtype=np.int64)
        assert all((12 * c).denominator == 1 for c in coef)
        out.append((coef12, xv, order))
    return tuple(out)


def _solve(M, b):
    """Exact Gaussian elimination."""
    n = len(M)
    A = [list(M[i]) + [Fr(b[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [a - f * bb for a, bb in zip(A[r], A[c], strict=True)]
    return [A[i][n] / A[i][i] for i in range(n)]


def _orth_complement(pt: Point, span: list[tuple]) -> list[tuple]:
    """Basis of {v in E : ip(v, s) = 0 for s in span} (rational)."""
    n = pt.dim
    rows = [[sum((s[i] * pt.G[i][j] for i in range(n)), Fr(0)) for j in range(n)] for s in span]
    # null space of rows (rational)
    A = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        A[r] = [t / A[r][c] for t in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r], strict=True)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        v = [Fr(0)] * n
        v[f] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -A[i][f]
        out.append(tuple(v))
    return out


def rank_of(pt: Point, vecs: list[tuple]) -> int:
    """Rank of a set of vectors (exact: integer coordinates times 12, numpy rank of small
    integer matrices)."""
    import numpy as np
    return int(np.linalg.matrix_rank(_int_rows(vecs).astype(float))) if vecs else 0


def _ip_matrix(pt: Point, rows: list[tuple], cols: list[tuple]) -> list[list[Fraction]]:
    """Exact inner products ip(r, c) for r in rows (coordinates in Z/12), via integers."""
    import numpy as np
    K = [[sum((pt.G[k][j] * c[j] for j in range(pt.dim) if c[j] and pt.G[k][j]), Fr(0))
          for c in cols] for k in range(pt.dim)]
    den = reduce(_lcm, (t.denominator for row in K for t in row), 1)
    KI = np.array([[int(t * den) for t in row] for row in K], dtype=object)
    A = _int_rows(rows).astype(object)
    P = A.dot(KI)
    return [[Fr(int(t), 12 * den) for t in row] for row in P]


def _independent(vecs: list[tuple]) -> list[tuple]:
    """A maximal linearly independent subset (greedy)."""
    import numpy as np
    A = _int_rows(vecs).astype(float)
    keep: list[int] = []
    for i in range(len(vecs)):
        if np.linalg.matrix_rank(A[keep + [i]]) == len(keep) + 1:
            keep.append(i)
            if len(keep) == A.shape[1]:
                break
    return [vecs[i] for i in keep]


def _int_rows(vecs: list[tuple]):
    """Coordinates times 12 as an int64 matrix (all our coordinates lie in Z/12)."""
    import numpy as np
    rows = []
    for v in vecs:
        row = []
        for t in v:
            d = t.denominator
            if 12 % d:
                raise ValueError("coordinate outside Z/12")
            row.append(t.numerator * (12 // d))
        rows.append(row)
    return np.array(rows, dtype=np.int64).reshape(len(vecs), len(vecs[0]) if vecs else 0)


def _inverse(M):
    """Exact inverse (Gauss-Jordan)."""
    n = len(M)
    A = [list(M[i]) + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        A[c] = [t / piv for t in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c], strict=True)]
    return [row[n:] for row in A]


# ------------------------------------------------------------------ outer points: linear part

# Eigenvalues are stored as counts over angles a/6 (a = 0..5); a Phi-exponent vector
# (e1, e2, e3, e6) means Phi1^e1 Phi2^e2 Phi3^e3 Phi6^e6.
_PHI_ANGLES = ((0,), (3,), (2, 4), (1, 5))


def _exps_to_angles(e) -> list[int]:
    return [a for k, ang in zip(e, _PHI_ANGLES, strict=True) for a in ang for _ in range(k)]


def _angles_to_exps(angles) -> tuple[int, int, int, int] | None:
    c = Counter(a % 6 for a in angles)
    if c[2] != c[4] or c[1] != c[5]:
        return None
    return (c[0], c[3], c[2], c[1])


def _roots_expand(e, ell: int) -> tuple[int, int, int, int] | None:
    """Eigenvalues of a map on an orbit of ell components whose ell-th power has eigenvalues e:
    every eigenvalue lambda contributes all ell-th roots of lambda. None if one is not a 6th root
    of unity."""
    out = []
    for a in _exps_to_angles(e):
        for j in range(ell):
            t = a + 6 * j
            if t % ell:
                return None
            out.append(t // ell)
    return _angles_to_exps(out)


def _add(e, f):
    return tuple(x + y for x, y in zip(e, f, strict=True))


_CYCLE_POS = {1: (1, 0, 0, 0), 2: (1, 1, 0, 0), 3: (1, 0, 1, 0), 6: (1, 1, 1, 1)}
_CYCLE_NEG = {1: (0, 1, 0, 0), 3: (0, 1, 0, 1)}


@cache
def _signed_cycle_exps(n: int, parity: int, allow_neg: bool = True) -> frozenset:
    """Phi-exponent vectors of signed permutations of n letters with cycles of length 1, 2, 3, 6
    (positive) and 1, 3 (negative), with number of negative cycles = parity mod 2."""
    out = set()
    # memoised on (rest, acc, neg) through the set of states
    states = {(n, (0, 0, 0, 0), 0)}
    while states:
        nxt = set()
        for rest, acc, neg in states:
            if rest == 0:
                if neg % 2 == parity:
                    out.add(acc)
                continue
            for k, e in _CYCLE_POS.items():
                if k <= rest:
                    nxt.add((rest - k, _add(acc, e), neg % 2))
            if allow_neg:
                for k, e in _CYCLE_NEG.items():
                    if k <= rest:
                        nxt.add((rest - k, _add(acc, e), (neg + 1) % 2))
        states = nxt
    return frozenset(out)


def _e_roots(n: int) -> list[tuple]:
    """Roots of E8 (coordinates in R^8), and E7, E6 as the roots orthogonal to an A1, A2."""
    R = []
    for i in range(8):
        for j in range(i + 1, 8):
            for si in (1, -1):
                for sj in (1, -1):
                    v = [Fr(0)] * 8
                    v[i], v[j] = Fr(si), Fr(sj)
                    R.append(tuple(v))
    for signs in itertools.product((HALF, -HALF), repeat=8):
        if sum(1 for t in signs if t < 0) % 2 == 0:
            R.append(tuple(signs))
    if n == 8:
        return R
    a = (HALF,) * 8
    b = (Fr(0),) * 6 + (Fr(1), Fr(1))
    R = [r for r in R if dot(r, a) == 0]
    if n == 7:
        return R
    return [r for r in R if dot(r, b) == 0]


@cache
def _e_class_exps(n: int) -> frozenset:
    """Phi-exponent vectors of the elements of W(E_n) of order dividing 6: the menu combinations
    that embed orthogonally in E_n (each such element is conjugate to one of them)."""
    R = _e_roots(n)
    idx = {r: i for i, r in enumerate(R)}
    gram = [[int(dot(a, b)) for b in R] for a in R]
    srch = _AbstractSearch(R, idx, gram)
    out = set()
    for n2 in range(n + 1):
        for n3 in range(n // 2 + 1):
            for n6 in range(n // 2 + 1):
                for combo in menu_combos(n2, n3, n6):
                    rk = sum(MENU[nm][1] for nm in combo)
                    if rk <= n and srch.fits(combo):
                        out.add((n - rk, n2, n3, n6))
    return frozenset(out)


class _AbstractSearch:
    """Orthogonal embeddings of menu pieces in a root system, values ignored, modulo the
    Weyl group of the roots orthogonal to the pieces already placed."""

    def __init__(self, R, idx, gram):
        self.R, self.idx, self.gram = R, idx, gram
        self._refl: dict[int, list[int]] = {}
        self._int = None

    refl = Search.refl
    root_orbit_reps = Search.root_orbit_reps

    def fits(self, combo) -> bool:
        """Do the pieces embed on mutually orthogonal root sets? Simple roots are placed one at
        a time, each up to the reflections that fix everything placed so far."""
        names = sorted(combo, key=lambda nm: (-MENU[nm][1], nm))
        n = len(self.R)
        g = self.gram
        plan = []                          # (piece index, position k, required ips with chain)
        for i, nm in enumerate(names):
            kind, r, _, _ = MENU[nm]
            adj = {(a, b) for a, b in dynkin_edges(kind, r)}
            adj |= {(b, a) for a, b in adj}
            for k in range(r):
                plan.append((i, k, adj))

        def rec(step, placed, chain):
            if step == len(plan):
                return True
            i, k, adj = plan[step]
            if k == 0:
                chain = []
            cand = [x for x in range(n)
                    if all(g[x][y] == 0 for y in placed)
                    and all(g[x][y] == (-1 if (k, j) in adj else 0) for j, y in enumerate(chain))]
            fixed = placed + chain
            gens = [x for x in range(n) if all(g[x][y] == 0 for y in fixed)]
            for x in self.root_orbit_reps(cand, gens):
                nchain = chain + [x]
                if step + 1 < len(plan) and plan[step + 1][1] == 0:
                    if rec(step + 1, placed + nchain, []):
                        return True
                elif rec(step + 1, placed, nchain):
                    return True
            return False
        return rec(0, [], [])


def _matrix_exps(M) -> tuple[int, int, int, int] | None:
    """Phi-exponents of an integer/rational matrix of order dividing 6 (None otherwise)."""
    import sympy as sp
    A = sp.Matrix(M)
    n = A.shape[0]
    if A ** 6 != sp.eye(n):
        return None
    f = {k: n - (A ** k - sp.eye(n)).rank() for k in (1, 2, 3, 6)}
    e1 = f[1]
    e2 = f[2] - e1
    e3 = (f[3] - e1) // 2
    e6 = (f[6] - e1 - e2 - 2 * e3) // 2
    return (e1, e2, e3, e6)


@cache
def _d4_triality_exps() -> frozenset:
    """Phi-exponents of the elements of W(D4) x triality of order dividing 6 (brute force)."""
    simple = [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)]
    # triality: alpha1 -> alpha3 -> alpha4 -> alpha1, alpha2 fixed; as a matrix on R^4
    import sympy as sp
    S = sp.Matrix(simple).T
    T_img = sp.Matrix([simple[2], simple[1], simple[3], simple[0]]).T
    tau = T_img * S.inv()
    out = set()
    for perm in itertools.permutations(range(4)):
        for signs in itertools.product((1, -1), repeat=4):
            if signs.count(-1) % 2:
                continue
            W = sp.zeros(4, 4)
            for i, (p, sg) in enumerate(zip(perm, signs, strict=True)):
                W[p, i] = sg
            e = _matrix_exps(W * tau)
            if e is not None:
                out.add(e)
    return frozenset(out)


def _component_type(nroots: int, rank: int) -> tuple[str, int]:
    if nroots == rank * (rank + 1):
        return ("A", rank)
    if nroots == 2 * rank * (rank - 1):
        return ("D", rank)
    return ("E", rank)


def _coset_exps(kind: str, n: int, tau: int) -> frozenset:
    """Phi-exponent vectors of the elements of W(K) tau of order dividing 6, for a component K
    and the order tau (1, 2, 3) of the diagram automorphism class."""
    if tau == 1:
        if kind == "A":
            return frozenset(_add(e, (-1, 0, 0, 0)) for e in _signed_cycle_exps(n + 1, 0, False))
        if kind == "D":
            return _signed_cycle_exps(n, 0)
        return _e_class_exps(n)
    if tau == 3:
        return _d4_triality_exps()
    if kind == "D":
        return _signed_cycle_exps(n, 1)
    base = _coset_exps(kind, n, 1)                          # A_n (n >= 2), E6: tau W = -W
    return frozenset((e2, e1, e6, e3) for e1, e2, e3, e6 in base)


def outer_linear_test(pt: Point, target: c56.Shape) -> dict:
    """Exact test of the linear part at any point: is there w in W(R) such that rho' w (rho' =
    the action of theta^ on the left lattice: identity on the gauge part, rho on Y) has the
    target shape on E? rho' permutes the components of R; an orbit of ell components K with
    rho'^ell acting on K in the diagram class tau contributes the ell-th roots of the
    eigenvalues of an element of W(K) tau; the complement of the roots contributes rho' itself."""
    S = Search(pt, (Fr(0),) * pt.dim)
    R, g = S.R, S.gram
    n = len(R)
    rho = [S.idx[pt.rho(r)] for r in R]
    comp = [-1] * n
    comps: list[list[int]] = []
    for i in range(n):
        if comp[i] >= 0:
            continue
        comp[i] = len(comps)
        stack, mem = [i], [i]
        while stack:
            a = stack.pop()
            for b in range(n):
                if comp[b] < 0 and g[a][b] != 0:
                    comp[b] = len(comps)
                    stack.append(b)
                    mem.append(b)
        comps.append(mem)
    # a generic vector h for positive systems
    h = [Fr(1, 7 ** (k + 1)) + Fr(k + 1, 1000) for k in range(pt.dim)]
    pos = [pt.ip(r, tuple(h)) > 0 for r in R]
    contributions = []
    seen = set()
    for c, mem in enumerate(comps):
        if c in seen:
            continue
        orbit = [c]
        while True:
            nxt = comp[rho[comps[orbit[-1]][0]]]
            if nxt == c:
                break
            orbit.append(nxt)
        seen.update(orbit)
        ell = len(orbit)
        rank = rank_of(pt, [R[i] for i in mem])
        kind, rk = _component_type(len(mem), rank)
        # sigma = rho'^ell restricted to K, as a permutation of K's roots
        sig = {}
        for i in mem:
            j = i
            for _ in range(ell):
                j = rho[j]
            sig[i] = j
        tau = _diagram_order(mem, sig, pos, g, S)
        exps = set()
        for e in _coset_exps(kind, rk, tau):
            f = _roots_expand(e, ell)
            if f is not None:
                exps.add(f)
        contributions.append((kind, rk, ell, tau, frozenset(exps)))
    # complement of the root span
    span = _independent(R) if R else []
    comp_basis = _orth_complement(pt, span) if span else [tuple(int(i == j) for j in
                                                                 range(pt.dim))
                                                           for i in range(pt.dim)]
    rest = (0, 0, 0, 0)
    if comp_basis:
        imgs = [pt.rho(v) for v in comp_basis]
        M = [[pt.ip(a, b) for b in comp_basis] for a in comp_basis]
        cols = [_solve(M, [pt.ip(v, b) for b in comp_basis]) for v in imgs]
        mat = [[cols[j][i] for j in range(len(comp_basis))] for i in range(len(comp_basis))]
        rest = _matrix_exps(mat)
    tgt = tuple(target.eig())
    reach = {rest}
    for *_, ex in contributions:
        reach = {_add(a, b) for a in reach for b in ex
                 if all(x <= y for x, y in zip(_add(a, b), tgt, strict=True))}
    return {"ok": tgt in reach,
            "components": [(k, r, ell, tau) for k, r, ell, tau, _ in contributions],
            "rest": rest}


def _diagram_order(mem, sig, pos, g, S) -> int:
    """Order of the diagram automorphism class of the permutation sig of the roots of one
    component: bring sig(simple roots) back to the simple roots by reflections."""
    P = [i for i in mem if pos[i]]
    S.refl(P[0])                                   # builds the integer root table
    simple = []
    for a in P:
        dec = False
        for b in P:
            if b != a and g[a][b] == 1:
                j = S._key.get((S._int[a] - S._int[b]).tobytes())
                if j is not None and pos[j]:
                    dec = True
                    break
        if not dec:
            simple.append(a)
    img = [sig[a] for a in simple]
    while True:
        neg = next((k for k, a in enumerate(img) if not pos[a]), None)
        if neg is None:
            break
        p = S.refl(img[neg])
        img = [p[a] for a in img]
    perm = {a: b for a, b in zip(simple, img, strict=True)}
    order, cur = 1, dict(perm)
    while any(cur[a] != a for a in simple):
        cur = {a: perm[cur[a]] for a in simple}
        order += 1
    return order


# ------------------------------------------------------------------ driver

def point_u0(pt: Point) -> tuple[tuple | None, list[int]]:
    """(u_inner, outer planes): u_inner = V + x_rho of the inner enhanced planes."""
    u = tuple(pt.g.m.V) + (Fr(0),) * (pt.r2 + pt.r3)
    outer = []
    for plane, on in ((2, pt.r2), (3, pt.r3)):
        if not on:
            continue
        x = pt.inner_shift(plane)
        if x is None:
            outer.append(plane)
        else:
            u = tuple(a + b for a, b in zip(u, x, strict=True))
    return u, outer


def point_test(pt: Point, first_only: bool = True) -> dict:
    """Frame search at one point. status 'frame' (inner point, frame found: 6A), 'none' (no
    frame: exact at inner points; at outer points either the linear part already fails or the
    power theta^k fails) or 'open' (outer point that passes both necessary tests)."""
    u, outer = point_u0(pt)
    tgt1 = pt.target(1)
    if not tgt1.valid():
        return {"kind": "inner" if not outer else "outer", "status": "none", "frame": None,
                "why": "target"}
    if outer:
        lin = outer_linear_test(pt, tgt1)
        if not lin["ok"]:
            return {"kind": "outer", "status": "none", "frame": None, "why": "linear",
                    "components": lin["components"]}
        k = {(3,): 2, (2,): 3}.get(tuple(outer))
        if k is None:
            return {"kind": "outer", "status": "open", "frame": None, "why": "outer23",
                    "components": lin["components"]}
    else:
        k = 1
    tgt = pt.target(k)
    a1, n2, n3, n6 = tgt.eig()
    uk = tuple(k * t for t in u)
    srch = Search(pt, uk)
    combos = [c for c in menu_combos(n2, n3, n6)
              if sum(MENU[nm][1] for nm in c) == pt.dim - a1]
    found = None
    for c in combos:
        f = srch.run(c, first_only)
        if f:
            found = (c, f[0])
            break
    if k == 1:
        return {"kind": "inner", "status": "frame" if found else "none", "frame": found,
                "target": repr(tgt)}
    return {"kind": "outer", "status": "open" if found else "none", "frame": None,
            "why": f"power{k}", "power_frame": found[0] if found else None,
            "target": repr(tgt), "components": lin["components"]}


def model_frames(m: c47.Model, generic: bool = True,
                 plane1: tuple[str, ...] = ("generic", "su3")) -> dict:
    """R1031-R1033 for one model: the exact search at the generic point (G_A) and at every
    mixing point, for each frame shape of plane 1; verdict '6A' (a frame at an inner point),
    'not 6A' (every point excluded) or 'undecided' (no frame found, some outer point passes the
    necessary tests)."""
    g = Gauge(m)
    rows = []
    pts = ([Point(g, None, None)] if generic else []) + mixing_points(g)
    for p1 in plane1:
        for pt in pts:
            pt.s1 = PLANE1_SHAPES[p1]
            r = point_test(pt)
            rows.append({"plane1": p1, "mixed": pt.mixed(),
                         "point": point_label(pt) if (pt.p2 or pt.p3) else "generic",
                         "kind": r["kind"], "status": r["status"], "why": r.get("why"),
                         "pieces": r["frame"][0] if r["frame"] else None})
            if r["status"] == "frame":
                break
        if rows and rows[-1]["status"] == "frame":
            break
    st = {x["status"] for x in rows}
    verdict = "6A" if "frame" in st else ("undecided" if "open" in st else "not 6A")
    return {"verdict": verdict, "points": rows, "n_points": len(rows)}


# ------------------------------------------------------------------ R1036: the family audit

def family_audit(m: c47.Model) -> dict:
    """Net index versus multiplicities. For every level-1 regular SU(3) x SU(2) of the unbroken
    group (the embeddings of core_sixtyone.q_index_bound), the gross numbers of left-handed
    (3, 2) and (3b, 2) multiplets (hidden charges summed, before any mass term) and the net
    index n(3, 2) - n(3b, 2), which no SU(3) x SU(2)-invariant mass term, mixing or moduli
    change can alter."""
    from strings4d import core_sixtyone as c61
    from strings4d.lie_weights import decompose
    comps = c61._component_supports(m)
    spec = c47.spectrum(m)
    rows = []
    for a, ca in enumerate(comps):
        if ca[0] == "E":
            continue
        col = c61._chain(ca[3], 2, set())
        if col is None:
            continue
        used = {i for r in col for i in range(16) if r[i]}
        for b, cb in enumerate(comps):
            if cb[0] == "E":
                continue
            weak = c61._chain(cb[3], 1, used if a == b else set())
            if weak is None:
                continue
            simple = col + weak
            w: Counter = Counter()
            for st in spec:
                lab = tuple(int(c47.dot(st["p"], r)) for r in simple)
                w[(((lab[0], lab[1]), (lab[2],)), ())] += st["mult"]
            cnt = decompose(w, (2, 1))
            plus = cnt.get((((1, 0), (1,)), ()), 0)
            minus = cnt.get((((0, 1), (1,)), ()), 0)
            rows.append({"colour": (ca[0], ca[1]), "weak": (cb[0], cb[1]),
                         "n32": plus, "n3b2": minus, "net": plus - minus})
    best = max(rows, key=lambda r: (abs(r["net"]), -min(r["n32"], r["n3b2"])), default=None)
    return {"embeddings": rows, "max_net": max((abs(r["net"]) for r in rows), default=0),
            "best": best,
            "max_gross": max((max(r["n32"], r["n3b2"]) for r in rows), default=0),
            "gross_ge3_net_lt3": sum(1 for r in rows if max(r["n32"], r["n3b2"]) >= 3
                                     and abs(r["net"]) < 3)}


# ------------------------------------------------------------------ R1031-R1033: all points

def _gram_automorphisms(gram) -> list[tuple]:
    """Integer 2x2 matrices g (columns = images of y1, y2) with g^T gram g = gram."""
    out = []
    rng = range(-2, 3)
    for a, b, c, d in itertools.product(rng, repeat=4):
        if a * d - b * c not in (1, -1):
            continue
        cols = ((a, c), (b, d))
        ok = all(sum(cols[i][k] * cols[j][q] * gram[k][q] for k in range(2) for q in range(2))
                 == gram[i][j] for i in range(2) for j in range(2))
        if ok:
            out.append(cols)
    return out


def _canonical_p3(g: Gauge, p3: dict) -> tuple:
    if p3["rank"] == 1:
        return (1, p3["gram"], p3["labels"])
    best = None
    for cols in _gram_automorphisms(p3["gram"]):
        labs = []
        for col in cols:
            c = g.zero
            for k in range(2):
                if col[k] % 2:
                    c = g.add(c, p3["labels"][k])
            labs.append(c)
        key = tuple(labs)
        best = key if best is None or key < best else best
    return (2, p3["gram"], best)


def mixing_points(g: Gauge, mixed_only: bool = False) -> list[Point]:
    """Every point (up to isometries of Y) where each enhanced plane carries roots; with
    mixed_only, only those where at least one root mixes gauge and torus (points without mixed
    roots are products, which R1011 covers for the plane-1 shape PHI6)."""
    P2 = [None]
    seen2 = set()
    for p2 in plane2_options(g)[1:]:
        key = (p2["a"], min(p2["labels"][0], g.mul(2, p2["labels"][0])))
        if key not in seen2:
            seen2.add(key)
            P2.append(p2)
    P3 = [None]
    seen3 = set()
    for p3 in plane3_options(g)[1:]:
        key = _canonical_p3(g, p3)
        if key not in seen3:
            seen3.add(key)
            P3.append(p3)
    out = []
    for p2, p3 in itertools.product(P2, P3):
        if p2 is None and p3 is None:
            continue
        pt = Point(g, p2, p3)
        if mixed_only and not pt.mixed():
            continue
        if p2 and not any(any(r[16:18]) for r in pt.roots):
            continue
        if p3 and not any(any(r[16 + pt.r2:]) for r in pt.roots):
            continue
        out.append(pt)
    return out


def point_label(pt: Point) -> dict:
    return {"p2": None if not pt.p2 else str(pt.p2["a"]),
            "p3": None if not pt.p3 else [pt.p3["rank"],
                                          [[str(t) for t in r] for r in pt.p3["gram"]]],
            "roots": len(pt.roots)}
