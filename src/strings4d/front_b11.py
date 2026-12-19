"""Front B-11: the family Z3 as a fixed-point-free affine symmetry, and a chirality counter for any
plane in the shift frame.

Author: opus-5.5-high (2026-12-17). Note: notes/front-b-11.md (R1300-R1306). Issue #606.

Three pieces.

1. Family symmetries (R1300-R1302). In the shift frame the theta^k-twisted states have left
   momenta in the affine lattice L* + kV. A lattice symmetry tau of order 3 with
   lambda = tau V - V in L commutes with the orbifold and acts on L* + kV by the affine map
   p -> tau p + k lambda. It has a fixed point iff k lambda lies in (1 - tau) L*: the class of
   k lambda in H^1(Z3, L*) = ker(1 + tau + tau^2) / (1 - tau) L*. That group is killed by 3, so tau
   is never free on the sectors with 3 | k and is free on the four sectors twisted in the 1/3 plane
   (k = 1, 2, 4, 5) iff [lambda] != 0. For the 6A-shaped Weyl elements of N(A5^4 D4) the cycle-wise
   tau = g^(l/3) on every cycle of length l divisible by 3 is the only candidate; it exists for the
   four profiles with (6)(6)(3,3) in the A5 blocks, and is then free for every lift and every plane.

2. A plane-independent chirality counter (R1303). Input: the same data as the exact modular
   engine of front_a3 (Grams of Gamma, the right rotation, the left shift). For each sector the
   massless left momenta are the norm-2 vectors of P_k + kV, where P_k is the left projection of
   {p in Gamma : p_R orthogonal to the theta^k-fixed right plane}; the torsion rule of R1292 is no
   longer an input. The sign rules come from the right-moving Ramond weights q = r + k v (odd
   GSO, helicity q_0) through the projection phase m [(x.V - k V^2/2) - (q.v + k v^2/2)] with m the
   residual generator (m = 1, -, 3, 2 for k = 0, 1, 2, 3): R1304.

3. Couplings and textures in the class-III model of front-a-4 (R1305).
"""

from __future__ import annotations

import itertools
from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction as Fr
from functools import cache

import numpy as np
import sympy as sp
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

from strings4d import front_b10 as b10
from strings4d.front_a3 import _short_shifted
from strings4d.leech import _int_row_reduce

HALF = Fr(1, 2)
Z6II_V = (Fr(0), Fr(1, 6), Fr(1, 3), Fr(-1, 2))     # right fermion twist, helicity first

# ================================================================ R1300-R1302: the family Z3


def cycle_blocks(a5_cycles) -> list[tuple[int, int, int]]:
    """(block, first position, length) of every A5 cycle whose length is divisible by 3."""
    out = []
    for blk, cycles in enumerate(a5_cycles):
        s = 0
        for length in cycles:
            if length % 3 == 0:
                out.append((blk, s, length))
            s += length
    return out


def tau_lambda(a5_cycles, eps) -> tuple[tuple[int, ...], ...]:
    """lambda = tau V - V (twelfths) for tau = rotation of the c-th 3-divisible cycle by
    eps_c * l/3 steps. Only the Kostant part rho/l of V matters: mu is constant on cycles."""
    lam = [[0] * 6 for _ in range(4)]
    for (blk, s, length), e in zip(cycle_blocks(a5_cycles), eps, strict=True):
        kost = [(length - 1 - 2 * i) * 6 // length for i in range(length)]
        step = e * length // 3
        for i in range(length):
            lam[blk][s + (i + step) % length] += kost[i]
            lam[blk][s + i] -= kost[i]
    return tuple(tuple(x) for x in lam)


def glue_word(lam) -> tuple[int, ...] | None:
    """A5^4 glue word of a vector with every block constant mod 12 (even), else None."""
    word = []
    for blk in lam:
        r = blk[0] % 12
        if r % 2 or any((x - blk[0]) % 12 for x in blk):
            return None
        word.append((-r // 2) % 6)
    return tuple(word)


def family_z3_scan() -> dict:
    """For each 6A-shaped Weyl profile of N(A5^4 D4): the nontrivial cycle-wise rotations
    tau_eps (eps_c in {0, 1, 2} on each 3-divisible A5 cycle) with lambda in N, i.e. that commute
    with every lift V = Kostant + mu. Returns {profile: [(eps, glue word of lambda)]}."""
    from strings4d.niemeier_a5d4 import frame_profiles
    code = set(b10.CODE)
    out = {}
    for a5c, d4c in frame_profiles():
        found = []
        n = len(cycle_blocks(a5c))
        for eps in itertools.product((0, 1, 2), repeat=n):
            if not any(eps):
                continue
            w = glue_word(tau_lambda(a5c, eps))
            if w is not None and w + (0, 0) in code:
                found.append((eps, w))
        out[(a5c, d4c)] = found
    return out


def residue_obstruction(V, spec, k: int) -> bool:
    """True if no vector of L* + kV is fixed by the coordinate permutation `spec` (front_b10
    format) acting on A5 blocks: inside an A5 block every vector of L* + kV has x_i - x_j = k(V_i -
    V_j) mod 1, so a tau-orbit of positions on which kV is not constant mod 1 cannot be fixed.
    This is the residue form of [k lambda] != 0 in H^1(Z3, L*)."""
    for blk in range(4):
        cycles, steps = spec[blk]
        for cy in cycles:
            orbit_reps = {}
            for i, p in enumerate(cy):
                q = cy[(i + steps) % len(cy)]
                orbit_reps[p] = q
            for p, q in orbit_reps.items():
                if p != q and (k * (V[blk][p] - V[blk][q])) % 12:
                    return True
    return False


def fixed_vectors(V, spec, k: int, norm: int = b10.NORM2) -> int:
    """Number of vectors of L* + kV of the given norm fixed by spec (twining count)."""
    return sum(1 for x, _ in b10.shell(V, k, norm) if b10.act(x, spec) == x)


def octads() -> list[int]:
    """The 759 weight-8 words of the extended Golay code of strings4d.leech, as bitmasks."""
    from strings4d.leech import golay_basis
    rows = [int("".join(str(int(x)) for x in r[::-1]), 2) for r in golay_basis()]
    out = []
    for coeffs in itertools.product((0, 1), repeat=len(rows)):
        w = 0
        for c, r in zip(coeffs, rows, strict=True):
            if c:
                w ^= r
        if bin(w).count("1") == 8:
            out.append(w)
    return out


def is_steiner_5_8_24(octs) -> bool:
    """Every 5-set of the 24 points lies in exactly one octad (S(5,8,24)): the 759 * 56 five-subsets
    of the octads are all distinct and exhaust the C(24, 5) = 42504 five-sets. Then the numbers of
    octads through i given points are 759, 253, 77, 21, 5, 1 (i = 0..5), and inclusion-exclusion
    gives at least 253 - 5*77 + 10*21 - 10*5 + 5*1 - 1 = 32 octads through a point avoiding any five
    others."""
    seen = set()
    for o in octs:
        pts = [i for i in range(24) if o >> i & 1]
        for sub in itertools.combinations(pts, 5):
            seen.add(sub)
    return len(seen) == len(octs) * 56 == 42504


def octads_through_avoiding(octs, a: int, avoid) -> int:
    """Number of octads containing point a and none of the points in `avoid`."""
    bad = sum(1 << x for x in avoid)
    return sum(1 for o in octs if o >> a & 1 and not o & bad)


def permutation_frame_tau_excluded(octs, a: int, cycle_mates) -> bool:
    """R1302 certificate for one 6-set: a permutation with exactly the 6 moved points
    {a} + cycle_mates (two 3-cycles, a in the first) and 18 fixed points cannot preserve the Golay
    code if some octad O contains a and avoids the other 5 moved points: then O + tau O = {a, tau a}
    would be a codeword of weight 2."""
    return octads_through_avoiding(octs, a, cycle_mates) > 0


# ================================================================ R1303: counter for any plane


def lll_gram(gram) -> list[list[int]]:
    """Exact LLL (delta = 3/4) of a positive definite rational Gram matrix (the LLL algorithm on a
    Gram matrix as in H. Cohen, A Course in Computational Algebraic Number Theory, GTM 138, §2.6).
    Returns the unimodular H (rows = new basis in old coordinates). Exact arithmetic,
    for safety on badly conditioned bases."""
    g = [[Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row] for row in
         sp.Matrix(gram).tolist()]
    n = len(g)
    h = [[int(i == j) for j in range(n)] for i in range(n)]
    mu = [[Fr(0)] * n for _ in range(n)]
    bb = [Fr(0)] * n

    def gk(i, j):
        return sum(h[i][a] * sum(g[a][c] * h[j][c] for c in range(n) if h[j][c])
                   for a in range(n) if h[i][a])

    def red(k, j):
        if abs(mu[k][j]) > HALF:
            q = round(mu[k][j])
            h[k] = [x - q * y for x, y in zip(h[k], h[j], strict=True)]
            mu[k][j] -= q
            for i in range(j):
                mu[k][i] -= q * mu[j][i]

    bb[0] = gk(0, 0)
    k, kmax = 1, 0
    while k < n:
        if k > kmax:
            kmax = k
            for j in range(k):
                mu[k][j] = (gk(k, j) - sum(mu[j][i] * mu[k][i] * bb[i] for i in range(j))) / bb[j]
            bb[k] = gk(k, k) - sum(mu[k][j] ** 2 * bb[j] for j in range(k))
        red(k, k - 1)
        if bb[k] < (Fr(3, 4) - mu[k][k - 1] ** 2) * bb[k - 1]:
            h[k], h[k - 1] = h[k - 1], h[k]
            for j in range(k - 1):
                mu[k][j], mu[k - 1][j] = mu[k - 1][j], mu[k][j]
            m = mu[k][k - 1]
            b = bb[k] + m * m * bb[k - 1]
            mu[k][k - 1] = m * bb[k - 1] / b
            bb[k] = bb[k - 1] * bb[k] / b
            bb[k - 1] = b
            for i in range(k + 1, kmax + 1):
                t = mu[i][k]
                mu[i][k] = mu[i][k - 1] - m * t
                mu[i][k - 1] = t + mu[k][k - 1] * mu[i][k]
            k = max(1, k - 1)
        else:
            for j in range(k - 2, -1, -1):
                red(k, j)
            k += 1
    return h


def _intmat(m) -> list[list[int]]:
    m = sp.Matrix(m)
    den = sp.ilcm(*[sp.Rational(x).q for x in m]) if len(m) else 1
    return [[int(x * den) for x in row] for row in m.tolist()]


def _left_kernel(m) -> tuple[sp.Matrix, sp.Matrix]:
    """(basis of {c in Z^n : c m = 0}, complementary rows) from a unimodular row reduction."""
    _, u, r = _int_row_reduce(_intmat(m))
    return sp.Matrix(u[r:]), sp.Matrix(u[:r])


@dataclass
class ShiftModel:
    """(exp(2 pi i V.p_L) | theta_R) on a Narain lattice Gamma = Z^n with left/right Grams
    gram_l, gram_r (Gamma coordinates); action: rows = images of the basis under theta (identity on
    the left); h: the shift in Gamma (x) Q coordinates (purely left); ambient: optional n x d matrix
    turning Gamma coordinates into ambient left coordinates (used only to label charges)."""

    gram_l: sp.Matrix
    gram_r: sp.Matrix
    action: sp.Matrix
    h: list
    ambient: sp.Matrix | None = None
    _shells: dict = field(default_factory=dict, repr=False, compare=False)

    def projected_lattice(self, k: int) -> sp.Matrix:
        """Rows (Gamma coordinates) whose left parts form a basis of P_k = left projection of
        {p in Gamma : p_R orthogonal to the right plane fixed by theta^k}. k = 0: p_R = 0 (the
        lattice L itself); k = 1: all of Gamma (L*)."""
        n = self.gram_l.rows
        if k % 6 == 0:
            fixed = sp.eye(n)
        else:
            fixed, _ = _left_kernel(self.action ** k - sp.eye(n))
        m, _ = _left_kernel(self.gram_r * fixed.T)
        _, comp = _left_kernel(m * self.gram_l)
        return comp * m

    def shell(self, k: int, mult: int) -> tuple:
        """Norm-2 vectors x of P_k + mult*V, as row matrices in Gamma (x) Q coordinates (left
        part meaningful), with x.V."""
        if (k, mult) in self._shells:
            return self._shells[(k, mult)]
        q = self.projected_lattice(k)
        q = DomainMatrix.from_Matrix(q).convert_to(ZZ).lll().to_Matrix()   # small entries first
        g = q * self.gram_l * q.T
        u = sp.Matrix(lll_gram(g))
        q = u * q
        g = q * self.gram_l * q.T
        hv = sp.Matrix([self.h])
        y = (hv * self.gram_l * q.T) * g.inv() * mult
        assert (y * q * self.gram_l - mult * hv * self.gram_l).is_zero_matrix, "V not in span"
        cands = _short_shifted(np.array(g.tolist(), dtype=float),
                               np.array([float(t) for t in y]), 2.0 + 1e-6)
        out = []
        for c in cands:
            z = sp.Matrix([c]) + y
            if (z * g * z.T)[0] == 2:
                x = z * q
                out.append((x, sp.Rational((x * self.gram_l * hv.T)[0]) % 1))
        self._shells[(k, mult)] = tuple(out)
        return self._shells[(k, mult)]

    def label(self, x) -> tuple:
        if self.ambient is None:
            return tuple(sp.Rational(t) for t in x * self.gram_l)
        return tuple(sp.Rational(t) for t in x * self.ambient)

    def net_index(self) -> Counter:
        """Net chiral index {charge: n > 0} (helicity +1/2 minus CPT), R1303 + R1304."""
        n: Counter = Counter()

        def add(x, s):
            if s:
                lab = self.label(x)
                n[lab] += s
                n[tuple(-t for t in lab)] -= s
        for k, mult in ((0, 0), (1, -1), (2, 2), (3, 3)):
            for x, xv in self.shell(k, mult):
                sgn = sector_sign(k, Fr(int(xv.p), int(xv.q)))
                # k = 0, 3: the set is symmetric under x -> -x with opposite signs: count the
                # +1 orientation once (its CPT image is then the -x entry)
                if k in (0, 3) and sgn < 0:
                    continue
                add(x, sgn)
        return +n


def from_glued(model, v_ambient) -> ShiftModel:
    """ShiftModel from a GluedModel-type Narain lattice (attributes coords, form, gram) with the
    left identity and the shift v_ambient (root coordinates of the 24 left directions)."""
    co, form = model.coords, model.form
    d = co.cols - 6
    fl = sp.diag(form[:d, :d], sp.zeros(6, 6))
    fr = sp.diag(sp.zeros(d, d), -form[d:, d:])
    gl, gr = co * fl * co.T, co * fr * co.T
    act = co * model.action(1) * form * co.T * model.gram.inv()
    v = sp.Matrix([list(v_ambient)]).row_join(sp.zeros(1, 6))
    h = v * form * co.T * model.gram.inv()
    assert (h * co - v).is_zero_matrix
    return ShiftModel(gl, gr, act, list(h), co[:, :d])


# ================================================================ R1304: the sign rules derived


@cache
def ramond_weights(k: int) -> tuple[tuple[Fr, Fr], ...]:
    """Massless right-moving Ramond states of the theta^k sector: (helicity q_0, phase
    q.v + k v^2/2 mod 1) for q = r + k v, r in the odd-GSO spinor class of SO(8),
    q^2/2 - 1/2 + delta_c = 0 with delta_c = (1/2) sum w(1 - w), w = {k v_i}."""
    v = Z6II_V
    v2 = sum(t * t for t in v)
    w = [(k * t) % 1 for t in v[1:]]
    dc = sum(t * (1 - t) for t in w) / 2
    out = []
    for r in itertools.product([Fr(m, 2) for m in range(-7, 8, 2)], repeat=4):
        if sum(r) % 2 != 1:
            continue
        q = tuple(a + k * c for a, c in zip(r, v, strict=True))
        if sum(t * t for t in q) / 2 - HALF + dc == 0:
            out.append((q[0], (sum(a * c for a, c in zip(q, v, strict=True)) + k * v2 / 2) % 1))
    return tuple(sorted(out))


# The theta^2 eigenvalues on the D3 = 2 ground states of the -1-twisted D4 bosons (k = 3), as
# 2 * phase mod 1: an order-3 symplectic map of D4/2D4 modulo its radical (F2^2) acting on the
# 2-dimensional Heisenberg module has eigenvalues in the ratio omega (Weil representation); the
# common offset 1/2 is the one normalisation fixed by modular invariance (front-b-10 engine).
D4_REFLECTION_MODULE = (HALF, Fr(1, 6))
RESIDUAL = {0: 1, 2: 3, 3: 2}                      # m: theta^m generates Z6 / <theta^k> phases


def derived_states(k: int, xv: Fr) -> Counter:
    """{helicity: number of surviving states} of left charge x with x.V = xv mod 1 in sector k
    (k = 0, 2, 3; k = 1 and 5 have no condition, R1304). V^2 drops because m k V^2 / 2 is an
    integer (V^2 in Z/3), and any class-dependent right phase has order 3 (k = 2) or 2 (k = 3) and
    is killed by m."""
    m = RESIDUAL[k]
    out: Counter = Counter()
    bos = D4_REFLECTION_MODULE if k == 3 else (Fr(0),)
    for h, ph in ramond_weights(k):
        for beta in bos:
            if (m * (xv - ph) - beta) % 1 == 0:
                out[h] += 1
    return out


def sector_sign(k: int, xv: Fr) -> int:
    """Net index contribution (helicity +1/2 counts +1) of charge x in sector k."""
    if k == 1:
        return 1
    c = derived_states(k, Fr(xv))
    return c[HALF] - c[-HALF]


def r1292_sign(k: int, xv: Fr) -> int:
    """The sign table of front-b-10 (R1292), read off the engine, for comparison."""
    xv = Fr(xv) % 1
    if k == 0:
        return {Fr(5, 6): 1, Fr(2, 3): 1, Fr(1, 6): -1, Fr(1, 3): -1}.get(xv, 0)
    if k == 1:
        return 1
    if k == 2:
        return {HALF: 1, Fr(0): -1}.get((3 * xv) % 1, 0)
    return {Fr(2, 3): 1, Fr(1, 3): -1}.get((2 * xv) % 1, 0)


# ================================================================ R1305: couplings and textures


def tau_orbits(vectors, spec) -> list[tuple]:
    """Split a tau-stable set of vectors into ordered orbits (x, tau x, tau^2 x)."""
    left = set(vectors)
    out = []
    while left:
        x = min(left)
        orb = (x, b10.act(x, spec), b10.act(b10.act(x, spec), spec))
        assert len(set(orb)) == 3 and set(orb) <= left
        out.append(orb)
        left -= set(orb)
    return out


def _add(*xs):
    return tuple(tuple(sum(c) for c in zip(*blks, strict=True))
                 for blks in zip(*xs, strict=True))


def coupling_patterns(V, spec=b10.TAU) -> dict:
    """Family patterns of charge-conserving couplings in the shift frame.

    * 'FFFX': F_a F_b F_c X with F in the 1/6 sector (L* - V) and X in the 1/2 sector (L* + 3V)
      (twist 5 + 5 + 5 + 3 = 0 mod 6), front-b-8 R1276: returns Counter of the family-label
      pattern of (a, b, c) up to an overall shift: 'aaa', 'abc' (all distinct) or 'aab'.
    * 'FFT': F_a F_b T_c with T in L* + 2V (5 + 5 + 2 = 0 mod 6): Counter of (b - a, c - a) mod 3
      for each orbit triple, i.e. the shape of the Yukawa matrix.
    Only left charge conservation is imposed (necessary condition)."""
    F = [x for x, _ in b10.shell(b10.scale(V, -1), 1)]
    X = {x for x, _ in b10.shell(V, 3)}
    T = [x for x, _ in b10.shell(V, 2)]
    oF = tau_orbits(F, spec)
    label = {x: (i, j) for i, o in enumerate(oF) for j, x in enumerate(o)}
    fff = Counter()
    for a, bb, c in itertools.combinations_with_replacement(F, 3):
        s = _add(a, bb, c)
        if b10._neg(s) in X:
            fam = sorted(label[t][1] for t in (a, bb, c))
            kind = "aaa" if len(set(fam)) == 1 else ("abc" if len(set(fam)) == 3 else "aab")
            fff[kind] += 1
    tset = set(T)
    oT = tau_orbits(T, spec)
    tlab = {x: (i, j) for i, o in enumerate(oT) for j, x in enumerate(o)}
    fft = Counter()
    for a, bb in itertools.product(F, repeat=2):
        t = b10._neg(_add(a, bb))
        if t in tset:
            ja, jb, jc = label[a][1], label[bb][1], tlab[t][1]
            fft[((jb - ja) % 3, (jc - ja) % 3)] += 1
    return {"FFFX": fff, "FFT": fft, "orbits": (len(oF), len(oT))}
