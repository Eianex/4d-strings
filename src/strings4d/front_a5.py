"""Front A-5: SU(3) x SU(2) x U(1) inside one SU(6) block of N(A5^4 D4) (the split 6 = 3 + 2 + 1).

Author: opus-5.5-high (2026-12-17). Note: notes/front-a-5.md (R1140-R1147). Issue #605.

Front A-4 (R1130-R1137) found colour in one A5 block and isospin in the A2 of D4 next to the
spacetime plane: orthogonal pieces, hence no (3, 2). Here both live in ONE A5 = SU(6): the shift V
restricted to that block has eigenphase multiplicities (3, 2, 1). Every lift of a Weyl element is a
shift (front_a4 docstring), so the shift frame is general; the question is which shifts.

Principle (the "SM element"). On a single SU(6) block, an element exp(2 pi i V) of order dividing 6
(6V in the A5 root lattice, forced when the other blocks carry no shift: no glue word is supported
on one A5 block plus D4) with multiplicities (3, 2, 1) has three distinct eigenphases a (colour),
b (isospin), c (singlet) in Z/6 with 3a + 2b + c in Z (determinant one). sm_block_elements lists
the 12 of them; up to the centre of SU(6) and complex conjugation there is exactly one,
exp(2 pi i Y) with the SU(5) hypercharge Y = (-1/3, -1/3, -1/3, 1/2, 1/2, 0), the generator of the
Z6 that the Standard Model fields do not see (Tong, arXiv:1705.01853). In all 12 the three
gaps between the eigenphases are 1/6, 1/3, 1/2 (sm_gaps) and the root phases V.alpha of the
(3,2), (3,1), (1,2) parts of the adjoint are +-1/6, +-1/3, 1/2 (root_phases): exactly the Z6-II
right angles. The centre still matters physically (the other blocks are glued to this one), so
the six classes up to V -> -V (sm_classes) are distinct models.

Families computed with the front_a3 engine (exact input, no lift phases to guess):

* family S ("SM block only"): V = (V1, 0, 0, 0; d) with V1 an SM element and d in the part of D4
  orthogonal to the plane, all d with 6d in the root lattice, V^2 in Z/3, for both spacetime
  planes of the repository (the D4 plane of front-a-4 and the diagonal plane of
  niemeier-a5d4-z6ii): 18 + 39 shift vectors (family_s).
* family W ("6A Weyl lifts"): every lift (Kostant shift + g-fixed mu) of every 6A-shaped Weyl
  element fixing the D4 plane whose shift has a (3, 2, 1) block (weyl_sm_lifts): empty.

Read-out: decompose_sm (SU(3) x SU(2) content per sector), quark_doublets (net (3,2) - (3bar,2)),
sm_family_readings (exhaustive colour test for a hypercharge in the abelian Cartan, with k_Y).

Coordinates: Cartesian, each A5 block the sum-zero part of Z^6, D4 inside Z^4; shifts are integer
vectors in units of 1/12 (as in front_a4).
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache

import sympy as sp

from strings4d import front_a3 as fa
from strings4d.leech_plane import D4_BASIS
from strings4d.niemeier_a5d4 import (
    A5_BASIS,
    LEFT_FORM,
    GluedA5D4,
    d4_plane,
    diagonal_plane,
    frame_profiles,
    shift_vector,
)

HALF = Fr(1, 2)
Z6 = (0,) * 6
PLANES = {"d4": d4_plane, "diagonal": diagonal_plane}


# ======================================================================= the SM element of SU(6)

def sm_block_elements() -> list[tuple[int, int, int]]:
    """All (a, b, c) in Z/6 (units of 1/6), pairwise distinct, with 3a + 2b + c = 0 mod 6: the
    order-6 elements diag(e^{2 pi i a/6} x3, e^{2 pi i b/6} x2, e^{2 pi i c/6}) of SU(6) up to the
    Weyl group (one per conjugacy class with multiplicities (3, 2, 1))."""
    return [(a, b, c) for a in range(6) for b in range(6) for c in range(6)
            if len({a, b, c}) == 3 and (3 * a + 2 * b + c) % 6 == 0]


def sm_classes() -> list[tuple[int, int, int]]:
    """sm_block_elements modulo complex conjugation (a, b, c) -> (-a, -b, -c)."""
    out = []
    for t in sm_block_elements():
        if tuple(-x % 6 for x in t) not in out:
            out.append(t)
    return out


def sm_gaps(t) -> tuple[Fr, ...]:
    """The three gaps between the eigenphases on the unit circle (sorted)."""
    s = sorted(t)
    return tuple(sorted((Fr(s[1] - s[0], 6), Fr(s[2] - s[1], 6), Fr(6 + s[0] - s[2], 6))))


def root_phases(t) -> dict[str, Fr]:
    """V.alpha mod 1 on the roots e_colour - e_isospin, e_colour - e_singlet, e_isospin - e_singlet:
    the phases of the (3, 2bar), (3, 1), (1, 2) parts of the SU(6) adjoint."""
    a, b, c = t
    return {"(3,2)": Fr((a - b) % 6, 6), "(3,1)": Fr((a - c) % 6, 6),
            "(1,2)": Fr((b - c) % 6, 6)}


def sm_block_vector(t) -> tuple[int, ...]:
    """Sum-zero representative of (a, a, a, b, b, c)/6 in twelfths."""
    a, b, c = t
    m = 3 * a + 2 * b + c
    return (2 * a,) * 3 + (2 * b,) * 2 + (2 * (c - m),)


def hypercharge_element() -> tuple[int, int, int]:
    """exp(2 pi i Y), Y = diag(-1/3, -1/3, -1/3, 1/2, 1/2, 0): (a, b, c) = (-2, 3, 0) mod 6."""
    return (4, 3, 0)


# ======================================================================= lattice data per plane

@cache
def gamma(plane: str):
    """(gram_l, gram_r, coords, form, model) of the Narain lattice for the plane."""
    m = GluedA5D4(PLANES[plane](), sp.eye(24))
    co, form = m.coords, m.form
    fl = sp.diag(LEFT_FORM, sp.zeros(6, 6))
    fr = sp.diag(sp.zeros(24, 24), m.gn)
    return co * fl * co.T, co * fr * co.T, co, form, m


def _root_coords(a5, d4) -> sp.Matrix:
    return shift_vector(a5, d4)


def orthogonal_to_plane(plane: str, a5, d4) -> bool:
    v = _root_coords(a5, d4)
    return (v * LEFT_FORM * PLANES[plane]().T).is_zero_matrix


@cache
def _left_pairing(plane: str) -> sp.Matrix:
    """LEFT_FORM * (left parts of the Gamma basis)^T: V.p_L for p in Gamma = v * this."""
    _, _, co, _, _ = gamma(plane)
    return LEFT_FORM * co[:, :24].T


def order(plane: str, a5, d4) -> int:
    """Order of exp(2 pi i V.p_L) on Gamma (the shift V in twelfths, orthogonal to the plane)."""
    w = _root_coords(a5, d4) * _left_pairing(plane)
    return int(sp.ilcm(*[sp.Rational(x).q for x in w]))


def norm144(a5, d4) -> int:
    return sum(x * x for b in a5 for x in b) + sum(x * x for x in d4)


def level_matched(a5, d4) -> bool:
    """V^2 in Z/3 (front_a4.level_matched)."""
    return norm144(a5, d4) % 48 == 0


@cache
def _roots(plane: str) -> tuple:
    """Roots of N orthogonal to the plane, in Cartesian twelfths... as integer Cartesian vectors."""
    out = []
    f = PLANES[plane]()
    for blk in range(4):
        for i, j in itertools.permutations(range(6), 2):
            v = [0] * 28
            v[6 * blk + i], v[6 * blk + j] = 1, -1
            out.append(tuple(v))
    for i, j in itertools.combinations(range(4), 2):
        for si, sj in itertools.product((1, -1), repeat=2):
            v = [0] * 28
            v[24 + i], v[24 + j] = si, sj
            out.append(tuple(v))
    keep = []
    for v in out:
        root = [sp.Matrix([v[6 * b:6 * b + 6]]) * A5_BASIS.T * (A5_BASIS * A5_BASIS.T).inv()
                for b in range(4)]
        rc = sp.Matrix([[x for r in root for x in r] + list(sp.Matrix([v[24:]]) * D4_BASIS.inv())])
        if (rc * LEFT_FORM * f.T).is_zero_matrix:
            keep.append(v)
    return tuple(keep)


def surviving_roots(plane: str, a5, d4) -> list[tuple[int, ...]]:
    vv = [x for b in a5 for x in b] + list(d4)
    return [r for r in _roots(plane) if sum(x * y for x, y in zip(r, vv, strict=True)) % 12 == 0]


def gauge_type(plane: str, a5, d4) -> tuple:
    """Simple factors of the unbroken algebra as sorted (type, rank) pairs."""
    roots = surviving_roots(plane, a5, d4)
    comps: list[set] = []
    for r in roots:
        hit = [c for c in comps if any(sum(x * y for x, y in zip(r, s, strict=True)) for s in c)]
        new = {r}.union(*hit)
        comps = [c for c in comps if c not in hit] + [new]
    out = []
    for c in comps:
        n = len(c)
        rank = len(sp.Matrix(list(c)).rank_decomposition()[0].T.tolist()) if n else 0
        kind = "A" if n == rank * (rank + 1) else ("D" if n == 2 * rank * (rank - 1) else "?")
        out.append((kind, rank))
    return tuple(sorted(out))


def dim_gauge(plane: str, a5, d4) -> int:
    return len(surviving_roots(plane, a5, d4)) + 22


# ======================================================================= family S

def a2_slice_shifts() -> list[tuple[int, ...]]:
    """D4-plane slice: d = (0, x, y, z)/12 with x + y + z = 0, 6d in the A2 root lattice (entries
    even), one per Weyl x translation orbit (sorted, x - z <= 12)."""
    out = []
    for x in range(0, 13, 2):
        for y in range(-12, x + 1, 2):
            z = -x - y
            if z <= y and x - z <= 12:
                out.append((0, x, y, z))
    return out


def d4_shifts() -> list[tuple[int, ...]]:
    """Diagonal plane: d in the D4 alcove (x1 >= x2 >= x3 >= |x4|, x1 + x2 <= 12 in twelfths) with
    6d in the D4 root lattice (even entries, sum divisible by 4)."""
    out = []
    r = range(-12, 13, 2)
    for d in itertools.product(r, repeat=4):
        x1, x2, x3, x4 = d
        if x1 >= x2 >= x3 >= abs(x4) and x1 + x2 <= 12 and sum(d) % 4 == 0:
            out.append(d)
    return out


@cache
def family_s(plane: str) -> list[dict]:
    """All V = (SM element, 0, 0, 0; d) of order 6 with V^2 in Z/3, up to V -> -V."""
    out = []
    ds = a2_slice_shifts() if plane == "d4" else d4_shifts()
    for t in sm_classes():
        b1 = sm_block_vector(t)
        for d in ds:
            a5 = (b1, Z6, Z6, Z6)
            if not orthogonal_to_plane(plane, a5, d) or not level_matched(a5, d):
                continue
            if order(plane, a5, d) != 6:
                continue
            out.append({"t": t, "a5": a5, "d4": d, "norm144": norm144(a5, d),
                        "gauge": gauge_type(plane, a5, d)})
    return out


# ======================================================================= family W

def kostant(cycles) -> tuple[int, ...]:
    """Kostant shift rho/l per cycle (twelfths), concatenated in cycle order."""
    out: list[int] = []
    for n in cycles:
        out += [(12 * (n - 1 - 2 * i)) // (2 * n) for i in range(n)]
    return tuple(out)


def _cycle_lifts(cycles, parity: int | None):
    """Residue classes (twelfths, sum exactly zero) of Kostant + mu for a permutation with the given
    cycle lengths, mu constant on cycles: every cycle value runs over Z/12, the sum is corrected on
    the last entry by a multiple of 12 (a root-lattice vector). Entries of the given parity."""
    cycles = tuple(cycles)
    k = kostant(cycles)
    starts = list(itertools.accumulate((0,) + cycles))[:-1]
    out = set()
    for vals in itertools.product(range(12), repeat=len(cycles)):
        v = list(k)
        for s, n, m in zip(starts, cycles, vals, strict=True):
            for i in range(n):
                v[s + i] += m
        tot = sum(v)
        if tot % 12:
            continue
        v[-1] -= tot
        if parity is None or all(x % 2 == parity for x in v):
            out.add(tuple(v))
    return sorted(out)


def _d4_lifts(d4_cycles) -> list[tuple[int, ...]]:
    """D4 part for the D4 plane: x1 = 0 (a 1-cycle), the permutation acts on x2..x4; Kostant + mu,
    entries even (6d in the A2 root lattice)."""
    lens = sorted(c for c, _ in d4_cycles)
    lens.remove(1)
    return [(0, *v) for v in _cycle_lifts(tuple(sorted(lens, reverse=True)), 0)]


def sm_pattern(block) -> tuple[int, int, int] | None:
    """(a, b, c) residues mod 12 (twelfths) if the block has multiplicities exactly (3, 2, 1)."""
    c = Counter(x % 12 for x in block)
    if sorted(c.values()) != [1, 2, 3]:
        return None
    inv = {n: r for r, n in c.items()}
    return inv[3], inv[2], inv[1]


@cache
def _pairing_int(plane: str) -> tuple[list[list[int]], int]:
    """Integer matrix P and denominator D with V.p_L = (V_cart . P_j) / (12 D) on a basis of Gamma
    (V_cart = 28 Cartesian twelfths)."""
    T = sp.diag(*([A5_BASIS.T * (A5_BASIS * A5_BASIS.T).inv()] * 4), D4_BASIS.inv())
    P = T * _left_pairing(plane)
    den = int(sp.ilcm(*[sp.Rational(x).q for x in P]))
    return [[int(x * den) for x in P.row(i)] for i in range(P.rows)], den


def fast_order(plane: str, a5, d4) -> int:
    from math import gcd
    P, den = _pairing_int(plane)
    v = [x for b in a5 for x in b] + list(d4)
    n = 1
    for j in range(len(P[0])):
        num = sum(v[i] * P[i][j] for i in range(28))
        q = 12 * den // gcd(num, 12 * den)
        n = n * q // gcd(n, q)
    return n


def residue_key(a5, d4) -> tuple:
    """Gauge-type key: sorted multiplicities (>1) of residues mod 12 per A5 block, then for the D4
    slice x2..x4 (front_a4.gauge_type)."""
    def eq(v):
        c = Counter(x % 12 for x in v)
        return tuple(sorted((n for n in c.values() if n > 1), reverse=True))
    return tuple(eq(b) for b in a5) + (eq(d4[1:]),)


def d4_plane_profiles() -> list[tuple]:
    """6A-shaped Weyl profiles (frame_profiles) whose D4 part fixes the D4 plane, with every
    distinct assignment of the A5 cycle types to the four (inequivalent in the glue code) blocks."""
    out = []
    for left, right in frame_profiles():
        if any(s == -1 for _, s in right) or (1, 1) not in right:
            continue
        cyc = [tuple(sorted(b, reverse=True)) for b in left]
        for perm in sorted(set(itertools.permutations(cyc))):
            out.append((perm, tuple(sorted(c for c, _ in right))))
    return out


@cache
def weyl_sm_lifts() -> dict:
    """Family W. For each 6A-shaped Weyl profile fixing the D4 plane (every block assignment): the
    lifts V = Kostant + mu (order 6, V^2 in Z/3) with a block of multiplicities exactly (3, 2, 1),
    grouped by residue_key. {(profile, d4 cycles): {key: (count, minimal-norm example)}}.
    Blocks with a 6-cycle are odd (class 3); the glue then forces every block odd (front_a4)."""
    out = {}
    for perm, dcyc in d4_plane_profiles():
        opts = [_cycle_lifts(c, 1) for c in perm]
        dopts = _d4_lifts(tuple((c, 1) for c in dcyc))
        res: dict = {}
        sm_ok = [[b for b in o if sm_pattern(b)] for o in opts]
        for i in range(4):
            if not sm_ok[i]:
                continue
            choices = [o if j != i else sm_ok[i] for j, o in enumerate(opts)]
            for blocks in itertools.product(*choices):
                if any(sm_pattern(blocks[j]) for j in range(i)):
                    continue                    # counted with the first SM block
                n0 = sum(x * x for b in blocks for x in b)
                for d in dopts:
                    if (n0 + sum(x * x for x in d)) % 48:
                        continue
                    if fast_order("d4", blocks, d) != 6:
                        continue
                    key = residue_key(blocks, d)
                    n, ex = res.get(key, (0, None))
                    if ex is None or norm144(blocks, d) < norm144(*ex):
                        ex = (blocks, d)
                    res[key] = (n + 1, ex)
        out[(perm, dcyc)] = res
    return out


# ======================================================================= the engine

def shift_model(plane: str, a5, d4) -> fa.Orbifold:
    """(exp(2 pi i V.p_L) | theta_R), V in twelfths, for the given plane."""
    gl, gr, co, form, m = gamma(plane)
    act = co * m.action(1) * form * co.T * m.gram.inv()
    v = shift_vector(a5, d4).row_join(sp.zeros(1, 6))
    h = v * form * co.T * m.gram.inv()
    assert (h * co - v).is_zero_matrix
    return fa.Orbifold(6, gl, gr, act, list(h), (), fa.Z6II_ANGLES, fa.Z6II_V,
                       name=f"A5^4D4 {plane} plane V={a5},{d4}")


def cartesian_map(plane: str, orb: fa.Orbifold):
    """Rows: Cartesian left vectors (28 coordinates) of the dual basis of I = Gamma^g."""
    _, _, co, _, _ = gamma(plane)
    inv = orb.I
    amb = (inv.basis * co)[:, :24]
    gi = inv.basis * (orb.gram_l - orb.gram_r) * inv.basis.T
    cart = sp.diag(*([A5_BASIS] * 4), D4_BASIS)
    c = gi.inv() * amb * cart
    return [[Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row] for row in c.tolist()]


def _cart(conv, ch) -> tuple[Fr, ...]:
    return tuple(sum(ch[i] * conv[i][j] for i in range(len(ch))) for j in range(28))


def weyl_vectors(plane: str, orb: fa.Orbifold, spec: dict) -> dict[int, Counter]:
    """Helicity +1/2 Weyl fermions per sector by Cartesian left momentum."""
    conv = cartesian_map(plane, orb)
    out: dict[int, Counter] = {}
    for a, st in spec.items():
        c = Counter()
        for (ch, r, _), n in st.items():
            if r[0] == HALF:
                c[_cart(conv, ch)] += n
        out[a] = c
    return out


# ----------------------------------------------------------------------- SU(3) x SU(2) read-out

def sm_indices(block) -> tuple[tuple[int, ...], tuple[int, ...], int]:
    """(colour positions, isospin positions, singlet position) in a (3,2,1) block."""
    a, b, c = sm_pattern(block)
    col = tuple(i for i, x in enumerate(block) if x % 12 == a)
    iso = tuple(i for i, x in enumerate(block) if x % 12 == b)
    sing = next(i for i, x in enumerate(block) if x % 12 == c)
    return col, iso, sing


def _su3(p, q) -> Counter:
    if p < 0 or q < 0:
        return Counter()
    c = Counter()
    for a in itertools.combinations_with_replacement(range(3), p):
        for b in itertools.combinations_with_replacement(range(3), q):
            v = [0, 0, 0]
            for i in a:
                v[i] += 1
            for i in b:
                v[i] -= 1
            c[(v[0] - v[1], v[1] - v[2])] += 1
    c.subtract(_su3(p - 1, q - 1))
    return +c


def _irrep(hw) -> Counter:
    (p, q), j = hw
    out = Counter()
    for w, n in _su3(p, q).items():
        for m in range(-j, j + 1, 2):
            out[(w, m)] += n
    return out


def decompose_sm(vectors: Counter, blk: int, col, iso) -> Counter:
    """{((SU(3) Dynkin), 2 j), remainder): multiplicity} for SU(3) x SU(2) on the given positions
    of block blk; every other non-abelian factor is left in the remainder (its weights counted
    one by one, so multiplicities include hidden dimensions)."""
    ci = [6 * blk + i for i in col]
    ii = [6 * blk + i for i in iso]
    by: dict = defaultdict(Counter)
    for w, n in vectors.items():
        d = ((int(w[ci[0]] - w[ci[1]]), int(w[ci[1]] - w[ci[2]])), int(w[ii[0]] - w[ii[1]]))
        rem = list(w)
        for grp in (ci, ii):
            mean = sum(w[i] for i in grp) / len(grp)
            for i in grp:
                rem[i] = mean
        by[tuple(rem)][d] += n
    out = Counter()
    for rem, c in by.items():
        c = +c
        while c:
            hw = max(c, key=lambda x: (3 * x[0][0] + 3 * x[0][1], x[1], x[0][0]))
            n = c[hw]
            for w, k in _irrep(hw).items():
                c[w] -= n * k
            assert all(v >= 0 for v in c.values()), (hw, rem)
            c = +c
            out[(hw, rem)] += n
    return out


def rep_name(hw) -> str:
    (p, q), j = hw
    d = (p + 1) * (q + 1) * (p + q + 2) // 2
    return f"({d}{'b' if q > p else ''},{j + 1})"


def net(content: Counter) -> Counter:
    """Remove vector-like pairs (R, q) + (Rbar, -q)."""
    out = Counter()
    for (hw, rem), n in content.items():
        (p, q), j = hw
        m = n - content.get((((q, p), j), tuple(-x for x in rem)), 0)
        if m > 0:
            out[(hw, rem)] = m
    return out


def table(content: Counter) -> dict[str, int]:
    return dict(sorted(Counter(rep_name(k[0]) for k in content.elements()).items()))


def quark_doublets(content: Counter) -> int:
    """Net number of (3, 2) minus (3bar, 2) (SU(2) doublets are self-conjugate)."""
    t = table(content)
    return t.get("(3,2)", 0) - t.get("(3b,2)", 0)


# ----------------------------------------------------------------------- hypercharge

CART = sp.diag(*([A5_BASIS] * 4), D4_BASIS)          # simple roots -> Cartesian rows


def u1_basis(plane: str, a5, d4) -> list[list[Fr]]:
    """Basis of the abelian part of the unbroken Cartan (Cartesian, 28 entries): orthogonal to the
    plane and to every surviving root, sum zero in each A5 block."""
    cons = [list(r) for r in surviving_roots(plane, a5, d4)]
    cons += (PLANES[plane]() * CART).tolist()
    for b in range(4):
        cons.append([1 if 6 * b <= i < 6 * b + 6 else 0 for i in range(28)])
    out = []
    for v in sp.Matrix(cons).nullspace():
        out.append([Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in v])
    return out


def abelian_charges(content: Counter, basis) -> Counter:
    """{(SU(3) x SU(2) highest weight, U(1) charge vector): multiplicity}: the remainder of each
    irreducible piece projected on the abelian basis (hidden non-abelian weights drop out)."""
    out = Counter()
    for (hw, rem), n in content.items():
        out[(hw, tuple(sum(a * b for a, b in zip(rem, u, strict=True)) for u in basis))] += n
    return out


SM_FAMILY = {(((1, 0), 1), Fr(1, 6)): 1, (((0, 1), 0), Fr(-2, 3)): 1, (((0, 1), 0), Fr(1, 3)): 1,
             (((0, 0), 1), Fr(-1, 2)): 1, (((0, 0), 0), Fr(1)): 1}


def sm_net(content_y: Counter) -> Counter:
    """Net content under SU(3) x SU(2) x U(1)_Y only: (R, y) minus (Rbar, -y)."""
    out = Counter()
    for (hw, y), n in content_y.items():
        (p, q), j = hw
        m = n - content_y.get((((q, p), j), -y), 0)
        if m > 0:
            out[(hw, y)] = m
    return out


def _solve(rows: list[list[Fr]], rhs: list[Fr]):
    """Exact Gaussian elimination: (particular solution, nullspace basis) or None."""
    m = len(rows[0]) if rows else 0
    A = [list(r) + [b] for r, b in zip(rows, rhs, strict=True)]
    piv = []
    r = 0
    for c in range(m):
        k = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if k is None:
            continue
        A[r], A[k] = A[k], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r], strict=True)]
        piv.append(c)
        r += 1
    if any(all(x == 0 for x in row[:-1]) and row[-1] != 0 for row in A):
        return None
    sol = [Fr(0)] * m
    for i, c in enumerate(piv):
        sol[c] = A[i][-1]
    free = [c for c in range(m) if c not in piv]
    ns = []
    for fcol in free:
        v = [Fr(0)] * m
        v[fcol] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -A[i][fcol]
        ns.append(v)
    return sol, ns


def _sm_check(cy: Counter, n: int) -> tuple[int, Counter]:
    """Chiral exotics left after removing n Standard-Model families and Y = 0 singlets from the
    SU(3) x SU(2) x U(1)_Y net content: (number of exotic states, their content)."""
    rest = sm_net(cy)
    for k, m in SM_FAMILY.items():
        rest[k] -= n * m
    bad = Counter({k: v for k, v in rest.items() if v and not (k[0] == ((0, 0), 0) and k[1] == 0)})
    return sum(abs(v) for v in bad.values()), bad


def _multisets(mult: dict, n: int):
    """Sub-multisets of size n of {key: multiplicity}, as Counters."""
    keys = sorted(mult)

    def rec(i, left):
        if left == 0:
            yield Counter()
            return
        if i == len(keys):
            return
        for take in range(min(left, mult[keys[i]]), -1, -1):
            for rest in rec(i + 1, left - take):
                c = Counter(rest)
                if take:
                    c[keys[i]] = take
                yield c
    yield from rec(0, n)


def _colour_net_ok(yq: Counter, yqb: Counter, ytb: Counter, yt: Counter, n: int) -> bool:
    """Coloured net content under Y alone is exactly n (Q, u^c, d^c)."""
    q = Counter({y: m - yqb.get(-y, 0) for y, m in yq.items()})
    qb = Counter({y: m - yq.get(-y, 0) for y, m in yqb.items()})
    tb = Counter({y: m - yt.get(-y, 0) for y, m in ytb.items()})
    t = Counter({y: m - ytb.get(-y, 0) for y, m in yt.items()})
    return (+q == Counter({Fr(1, 6): n}) and not +qb and not +t
            and +tb == Counter({Fr(-2, 3): n, Fr(1, 3): n}))


def _pair_search(fixed_rows, fixed_rhs, rest_a, rest_b, cap):
    """Some matching of the charge lists rest_a <-> rest_b (sum of Y = 0 on each pair) consistent
    with the fixed rows; depth-first with pruning, at most `cap` nodes. Solution or None."""
    if len(rest_a) != len(rest_b):
        return None
    count = [0]

    def rec(rows, rhs, a, b):
        count[0] += 1
        if count[0] > cap:
            return None
        res = _solve(rows, rhs)
        if res is None:
            return None
        if not a:
            return res
        x = a[0]
        tried = set()
        for j, y in enumerate(b):
            if y in tried:
                continue
            tried.add(y)
            out = rec(rows + [[u + v for u, v in zip(x, y, strict=True)]], rhs + [Fr(0)],
                      a[1:], b[:j] + b[j + 1:])
            if out is not None:
                return out
        return None
    return rec([list(r) for r in fixed_rows], list(fixed_rhs), list(rest_a), list(rest_b))


def _lepton_search(rows, rhs, pa, pb, ab, n, G, cap):
    """Within the colour solution space: n net doublets (a multiset of charge classes) at -1/2,
    the coloured pairings kept (_pair_search). The singlets e^c are not imposed: they are checked
    afterwards (_sm_check). Returns the (solution, nullspace) with the fewest colourless chiral
    exotics, or None."""
    dl = Counter({ch: m for (h, ch), m in ab.items() if h == ((0, 0), 1)})
    best, best_score = None, None
    for lsel in _multisets(dict(dl), n):
        r1 = rows + list(lsel.elements())
        h1 = rhs + [Fr(-1, 2)] * n
        if _solve([list(r) for r in r1], h1) is None:
            continue
        res = _pair_search(r1, h1, pa, pb, cap)
        if res is None:
            continue
        c0, ns = res
        cy = Counter()
        for (hw, ch), m in ab.items():
            cy[(hw, sum(a * b for a, b in zip(c0, ch, strict=True)))] += m
        score = (_sm_check(cy, n)[0], len(ns))
        if best_score is None or score < best_score:
            best, best_score = res, score
    return best


def sm_family_readings(plane: str, a5, d4, net_content: Counter, n: int = 3, limit: int = 5,
                       cap: int = 20000, leptons: bool = False):
    """Exhaustive colour test for a Standard-Model reading with n families. Y runs over the abelian
    part of the unbroken Cartan (it must commute with every non-abelian factor). We demand that the
    coloured net content under SU(3) x SU(2) x U(1)_Y alone be exactly n x (Q, u^c, d^c): n net
    (3,2) at 1/6 (the others vector-like with the (3bar,2)), n net (3bar,1) at -2/3 and n at 1/3
    (the others vector-like with the (3,1)). Choices of Q, u^c, d^c run over all multisets of charge
    classes; when they fix Y the test is direct, otherwise a pairing search (cap nodes) looks for
    the vector-like matchings and the remaining freedom is fixed by least norm. Each solution is
    scored by its colourless chiral exotics (_sm_check) and k_Y = 2 Y^2. Returns the `limit` best
    [(exotics, k_Y, free parameters, Y coefficients, exotic content)]; [] = no Y passes. With
    leptons=True a remaining freedom is first spent on n lepton doublets at -1/2 and n singlets at
    +1 (_lepton_search) before the least-norm choice."""
    basis = u1_basis(plane, a5, d4)
    ab = abelian_charges(net_content, basis)
    if quark_doublets(net_content) < 0:
        ab = Counter({(((b, a), j), tuple(-x for x in ch)): m
                      for (((a, b), j), ch), m in ab.items()})

    def cls(hw):
        return Counter({ch: m for (h, ch), m in ab.items() if h == hw})
    cq, cqb, ctb, ct = (cls(((1, 0), 1)), cls(((0, 1), 1)), cls(((0, 1), 0)), cls(((1, 0), 0)))
    G = [[sum(x * y for x, y in zip(u, w, strict=True)) for w in basis] for u in basis]
    dim = len(basis)

    def yof(c0, ch):
        return sum(a * b for a, b in zip(c0, ch, strict=True))

    def ymap(c0, cc):
        out = Counter()
        for ch, m in cc.items():
            out[yof(c0, ch)] += m
        return out
    out, seen_y = [], set()
    for qsel in _multisets(dict(cq), n):
        for usel in _multisets(dict(ctb), n):
            left = ctb - usel
            for dsel in _multisets(dict(+left), n):
                rows = list(qsel.elements()) + list(usel.elements()) + list(dsel.elements())
                rhs = [Fr(1, 6)] * n + [Fr(-2, 3)] * n + [Fr(1, 3)] * n
                res = _solve([list(r) for r in rows], rhs)
                if res is None:
                    continue
                c0, ns = res
                if ns:
                    pa = list((cq - qsel).elements()) + list((left - dsel).elements())
                    pb = list(cqb.elements()) + list(ct.elements())
                    res = _pair_search(rows, rhs, pa, pb, cap)
                    if res is None:
                        continue
                    c0, ns = res
                    if ns and leptons:          # use the freedom for L and e^c
                        best = _lepton_search(rows, rhs, pa, pb, ab, n, G, cap)
                        if best is not None:
                            c0, ns = best
                    if ns:                      # least norm in the Cartesian metric
                        k = len(ns)
                        M = [[sum(ns[a][i] * G[i][j] * ns[b][j] for i in range(dim)
                                  for j in range(dim)) for b in range(k)] for a in range(k)]
                        r2 = [-sum(ns[a][i] * G[i][j] * c0[j] for i in range(dim)
                                   for j in range(dim)) for a in range(k)]
                        t, _ = _solve(M, r2)
                        c0 = [c0[i] + sum(t[a] * ns[a][i] for a in range(k)) for i in range(dim)]
                key = tuple(c0)
                if key in seen_y:
                    continue
                seen_y.add(key)
                if not _colour_net_ok(ymap(c0, cq), ymap(c0, cqb), ymap(c0, ctb), ymap(c0, ct), n):
                    continue
                cy = Counter()
                for (hw, ch), m in ab.items():
                    cy[(hw, yof(c0, ch))] += m
                kY = 2 * sum(c0[a] * G[a][b] * c0[b] for a in range(dim) for b in range(dim))
                nbad, bad = _sm_check(cy, n)
                out.append((nbad, kY, len(ns), c0, bad))
    out.sort(key=lambda x: (x[0], x[1]))
    return out[:limit]


# ----------------------------------------------------------------------- full computation

def full(plane: str, a5, d4) -> dict:
    """Closure, N, tachyons, gauge bosons, sector tables and the SU(3) x SU(2) content. ~60 s."""
    orb = shift_model(plane, a5, d4)
    spec = fa.spectrum(orb)
    vecs = weyl_vectors(plane, orb, spec)
    blk = next(i for i, b in enumerate(a5) if sm_pattern(b))
    col, iso, _ = sm_indices(a5[blk])
    per = {a: decompose_sm(v, blk, col, iso) for a, v in vecs.items()}
    tot = Counter()
    for c in per.values():
        tot += c
    return {
        "closure": orb.closure_defect(),
        "N": fa.supersymmetries(orb, spec),
        "tachyons": fa.tachyons(orb),
        "gauge": sum(sum(c.values()) for c in fa.gauge_bosons(spec).values()),
        "table": fa.sector_table(orb, spec),
        "net": sum(fa.net_chiral(fa.weyl_fermions(spec)).values()),
        "per_sector": per,
        "total": tot,
        "net_content": net(tot),
        "block": blk,
        "orb": orb,
        "spec": spec,
    }
