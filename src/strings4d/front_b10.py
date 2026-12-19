"""Front B-10: copy and family counting in the shift frame of N(A5^4 D4) with the right Z6-II.

Author: opus-5.5-high (2026-12-17). Note: notes/front-b-10.md (R1290-R1297). Issue #606.

Setting (front-a-4): the left lattice L = N(A5^4 D4) cap F^perp (rank 22, F = A2(2) in D4), the
right lattice R = A2 + D4 with the Z6-II rotation, glued into the even self-dual Gamma. An inner
(Weyl) 6A-shaped element is equivalent to a pure shift V; the orbifold is (exp(2 pi i V.p_L) |
theta_R). The right rotation is a Coxeter element of R, so (1 - theta_R) R* = R and every NSV
degeneracy is set by the right side alone (R1290).

Everything below is plain integer arithmetic. Vectors are 27-tuples of integers in units of 1/12:
four A5 blocks (6 Cartesian coordinates each, sum zero) and the A2 = D4 cap F^perp written as the
D4 coordinates (x2, x3, x4) (sum zero; x1 = 0). Squared norms are in units of 1/144 (norm 2 = 288).

The chirality rule (R1292) gives the net 4D chiral index n(x) of every left charge x from four
shifted-lattice counts, one per sector, without the modular engine. It was found against the exact
engine of front_a3 on front-a-4's models (tests) and is a lattice formula afterwards.
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from functools import cache

from strings4d.niemeier_a5d4 import glue_code

NORM2 = 288                                     # squared norm 2 in units of 1/144
RHO6 = (5, 3, 1, -1, -3, -5)

# ======================================================================= R1290: Coxeter lemma

# Z6-II on R = A2 + D4 as integer matrices on simple-root coordinates (rows = images of the simple
# roots): the Coxeter element s1 s2 ... of each factor.
A2_CARTAN = ((2, -1), (-1, 2))
D4_CARTAN = ((2, -1, 0, 0), (-1, 2, -1, -1), (0, -1, 2, 0), (0, -1, 0, 2))


def _reflection(cartan, i):
    n = len(cartan)
    # s_i(alpha_j) = alpha_j - A_{ji} alpha_i  (A_{ji} = <alpha_j, alpha_i^vee>)
    return [[(1 if j == k else 0) - (cartan[j][i] if k == i else 0) for k in range(n)]
            for j in range(n)]


def _matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]


def coxeter(cartan):
    """Coxeter element c = s_1 s_2 ... s_n acting on root coordinates (row convention: the matrix
    maps a row vector of root coordinates to its image)."""
    n = len(cartan)
    m = [[int(i == j) for j in range(n)] for i in range(n)]
    for i in reversed(range(n)):
        m = _matmul(m, _reflection(cartan, i))
    return m


def _det(m):
    m = [list(map(int, r)) for r in m]
    n = len(m)
    if n == 1:
        return m[0][0]
    return sum((-1) ** j * m[0][j] * _det([r[:j] + r[j + 1:] for r in m[1:]]) for j in range(n))


def coxeter_lemma(cartan) -> tuple[int, int, int]:
    """(order of c, det(1 - c), det Cartan). For a simply-laced root lattice Q the Coxeter element
    satisfies (1 - c) Q* = Q, so det(1 - c) = det Cartan = |Q*/Q| (R1290)."""
    n = len(cartan)
    c = coxeter(cartan)
    one_minus = [[int(i == j) - c[i][j] for j in range(n)] for i in range(n)]
    p, k = c, 1
    while p != [[int(i == j) for j in range(n)] for i in range(n)]:
        p, k = _matmul(p, c), k + 1
    return k, abs(_det(one_minus)), _det(cartan)


def shift_frame_degeneracies() -> dict[int, tuple[int, int]]:
    """NSV D_k^2 = det'(1 - theta^k) / |det Gamma^{theta^k}| in the shift frame: (numerator,
    denominator). Numerators: |1-z6|^2 |1-z3|^2 |1+1|^2 = 12, |1-z3|^4 = 9, 2^4 = 16; the invariant
    lattices have det 12 = |L*/L|, 9, 4 (front-a-4 R1131). So D = (1, 1, 2) for every shift V."""
    return {1: (12, 12), 2: (9, 9), 3: (16, 4)}


# ======================================================================= the lattice L* + kV

CODE = sorted(glue_code())


def _a5_shell(a: int, v: tuple[int, ...], bound: int) -> tuple:
    """Vectors x = 12 y - 2a + v (y in Z^6, sum y = a) with |x|^2 <= bound: the A5* class a
    shifted by v (twelfths)."""
    out = []
    ranges = []
    for vj in v:
        lo = -((17 - 2 * a + vj) // 12) - 1
        hi = (17 + 2 * a - vj) // 12 + 1
        ranges.append(range(lo, hi + 1))

    def rec(j, part, s, n):
        if j == 6:
            if s == a:
                out.append((tuple(part), n))
            return
        for y in ranges[j]:
            x = 12 * y - 2 * a + v[j]
            nn = n + x * x
            if nn <= bound:
                part.append(x)
                rec(j + 1, part, s + y, nn)
                part.pop()
    rec(0, [], 0, 0)
    return tuple(out)


def _f_class(f1: int, f2: int) -> tuple[int, int]:
    """Canonical representative of (f1, f2) in Z^2 / G Z^2, G = [[4, -2], [-2, 4]] (F*/F)."""
    best = None
    for a in range(-6, 7):
        for b in range(-6, 7):
            r = (f1 + 4 * a - 2 * b, f2 - 2 * a + 4 * b)
            key = (abs(r[0]) + abs(r[1]), r)
            if best is None or key < best:
                best = key
    return best[1]


def torsion(cls: tuple[int, int]) -> int:
    """Order of an F*/F class (1, 2, 3, 4?, 6): F*/F = Z3 x Z2^2, so 1, 2, 3 or 6."""
    for k in (1, 2, 3, 6):
        f1, f2 = k * cls[0], k * cls[1]
        if (4 * f1 + 2 * f2) % 12 == 0 and (2 * f1 + 4 * f2) % 12 == 0:
            return k
    raise ValueError(cls)


def _d4_shell(bits: tuple[int, int], v: tuple[int, int, int], bound: int) -> tuple:
    """Projections to F^perp (coordinates x2, x3, x4, twelfths) of the D4* class with bits
    (vector, spinor), shifted by v, with |x|^2 <= bound; each with its F*/F class."""
    vb, sb = bits
    found: dict = {}
    for y2 in itertools.product(range(-8, 9), repeat=4):
        if any((t % 2) != sb for t in y2):
            continue
        s2 = sum(y2)
        if (s2 // 2) % 2 != vb:
            continue
        m6 = 2 * (y2[1] + y2[2] + y2[3])          # 12 * mean of y2..y4 (y = y2/2)
        z = tuple(6 * y2[i] - m6 + v[i - 1] for i in (1, 2, 3))
        n = sum(t * t for t in z)
        if n > bound:
            continue
        f1 = y2[0]                                  # 2 y1
        f2 = (-y2[0] + y2[1] + y2[2] + y2[3]) // 2
        found.setdefault(z, (n, _f_class(f1, f2)))
    return tuple((z, n, c) for z, (n, c) in found.items())


def scale(V, k: int):
    return tuple(tuple(k * x for x in b) for b in V)


@cache
def _a5_cached(a, v, bound):
    return _a5_shell(a, v, bound)


@cache
def _d4_cached(bits, v, bound):
    return _d4_shell(bits, v, bound)


def shell(V, k: int = 1, norm: int = NORM2) -> tuple:
    """All x in L* + kV with |x|^2 = norm (units 1/144), as (x, F*/F class of x - kV)."""
    W = scale(V, k)
    res = []
    for w in CODE:
        lists = [_a5_cached(w[i], W[i], norm) for i in range(4)]
        dl = _d4_cached((w[4], w[5]), W[4], norm)
        mins = [min((n for _, n in lst), default=None) for lst in lists]
        if None in mins or not dl:
            continue
        dmin = min(n for _, n, _ in dl)
        if sum(mins) + dmin > norm:
            continue
        for combo in itertools.product(*lists):
            n = sum(c[1] for c in combo)
            if n + dmin > norm:
                continue
            for z, nd, cl in dl:
                if n + nd == norm:
                    res.append((tuple(c[0] for c in combo) + (z,), cl))
    return tuple(res)


def in_L(u) -> bool:
    """u (twelfths) lies in L = N cap F^perp: every A5 block is 12y - 2a (one class a), the A2
    part has entries = 0 mod 12, and (a1..a4; 0, 0) is a glue word."""
    word = []
    for b in u[:4]:
        r = b[0] % 12
        if r % 2 or any((x - b[0]) % 12 for x in b) or sum(b):
            return False
        word.append((-r // 2) % 6)
    if any(x % 12 for x in u[4]) or sum(u[4]):
        return False
    return tuple(word) + (0, 0) in set(CODE)


def dot(x, y) -> int:
    """144 x.y."""
    return sum(a * b for xb, yb in zip(x, y, strict=True) for a, b in zip(xb, yb, strict=True))


def roots_of_L() -> tuple:
    """The 4 x 30 + 6 roots of L (A5^4 + A2), twelfths."""
    out = []
    for blk in range(4):
        for i, j in itertools.permutations(range(6), 2):
            b = [0] * 6
            b[i], b[j] = 12, -12
            out.append(tuple(tuple(b) if q == blk else (0,) * 6 for q in range(4)) + ((0, 0, 0),))
    for i, j in itertools.permutations(range(3), 2):
        d = [0, 0, 0]
        d[i], d[j] = 12, -12
        out.append(((0,) * 6,) * 4 + (tuple(d),))
    return tuple(out)


# ======================================================================= R1292: chirality rule

def _neg(x):
    return tuple(tuple(-t for t in b) for b in x)


def net_index(V) -> Counter:
    """Net 4D chiral index n(x) of every left charge x (left-handed count of x minus that of -x),
    returned as the multiset {x: n(x)} over x with n(x) > 0 (R1292). Sector rules (units of 1):

    * untwisted: roots alpha of L with alpha.V = 5/6 or 2/3 count +1 (plane 1 or 2);
    * 1/6 sector: x in L* - V with x^2 = 2 counts +1 (g^5; g gives the CPT partners);
    * 1/3 sector: x in L*_3 + 2V (classes of 3-torsion, the right plane 3 is fixed), x^2 = 2:
      +1 if 3 x.V = 1/2 mod 1, -1 if 3 x.V = 0;
    * 1/2 sector: x in L*_2 + 3V (classes of 2-torsion, the right plane 2 is fixed), x^2 = 2:
      +1 if 2 x.V = 2/3, -1 if 2 x.V = 1/3, 0 if 2 x.V = 0.
    """
    n: Counter = Counter()

    def add(x, s):
        if s:
            n[x] += s
            n[_neg(x)] -= s
    for a in roots_of_L():
        r = dot(a, V) % 144
        if r in (120, 96):
            add(a, 1)
    for x, _ in shell(scale(V, -1), 1):
        add(x, 1)
    for x, cl in shell(V, 2):
        if 3 % torsion(cl) == 0:
            add(x, 1 if (3 * dot(x, V)) % 144 == 72 else -1)
    for x, cl in shell(V, 3):
        if 2 % torsion(cl) == 0:
            r = (2 * dot(x, V)) % 144
            # each x and -x both lie in L* + 3V: count once, from the orientation with +1
            if r == 96:
                n[x] += 1
    return +n


# ======================================================================= SU(3) x SU(2) in a block

def residue_pattern(block) -> tuple[int, ...]:
    c = Counter(x % 12 for x in block)
    return tuple(sorted(c.values(), reverse=True))


def sm_positions(block):
    """(triple, pair, single) index sets of a block with residue pattern 3 + 2 + 1, else None."""
    c = defaultdict(list)
    for i, x in enumerate(block):
        c[x % 12].append(i)
    groups = sorted(c.values(), key=len, reverse=True)
    if [len(g) for g in groups] != [3, 2, 1]:
        return None
    return tuple(groups)


# ======================================================================= R1293: family symmetries

def _rotate(block, cycles, k):
    out = list(block)
    for cy in cycles:
        for i, p in enumerate(cy):
            out[cy[(i + k) % len(cy)]] = block[p]
    return tuple(out)


def act(x, spec):
    """Apply cyclic rotations block by block: spec = five (cycles, steps) pairs."""
    return tuple(_rotate(x[i], spec[i][0], spec[i][1]) for i in range(5))


SIX = ((0, 1, 2, 3, 4, 5),)
THREE_THREE = ((0, 1, 2), (3, 4, 5))
# tau: g^2 on the two 6-cycle blocks and g^-2 (= g^4) on both 3-cycles of the (3,3) block; identity
# on block 4 and on the A2. Needs two 6-cycles and a (3,3) block (front-b-2 element, P1, ...).
TAU = ((SIX, 2), (SIX, 2), (THREE_THREE, 1), ((), 0), ((), 0))
# sigma: the 3-cycle of the A2 = D4 cap F^perp (P2 has it in its Weyl element).
SIGMA_A2 = (((), 0), ((), 0), ((), 0), ((), 0), (((0, 1, 2),), 1))


def _sub(a, c):
    return tuple(tuple(p - q for p, q in zip(x, y, strict=True)) for x, y in zip(a, c, strict=True))


def symmetry_report(V, spec, n: Counter | None = None) -> dict:
    """lambda = sigma V - V in L? (then sigma commutes with the shift on the nose);
    n(sigma x) = n(x) for all x? number of net charges fixed by sigma."""
    n = net_index(V) if n is None else n
    lam = _sub(act(V, spec), V)
    return {
        "lambda_in_L": in_L(lam),
        "invariant": all(n.get(act(x, spec), 0) == m for x, m in n.items()),
        "fixed": sum(1 for x in n if act(x, spec) == x),
        "total": sum(n.values()),
    }


# ============================================================ R1295: 3+2+1 vs level matching

def block_norm_mod48(v) -> int:
    """144 |v|^2 mod 48 for the sum-zero representative of an A5 block with residues v mod 12
    (same parity). For odd entries it equals sum r^2 - 2 sum r (mod 48) with any representatives."""
    blk = list(v)
    k = sum(blk) // 12
    if sum(blk) % 12:
        raise ValueError("block sum must be 0 mod 12")
    i = 0
    while k:
        step = 1 if k > 0 else -1
        blk[i % 6] -= 12 * step
        k -= step
        i += 1
    return sum(x * x for x in blk) % 48


def odd_321_norms() -> set[int]:
    """All values of 144|v|^2 mod 48 for odd sum-zero A5 blocks with residue pattern 3 + 2 + 1."""
    out = set()
    odd = range(1, 12, 2)
    for r, s, t in itertools.product(odd, repeat=3):
        if len({r, s, t}) < 3 or (3 * r + 2 * s + t) % 12:
            continue
        out.add(block_norm_mod48((r, r, r, s, s, t)))
    return out


def _kostant(cycles):
    out = []
    for length in cycles:
        out += [(length - 1 - 2 * i) * 6 // length for i in range(length)]
    return out


def d4_plane_lifts(profile: str) -> Counter:
    """Order-six lifts V = Kostant + mu (mu fixed by the element and orthogonal to F) of the two
    6A-shaped Weyl elements fixing the D4 plane whose fourth block can carry 3 + 2 + 1:
    P1 = (6)(6)(3,3)(1,1,1,1,2) | (x3 x4) and P2 = (6)(6)(1,2,3)(1,1,1,1,2) | (x2 x3 x4).
    Returns {(block-4 residue pattern, level matched): number of lifts} (block 4 up to the order of
    its four fixed entries). Two 6-cycles force every block odd (the glue word (3,3,3,3))."""
    if profile == "P1":
        b3s = [(4 + t, t, -4 + t, 4 + u, u, -4 + u)
               for t, u in itertools.product(range(1, 12, 2), repeat=2)]
        d4s = [(-2 * t, 3 + t, -3 + t) for t in range(1, 12, 2)]
    elif profile == "P2":
        b3s = [(4 + t, t, -4 + t, 3 + u, -3 + u, w)
               for t, u, w in itertools.product(range(1, 12, 2), range(0, 12, 2), range(1, 12, 2))]
        d4s = [(4, 0, -4)]
    else:
        raise ValueError(profile)
    b3s = [b for b in b3s if sum(b) % 12 == 0]
    out = Counter()
    for A, B, C, D in itertools.combinations_with_replacement(range(1, 12, 2), 4):
        for E in range(0, 12, 2):
            b4 = (A, B, C, D, 3 + E, -3 + E)
            if sum(b4) % 12:
                continue
            for b3, d4 in itertools.product(b3s, d4s):
                V = (RHO6, RHO6, _sum_zero(b3), _sum_zero(b4), d4)
                if not in_L(scale(V, 6)):
                    continue
                lm = sum(x * x for blk in V for x in blk) % 48 == 0
                out[(residue_pattern(b4), lm)] += 1
    return out


def _sum_zero(v):
    blk = list(v)
    k = sum(blk) // 12
    i = 0
    while k:
        step = 1 if k > 0 else -1
        blk[i % 6] -= 12 * step
        k -= step
        i += 1
    return tuple(blk)


def untwisted_32(block) -> int:
    """Net (3,2) from the untwisted sector of a 3 + 2 + 1 block: the roots e_T - e_P have
    alpha.V = d/12 with d = r_T - r_P; +1 if alpha.V = 5/6 or 2/3, -1 if 1/6 or 1/3, 0 if 1/2."""
    tri, pair, _ = sm_positions(block)
    d = (block[tri[0]] - block[pair[0]]) % 12
    return {10: 1, 8: 1, 2: -1, 4: -1}.get(d, 0)



# ======================================================================= R1296: the 13 6A profiles

def _block_options(cycles):
    """Residue vectors (twelfths, mod 12) Kostant + mu, mu constant on the cycles, sum 0 mod 12."""
    out = set()
    for mu in itertools.product(range(12), repeat=len(cycles)):
        v = []
        for length, m in zip(cycles, mu, strict=True):
            v += [k + m for k in _kostant((length,))]
        if sum(v) % 12 == 0:
            out.add(tuple(v))
    return out


@cache
def _block_stats(cycles) -> Counter:
    """{(class of 6v: 0 or 3, 144|v|^2 mod 48, d of a 3 + 2 + 1 pattern or None): count}."""
    c = Counter()
    for v in _block_options(cycles):
        par = {x % 2 for x in v}
        if len(par) > 1:
            continue
        pos = sm_positions(v)
        d = (v[pos[0][0]] - v[pos[1][0]]) % 12 if pos else None
        c[(0 if 0 in par else 3, block_norm_mod48(v), d)] += 1
    return c


def _d4_options(d4cycles):
    """D4 parts (twelfths) Kostant + mu; negative cycles: (-1)(-1) -> (6, 0), (-1)(-3) -> the D4
    Coxeter shift rho/6 = (6, 4, 2, 0); mu free on the positive cycles (no plane condition)."""
    neg = sorted(c for c in d4cycles if c[1] == -1)
    pos = [c for c in d4cycles if c[1] == 1]
    base = {(): [], ((1, -1), (1, -1)): [6, 0], ((1, -1), (3, -1)): [6, 4, 2, 0]}[tuple(neg)]
    out = set()
    for mu in itertools.product(range(12), repeat=len(pos)):
        v = list(base)
        for (length, _), m in zip(pos, mu, strict=True):
            v += [k + m for k in _kostant((length,))]
        out.add(tuple(v))
    return out


def _d4_bits(v):
    """D4* class (vector, spinor bits) of 6V_D4 = v/2, or None if it is not in D4*."""
    par = {x % 2 for x in v}
    if len(par) > 1:
        return None
    if 0 in par:
        return (sum(x // 2 for x in v) % 2, 0)
    return ((sum(v) // 2) % 2, 1)


def profile_321_scan() -> dict:
    """For each of the 13 6A-shaped profiles of N(A5^4 D4): the d values (r_T - r_P) of 3 + 2 + 1
    blocks in lifts with 6V in N and V^2 in Z/3 (necessary conditions for any spacetime plane; the
    plane condition mu perp F is not imposed). Slow (about a minute)."""
    from strings4d.niemeier_a5d4 import frame_profiles
    code = set(CODE)
    out = {}
    for a5c, d4c in frame_profiles():
        stats = [_block_stats(c) for c in a5c]
        dst = Counter()
        for dv in _d4_options(d4c):
            bits = _d4_bits(dv)
            if bits is not None:
                dst[(bits, sum(x * x for x in dv) % 48)] += 1
        ds = Counter()
        for combo in itertools.product(*[list(s) for s in stats]):
            word = tuple(k[0] for k in combo)
            n = sum(k[1] for k in combo)
            dd = tuple(k[2] for k in combo if k[2] is not None)
            if not dd:
                continue
            for (bits, dn) in dst:
                if word + bits in code and (n + dn) % 48 == 0:
                    ds[dd] += 1
        out[(a5c, d4c)] = ds
    return out
