"""Finite spaces and right coefficient of the seven-mark W18 leader."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

import opus_b46_su9_neutral_g5_angular_jet as aj
import sympy as sp
from opus_b46_su9_neutral_g5_local_rank import cross_signature, dot_key, sub
from opus_b46_su9_neutral_g5_radial import run as radial
from opus_b46_su9_neutral_g5_right_triple import factors, opt_coeff

T = (0, 2, 5)
ORD = (3, 7, 16, 17)
S = tuple(sorted(T + ORD))
CROSS = {(3, 17), (7, 16)}
CUTS = tuple(q for n in range(2, 8) for q in combinations(S, n))
PAIRS = tuple(combinations(S, 2))
Y = sp.symbols("x y c d a b")
POS = dict(zip(T[1:] + ORD, Y, strict=True))
VARS = T[1:] + ORD
DEG = (7, 5)
WEIGHT = {
    q: tuple(
        F(5, 6)
        if set(q) <= set(T)
        else F(5, 6)
        if set(q) & set(T) and set(q) & {3, 7}
        else F(1, 2)
        if set(q) & set(T)
        else F(1)
        if side == 0 and q in CROSS
        else F(0)
        for side in range(2)
    )
    for q in PAIRS
}


def basis(h, side):
    ws = {q: h[q][side] - len(q) + sum(WEIGHT[z][side] for z in combinations(q, 2)) for q in CUTS}
    assert ws[S] == DEG[side] and all(w.denominator == 1 for w in ws.values())
    escape = {
        q: DEG[side] - ws[tuple(sorted(T + tuple(i for i in ORD if i not in q)))]
        for n in range(1, 5)
        for q in combinations(ORD, n)
    }
    print("escape", side, escape, flush=True)
    mons = []
    for v in product(*(range(1 + int(escape[i,])) for i in ORD)):
        if any(sum(v[ORD.index(i)] for i in q) > e for q, e in escape.items()):
            continue
        d = DEG[side] - sum(v)
        mons.extend((i, d - i, *v) for i in range(d + 1))
    print("ansatz", side, len(mons), flush=True)
    rows = []
    for q, r in ws.items():
        if q == S or r <= 0:
            continue
        idx = [j for j, i in enumerate(VARS) if i in q]
        eq = defaultdict(dict)
        for k, m in enumerate(mons):
            choices = tuple((m[j],) if 0 in q else range(m[j] + 1) for j in idx)
            for powers in product(*choices):
                if sum(powers) >= r:
                    continue
                out = list(m)
                mult = 1
                for j, p in zip(idx, powers, strict=True):
                    out[j] = p
                    mult *= comb(m[j], p)
                eq[(sum(m) - sum(out), *out)][k] = mult
        rows.extend(tuple(row.get(k, 0) for k in range(len(mons))) for row in eq.values())
    M = sp.Matrix(sorted(set(rows)))
    ns = M.nullspace()
    ans = [
        sp.factor(
            sum(
                c * sp.prod(z**i for z, i in zip(Y, m, strict=True))
                for m, c in zip(mons, v, strict=True)
                if c
            )
        )
        for v in ns
    ]
    print("basis", side, "rows", M.rows, "dim", len(ans), *ans, sep="\n", flush=True)
    assert len(ans) == (12, 8)[side]
    return ans


def profiles(info, data, rb):
    opts, coeff, K = rb
    _, legs, p, _, _ = data
    h = tuple(int(-1 - sum(H[j] for _, _, H in legs)) for j in range(3))
    carry = tuple(-sum(x[j] for x in p) for j in range(6))
    assert all(v.denominator == 1 for v in carry)
    assert all(v.denominator == 1 for bank in opts for _, row in bank for v in row)
    goal = h + tuple(map(int, carry))
    outer = tuple(sorted(set(range(18)) - set(S), key=lambda j: (len(opts[j]), j)))
    bank = tuple(tuple(dot_key((v,)) for v in opts[i]) for i in outer)

    @cache
    def comp(k, raw):
        if k == len(bank):
            return int(not any(raw))
        return sum(
            comp(k + 1, sub(raw, v))
            for v in bank[k]
            if all(a >= b for a, b in zip(raw[:3], v[:3], strict=True))
        )

    base = {q: F(info["right_base"][q[0]][q[1]]) for q in PAIRS}
    norm = {q: base[q] + WEIGHT[q][1] for q in PAIRS}
    deg = F(3, 2) - len(S) - sum(base.values())
    assert deg.denominator == 1 and all(v.denominator == 1 for v in norm.values())
    pos = {0: 0, **POS}
    groups = defaultdict(list)
    cnt = Counter()
    shell = Counter()
    for seq in product(*(range(len(opts[i])) for i in S)):
        vv = dict(zip(S, seq, strict=True))
        g = {q: K[q[0], q[1], vv[q[0]], vv[q[1]]] for q in PAIRS}
        degree = sum(e for _, e in g.values())
        if degree > deg:
            continue
        charge = dot_key(opts[i][j] for i, j in vv.items())
        n = comp(0, sub(goal, charge))
        if not n:
            continue
        shell[degree] += n
        assert degree == deg
        sig = cross_signature(K, opts, S, outer, seq)
        coeff0 = sp.expand_complex(sp.prod(coeff[i, j] for i, j in vv.items())).expand()
        re, im = coeff0.as_real_imag()
        coeffs = sp.Rational(sp.simplify(re)), sp.Rational(sp.simplify(im / sp.sqrt(3)))
        weights = tuple(int(g[q][1] + norm[q]) for q in PAIRS)
        sign = sp.prod(g[q][0] for q in PAIRS)
        groups[charge, sig].append((weights, tuple(sign * v for v in coeffs)))
        cnt[charge, sig] += n
    assert list(map(len, groups.values())) == [30]
    assert list(cnt.values()) == [97200]
    out = []
    print("right groups", [(k[0], len(v), cnt[k]) for k, v in groups.items()], shell, flush=True)
    for terms in groups.values():
        low = tuple(min(0, min(w[i] for w, _ in terms)) for i in range(len(PAIRS)))
        factors0 = [sp.Poly(pos[q[0]] - pos[q[1]], *Y, domain=sp.QQ) for q in PAIRS]
        den = sp.prod(p ** (-e) for p, e in zip(factors0, low, strict=True))
        re = im = sp.Poly(0, *Y, domain=sp.QQ)
        for w, (r, i) in terms:
            poly = sp.prod(p ** (e - c) for p, e, c in zip(factors0, w, low, strict=True))
            re += r * poly
            im += i * poly
        re = re.exquo(den).as_expr()
        im = im.exquo(den).as_expr()
        p0 = re + sp.sqrt(-3) * im
        print("right profiles re,im", sp.factor(re), sp.factor(im), flush=True)
        out.append(p0)
    return out


x, y, c, d, a, b = Y
s = sp.sqrt(-3)
center = (x + y) / 3
D = x * x - x * y + y * y
Q = sp.prod(z - center for z in (0, x, y))
delta = x * y * (x - y)
RE = sp.Rational(27, 4) * Q * c * d + D**2 * (c + d) / 6 + sp.Rational(3, 4) * D * Q
RI = delta * (9 * c * d - D) / 4


def PP(z):
    return z**3 - D * z / 3 - Q


def RP(z):
    return D * z + sp.Rational(9, 2) * Q


EVEN = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
ODD = ((0, 2, 1), (2, 1, 0), (1, 0, 2))


def initialize():
    info, L, data, saved, shift = aj.context()
    hh = radial(saved, None, None, shift, external=data, probe=CUTS, all_pictures=True)
    eps, co = opt_coeff(data[3])
    rb = factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    assert hh[S] == (F(3, 2), F(3, 2))
    assert {q for q in CUTS if q != S and sum(hh[q]) <= 2} == {
        tuple(sorted((*T, *p))) for p in CROSS
    }
    assert min(sum(hh[q]) for q in CUTS if q != S) == 2
    assert all(hh[q][i] >= 2 - WEIGHT[q][i] for q in PAIRS for i in range(2))
    return info, L, data, hh, rb


def centered(z):
    return sp.expand(z.xreplace({w: w + center for w in (a, b, c, d)}))


def average(z, perms):
    roots = (0, x, y)
    return sp.expand(
        sum(z.xreplace({x: roots[j] - roots[i], y: roots[k] - roots[i]}) for i, j, k in perms) / 3
    )


def split(z):
    """Polynomial division with poles 1/(a-d), 1/(b-c)."""
    aq, ar = sp.div(z, a - d, a)
    p0, p2 = sp.div(aq, b - c, b)
    p1, p12 = sp.div(ar, b - c, b)
    parts = tuple(sp.cancel(q) for q in (p0, p1 / PP(d), p2 / PP(c), p12 / (PP(c) * PP(d))))
    for q in parts:
        sp.Poly(q, *Y)
    return parts


def left_family(basis, U, W, Z):
    return (
        U * (basis[0] - basis[2] - basis[4] + basis[10] + basis[11])
        + W * (basis[1] - basis[5] - basis[7] + basis[8] + basis[9])
        + Z * (basis[3] - basis[5])
    )


def moment_reduce(z):
    ans = 0
    for (m, n), q in sp.Poly(z, c, d).terms():
        assert m <= 2 and n <= 2
        ans += q * (c**m if m < 2 else D / 9) * (d**n if n < 2 else D / 9)
    return sp.expand(ans)


def check_even_diameter(E, p):
    """Raw regular numerator in the uncentred branch-diameter chart."""
    t = sp.Symbol("t")
    raw = E.xreplace({c: c - (1 + t) / 3, d: d - (1 + t) / 3}).subs({x: 1, y: t})
    dt = t**2 - t + 1
    expected = p * (
        -dt * c * d * (c + d) / 6
        + t * (1 + t) * (c**2 + d**2) / 12
        + (1 + t) * (2 * t**2 - 3 * t + 2) * c * d / 6
        - t * dt * (c + d) / 6
    )
    assert sp.expand(raw - expected) == 0


# Coordinates of the two even and three odd profiles in the left basis.
# The q row is stored with its denominator 6 removed.
PROJECTION_ROWS = (
    (0, 0, -1, 2, 1, 1, 0, 2, 0, 3, 0, 3),
    (0, 0, 1, -2, -1, -1, 0, -2, 1, -2, 1, -2),
    (0, 0, 1, 0, 3, 1, 2, 2, -1, 2, 1, 4),
    (2, -2, -2, 0, 0, 0, 0, 2, 0, 0, 0, 0),
    (0, 0, 1, 0, 3, 1, 2, 2, 0, 3, 0, 3),
)


def check_full_projection(lb):
    """Fold all twelve left basis vectors, not just the two exterior fixtures."""
    matrix = sp.Matrix(PROJECTION_ROWS)
    assert matrix.rank() == 5 and matrix[:2, :].rank() == 2
    assert matrix[2:, :].rank() == 3 and matrix[[0, 1, 2, 4], :].rank() == 4
    a0 = {a: b, b: a, c: d, d: c}
    for profile, (p, q6, r, s0, t0) in zip(lb, zip(*PROJECTION_ROWS, strict=True), strict=True):
        z = centered(profile)
        z = (z + z.xreplace(a0)) / 2
        cyc, anti = average(z, EVEN), average(z, ODD)
        E, C1, C2, double = split((cyc + anti) / 2)
        assert not double and not ({a, b} & E.free_symbols)
        check_even_diameter(E, p)
        assert sp.expand(moment_reduce(E) - sp.Rational(2, 9) * p * RE) == 0
        assert sp.expand(C1 - q6 * RP(c) / 6) == sp.expand(C2 - q6 * RP(d) / 6) == 0
        odd, C1, C2, double = split((cyc - anti) / 2)
        assert not double and sp.expand(C1 - r * delta / 12) == sp.expand(C2 - r * delta / 12) == 0
        assert sp.expand(odd - delta * (c - d) * (s0 * (a - b) + t0 * (c - d)) / 12) == 0
    print("full CCAA projection: even rank 2, odd rank 3; rank 4 without the odd zero moment")


def check_projection(lb, rr):
    """Prove the two-even-moment reduction for the exact witness family."""
    assert sp.expand(centered(rr) - RE - s * RI) == 0
    assert average(RE, EVEN) == sp.expand(RE) == average(RE, ODD)
    assert average(RI, EVEN) == sp.expand(RI) == -average(RI, ODD)
    U, W, Z = sp.symbols("U W Z")
    ln = left_family(lb, U, W, Z)
    z = centered(ln)
    orig = split(z)
    for i, coords in enumerate(((a, b, c, d), (b, c), (a, d), ())):
        allowed = {q: k for q, k in zip(coords, ((1, 1, 2, 2), (1, 2), (1, 2), ())[i], strict=True)}
        for w in (a, b, c, d):
            assert sp.Poly(orig[i], w).degree() <= allowed.get(w, 0)
    z = (z + z.xreplace({a: b, b: a, c: d, d: c})) / 2
    cyclic, anti = average(z, EVEN), average(z, ODD)
    E, P1, P2, double = split((cyclic + anti) / 2)
    assert not double and not ({a, b} & E.free_symbols)
    check_even_diameter(E, 3 * U + Z)
    assert sp.expand(moment_reduce(E) - sp.Rational(2, 9) * (3 * U + Z) * RE) == 0
    q = -(U - 2 * W + Z) / 6
    assert sp.expand(P1 - q * RP(c)) == sp.expand(P2 - q * RP(d)) == 0
    odd_poly, P1, P2, double = split((cyclic - anti) / 2)
    assert (
        sp.expand(odd_poly - delta * (c - d) * (4 * (U - W) * (a - b) - (U + Z) * (c - d)) / 12)
        == 0
    )
    assert not double and sp.expand(P1 - delta * (U - 2 * W - Z) / 12) == 0 and P1 == P2


if __name__ == "__main__":
    _, _, _, h, _ = initialize()
    check_full_projection(basis(h, 0))
