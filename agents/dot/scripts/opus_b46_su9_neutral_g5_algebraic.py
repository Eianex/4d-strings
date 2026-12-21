"""Rational Szego determinant evaluator of the physical W18 genus-five block.

All branch labels are in a D8 frame, with exactly two odd coordinates.
Thomae weights and the oscillator determinant cancel the common branch
normalizations. The physical A-odd sheet sum supplies two factors y(A);
this script leaves them in the common worldsheet powers, not the rational part.
"""

import time
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product

import sympy as sp
from flint import acb, acb_mat, arb, ctx
from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_neutral_g5_blocks import data
from opus_b46_su9_neutral_g5_left import charges, rat
from opus_b46_su9_toral import projector


def integral_frame(q):
    r = (F(1, 2), F(1, 2), F(1, 2), F(1, 2), F(-1, 2), F(1, 2), F(1, 2), F(-1, 2))
    E = []
    for p in q:
        d = sum(F(x) * y for x, y in zip(p, r, strict=True))
        z = tuple(F(x) - d * y for x, y in zip(p, r, strict=True))
        assert not z[-1] and all(x.denominator == 1 for x in z) and sum(z) % 2 == 0
        E.append(tuple(int(x) for x in z))
    assert tuple(j for j in range(8) if any(q[j] for q in E)) == (0, 1, 2, 3, 5)
    return E


class Arb:
    @staticmethod
    def add(a, b):
        return a + b

    @staticmethod
    def mul(a, b):
        return a * b

    @staticmethod
    def div(a, b):
        return a / b

    @staticmethod
    def neg(a):
        return -a

    @staticmethod
    def sqrt(a):
        return a.sqrt()

    @staticmethod
    def c(a):
        return acb(a) if isinstance(a, (acb, arb)) else acb(rat(a))

    @staticmethod
    def det(rows):
        if not rows:
            return acb(1)
        n = len(rows)
        matrix = acb_mat(n, n, [x for r in rows for x in r])
        enclosure = matrix.det()
        if enclosure.contains(0) and not enclosure.is_exact():
            # The elimination fallback at a singular pivot can be wide
            # even as the input radii tend to zero. The constant term of
            # det(t I - M) gives a second enclosure without that pivot.
            # Do not use "enclosure != 0": Arb comparisons at an
            # overlapping interval can make both == and != false.
            characteristic = (-1) ** n * matrix.charpoly()[0]
            assert enclosure.overlaps(characteristic)
            return characteristic
        return enclosure


class Mod:
    def __init__(self, p):
        assert sp.isprime(p)
        self.p = p

    def add(self, a, b):
        return (a + b) % self.p

    def mul(self, a, b):
        return (a * b) % self.p

    def div(self, a, b):
        return a * pow(b, -1, self.p) % self.p

    def neg(self, a):
        return -a % self.p

    def sqrt(self, a):
        return int(sp.sqrt_mod(a, self.p))

    def c(self, a):
        q = F(a)
        return self.div(q.numerator, q.denominator)

    def det(self, rows):
        p = self.p
        n = len(rows)
        d = 1
        rows = [list(r) for r in rows]
        for j in range(n):
            i = next((k for k in range(j, n) if rows[k][j]), None)
            if i is None:
                return 0
            if i != j:
                rows[i], rows[j] = rows[j], rows[i]
                d = -d
            R = rows[j]
            a = R[j]
            d = d * a % p
            ar = pow(a, -1, p)
            for k in range(j + 1, n):
                S = rows[k]
                b = S[j] * ar % p
                if b:
                    S[j + 1 :] = [
                        (x - b * y) % p for x, y in zip(S[j + 1 :], R[j + 1 :], strict=True)
                    ]
        return d % p


def _walsh(vals, add, neg):
    """Unnormalized Walsh transform of a polynomial multilinear in signs."""
    step = 1
    while step < len(vals):
        for k in range(0, len(vals), 2 * step):
            for j in range(k, k + step):
                a, b = vals[j], vals[j + step]
                vals[j], vals[j + step] = add(a, b), add(a, neg(b))
        step *= 2
    return vals


def _sheet_recipes(uses, n, odd):
    """Endpoint bits in each charge-coordinate determinant, one bit per root."""
    incident = tuple(tuple(ch for ch, u in enumerate(uses) if i in u) for i in range(n))
    assert all(len(j) == 2 for j in incident)
    recipes = []
    for bits in product((0, 1), repeat=n):
        masks = []
        for ch, around in enumerate(uses):
            m = 0
            for i in around:
                # Odd legs retain equal local exponents; even legs the complement.
                local = bits[i] ^ int(i not in odd and ch == incident[i][1])
                m = 2 * m + local
            masks.append(m)
        recipes.append((tuple(masks), tuple(bits[i] for i in odd)))
    return tuple(recipes)


def _coefficient_walsh(P, N, n, around, branch_bit, matelt, Fld):
    """Fixed sign coefficients split into two opposite-bit blocks.

    Each sign belongs to a single row or column of this determinant, so
    multilinearity extracts it by selecting its bit in the corresponding
    endpoint. The unnormalized Walsh table retains the factor 2**len(around).
    """

    def inversion(bits, first):
        return sum(a != first and b == first for j, a in enumerate(bits) for b in bits[j + 1 :])

    out = []
    norm = Fld.c(2 ** len(around))
    core = []
    for i, ell in P:
        row = []
        for j, k in N:
            # One selected factor at an ordinary–ordinary edge.
            row.append(matelt(i, ell, j, k, int(i >= n), int(j >= n and i < n)))
        core.append(row)
    for bits in product((0, 1), repeat=len(around)):
        o = dict(zip(around, bits, strict=True))
        bp = tuple(int(branch_bit(i, k)) if i < n else o[i - n] for i, k in P)
        bn = tuple(int(branch_bit(i, k)) if i < n else o[i - n] for i, k in N)
        if sum(bp) + sum(bn) != len(P):
            out.append(Fld.c(0))
            continue
        z = norm
        for bit in (0, 1):
            rows = [r for r, t in enumerate(bp) if t == bit]
            cols = [j for j, t in enumerate(bn) if t != bit]
            if rows:
                z = Fld.mul(z, Fld.det([[core[r][j] for j in cols] for r in rows]))
        if (inversion(bp, 0) + inversion(bn, 1)) % 2:
            z = Fld.neg(z)
        out.append(z)
    return out


def run(
    branch,
    ordinary,
    q,
    X,
    Fld,
    *,
    physical=False,
    odd=(1, 3),
    quiet=False,
    parity=True,
    direct_walsh=False,
):
    """Output each sheet placement, normalized by a reference placement."""
    add, mul, div, neg = Fld.add, Fld.mul, Fld.div, Fld.neg
    c = Fld.c

    def sum0(ell):
        out = c(0)
        for x in ell:
            out = add(out, x)
        return out

    def prod0(ell):
        out = c(1)
        for x in ell:
            out = mul(out, x)
        return out

    B = tuple(map(c, branch))
    Z = tuple(map(c, ordinary))
    g = len(B) // 2 - 1
    n = len(B)
    assert n == 12 and len(X) == len(Z)
    assert len(set(odd)) == len(odd) and all(0 <= j < len(Z) for j in odd)
    assert physical or len(Z) == 6
    x = B + Z
    E = integral_frame((*q, *X))
    assert all(not sum(r[j] for r in E) for j in range(8))
    # Exactly two odd coordinate charges at every branch, and norm-two
    # roots with two ±1 coordinates at every ordinary point.
    assert all(sum(a % 2 for a in v) == 2 for v in E)
    assert all(sum(a * a for a in v) == 2 for v in E[n:])
    assert max(abs(a) for v in E for a in v) == 3
    coords = [j for j in range(8) if any(r[j] for r in E)]
    curve = tuple(prod0(add(z, neg(b)) for b in B) for z in Z)
    y = () if physical else tuple(Fld.sqrt(v) for v in curve)
    ib = {
        (i, j): div(c(1), add(x[i], neg(x[j])))
        for i in range(len(x))
        for j in range(len(x))
        if i != j
    }
    tot = tuple(sum0(ib[i, j] for j in range(n) if i != j) for i in range(n))
    all_signs = (
        ()
        if physical and parity
        else tuple(
            product(*((1, -1, 2, -2) if physical and j in odd else (1, -1) for j in range(len(Z))))
        )
    )
    sheet = {s: c(0) for s in all_signs}
    phys = c(0)
    PQ = []
    for ch in coords:
        pos = tuple((i, k) for i, v in enumerate(E) if v[ch] > 0 for k in range(v[ch]))
        neg0 = tuple((i, k) for i, v in enumerate(E) if v[ch] < 0 for k in range(-v[ch]))
        assert len(pos) == len(neg0)
        PQ.append((pos, neg0))
    uses = [tuple(sorted({i - n for i, k in (*P, *N) if i >= n})) for P, N in PQ]
    if physical and parity:
        recipes = _sheet_recipes(uses, len(Z), odd)
        signgrids = [tuple(product((1, -1), repeat=len(around))) for around in uses]
        scale = div(c(1), c(2 ** len(Z)))
    executed = 0
    pruned = 0
    time0 = time.monotonic()
    for current in combinations(range(1, n), g):
        T = (0, *current)
        Tset = set(T)

        def Abranch(i, ell, Tset=Tset):
            return (ell % 2 == 1) == (i in Tset)

        # A-only/B-only selection at every branch for a prescribed
        # derivative parity. Branch-only determinants can be zero
        # without doing any arithmetic.
        good = True
        for pos, neg0 in PQ:
            if all(i < n for i, k in (*pos, *neg0)):
                ap = sum(Abranch(i, k) for i, k in pos)
                bn = sum(not Abranch(i, k) for i, k in neg0)
                if ap != bn:
                    good = False
                    break
        if not good:
            pruned += 1
            continue
        executed += 1
        cc = [
            add(div(sum0(ib[i, j] for j in T if j != i), c(2)), neg(div(tot[i], c(4))))
            for i in range(n)
        ]
        pT = tuple(prod0(add(z, neg(B[j])) for j in T) for z in Z)
        u = () if physical else tuple(div(t, y[i]) for i, t in enumerate(pT))

        def U(i, s, u=u):
            return c(s) if physical else mul(c(s), u[i])

        weighs = {}
        if physical and not parity:
            for i in odd:
                ai = div(c(1), pT[i])
                bi = div(pT[i], curve[i])
                w1 = div(add(mul(c(4), ai), neg(bi)), c(3))
                w2 = div(mul(c(2), add(bi, neg(ai))), c(3))
                weighs[i] = {1: w1, -1: neg(w1), 2: w2, -2: neg(w2)}

        @cache
        def matelt(i, ell, j, k, si, sj, cc=cc):
            dd = ib[i, j]
            ab = Abranch(i, ell) if i < n else None
            bb = Abranch(j, k) if j < n else None
            if i < n and j < n and ab == bb:
                return c(0)
            if i >= n and j >= n:
                n0 = add(U(i - n, si), U(j - n, sj))
            elif i >= n:
                n0 = c(1) if bb else U(i - n, si)
            elif j >= n:
                n0 = c(1) if ab else U(j - n, sj)
            else:
                n0 = c(1)
            da = cc[i] if ell == 2 and ab else neg(cc[i]) if ell == 2 else c(0)
            db = cc[j] if k == 2 and bb else neg(cc[j]) if k == 2 else c(0)
            if ell == 2 and k == 2:
                core = mul(
                    dd,
                    add(add(mul(da, db), mul(dd, add(da, neg(db)))), neg(mul(c(2), mul(dd, dd)))),
                )
            elif ell == 2:
                core = mul(dd, add(da, neg(dd)))
            elif k == 2:
                core = mul(dd, add(db, dd))
            else:
                core = dd
            return mul(n0, core)

        @cache
        def determinant(ch, signs):
            P, N = PQ[ch]
            sd = dict(signs)
            return Fld.det(
                [[matelt(i, ell, j, k, sd.get(i, 0), sd.get(j, 0)) for j, k in N] for i, ell in P]
            )

        if physical and parity:
            if direct_walsh:
                table = [
                    _coefficient_walsh(P, N, n, around, Abranch, matelt, Fld)
                    for (P, N), around in zip(PQ, uses, strict=True)
                ]
            else:
                table = [
                    _walsh(
                        [
                            determinant(
                                ch, tuple((n + i, x) for i, x in zip(around, ss, strict=True))
                            )
                            for ss in grid
                        ],
                        add,
                        neg,
                    )
                    for ch, (around, grid) in enumerate(zip(uses, signgrids, strict=True))
                ]
            factors = [(div(c(1), pT[i]), div(pT[i], curve[i])) for i in odd]
            for masks, bits in recipes:
                z = prod0(v[j] for v, j in zip(table, masks, strict=True))
                z = mul(z, prod0(w[b] for w, b in zip(factors, bits, strict=True)))
                phys = add(phys, z)
        for s in all_signs:
            yterm = div(c(1), prod0(U(i, t) for i, t in enumerate(s)))
            for ch, around in enumerate(uses):
                yterm = mul(yterm, determinant(ch, tuple((n + i, s[i]) for i in around)))
            if physical:
                phys = add(phys, mul(yterm, prod0(weighs[i][s[i]] for i in odd)))
            else:
                sheet[s] = add(sheet[s], yterm)
    assert executed + pruned == 462
    if len(Z) == 6:
        assert (executed, pruned) == (210, 252)
    if not quiet:
        print(
            "spin structures",
            executed,
            "pruned",
            pruned,
            "elapsed",
            time.monotonic() - time0,
            flush=True,
        )
    if physical:
        if not quiet:
            print("physical rational value", mul(phys, scale) if parity else phys, flush=True)
        return mul(phys, scale) if parity else phys
    ref = sheet[(1, 1, 1, 1, -1, -1)]
    assert ref != 0, ref
    out = {s: div(x, ref) for s, x in sheet.items()}
    for pa, aa in product((1, -1), repeat=2):
        v = sum0(
            mul(
                v,
                c(pa ** sum(s[j] < 0 for j in (0, 2, 4, 5)) * aa ** sum(s[j] < 0 for j in (1, 3))),
            )
            for s, v in out.items()
        )
        print("algebraic parity", pa, aa, v, flush=True)
    return out, sheet


def monodromy(saved, d, left):
    f, o, q, p, v, a = left
    z, ib, gi, *_ = saved
    _, G, P, L1, L2, _ = z
    E = projector(L1 + L2, G)
    ns, legs, pp, GR, roots = d
    spec = sp.Matrix([u for g, u, h in legs]) * gi * ib * P * (sp.eye(28) - E)
    S = spec * G * spec.T
    D = sp.Matrix(q)
    base = (p * p.T - D * D.T) / 2 + S
    ram = {11, 15}
    H = sp.Matrix(
        [tuple(x + F(1, 2) * int(i in ram) for x in h) for i, (g, u, h) in enumerate(legs)]
    )
    GH = sp.Matrix([-F(1, 2) if i in ram else -1 for i in range(18)])
    R = sp.Matrix(pp) * GR * sp.Matrix(pp).T + H * H.T - GH * GH.T
    R[11, 15] -= F(1, 2)
    R[15, 11] -= F(1, 2)
    bad_count = {}
    physical = None
    for C, eta_A in product((1, -1), repeat=2):
        K = base - R
        bad = []
        for j in f:
            for i in o:
                if (C if i in (3, 7, 11, 15) else eta_A) == -1:
                    K[i, j] += F(1, 2)
                    K[j, i] += F(1, 2)
        for i, j in combinations(range(18), 2):
            if not K[i, j].is_Integer:
                bad.append((i, j, K[i, j] % 1, ns[i], ns[j]))
        bad_count[C, eta_A] = len(bad)
        if (C, eta_A) == (1, -1):
            physical = K + R
    assert bad_count == {(1, 1): 24, (1, -1): 0, (-1, 1): 72, (-1, -1): 48}
    print("Pairs with nonintegral monodromy mismatch", bad_count, flush=True)
    assert physical is not None
    return physical, R


def test_case(saved, right, mom, shift):
    ctx.prec = 120
    d = data(saved, right, mom)
    left = charges(saved, d, shift)
    f, o, q, _, _, _ = left
    monodromy(saved, d, left)
    eps = F(1, 10000)
    branch = [F(m, 10) + sign * eps for m in (-8, -5, -2, 1, 4, 7) for sign in (-1, 1)]
    ord0 = [F(m, 10) for m in (32, 27, 19, 16, 12, 10)]
    block = [q[i] for i in f]
    ordinary = [q[i] for i in o]
    res, raw = run(branch, ord0, block, ordinary, Arb())
    expected = {
        (1, 1): F("95.258737781668546008"),
        (1, -1): F("-91.258737550106515068"),
        (-1, 1): F("95.258736358414678116"),
        (-1, -1): F("-91.258736953265140316"),
    }
    for ca, aa in product((1, -1), repeat=2):
        check = sum(
            v * ca ** sum(s[i] < 0 for i in (0, 2, 4, 5)) * aa ** sum(s[i] < 0 for i in (1, 3))
            for s, v in res.items()
        )
        assert abs(check.real - rat(expected[ca, aa])) < rat(F(1, 10**12)) and check.imag.contains(
            0
        )
    v = run(branch, ord0, block, ordinary, Arb(), physical=True)
    yA = [
        acb(rat(sp.prod(z - b for b in branch))).sqrt() for i, z in enumerate(ord0) if i in (1, 3)
    ]
    both = sum(t * s[1] * s[3] for s, t in raw.items())
    test = both / (v * yA[0] * yA[1])
    assert (test - 1).contains(0) and not test.contains(0), test
    print("rational extraction rigorous overlap", test, flush=True)
    w = run(branch, ord0, block, ordinary, Mod(100000081), physical=True)
    assert w == 95419122
    return w


if __name__ == "__main__":
    test_case(*rebuild(with_shift=True))
