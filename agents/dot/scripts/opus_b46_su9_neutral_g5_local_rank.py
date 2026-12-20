"""Exact charge-profile decomposition of the leading right W18 bubble."""

import subprocess
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp
from flint import fmpq, fmpq_mpoly_ctx
from opus_b46_su9_neutral_g5_local_pair import CASES, POINT, bubbles, factors, inputs, opt_coeff
from opus_b46_su9_neutral_g5_local_pair_integer import right_exact

CTX = fmpq_mpoly_ctx.get(("a", "c", "t"), "lex")
A, C, T = CTX.gens()


def q(v):
    x = F(v)
    return fmpq(x.numerator, x.denominator)


def coefficients(x):
    re, im = sp.expand_complex(x).as_real_imag()
    return q(re), q(sp.simplify(im / sp.sqrt(3)))


def add(u, v):
    return u[0] + v[0], u[1] + v[1]


def mul(X, Y):
    r, i = X
    a, b = Y
    return r * a - 3 * i * b, r * b + i * a


def dot_key(opts):
    opts = tuple(opts)
    c = tuple(sum(j == k for j, _ in opts) for k in range(3))
    return c + tuple(sum(int(r[k]) for _, r in opts) for k in range(6))


def sub(A, B):
    return tuple(x - y for x, y in zip(A, B, strict=True))


def cross_signature(K, opts, inner, outer, seq):
    """Integer exponent and sign for each exterior option, with inside first."""
    sig = []
    for j in outer:
        for b in range(len(opts[j])):
            degree, s = 0, 1
            for i, a in zip(inner, seq, strict=True):
                if i < j:
                    sg, e = K[i, j, a, b]
                else:
                    sg, e = K[j, i, b, a]
                    sg *= 1 - 2 * (e % 2)
                degree += e
                s *= sg
            sig.append((degree, s))
    return tuple(sig)


def data_groups(dat, info, S, drop, right):
    opts, coeff, K = right
    _, legs, p, _, _ = dat
    sc = lcm(*(x.denominator for v in p for x in v))
    key = tuple(int(-1 - sum(h[j] for _, _, h in legs)) for j in range(3))
    R = tuple(-sum(v[k] for v in p) for k in range(6))
    assert all(x.denominator == 1 for x in R), R
    key += tuple(map(int, R))
    assert sc == 6
    inner = tuple(sorted(S))
    outer = tuple(sorted((i for i in range(18) if i not in S), key=lambda j: (len(opts[j]), j)))
    outer_opts = tuple(tuple(dot_key((v,)) for v in opts[i]) for i in outer)

    @cache
    def comp(k, raw):
        if k == len(outer_opts):
            return int(not any(raw))
        return sum(
            comp(k + 1, sub(raw, v))
            for v in outer_opts[k]
            if all(x >= y for x, y in zip(raw[:3], v[:3], strict=True))
        )

    cc, a0 = bubbles(S)
    ff = tuple(i for i in inner if i not in (cc, a0))
    pairs = tuple(combinations(range(len(inner)), 2))
    loc = {ff[0]: CTX.constant(0), ff[1]: CTX.constant(1), ff[2]: T, cc: C, a0: A}
    deltas = [loc[inner[i]] - loc[inner[j]] for i, j in pairs]
    norms = []
    for i, j in pairs:
        u, v = inner[i], inner[j]
        b = F(info["right_base"][u][v])
        if a0 in (u, v) and cc not in (u, v):
            b += F(1, 2)
        elif cc in (u, v) and a0 not in (u, v):
            b += F(5, 6)
        norms.append(b if a0 in (u, v) or cc in (u, v) else F(0))
    assert all(b.denominator == 1 for b in norms)
    reference = sum(F(info["right_base"][i][j]) for i, j in combinations(inner, 2))
    needed = F(3, 2) - len(S) - reference
    assert needed.denominator == 1
    Q = {(v, j): coefficients(coeff[v, j]) for v in inner for j in range(len(opts[v]))}
    groups = defaultdict(list)
    size = Counter()
    profiles = {}
    for seq in product(*(range(len(opts[i])) for i in inner)):
        g = [K[inner[i], inner[j], seq[i], seq[j]] for i, j in pairs]
        if sum(z for _, z in g) != needed:
            continue
        charges = dot_key(opts[i][j] for i, j in zip(inner, seq, strict=True))
        n = comp(0, sub(key, charges))
        if not n:
            continue
        sig = cross_signature(K, opts, inner, outer, seq)
        if charges in profiles:
            assert sig == profiles[charges]
        else:
            profiles[charges] = sig
        w = (q(prod(sign for sign, _ in g)), q(0))
        for i, j in zip(inner, seq, strict=True):
            w = mul(w, Q[i, j])
        ex = tuple(z + int(b) for b, (_, z) in zip(norms, g, strict=True))
        groups[charges].append((ex, w))
        size[charges] += n
    assert size == {(2, 0, 2, 0, 0, 1, 0, 1, 0): 163296}, (drop, size)
    assert [len(x) for x in groups.values()] == [21]
    charge = next(iter(groups))
    remaining = sub(key, charge)
    paths = []

    def visit(k, raw, seq):
        if k == len(outer_opts):
            assert not any(raw)
            paths.append(seq)
            return
        for j, w in enumerate(outer_opts[k]):
            v = sub(raw, w)
            if comp(k + 1, v):
                visit(k + 1, v, (*seq, j))

    visit(0, remaining, ())
    assert len(paths) == 7776
    d, r = charge[:3], charge[3:]
    H = tuple(sum(legs[i][2][j] for i in S) + d[j] for j in range(3))
    P = tuple(sum(p[i][j] for i in S) + r[j] for j in range(6))
    print(
        "cut",
        S,
        "picture",
        drop,
        "key",
        charge,
        "H",
        H,
        "P",
        P,
        "local 21 x exterior",
        len(paths),
        "homogeneity",
        needed + sum(norms),
        flush=True,
    )
    return groups, deltas, outer, paths, profiles[charge], int(needed + sum(norms))


def prod(items):
    n = 1
    for v in items:
        n *= v
    return n


def assemble(groups, deltas):
    terms = [ex for group in groups.values() for ex, _ in group]
    lo = tuple(min(0, min(r[j] for r in terms)) for j in range(len(deltas)))
    den = prod(x ** (-v) for x, v in zip(deltas, lo, strict=True))
    out = {}
    for key, rows in groups.items():
        total = (CTX.constant(0), CTX.constant(0))
        for ex, w in rows:
            x = prod(u ** (j - i) for u, i, j in zip(deltas, lo, ex, strict=True))
            total = add(total, (w[0] * x, w[1] * x))
        out[key] = total
    return den, out


def profile(t, c):
    """Rank-one normalized local bubble on (b0,b3,b6)=(0,1,t)."""
    return (-(1 - t + t * t) * c - 4 * t * t + 5 * t) / 72, (
        -(1 - t + t * t) * c + 2 * t * t - t
    ) / 72


def affine_control():
    """Exhibit cyclic shape covariance in a fully affine formula."""
    x, y, z, c = sp.symbols("b0 b3 b6 c")
    d, w = y - x, z - x
    centre = (x + y + z) / 3
    D = d * d - d * w + w * w
    Q = (x - centre) * (y - centre) * (z - centre)
    V = d * w * (d - w)
    s = sp.sqrt(-3)
    direct = D * (c - x) - d * w * (d + w) / 2 + 3 * s * V / 2
    invariant = D * (c - centre) + 9 * Q / 2 + 3 * s * V / 2
    assert sp.expand(direct - invariant) == 0
    assert sp.expand(V**2 - (4 * (D / 3) ** 3 - 27 * Q**2)) == 0
    assert sp.expand(invariant - invariant.xreplace({x: y, y: z, z: x})) == 0


def check_fused_vertex(dat, info, S, outer, right, sig, eps):
    """Match exterior powers to one bare fused right exponential."""
    _, legs, p, gram, _ = dat
    root = (0, 0, 1, 0, 1, 0)
    P = (F(0), F(0), F(1, 2), F(0), F(1, 2), F(0))
    H = (0, -1, 0)

    @cache
    def pdot(u, v):
        return F((sp.Matrix([u]) * gram * sp.Matrix(v))[0])

    pos = 0
    for j in outer:
        ram = j in (11, 15)
        H0 = tuple(h + F(int(ram), 2) for h in legs[j][2])
        gh = F(-1, 2) if ram else F(-1)
        ref = sum(F(info["right_base"][i][j]) for i in S)
        for ell, r in right[0][j]:
            pj = tuple(x + u for x, u in zip(p[j], r, strict=True))
            hj = tuple(h + int(k == ell) for k, h in enumerate(H0))
            gj = gh + int(ell >= 0)
            exp = pdot(P, pj) + sum(x * y for x, y in zip(H, hj, strict=True)) + gj
            e, sg = sig[pos]
            pos += 1
            assert exp == ref + e
            if ell < 0:
                sign = 1
            else:
                parity = (3, 4, 3)[ell] - pdot(P, r)
                assert parity.denominator == 1
                sign = eps(root, r) * (1 - 2 * (int(parity) % 2))
            assert sg == sign
    assert pos == len(sig)


def exterior(right, outer, paths, sig, xyz):
    opts, coeff, K = right
    vv = {}
    pair = {}
    j = 0
    for i in outer:
        for a in range(len(opts[i])):
            e, s = sig[j]
            j += 1
            r, t = coefficients(coeff[i, a])
            f = s * F(-xyz[i]) ** e
            vv[i, a] = (
                F(int(r.numerator), int(r.denominator)) * f,
                F(int(t.numerator), int(t.denominator)) * f,
            )
    for i, j in combinations(sorted(outer), 2):
        for a, b in product(range(len(opts[i])), range(len(opts[j]))):
            s, e = K[i, j, a, b]
            pair[i, j, a, b] = s * F(xyz[i] - xyz[j]) ** e
    z = (F(0), F(0))
    outer_opts = tuple(outer)
    for seq in paths:
        x = dict(zip(outer_opts, seq, strict=True))
        w = (F(1), F(0))
        for i in outer_opts:
            w = mul(w, vv[i, x[i]])
        m = prod(pair[i, j, x[i], x[j]] for i, j in combinations(sorted(outer_opts), 2))
        z = add(z, (w[0] * m, w[1] * m))
    return z


def job(dat, info, eps, co, S, engine):
    drop = bubbles(S)[0]
    right = factors(dat[1], dat[2], dat[3], dat[4], (11, 15, drop), eps, co)
    groups, deltas, outer, paths, sig, degree = data_groups(dat, info, S, drop, right)
    check_fused_vertex(dat, info, S, outer, right, sig, eps)
    den, L = assemble(groups, deltas)
    pair = next(iter(L.values()))
    formula = profile(T, C)
    assert all(x == den * y for x, y in zip(pair, formula, strict=True))
    print("symbolic right local rank one, common artificial denominator removed", flush=True)
    xyz = list(POINT)
    # Shift exterior geometry while retaining all exterior marks distinct.
    xyz = [3 * x + i + 8 if i not in S else x for i, x in enumerate(xyz)]
    v = exterior(right, outer, paths, sig, xyz)
    assert any(v)
    # An independent full GMP sum including configurations in the exterior.
    # The second interior interval reverses the order of the three roots.
    for branch, a, c in (((0, 9, 4), 13, 7), ((7, -5, 2), 19, 11)):
        xyz[0], xyz[2], xyz[5] = branch
        x, y, z = map(F, branch)
        d = y - x
        t = (z - x) / d
        pred = mul(v, tuple(d**degree * w for w in profile(t, (F(c) - x) / d)))
        ref = right_exact(engine, dat, info, right, S, (a, c), xyz)
        assert pred == ref and any(ref), (S, branch, pred, ref)
        print("Exact independent GMP control", S, branch, flush=True)
        if drop == 7:
            other = factors(dat[1], dat[2], dat[3], dat[4], (11, 15, 3), eps, co)
            assert right_exact(engine, dat, info, other, S, (a, c), xyz) == ref


def main():
    affine_control()
    dat, info = inputs()
    eps, co = opt_coeff(dat[3])
    with TemporaryDirectory() as d:
        src = Path(__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
        engine = Path(d) / "right"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(src), "-lgmpxx", "-lgmp", "-o", str(engine)],
            check=True,
        )
        for S in CASES:
            job(dat, info, eps, co[0], S, engine)


if __name__ == "__main__":
    main()
