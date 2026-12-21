"""Leading spin-zero double-A bubble and its diameter-folded shape (#690)."""

import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_angular_jet import context
from opus_b46_su9_neutral_g5_local_pair import LROOTS, OROOTS, POINT
from opus_b46_su9_neutral_g5_local_pair_integer import right_raw
from opus_b46_su9_neutral_g5_outer_axial import FastSeries
from opus_b46_su9_neutral_g5_radial import run as radial
from opus_b46_su9_neutral_g5_right_triple import factors, opt_coeff

T = (0, 2, 5)
AA = (16, 17)
S = (*T, *AA)
PAIRS = tuple(combinations(S, 2))
GRID = ((17, 23), (19, 23), (21, 23), (17, 25), (29, 13), (25, 17))
STATE = None
ENGINE = None
COUNT = 478818


def initialize():
    global STATE
    info, L, data, saved, shift = context()
    pairs = tuple(product(T, AA))
    local_triplets = [tuple(sorted((*p, a))) for p in combinations(T, 2) for a in AA]
    probes = [
        S,
        T,
        AA,
        *combinations(T, 2),
        *pairs,
        *local_triplets,
        *((b, *AA) for b in T),
        *((*T, a) for a in AA),
    ]
    h = radial(saved, None, None, shift, external=data, probe=probes, all_pictures=True)
    eps, co = opt_coeff(data[3])
    rb = factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    STATE = info, L, data, h, rb


def coords(t, a, b, e):
    z = list(POINT)
    z[0], z[2], z[5] = 0, 9, t
    z[16], z[17] = a, b
    if e:
        z[11] += 4
        z[8] -= 1
    return z


def normalization(z, L):
    exps = [F(L[i, j]) + (F(5, 6) if j in T else F(1, 2) if i in T else 0) for i, j in PAIRS]
    assert all(x.denominator == 1 for x in exps)
    return prod(F(z[i] - z[j]) ** int(x) for (i, j), x in zip(PAIRS, exps, strict=True))


def left(J):
    info, L, *_ = STATE
    z = coords(*J)
    f, o = (info[k] for k in ("branch_indices", "ordinary_indices"))
    fld = FastSeries(10)
    Z = [fld.monomial(x, int(i in S)) for i, x in enumerate(z)]
    v, u, p = run(
        [Z[i] for i in f],
        [Z[i] for i in o],
        LROOTS,
        OROOTS,
        fld,
        physical=True,
        quiet=True,
        direct_walsh=True,
    )
    assert p > -10 and v >= -10
    return F(str(u[-10 - v] if v <= -10 else 0)) * normalization(z, L)


def right(J):
    info, _, data, _, rb = STATE
    z = coords(*J)
    q = right_raw(ENGINE, data, info, rb, S, z, degree=2, count=COUNT)
    n = F(1)
    for i, j in PAIRS:
        ex = F(info["right_base"][i][j]) + (F(5, 6) if j in T else F(1, 2) if i in T else 0)
        assert ex.denominator == 1
        n *= F(z[i] - z[j]) ** int(ex)
    return tuple(n * x for x in q)


def check_bounds(h):
    assert h[S] == h[T] == (F(3, 2), F(3, 2))
    assert h[AA] == (F(2), F(2))
    assert all(h[p] == (F(7, 6), F(7, 6)) for p in combinations(T, 2))
    assert all(min(h[p]) >= F(3, 2) for p in product(T, AA))
    assert all(h[(*T, a)] == (F(1), F(2)) for a in AA)
    assert h[(2, *AA)][0] == 3
    assert h[(0, 2, 17)][0] == h[(2, 5, 16)][0] == F(13, 6)


def gram_and_moment(t):
    k, kp = t.elliptic_k(), (1 - t).elliptic_k()
    e, ep = t.elliptic_e(), (1 - t).elliptic_e()
    return 8 * (k * kp.conjugate()).real, 4 * ((k - e) * kp.conjugate() + ep * k.conjugate())


def check_moment():
    ctx.dps = 48
    base = (acb(arb(4) / 9), acb(arb(4) / 9, arb(2) / 9), acb(arb(1) / 2, arb(3).sqrt() / 2))
    for t in base:
        g, m = gram_and_moment(t)
        gg, mm = gram_and_moment(1 - t)
        assert g.overlaps(gg) and (g - m).overlaps(mm)
        gg, mm = gram_and_moment(1 / t)
        assert (abs(t) * g).overlaps(gg) and (abs(t) / t * m).overlaps(mm)
        if t.overlaps(base[-1]):
            assert m.overlaps((1 + t) * g / 3)
        print("Legendre mean", t, m / g, flush=True)


def check_fold():
    t, u = sp.symbols("t u")
    b, c = (0, 1, t), (0, 1, u)
    A, B = [0] * 3, [0] * 3
    for i, j, k in permutations(range(3)):
        d, e = b[j] - b[i], b[k] - b[i]
        dv, ev = c[j] - c[i], c[k] - c[i]
        for n in range(3):
            f = (2 * d - e) * dv ** (2 - n) * ev**n
            A[n] += f
            B[n] += f * b[j]
    assert sp.expand(A[0] + A[1]) == sp.expand(2 * A[1] - A[2]) == 0
    assert sp.expand(2 * B[1] - B[2]) == 0
    assert sp.expand(B[0] + B[1] - 4 * (1 - t + t * t) * (1 - u + u * u)) == 0


def main():
    initialize()
    check_exteriors()


def check_exteriors():
    global ENGINE
    _, _, _, h, _ = STATE
    check_bounds(h)
    check_fold()
    check_moment()
    ljs = [(t, a, b, e) for t, e in product((4, 6, 3), range(2)) for a, b in GRID]
    rjs = [
        (t, a, b, e) for t, e in product((4, 6, 3, 7), range(2)) for a, b in GRID[:1] + GRID[-1:]
    ]
    with TemporaryDirectory() as work:
        ENGINE = Path(work) / "exact"
        src = Path(__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(src), "-lgmpxx", "-lgmp", "-o", str(ENGINE)],
            check=True,
        )
        with ProcessPoolExecutor(max_workers=8) as pool:
            ll = dict(zip(ljs, pool.map(left, ljs), strict=True))
            rr = dict(zip(rjs, pool.map(right, rjs), strict=True))
    for e in range(2):
        lam = (ll[4, 19, 23, e] - ll[4, 17, 23, e]) / 2
        assert lam
        assert all(
            v == lam * ((a - 9) + (1 - F(t, 9)) * (b - 9))
            for (t, a, b, k), v in ll.items()
            if k == e
        )
        M = sp.Matrix([[1, F(t, 9), F(t, 9) ** 2] for t in (4, 6, 3)]).inv()
        R = [
            tuple(map(F, M * sp.Matrix([rr[t, 17, 23, e][i] for t in (4, 6, 3)]))) for i in range(2)
        ]
        for (t, _a, _b, k), v in rr.items():
            if k == e:
                assert tuple(sum(x * F(t, 9) ** j for j, x in enumerate(q)) for q in R) == v
        P = [(q[0], q[1] + 2 * q[2]) for q in R]
        det = P[0][0] * P[1][1] - P[0][1] * P[1][0]
        scale = rr[4, 17, 23, e][0]
        d = det / scale**2
        witness = d.numerator * pow(d.denominator, -1, 1009) % 1009
        assert witness == (983, 710)[e] != 0
        print("Projected real determinant", e, witness, flush=True)


if __name__ == "__main__":
    main()
