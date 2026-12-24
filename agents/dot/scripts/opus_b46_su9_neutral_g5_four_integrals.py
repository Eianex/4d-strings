"""Four period contractions for the g5 threshold density with the other points fixed."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import ceil

import sympy as sp
from flint import acb, acb_mat, arb, ctx
from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_neutral_g5_algebraic import monodromy
from opus_b46_su9_neutral_g5_blocks import allocate, count_data, data
from opus_b46_su9_neutral_g5_left import RealCover, charges, rat


def right_factors(dat):
    names, legs, pp, G, currents = dat
    typed, typ, opts, order, counts, target, sc = count_data(dat)
    _, valid = allocate(opts, order, counts, target, typ)
    z = (0,) * 6

    @cache
    def q(t, ar):
        j, r = ar
        if j < 0:
            return 0
        h, p = typed[t]
        q0 = (sp.Matrix([p]) * G * sp.Matrix([F(x, sc) for x in r]))[0] + h[j] + 1
        assert q0.is_Integer and q0 >= 0
        return int(q0)

    @cache
    def v(ar, br):
        j, r = ar
        k, s = br
        if min(j, k) < 0:
            return 0
        z = (sp.Matrix([r]) * G * sp.Matrix(s))[0] / sc**2 + int(j == k) - 1
        assert z.is_Integer
        return int(z)

    table = {}
    traces = Counter()
    for a, b in combinations_with_replacement(range(len(typed)), 2):
        ii = (typ.index(a), typ.index(b))
        if a == b:
            ii = (typ.index(a), typ.index(a, typ.index(a) + 1))
        still = set(range(18)) - set(ii)
        cap = Counter(typ[j] for j in still)
        best = None
        for oa, ob in product((False, True), repeat=2):
            for omit in combinations_with_replacement(range(len(typed)), 3 - oa - ob):
                co = Counter(omit)
                if any(co[t] > cap[t] for t in co):
                    continue
                tt = tuple(t for t in order for _ in range(cap[t] - co[t]))
                exs = []
                for ar, br in product(((-1, z),) if oa else opts[a], ((-1, z),) if ob else opts[b]):
                    j, r = ar
                    k, s = br
                    hr = tuple(x - int(j == i) - int(k == i) for i, x in enumerate(counts))
                    if min(hr) < 0:
                        continue
                    p = tuple(x - y - z for x, y, z in zip(target, r, s, strict=True))
                    n = valid(tt, hr, p)
                    if n:
                        exs.append(q(a, br) + q(b, ar) + v(ar, br))
                assert exs
                w = min(exs)
                if best is None or w > best[0]:
                    best = (w, (oa, ob, omit))
                traces[w] += 1
        table[a, b] = best
    ex = {(i, j): table[tuple(sorted((typ[i], typ[j])))][0] for i, j in combinations(range(18), 2)}
    print("types", [(names[typ.index(i)], typ.count(i)) for i in range(len(typed))], flush=True)
    print(
        "right R total degree",
        82,
        "known factors",
        Counter(ex.values()),
        "residual degree",
        82 - sum(ex.values()),
        flush=True,
    )
    assert traces == {0: 714, -1: 219, 1: 29, -2: 20}
    assert Counter(ex.values()) == {0: 145, 1: 8}
    print("pair minima hist", traces, flush=True)
    return table, ex


def intervals(branch, lam, dimension, pole=None):
    """I_mj = integral over j of x^m |P(x)|^(-lam), optionally / (x-pole)."""
    x = tuple(map(rat, branch))
    den = lam.denominator
    assert den * lam == den - 1
    mat = acb_mat(dimension, len(x) - 1)
    for k in range(len(x) - 1):
        a, b = x[k : k + 2]
        bs = tuple((u, i <= k) for i, u in enumerate(x) if i not in (k, k + 1))
        const = den * ((b - a).log() * rat(1 - 2 * lam)).exp()
        for m in range(dimension):

            def func(t, analytic, a=a, b=b, bs=bs, m=m, const=const):
                u = t**den
                v = (1 - t) ** den
                D = u + v
                z = (a * v + b * u) / D
                logQ = acb(0)
                for w, left in bs:
                    x0, y0 = (a - w, b - w) if left else (w - a, w - b)
                    logQ += (x0 * v + y0 * u).log(analytic=analytic)
                value = const * z**m * D ** int(len(x) * lam - 2) * (-rat(lam) * logQ).exp()
                return value if pole is None else value / (z - rat(pole))

            grid = [rat(F(j, 16)) for j in range(17)]
            mat[m, k] = sum(
                (
                    acb.integral(
                        func, u, v, deg_limit=64, rel_tol=arb("1e-24"), abs_tol=arb("1e-24")
                    )
                    for u, v in zip(grid[:-1], grid[1:], strict=True)
                ),
                acb(0),
            )
            assert mat[m, k].is_finite(), (lam, m, k)
    return mat


def real_pair(branch, lam, dim, C=None):
    """(i/2) integral on the sphere of cut differentials with their conjugates."""
    tables = intervals(branch, lam, dim)
    n = tables.ncols()
    pi = arb.pi()
    phases = tuple((rat(lam * d) * pi).sin() for d in range(n))
    M = acb_mat(dim, dim)
    for m in range(dim):
        for r in range(dim):
            M[m, r] = sum(
                phases[k - j] * tables[m, k] * tables[r, j] for k in range(1, n) for j in range(k)
            )
    assert all((M[i, j] - M[j, i]).contains(0) for i in range(dim) for j in range(i))
    assert all(
        acb_mat(k, k, [M[i, j] for i in range(k) for j in range(k)]).det().real > 0
        for k in range(1, dim + 1)
    )
    print("positive Gram", lam, dim, "entries", M[0, 0], M[dim - 1, dim - 1], flush=True)
    if C is None:
        return M, None
    assert lam == F(1, 2) and C.g == dim
    Araw = C.inv.inv()
    TV = acb_mat(dim, dim, [C.t[i, j].imag for i in range(dim) for j in range(dim)])
    B = Araw * TV * Araw.conjugate().transpose() / 2
    assert all((M[i, j] - B[i, j]).contains(0) for i in range(dim) for j in range(dim))
    out = []
    for z in (F(32, 10), F(19, 10)):
        Iy = intervals(branch, lam, 1, pole=z)
        U = C.ordinate(z)[0]
        Uraw = Araw * U
        Y = arb(1)
        for b in branch:
            Y *= rat(z - b)
        E = acb_mat(
            1,
            dim,
            [
                sum(phases[k - j] * Iy[0, j] * tables[r, k] for k in range(1, n) for j in range(k))
                - pi * Uraw[r, 0].conjugate() / Y.sqrt()
                for r in range(dim)
            ],
        )
        a5 = acb_mat(1, dim, [2 * Iy[0, 2 * j] / (acb(0, 1) ** (n - 2 * j)) for j in range(dim)])
        normOp = a5 * TV / 2 + acb_mat(
            1, dim, [acb(0, 1) * 2 * pi * U[r, 0].imag / Y.sqrt() for r in range(dim)]
        )
        assert all(
            (E[0, i] - (normOp * Araw.conjugate().transpose())[0, i]).contains(0)
            for i in range(dim)
        ), (E, normOp)
        print("third-kind pole", z, "first pairing", E[0, 0], flush=True)
        out.append(E)
    return M, out


def test_case(saved, right, mom, shift):
    dat = data(saved, right, mom)
    left = charges(saved, dat, shift)
    f, o, q, p, v, a = left
    beta, gamma = monodromy(saved, dat, left)
    ex = right_factors(dat)[1]
    M = sp.zeros(18)
    for (i, j), val in ex.items():
        M[i, j] = M[j, i] = gamma[i, j] + val
    assert sum(gamma[i, j] for i, j in ex) == -100
    assert -18 - sum(M[i, j] for i, j in ex) == 74
    assert -18 - sum(gamma[i, j] for i, j in ex) == 82
    # Leaves (variable, other ordinary pole or None, holomorphic dimension).
    for i, pole, dim in (
        (16, 7, 5),
        (17, 3, 5),
        (11, None, 9),
        (15, None, 9),
        (3, 17, 9),
        (7, 16, 9),
    ):
        lam = F(1, 2) if dim == 5 else F(5, 6)
        assert all(M[i, j] == -lam for j in f)
        assert all(M[i, j] == 0 for j in o)
        assert -2 - sum(M[i, :]) == dim - 1
        for j in f:
            low = -F(1, 2) + F((p[i, :] * p[j, :].T)[0]) / 2
            # Integer monodromy offset after the common fractional powers.
            low = beta[i, j] + ceil(low - beta[i, j])
            assert low >= -lam
            if dim == 5 or pole is None:
                assert low == -lam
        for j in o:
            if j == i:
                continue
            assert min(0, (p[i, :] * p[j, :].T)[0]) == (-1 if j == pole else 0)
    print(
        "All six ordinary right degrees 4/4/8/8/8/8; only the two crossed simple left poles",
        flush=True,
    )
    return M


def contract_four(left, right, matrices):
    """Contract coefficient dictionaries against the sphere pairings.

    Axes are A0, A2, C3, C4. The right coefficients already multiply
    the antiholomorphic basis, so do not conjugate them again here.
    """
    assert [(M.nrows(), M.ncols()) for M in matrices] == [(6, 5), (6, 5), (9, 9), (9, 9)]
    work = dict(left)
    for axis, M in enumerate(matrices):
        new = {}
        for indices, val in work.items():
            for j in range(M.ncols()):
                k = (*indices[:axis], j, *indices[axis + 1 :])
                new[k] = new.get(k, 0) + val * M[indices[axis], j]
        work = new
    return sum(work.get(key, 0) * val for key, val in right.items())


def cauchy_table(seeds, gram_a, gram_c, p, q):
    """Fill the 6 x 10 table from one seed per total degree.

    seeds[t] stands for B[min allowed m, t-m; p,q]. No seed is
    calculated here; the recurrence only removes duplicate integrals.
    """
    assert len(seeds) == 15
    values = {}
    for total, val in enumerate(seeds):
        lo, hi = max(0, total - 9), min(5, total)
        values[lo, total - lo] = val
        for m in range(lo, hi):
            n = total - m - 1
            values[m + 1, n] = values[m, n + 1] + gram_a[m, p] * gram_c[n, q]
    assert len(values) == 60
    return values


def test_periods():
    ctx.prec = 96
    branch = [F(2 * i - 11, 20) for i in range(12)]
    C = RealCover(branch)
    A0, polar = real_pair(branch, F(1, 2), 5, C)
    C0, _ = real_pair(branch, F(5, 6), 9)

    def augmented(row):
        return acb_mat(6, 5, [A0[i, j] if i < 5 else row[0, j] for i in range(6) for j in range(5)])

    M = (augmented(polar[1]), augmented(polar[0]), C0, C0)
    q = contract_four({(5, 5, 0, 0): acb(1)}, {(0, 0, 0, 0): acb(1)}, M)
    assert (q - polar[0][0, 0] * polar[1][0, 0] * C0[0, 0] ** 2).contains(0)
    print("Four-axis contraction matches rank-one pairing control", flush=True)
    tab = cauchy_table([acb(0)] * 15, A0, C0, 0, 0)
    assert (tab[1, 0] - A0[0, 0] * C0[0, 0]).contains(0)
    assert all(
        (tab[m + 1, n] - tab[m, n + 1] - A0[m, 0] * C0[n, 0]).contains(0)
        for m in range(5)
        for n in range(9)
    )
    print("Cauchy recurrence reconstructs 60 entries from 15 seeds", flush=True)


if __name__ == "__main__":
    test_case(*rebuild(with_shift=True))
    test_periods()
