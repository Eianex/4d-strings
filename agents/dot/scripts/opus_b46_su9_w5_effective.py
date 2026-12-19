"""SU9 flavour-polynomial W5 after eliminating the heavy 84 pair (necessary, not amplitudes)."""

from collections import Counter
from itertools import combinations, product

import sympy as sp

TRI = ((0, 3, 6), (0, 5, 7), (1, 2, 6), (1, 5, 8), (2, 4, 7), (3, 4, 8))
SUP = {0: 5, 3: 6, 6: 7, 1: 5, 5: 6, 8: 8}
EXT = list(combinations(range(9), 3))
EX = {q: i for i, q in enumerate(EXT)}
C0 = EX[5, 6, 7]


def wedge(a, b, c):
    out = sp.zeros(84, 1)
    for i, j, k in product(*[[i for i in range(9) if x[i]] for x in (a, b, c)]):
        if len({i, j, k}) < 3:
            continue
        v = (i, j, k)
        s = (-1) ** sum(v[p] > v[q] for p in range(3) for q in range(p + 1, 3))
        out[EX[tuple(sorted(v))]] += s * a[i] * b[j] * c[k]
    return out


def exterior(a):
    E = sp.eye(9)
    cols = []
    for ix in EXT:
        v = [E[:, j] for j in ix]
        x = sp.zeros(84, 1)
        for i in range(3):
            vv = v.copy()
            vv[i] = a * vv[i]
            x += wedge(*vv)
        cols.append(x)
    return sp.Matrix.hstack(*cols)


def model(delta=26, rotate=False, assign=None):
    A = sp.diag(4, 4, 4, 8, 8, -15, -10, -2, -1)
    B = sp.zeros(9)
    for i in range(5, 8):
        B[i, i + 1] = B[i + 1, i] = delta
    A3 = exterior(A)
    B3 = exterior(B)
    assert A3.det() != 0
    M = -B3 * A3.inv()
    C = sp.eye(84).row(C0)
    # Coupling ratio absorbed into B. For delta=26, C_s=1 in anti-triple 568.
    Cs = C * M
    assert {EXT[j]: x for j, x in enumerate(Cs) if x} == {(5, 6, 8): sp.Rational(delta, 26)}
    identity = sp.eye(9)
    support = SUP if assign is None else dict(assign)
    vevs = [
        identity[:, support[i]] * (sp.Rational(delta, 26) if i in (1, 5, 8) else 1)
        if i in support
        else sp.zeros(9, 1)
        for i in range(9)
    ]
    if rotate:
        # Exact rational orthonormal bases of the two anti-triple
        # complements. Each neutral triangle still cancels D.
        for tri, ix, vec, scale in (
            (TRI[0], (5, 6, 7), (1, 2, 3), sp.S.One),
            (TRI[3], (5, 6, 8), (2, -3, 1), sp.Rational(delta, 26)),
        ):
            z = sp.Matrix(vec)
            orth = sp.eye(3) - 2 * z * z.T / (z.T * z)[0]
            assert orth * orth.T == sp.eye(3)
            bas = sp.Matrix.hstack(*(identity[:, j] for j in ix)) * orth * scale
            for j, f in enumerate(tri):
                vevs[f] = bas[:, j]
    # 36 independent effective gauge polynomials, NOT presumed nonzero physical.
    terms = [(tri, a, g) for tri in TRI for a in range(3) for g in ("t", "s")]

    def eval_term(term, vs):
        tri, a, g = term
        v = list(vs)
        v[a] = (A if g == "t" else B) * v[a]
        x = wedge(*v)
        return x if g == "t" else M * x

    def column(term, repl=None):
        tri, a, g = term
        vs = [(repl or {}).get(i, vevs[i]) for i in tri]
        return eval_term(term, vs)

    return A, B, C, M, vevs, terms, column


def screen(delta=26, adjoints=True):
    A, B, C, M, vevs, terms, column = model(delta)
    identity = sp.eye(9)
    # Effective F_C and F_F at this background. Heavy F is solved by
    # C_s=-A^{-T}B^T C_t (coupling ratio absorbed). Coefficients W5 unknown.
    Fcols = sp.Matrix.hstack(*(column(t) for t in terms))
    Frows = []
    for i, j in product(range(9), range(5, 9)):
        Frows.append([(C * column(t, {i: identity[:, j]}))[0] if i in t[0] else 0 for t in terms])
    Fmat = Fcols.col_join(sp.Matrix(Frows))
    baseF = Fmat
    if adjoints:
        A3 = exterior(A)
        B3 = exterior(B)
        Ai = A3.inv()
        directions = []
        for i, j in product(range(5, 9), repeat=2):
            if i != j:
                e = sp.zeros(9)
                e[i, j] = 1
                directions.append(e)
        for i in range(5, 8):
            e = sp.zeros(9)
            e[i, i] = 1
            e[8, 8] = -1
            directions.append(e)
        directions.extend(
            [sp.diag(4, 4, 4, 0, 0, -3, -3, -3, -3), sp.diag(0, 0, 0, 2, 2, -1, -1, -1, -1)]
        )
        assert len(directions) == 17
        extra = []
        for D in directions:
            D3 = exterior(D)
            dMA = B3 * Ai * D3 * Ai
            dMB = -D3 * Ai
            for kind in ("A", "B"):
                row = []
                for tri, a, g in terms:
                    v = [vevs[j] for j in tri]
                    if kind == "A" and g == "t":
                        v[a] = D * v[a]
                        x = wedge(*v)
                    elif kind == "B" and g == "t":
                        x = sp.zeros(84, 1)
                    else:
                        v1 = v.copy()
                        v1[a] = B * v1[a]
                        x = (dMA if kind == "A" else dMB) * wedge(*v1)
                        if kind == "B":
                            v[a] = D * v[a]
                            x += M * wedge(*v)
                    row.append((C * x)[0])
                extra.append(row)
        Fmat = Fmat.col_join(sp.Matrix(extra))
        print("including SM-singlet adjoint derivatives, rank", Fmat.rank(), flush=True)
    # No externally visible F source because all backgrounds are SM singlets.
    Fmat = sp.Matrix([list(row) for row in Fmat.tolist() if any(row)])
    print(
        "effective F total degree5 rank",
        Fmat.rank(),
        "kernel dim",
        len(terms) - Fmat.rank(),
        flush=True,
    )
    N = sp.Matrix.hstack(*Fmat.nullspace())
    ranks = []
    for i in (0, 3):
        pairs = list(combinations(range(5, 9), 2))
        rows = []
        for f, p in product(range(9), pairs):
            e = sp.eye(84).row(EX[tuple(sorted((i,) + p))])
            rows.append(
                [(e * column(t, {f: identity[:, i]}))[0] if f in t[0] else 0 for t in terms]
            )
        raw = sp.Matrix(rows)
        print(
            "raw last column support",
            [(j, terms[k]) for j in range(9) for k in range(len(terms)) if raw[6 * j + 5, k]],
            flush=True,
        )
        for j in range(9):
            v = raw.row(6 * j + 5)
            if any(v):
                # use only F_C/F_F, no adjoint derivatives, for obstruction.
                y = baseF.T.gauss_jordan_solve(v.T)[0]
                y = y.subs({x: 0 for x in y.free_symbols})
                assert y.T * baseF == v
                print(
                    "null column row",
                    j,
                    "certificate",
                    [(k, a) for k, a in enumerate(y) if a],
                    flush=True,
                )
        W = raw * N
        # Exact deterministic trials in kernel, not an upper bound unless
        # structural zero patterns or minors prove it.
        print("visible index", i, "linear dimension", W.rank(), flush=True)
        nz = Counter()
        for f, p in product(range(9), range(6)):
            if any(W.row(6 * f + p)):
                nz[f] += 1
        print("possible effective matrix entries by row", nz, flush=True)
        mats = [W[:, j].reshape(9, 6) for j in range(W.cols)]
        null = sp.Matrix.vstack(*mats).nullspace()
        print("common right nullspace", [tuple(v) for v in null], flush=True)
        # Full structural terms graph; a common null vector proves rank<=5.
        assert sp.eye(6).col(5) in null
        # exact proof missing column: each row lies in row span F (zero on kernel).
        assert all(not any(W.row(6 * j + 5)) for j in range(9))

        best = 0
        witness = None
        for n in range(1, 51):
            vals = sp.Matrix([((j + 3) ** (n % 7 + 1) + n * j * j) % 19 - 9 for j in range(N.cols)])
            mass = (W * vals).reshape(9, 6)
            rk = mass.rank()
            if rk > best:
                best = rk
                witness = vals
            if best == 6:
                break
        print(
            "effective rank witness", best, "kernel coefficients", tuple(witness or []), flush=True
        )
        ranks.append(best)
    return ranks


def full_hessian(delta=26, rotate=False, assign=None, scan=False):
    """Include both adjoints and exact broken-gauge null directions."""
    A, B, C, M, vevs, terms, column = model(delta, rotate, assign)
    A3 = exterior(A)
    B3 = exterior(B)
    Ai = A3.inv()
    Cs = C * M
    identity = sp.eye(9)
    I84 = sp.eye(84)
    zero9 = sp.zeros(9, 1)
    z9 = sp.zeros(9)
    z84 = sp.zeros(1, 84)
    from functools import cache

    def E(i, j):
        e = sp.zeros(9)
        e[i, j] = 1
        return e

    @cache
    def variation(v):
        kind, i, j = v
        a = E(i, j) if kind == "A" else z9
        b = E(i, j) if kind == "B" else z9
        c = I84.row(i) if kind == "C" else z84
        da = exterior(a) if kind == "A" else sp.zeros(84)
        db = exterior(b) if kind == "B" else sp.zeros(84)
        cs = -(c * B3 + C * db + Cs * da) * Ai
        return a, b, c, da, db, cs

    def dv(v, f):
        return identity[:, v[2]] if v[0] == "F" and v[1] == f else zero9

    @cache
    def base(term):
        tri, a, g = term
        v = [vevs[j] for j in tri]
        v[a] = (A if g == "t" else B) * v[a]
        return tuple(v), wedge(*v)

    @cache
    def first(term, v):
        tri, a, g = term
        av, bv, *_ = variation(v)
        ds = [dv(v, f) for f in tri]
        ds[a] = (A if g == "t" else B) * ds[a] + (av if g == "t" else bv) * vevs[tri[a]]
        vs, _ = base(term)
        dw = sp.zeros(84, 1)
        for i in range(3):
            vv = list(vs)
            vv[i] = ds[i]
            dw += wedge(*vv)
        return tuple(ds), dw

    def second(term, v, u):
        tri, a, g = term
        av, bv, cv, dav, dbv, csv = variation(v)
        au, bu, cu, dau, dbu, csu = variation(u)
        vs, w0 = base(term)
        ds, dw1 = first(term, v)
        dt, dw2 = first(term, u)
        d2 = (av if g == "t" else bv) * dv(u, tri[a]) + (au if g == "t" else bu) * dv(v, tri[a])
        ww = list(vs)
        ww[a] = d2
        d2w = wedge(*ww)
        for i, j in product(range(3), repeat=2):
            if i == j:
                continue
            ww = list(vs)
            ww[i] = ds[i]
            ww[j] = dt[j]
            d2w += wedge(*ww)
        if g == "t":
            return (C * d2w + cv * dw2 + cu * dw1)[0]
        cs2 = -(csv * dau + csu * dav + cv * dbu + cu * dbv) * Ai
        return (Cs * d2w + csv * dw2 + csu * dw1 + cs2 * w0)[0]

    # Recompute F linear forms with general traceless SM-singlet adjoint variations.
    def first_scalar(term, v):
        _, _, c, _, _, cs = variation(v)
        g = term[2]
        _, w = base(term)
        _, dw = first(term, v)
        return ((C if g == "t" else Cs) * dw + (c if g == "t" else cs) * w)[0]

    neutral = [("F", i, j) for i in range(9) for j in range(5, 9)]
    neutral.extend(("C", EX[ix], 0) for ix in combinations(range(5, 9), 3))
    neutral.extend(
        (g, i, j) for g in ("A", "B") for i, j in product(range(5, 9), repeat=2) if i != j
    )
    Frows = [[first_scalar(t, v) for t in terms] for v in neutral]
    for g in ("A", "B"):
        for i in range(5, 8):
            Frows.append([first_scalar(t, (g, i, i)) - first_scalar(t, (g, 8, 8)) for t in terms])
        Frows.append(
            [
                4 * sum(first_scalar(t, (g, i, i)) for i in range(3))
                - 3 * sum(first_scalar(t, (g, i, i)) for i in range(5, 9))
                for t in terms
            ]
        )
        Frows.append(
            [
                2 * sum(first_scalar(t, (g, i, i)) for i in range(3, 5))
                - sum(first_scalar(t, (g, i, i)) for i in range(5, 9))
                for t in terms
            ]
        )
    Fmat = sp.Matrix(Frows)
    assert Fmat.rank() == 13 or rotate or assign is not None
    N = sp.Matrix.hstack(*Fmat.nullspace())
    print("full effective light F rank", Fmat.rank(), "kernel", N.cols, flush=True)
    if not scan and not rotate and assign is None:
        FF, _ = Fmat.rref()
        for row in FF.tolist():
            if any(row):
                print("F relation", [(terms[j], x) for j, x in enumerate(row) if x], flush=True)
    outcomes = []
    for i in (0,) if scan else (0, 3):
        plus = [("F", f, i) for f in range(9)]
        plus += [(g, i, j) for g in ("A", "B") for j in range(5, 9)]
        minus = [("C", EX[tuple(sorted((i,) + p))], 0) for p in combinations(range(5, 9), 2)]
        minus += [(g, j, i) for g in ("A", "B") for j in range(5, 9)]
        print("Hessian build", i, len(plus), len(minus), flush=True)
        W = sp.Matrix([[second(t, v, u) for t in terms] for v, u in product(plus, minus)]) * N

        # Gauge tangent: T=e_i,j sends F -> T F, C -> -C T3,
        # A/B -> [T,A/B]. Other tangent opposite.
        def tangent(T, vs):
            dvv = [T * v for v in vevs]
            dc = -C * exterior(T)
            da = T * A - A * T
            db = T * B - B * T
            out = []
            for g, j, k in vs:
                out.append(
                    dvv[j][k]
                    if g == "F"
                    else dc[j]
                    if g == "C"
                    else da[j, k]
                    if g == "A"
                    else db[j, k]
                )
            return sp.Matrix(out)

        Gp = sp.Matrix.hstack(*(tangent(E(i, j), plus) for j in range(5, 9)))
        Gm = sp.Matrix.hstack(*(tangent(E(j, i), minus) for j in range(5, 9)))
        assert Gp.rank() == Gm.rank() == 4
        mats = [W[:, j].reshape(17, 14) for j in range(N.cols)]
        assert all(m * Gm == sp.zeros(17, 4) and Gp.T * m == sp.zeros(4, 14) for m in mats)
        nr = sp.Matrix.vstack(*mats).nullspace()
        nl = sp.Matrix.vstack(*(m.T for m in mats)).nullspace()
        print("common full null dimensions", len(nl), len(nr), flush=True)
        assert rotate or assign is not None or (len(nl) == 10 and len(nr) == 7)
        # Identify an explicit complement of the four gauge tangent directions.
        Q = Gm
        for v in nr:
            if Q.row_join(v).rank() > Q.rank():
                Q = Q.row_join(v)
                print(
                    "extra right-null",
                    [(lab, x) for lab, x in zip(minus, v, strict=True) if x],
                    flush=True,
                )
        assert Q.rank() == len(nr)
        # Compress to the common right/left-null quotient. The rank is
        # at most seven even before requiring the physical coefficients.
        # Extract a 7 by 7 full coordinate compression, since stacked
        # row/column spaces of the family have dimensions seven.
        right = sp.Matrix.vstack(*mats)
        left = sp.Matrix.vstack(*(m.T for m in mats))
        cols = list(right.rref()[1])
        rows = list(left.rref()[1])
        assert rotate or assign is not None or len(cols) == len(rows) == 7
        compressed = [m[rows, cols] for m in mats]
        graph = [
            [j for j in range(len(cols)) if any(m[i, j] for m in compressed)]
            for i in range(len(rows))
        ]
        match = {}

        def aug(i, seen, graph=graph, match=match):
            for j in graph[i]:
                if j in seen:
                    continue
                seen.add(j)
                if j not in match or aug(match[j], seen):
                    match[j] = i
                    return True
            return False

        upper = sum(aug(i, set()) for i in range(len(graph)))
        print("compressed support", graph, "matching upper", upper, flush=True)

        best = 0
        for n in range(1, 4 if scan else 101):
            vals = sp.Matrix([((j + 3) ** (n % 7 + 1) + n * j * j) % 19 - 9 for j in range(N.cols)])
            mass = (W * vals).reshape(17, 14)
            rk = mass.rank()
            if rk > best:
                best = rk
            if best == upper:
                break
        print(
            "full 5 Hessian rank witness",
            best,
            "physical target",
            10,
            "common right bound",
            14 - len(nr),
            flush=True,
        )
        outcomes.append((Fmat.rank(), len(nl), len(nr), upper, best))
    return outcomes


def scan_assignments():
    import contextlib
    import os
    from itertools import permutations

    counts = Counter()
    for a, b in product(permutations((5, 6, 7)), permutations((5, 6, 8))):
        v = tuple(zip((0, 3, 6, 1, 5, 8), a + b, strict=True))
        with open(os.devnull, "w") as f, contextlib.redirect_stdout(f):
            r = full_hessian(26, assign=v, scan=True)
        counts[r[0]] += 1
        print(a, b, r, flush=True)
    assert counts == {
        (13, 10, 7, 6, 6): 6,
        (14, 11, 9, 5, 5): 6,
        (12, 11, 7, 6, 6): 6,
        (13, 10, 6, 7, 6): 6,
        (12, 12, 9, 5, 5): 6,
        (12, 10, 7, 7, 7): 6,
    }
    # All ordered disjoint pairs belong to one combinatorial symmetry orbit.
    T = {tuple(sorted(x)) for x in TRI}
    G = []
    for a, b in product(permutations(range(6)), permutations(range(6, 9))):
        p = a + b
        if {tuple(sorted(p[i] for i in t)) for t in T} == T:
            G.append(p)
    assert len(G) == 12
    assert (
        len({(tuple(sorted(p[i] for i in TRI[0])), tuple(sorted(p[i] for i in TRI[3]))) for p in G})
        == 12
    )
    print(
        "all 36 weight assignments, ordered disjoint pairs equivalent in flavour hypergraph",
        counts,
        flush=True,
    )


if __name__ == "__main__":
    screen()
    assert full_hessian() == [(13, 10, 7, 6, 6)] * 2
    assert full_hessian(13) == [(13, 10, 7, 6, 6)] * 2
    assert full_hessian(26, rotate=True) == [(24, 14, 8, 3, 3)] * 2
    scan_assignments()
