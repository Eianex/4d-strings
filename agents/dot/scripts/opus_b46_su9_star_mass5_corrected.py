"""Corrected representative effective 5/anti5 mass pencil (conditional)."""

from functools import cache
from itertools import combinations, permutations, product

import sympy as sp
from opus_b46_su9_normal_parallel import K
from opus_b46_su9_parallel_hessian import EX, EXT, exterior, hessian
from opus_b46_su9_star_asymmetric import COEFF, bg, unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_quadratic import certificate, solve
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_w5_matched_triangles import TERMS
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring

R, e = ring("e", K)


def cv(x):
    return R.ground_new(K.from_sympy(sp.sympify(x)))


def trunc(x):
    return R.from_dict({a: c for a, c in x.items() if a[0] <= 2})


def dot(a, b):
    return trunc(sum((x * y for x, y in zip(a, b, strict=True) if x and y), R.zero))


def mm(A, B):
    return [[dot(row, col) for col in zip(*B, strict=True)] for row in A]


def mv(A, v):
    return [dot(row, v) for row in A]


def add(a, b):
    return [x + y for x, y in zip(a, b, strict=True)]


def scale(a, k):
    return [k * x for x in a]


def madd(a, b):
    return [add(row, col) for row, col in zip(a, b, strict=True)]


def mat(A):
    return [[cv(A[i, j]) for j in range(A.cols)] for i in range(A.rows)]


def affine(A, D, E=None):
    E = sp.zeros(A.rows, A.cols) if E is None else E
    return [
        [cv(A[i, j]) + e * cv(D[i, j]) + e**2 * cv(E[i, j]) for j in range(A.cols)]
        for i in range(A.rows)
    ]


def wedge(a, b, c):
    out = [R.zero] * 10
    rows = [a, b, c]
    for i, t in enumerate(EXT):
        p = R.zero
        for pp in permutations(range(3)):
            x, y, z = (rows[j][t[pp[j]]] for j in range(3))
            if x and y and z:
                p += (-1) ** sum(pp[k] > pp[j] for k, j in combinations(range(3), 2)) * x * y * z
        out[i] = trunc(p)
    return out


def ext(U):
    cols = []
    for p in EXT:
        v = [[cv(int(j == i)) for j in range(5)] for i in p]
        out = [R.zero] * 10
        for i in range(3):
            vv = v.copy()
            vv[i] = mv(U, v[i])
            out = add(out, wedge(*vv))
        cols.append(out)
    return list(map(list, zip(*cols, strict=True)))


def simp(M):
    return DomainMatrix.from_Matrix(M).convert_to(K).to_Matrix()


def rank(M):
    return DomainMatrix.from_Matrix(M).convert_to(K).rank()


def calc(vis, d, D):
    aa, bb, cc, ff = bg(vis)
    dA = sp.zeros(5)
    dB = sp.zeros(5)
    dA[1:, 1:] = sp.Matrix(4, 4, [d[40 + 2 * i] for i in range(16)])
    dB[1:, 1:] = sp.Matrix(4, 4, [d[41 + 2 * i] for i in range(16)])
    dA[0, 0] = -dA[1:, 1:].trace() / 5
    dB[0, 0] = -dB[1:, 1:].trace() / 5
    a2 = sp.zeros(5)
    b2 = sp.zeros(5)
    a2[1:, 1:] = sp.Matrix(4, 4, [D[40 + 2 * i] for i in range(16)])
    b2[1:, 1:] = sp.Matrix(4, 4, [D[41 + 2 * i] for i in range(16)])
    a2[0, 0] = -a2[1:, 1:].trace() / 5
    b2[0, 0] = -b2[1:, 1:].trace() / 5
    dc = sp.zeros(1, 10)
    c2 = sp.zeros(1, 10)
    from opus_b46_su9_w5_matched_triangles import EXT as EXT4

    for i, t in enumerate(EXT4):
        dc[0, EX[tuple(j + 1 for j in t)]] = d[36 + i]
        c2[0, EX[tuple(j + 1 for j in t)]] = D[36 + i]
    df0 = [sp.Matrix([0] + list(d[4 * f : 4 * f + 4, :])) for f in range(9)]
    df2 = [sp.Matrix([0] + list(D[4 * f : 4 * f + 4, :])) for f in range(9)]
    A, B = affine(aa, dA, a2), affine(bb, dB, b2)
    C = affine(cc, dc, c2)[0]
    fs = [affine(f, v, w) for f, v, w in zip(ff, df0, df2, strict=True)]
    fs = [[row[0] for row in v] for v in fs]
    _A3, B3 = ext(A), ext(B)
    inv = exterior(aa).inv()
    dai = -inv * exterior(dA) * inv
    ai2 = inv * exterior(dA) * inv * exterior(dA) * inv - inv * exterior(a2) * inv
    Ai = affine(inv, dai, ai2)
    Cs = scale(mm(mm([C], B3), Ai)[0], -1)
    ID = mat(sp.eye(5))
    I3 = mat(sp.eye(10))
    Z = mat(sp.zeros(5))
    Z3 = mat(sp.zeros(10))
    z = [R.zero] * 5
    z3 = [R.zero] * 10

    def E(i, j):
        return [[cv(int((a, b) == (i, j))) for b in range(5)] for a in range(5)]

    @cache
    def var(v):
        g, i, j = v
        a, b = (E(i, j) if g == k else Z for k in ("A", "B"))
        c = I3[i] if g == "C" else z3
        da = ext(a) if g == "A" else Z3
        db = ext(b) if g == "B" else Z3
        cs = scale(mm([add(add(mm([c], B3)[0], mm([C], db)[0]), mm([Cs], da)[0])], Ai)[0], -1)
        return a, b, c, da, db, cs

    def df(v, f):
        return ID[v[2]] if v[0] == "F" and v[1] == f else z

    @cache
    def word(w):
        L = ID
        for k in w:
            L = mm(L, (A, B)[k])
        return L

    @cache
    def dw(w, v):
        a, b, *_ = var(v)
        out = Z
        for i, k in enumerate(w):
            D0 = (a, b)[k]
            if not any(any(row) for row in D0):
                continue
            L = ID
            for j, letter in enumerate(w):
                L = mm(L, D0 if i == j else (A, B)[letter])
            out = madd(out, L)
        return out

    @cache
    def d2w(w, v, u):
        av, bv, *_ = var(v)
        au, bu, *_ = var(u)
        out = Z
        for i, j in product(range(len(w)), repeat=2):
            if i == j:
                continue
            D0 = (av, bv)[w[i]]
            D1 = (au, bu)[w[j]]
            if not any(any(row) for row in D0) or not any(any(row) for row in D1):
                continue
            L = ID
            for k, letter in enumerate(w):
                L = mm(L, D0 if k == i else D1 if k == j else (A, B)[letter])
            out = madd(out, L)
        return out

    @cache
    def base(term):
        tri, words, g = term
        v = [mv(word(w), fs[f]) for w, f in zip(words, tri, strict=True)]
        return v, wedge(*v)

    @cache
    def first(term, v):
        tri, words, g = term
        ds = [
            add(mv(word(w), df(v, f)), mv(dw(w, v), fs[f])) for w, f in zip(words, tri, strict=True)
        ]
        vs, _ = base(term)
        dW = [R.zero] * 10
        for i in range(3):
            vv = vs.copy()
            vv[i] = ds[i]
            dW = add(dW, wedge(*vv))
        return ds, dW

    def second(term, v, u):
        tri, words, g = term
        av, bv, cv0, dav, dbv, csv = var(v)
        au, bu, cu, dau, dbu, csu = var(u)
        vs, w = base(term)
        ds, dwv = first(term, v)
        dt, dwu = first(term, u)
        d2W = [R.zero] * 10
        for k, (w0, f) in enumerate(zip(words, tri, strict=True)):
            vv = vs.copy()
            vv[k] = add(
                add(mv(dw(w0, v), df(u, f)), mv(dw(w0, u), df(v, f))), mv(d2w(w0, v, u), fs[f])
            )
            d2W = add(d2W, wedge(*vv))
        for i, j in product(range(3), repeat=2):
            if i != j:
                vv = vs.copy()
                vv[i], vv[j] = ds[i], dt[j]
                d2W = add(d2W, wedge(*vv))
        if g == "t":
            return dot(C, d2W) + dot(cv0, dwu) + dot(cu, dwv)
        cs2 = scale(
            mm(
                [
                    add(
                        add(mm([csv], dau)[0], mm([csu], dav)[0]),
                        add(mm([cv0], dbu)[0], mm([cu], dbv)[0]),
                    )
                ],
                Ai,
            )[0],
            -1,
        )
        return dot(Cs, d2W) + dot(csv, dwu) + dot(csu, dwv) + dot(cs2, w)

    plus = [("F", f, 0) for f in range(9)] + [(g, 0, j) for g in ("A", "B") for j in range(1, 5)]
    minus = [("C", EX[(0,) + p], 0) for p in combinations(range(1, 5), 2)] + [
        (g, j, 0) for g in ("A", "B") for j in range(1, 5)
    ]
    Q = []
    Q7 = []
    terms5 = [
        (tri, tuple((0 if g == "t" else 1,) if i == j else () for j in range(3)), g)
        for tri, i, g in TERMS
    ]
    terms7 = [(tri, ((), (0,), (0, 1)), "s") for tri in orders()]
    for idx, (v, u) in enumerate(product(plus, minus)):
        z0 = sum((cv(c) * second(t, v, u) for t, c in zip(terms5, COEFF, strict=True)), R.zero)
        Q.append(trunc(z0))
        z7 = sum((second(t, v, u) for t in terms7), R.zero)
        Q7.append(z7)
        if idx % 70 == 69:
            print("mass", vis, "pairs", idx + 1, flush=True)
    M = [sp.Matrix(17, 14, [K.to_sympy(p.get((k,), K.zero)) for p in Q]) for k in (0, 1, 2)]
    M7 = sp.Matrix(17, 14, [K.to_sympy(p.get((0,), K.zero)) for p in Q7])
    HH, Gp, Gm = hessian(vis, bg=bg, raw=True)
    assert not any(simp(M[0] - (HH * COEFF).reshape(17, 14)))
    from sympy.polys.matrices import DomainMatrix

    L = DomainMatrix.from_Matrix(M[0].T).convert_to(K).nullspace().to_Matrix()
    N = DomainMatrix.from_Matrix(M[0]).convert_to(K).nullspace().to_Matrix().T
    P = simp(L * M[1] * N)
    print(
        "mass5", vis, "base", rank(M[0]), "gain", rank(P), "null dims", L.rows, N.cols, flush=True
    )
    # gauge tangents at zeroth order must be annihilated in projected gain
    assert not any(simp(Gp.T * M[1] * N)) and not any(simp(L * M[1] * Gm))
    assert rank(P) == 0
    X = solve(M[0], -M[1] * N)
    R2 = simp(L * ((M[2] + M7) * N + M[1] * X))
    print("mass5", vis, "second gain", rank(R2), flush=True)
    # Gauge tangents in the residual null spaces.
    LG = solve(L.T, Gp)
    RG = solve(N, Gm)
    assert not any(simp(LG.T * R2)) and not any(simp(R2 * RG))
    assert rank(R2) == 1
    print("mass5 second gain gauge verified", vis, rank(R2), flush=True)
    return M, L, N, P, M7, R2


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    d = args[0]
    D, _ = representative(*data, *args)
    for v in (4, 8):
        calc(v, d, D)
