"""Exact W5 mass Hessian of the parallel-plane witness, with heavy pair eliminated.

The polynomial coefficients need not equal projected physical string amplitudes.
One visible coordinate plus the four hidden coordinates suffices for each
5 or anti-5 derivative: all matrices at the background preserve that subspace.
"""

from functools import cache
from itertools import combinations, product

import sympy as sp
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w5_matched_triangles import TERMS, fm

EXT = list(combinations(range(5), 3))
EX = {p: i for i, p in enumerate(EXT)}
ID5 = sp.eye(5)
I3 = sp.eye(10)
ASS = dict(zip(TRI[0] + TRI[3], (1, 2, 3, 1, 2, 3), strict=True))


def wedge(a, b, c):
    out = sp.zeros(10, 1)
    for i, j, k in product(*[[i for i in range(5) if x[i]] for x in (a, b, c)]):
        if len({i, j, k}) != 3:
            continue
        v = (i, j, k)
        sign = (-1) ** sum(v[p] > v[q] for p in range(3) for q in range(p + 1, 3))
        out[EX[tuple(sorted(v))]] += sign * a[i] * b[j] * c[k]
    return out


def exterior(A):
    cols = []
    for p in EXT:
        v = [ID5[:, j] for j in p]
        col = sp.zeros(10, 1)
        for k in range(3):
            v1 = v.copy()
            v1[k] = A * v1[k]
            col += wedge(*v1)
        cols.append(col)
    return sp.Matrix.hstack(*cols)


def background(visible):
    A = sp.diag(visible, -15, -10, -2, -1)
    for k in range(1, 4):
        A[k, k + 1] = A[k + 1, k] = 1
    B = -A + sp.diag(-sp.Rational(1, 3) if visible == 4 else 0, 0, 0, 0, 1)
    C = I3.row(EX[1, 2, 3])
    vs = [ID5[:, ASS[f]] if f in ASS else sp.zeros(5, 1) for f in range(9)]
    return A, B, C, vs


def coefficients():
    """The explicit Q(omega) point from #686 and the linear F5 kernel."""
    A, B, _, _ = background(4)
    F = fm(A[1:, 1:], B[1:, 1:], {f: j - 1 for f, j in ASS.items()}, parallel=True)
    assert F.rank() == 17
    N = sp.Matrix.hstack(*F.nullspace())
    ts = (1, 1, 1, -1, 1, 1)
    s = (((1, 0), (0, 1), (-1, -1)),) * 3 + (
        ((-1, 0), (0, -1), (1, 1)),
        ((1, 1), (1, 1), (1, 1)),
        (
            (-sp.Rational(4, 25), sp.Rational(21, 25)),
            (sp.Rational(21, 25), -sp.Rational(4, 25)),
            (1, 1),
        ),
    )
    pairs = []
    for tri, i, g in TERMS:
        k = TRI.index(tri)
        f = tri[i]
        n = 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2
        pairs.append(
            tuple(ts[k] * z for z in ((1, 0), (0, 1), (-1, -1))[n]) if g == "t" else s[k][i]
        )
    coeff0, coeff1 = sp.Matrix(pairs)[:, 0], sp.Matrix(pairs)[:, 1]
    assert not any(F * coeff0) and not any(F * coeff1)
    # New s-cover conditional profile: the same three ratios as t,
    # up to a separate overall scalar per triangle and species.
    kernels = []
    for conjugate in (False, True):
        T0, T1 = sp.zeros(36, 12), sp.zeros(36, 12)
        for j, (tri, i, g) in enumerate(TERMS):
            k = TRI.index(tri) + (6 if g == "s" else 0)
            f = tri[i]
            n = 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2
            if conjugate and g == "s":
                n = -n % 3
            T0[j, k] = (1, 0, -1)[n]
            T1[j, k] = (0, 1, -1)[n]
        M0, M1 = F * T0, F * T1
        R = M0.row_join(-M1).col_join(M1.row_join(M0 - M1))
        ker = R.nullspace()
        print(
            "common s/t profile",
            "conjugate" if conjugate else "same",
            "dimension over Q(omega)",
            len(ker) // 2,
            flush=True,
        )
        if conjugate:
            assert all(
                not v[j] and not v[j + 12] for v in ker for j in range(12) if j not in (4, 10)
            )
            assert len(ker) == 4
            continue
        assert len(ker) == 12
        # All active normalizations must satisfy t3=-t0, s=t
        # except the completely inactive triangle TRI[4].
        for v in ker:
            for z in (v[:12, :], v[12:, :]):
                assert z[3] == -z[0]
                assert all(z[j] == z[j + 6] for j in (0, 1, 2, 3, 5))
            a, b = v[:12, :], v[12:, :]
            kernels.append((T0 * a - T1 * b, T1 * a + (T0 - T1) * b))
        tt = sp.Matrix(list(ts) * 2)
        cnew0, cnew1 = T0 * tt, T1 * tt
        assert not any(F * cnew0) and not any(F * cnew1)
    return N, coeff0, coeff1, kernels, cnew0, cnew1


def hessian(
    visible, N=None, c0=None, c1=None, kernels=None, cn0=None, cn1=None, bg=background, raw=False
):
    A, B, C, fs = bg(visible)
    A3, B3 = exterior(A), exterior(B)
    Ai = A3.inv()
    Cs = -C * B3 * Ai
    assert Cs == C
    Z, Z3 = sp.zeros(5), sp.zeros(10)
    z, z3 = sp.zeros(5, 1), sp.zeros(1, 10)

    def E(i, j):
        return ID5[:, i] * ID5[j, :]

    @cache
    def var(v):
        g, i, j = v
        a, b = (E(i, j) if g == k else Z for k in ("A", "B"))
        c = I3.row(i) if g == "C" else z3
        da = exterior(a) if g == "A" else Z3
        db = exterior(b) if g == "B" else Z3
        cs = -(c * B3 + C * db + Cs * da) * Ai
        return a, b, c, da, db, cs

    def df(v, f):
        return ID5[:, v[2]] if v[0] == "F" and v[1] == f else z

    @cache
    def base(term):
        tri, leg, g = term
        v = [fs[k] for k in tri]
        v[leg] = (A if g == "t" else B) * v[leg]
        return v, wedge(*v)

    @cache
    def first(term, v):
        tri, leg, g = term
        a, b, *_ = var(v)
        ds = [df(v, f) for f in tri]
        ds[leg] = (A if g == "t" else B) * ds[leg] + (a if g == "t" else b) * fs[tri[leg]]
        vs, _ = base(term)
        dw = sp.zeros(10, 1)
        for i in range(3):
            vv = vs.copy()
            vv[i] = ds[i]
            dw += wedge(*vv)
        return ds, dw

    def second(term, v, u):
        tri, leg, g = term
        av, bv, cv, dav, dbv, csv = var(v)
        au, bu, cu, dau, dbu, csu = var(u)
        vs, w = base(term)
        ds, dwv = first(term, v)
        dt, dwu = first(term, u)
        vv = vs.copy()
        vv[leg] = (av if g == "t" else bv) * df(u, tri[leg]) + (au if g == "t" else bu) * df(
            v, tri[leg]
        )
        d2w = wedge(*vv)
        for i, j in product(range(3), repeat=2):
            if i != j:
                vv = vs.copy()
                vv[i], vv[j] = ds[i], dt[j]
                d2w += wedge(*vv)
        if g == "t":
            return (C * d2w + cv * dwu + cu * dwv)[0]
        cs2 = -(csv * dau + csu * dav + cv * dbu + cu * dbv) * Ai
        return (Cs * d2w + csv * dwu + csu * dwv + cs2 * w)[0]

    plus = [("F", f, 0) for f in range(9)] + [(g, 0, j) for g in ("A", "B") for j in range(1, 5)]
    minus = [("C", EX[(0,) + p], 0) for p in combinations(range(1, 5), 2)]
    minus += [(g, j, 0) for g in ("A", "B") for j in range(1, 5)]
    H = sp.Matrix([[second(t, v, u) for t in TERMS] for v, u in product(plus, minus)])

    def tangent(T, labs):
        d = {"A": T * A - A * T, "B": T * B - B * T, "C": -C * exterior(T)}
        return sp.Matrix(
            [
                (T * fs[i])[j] if g == "F" else d[g][i, j] if g != "C" else d[g][i]
                for g, i, j in labs
            ]
        )

    Gp = sp.Matrix.hstack(*(tangent(E(0, j), plus) for j in range(1, 5)))
    Gm = sp.Matrix.hstack(*(tangent(E(j, 0), minus) for j in range(1, 5)))
    assert Gp.rank() == Gm.rank() == 4
    if raw:
        return H, Gp, Gm
    W = H * N
    mats = [W[:, i].reshape(17, 14) for i in range(N.cols)]
    assert all(not any(m * Gm) and not any(Gp.T * m) for m in mats)
    nr = sp.Matrix.vstack(*mats).nullspace()
    nl = sp.Matrix.vstack(*(m.T for m in mats)).nullspace()
    print("visible", visible, "common null left/right", len(nl), len(nr), flush=True)
    cols = list(sp.Matrix.vstack(*mats).rref()[1])
    rows = list(sp.Matrix.vstack(*(m.T for m in mats)).rref()[1])
    compressed = [m[rows, cols] for m in mats]
    graph = [
        [j for j in range(len(cols)) if any(m[i, j] for m in compressed)] for i in range(len(rows))
    ]
    match = {}

    def aug(i, seen):
        for j in graph[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in match or aug(match[j], seen):
                match[j] = i
                return True
        return False

    upper = sum(aug(i, set()) for i in range(len(graph)))
    print("matching upper", upper, "graph", graph, flush=True)
    hh0, hh1 = (H * c0).reshape(17, 14), (H * c1).reshape(17, 14)
    # Multiplication by a+b*omega on Q(omega): [[a,-b],[b,a-b]].
    doubled = hh0.row_join(-hh1).col_join(hh1.row_join(hh0 - hh1))
    assert doubled.rank() % 2 == 0
    rank = doubled.rank() // 2
    best = 0
    for n in range(1, 41):
        v = sp.Matrix([((j + 3) ** (n % 7 + 1) + n * j * j) % 19 - 9 for j in range(N.cols)])
        best = max(best, (W * v).reshape(17, 14).rank())
        if best == upper:
            break
    print(
        "explicit physical-profile-conditional witness rank",
        rank,
        "unrestricted F5 best",
        best,
        "target",
        10,
        flush=True,
    )

    def dbl(a, b):
        return a.row_join(-b).col_join(b.row_join(a - b))

    conditional = [((H * a).reshape(17, 14), (H * b).reshape(17, 14)) for a, b in kernels]
    kr = sp.Matrix.vstack(*(dbl(a, b) for a, b in conditional)).rank() // 2
    kl = sp.Matrix.vstack(*(dbl(a.T, b.T) for a, b in conditional)).rank() // 2
    newrank = dbl((H * cn0).reshape(17, 14), (H * cn1).reshape(17, 14)).rank() // 2
    print(
        "same s/t profile common row/column ranks",
        kr,
        kl,
        "equal modulus witness",
        newrank,
        flush=True,
    )
    result = (len(nl), len(nr), upper, rank, best, kr, kl, newrank)
    assert result == (11, 8, 6, 4, 6, 3, 6, 3)
    return result


if __name__ == "__main__":
    args = coefficients()
    print("parallel Hessian results", [hessian(a, *args) for a in (4, 8)], flush=True)
