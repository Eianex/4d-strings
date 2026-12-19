"""W8 spectator compatibility of perturbative W7 repairs in the star.

Compare both coefficient-independent W6 derivatives and the conditional
S3 flavor-symmetric sums. Direct W8 gauge-polynomial values are audited
separately. No physical coefficients are set by hand.
"""

from itertools import product

import sympy as sp
from opus_b46_su9_star_all_flavors import FIBRES
from opus_b46_su9_star_w7_flat import neutral_hessian, rank, sources, words3
from opus_b46_su9_w5_matched_triangles import EX, exterior, wedge


def one(A, B, fs, tri, leg, kind, cs):
    ID = sp.eye(4)
    C = ID.row(EX[0, 1, 2])
    Ai = exterior(tuple(A)).inv()
    M = A if kind == 0 else B
    v = [fs[f] for f in tri]
    v[leg] = M * v[leg]
    w = wedge(*v)
    assert (C * w)[0] == 0
    out = []
    for f, j in product(range(9), range(4)):
        if f not in tri:
            out.append(0)
            continue
        k = tri.index(f)
        vv = v.copy()
        vv[k] = M * ID[:, j] if k == leg else ID[:, j]
        out.append((C * wedge(*vv))[0])
    out.extend(list(w))
    for i, j in product(range(4), repeat=2):
        D = ID[:, i] * ID[j, :]
        dcs = -C * exterior(tuple(D)) * Ai
        for k in (0, 1):
            value = (dcs * w)[0] if cs else 0
            if k == kind:
                vv = v.copy()
                vv[leg] = D * fs[tri[leg]]
                value += (C * wedge(*vv))[0]
            out.append(value)
    return sp.Matrix([out]), w


def derivative_maps(A, B, fs, H, null, G, heavy):
    allrows = []
    syms = []
    vectors = []

    def cls(f):
        return 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2

    for si, triads in FIBRES.items():
        for kind in (0, 1):
            # U species crossed; t/k species equal. kind 0 uses As.
            cs = (kind == 0) if si not in (2, 5, 8) else (kind != 0)
            row = sp.zeros(1, 72)
            vec = sp.zeros(4, 1)
            for tri in triads:
                if si in (2, 5, 8):
                    for i in range(3):
                        R, v = one(A, B, fs, tri, i, kind, cs)
                        assert not any(R) and not any(v)
                        allrows.append(R)
                    continue
                rep = next(k for k in range(3) if sum(cls(f) == k for f in tri) == 2)
                t = tuple(f for f in tri if cls(f) == rep) + tuple(f for f in tri if cls(f) != rep)
                for i in range(3):
                    R, v = one(A, B, fs, t, i, kind, cs)
                    allrows.append(R)
                    if i < 2:
                        row += (-1) ** i * R
                        vec += (-1) ** i * v
            syms.append(row)
            vectors.append(vec)
            print(
                "S W6 symmetric derivative",
                si,
                kind,
                "row rank",
                rank(row),
                "vector",
                list(vec),
                flush=True,
            )
    allR = sp.Matrix.vstack(*allrows)
    R = sp.Matrix.vstack(*syms)
    assert len(allrows) == 126 and R.rows == 18
    assert R == sp.zeros(18, 72) and all(not any(v) for v in vectors)
    from opus_b46_su9_normal_parallel import K
    from sympy.polys.matrices import DomainMatrix

    DomainMatrix.from_Matrix(H).convert_to(K)
    GG = G.row_join(heavy.T)
    for name, r0 in (("all", allR), ("symmetric", R)):
        M = H.col_join(r0)
        rhs = GG.col_join(sp.zeros(r0.rows, GG.cols))
        rk = rank(M)
        print(
            "simultaneous H5 and W6 derivative",
            name,
            "rank",
            rk,
            "obstruction",
            rank(M.row_join(rhs)) - rk,
            "map on null",
            rank(r0 * null.T),
            flush=True,
        )
    print(
        "symmetric W6 source vectors for heavy correction span",
        rank(sp.Matrix.hstack(*vectors)),
        flush=True,
    )
    return R, allR, vectors


def direct_w8(A, B, fs):
    C = sp.eye(4).row(EX[0, 1, 2])
    mats = (A, B)

    def apply(w, v):
        for k in reversed(w):
            v = mats[k] * v
        return v

    def cls(f):
        return 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2

    cnt = 0
    for si, triads in FIBRES.items():
        for tri in triads:
            if si in (2, 5, 8):
                # Monochromatic: all dressed vectors projected to P
                # lie in a space spanned by e_i and the star vector.
                for w in words3():
                    v = [apply(w0, fs[f]) for w0, f in zip(w, tri, strict=True)]
                    assert (C * wedge(*v))[0] == 0
                    cnt += 1
            else:
                rep = next(k for k in range(3) if sum(cls(f) == k for f in tri) == 2)
                t = tuple(f for f in tri if cls(f) == rep) + tuple(f for f in tri if cls(f) != rep)
                for w in words3():
                    # Symmetrize exchange of the repeated flavor
                    # labels; the reflected gauge weights exchange
                    # colors, and C transforms with determinant -1.
                    v = [apply(w0, fs[f]) for w0, f in zip(w, t, strict=True)]
                    tt = (t[1], t[0], t[2])
                    vv = [apply(w0, fs[f]) for w0, f in zip(w, tt, strict=True)]
                    assert (C * (wedge(*v) + wedge(*vv)))[0] == 0
                    cnt += 1
    assert cnt == 1680
    print("direct W8 gauge value controls conditional flavor exchange", cnt, flush=True)


def flavor_transport(saved, right, mom):
    """The W6/W8 repeated-class exchange uses the same phase on a fiber.

    This checks the combinatorics and fixed D4 charges. Equal phases
    on the three triads then follow conditionally from the actual
    flavor lift and the primitive neutral-circuit relations.
    """
    from fractions import Fraction as F

    from opus_b46_su9_flat import A, B, add, neg
    from opus_b46_su9_w5_screens import helper

    def cls(f):
        return 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2

    perms = ((1, 0, 3, 2, 4, 5, 6, 8, 7), (0, 4, 2, 5, 1, 3, 7, 6, 8))
    for si, triads in FIBRES.items():
        if si in (2, 5, 8):
            continue
        for p in perms:
            assert {tuple(sorted(p[f] for f in t)) for t in triads} == set(triads)
            fixed = [t for t in triads if tuple(sorted(p[f] for f in t)) == t]
            assert len(fixed) == 1
            swapped = [f for f in fixed[0] if p[f] != f]
            assert len(swapped) == 2 and cls(swapped[0]) == cls(swapped[1])
            print(
                "S",
                si,
                "fixed fiber triad",
                fixed[0],
                "swapped repeated class",
                swapped,
                flush=True,
            )
    q, _ = helper(saved)
    w = saved[5]
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    pa = sp.Matrix([next(iter(mom[A, (0,) * 14, hA]))])
    pb = sp.Matrix([next(iter(mom[B, (0,) * 14, hA]))])
    pcs = sp.Matrix([next(iter(mom[A, cq, hA]))])
    pct = sp.Matrix([next(iter(mom[B, cq, hA]))])
    assert pcs == -pa and pct == -pb
    for g, p0 in ((A, pcs), (B, pct)):
        for na in range(4):
            if (na + int(g == A)) % 2 != 0:
                continue
            p8 = p0 + na * pa + (3 - na) * pb
            assert p8 == 2 * pa or p8 == 2 * pb
            assert all(x.is_Integer for x in p8) and not any(p8[:, :2])
            print(
                "W8 twisted S species", g, "n_A", na, "fixed D4 shift relative W6", p8, flush=True
            )


if __name__ == "__main__":
    A, B, fs, H, null = neutral_hessian()
    polys, G, obs, heavy = sources(A, B, fs, H, null)
    derivative_maps(A, B, fs, H, null, G, heavy)
    direct_w8(A, B, fs)
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom = rebuild()
    flavor_transport(saved, right, mom)
