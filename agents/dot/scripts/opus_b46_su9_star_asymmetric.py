"""Unequal-edge SU9 star: break the residual S3 but retain lower-order flatness.

This requires the same conditional W5 physical profiles and flavor lift.
No coefficient of W7--W9 is computed here.
"""

from itertools import permutations, product

import sympy as sp
from opus_b46_su9_normal_parallel import OM, K
from opus_b46_su9_parallel_hessian import hessian
from opus_b46_su9_star_all_flavors import ASS, FIBRES, background, profile
from opus_b46_su9_star_w7_flat import neutral_hessian, orders, rank, words3
from opus_b46_su9_star_w8 import one
from opus_b46_su9_star_w9 import forms, polynomial
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w5_matched_triangles import EX, exterior, fm, wedge
from sympy.polys.matrices import DomainMatrix

COEFF = profile() * sp.Matrix([-1, -1, -1, -1, 1, 1])


def gradient_general(A, B, fs, words, species):
    """Linear derivative of sum of class-ordered triangle contractions."""
    C = sp.eye(4).row(EX[0, 1, 2])
    mats = (A, B)
    ID = sp.eye(4)

    def word(w):
        z = ID
        for k in w:
            z = z * mats[k]
        return z

    def dw(w, kind, D):
        z = sp.zeros(4)
        for j, k in enumerate(w):
            if k != kind:
                continue
            v = ID
            for i, letter in enumerate(w):
                v = v * (D if i == j else mats[letter])
            z += v
        return z

    L = [word(w) for w in words]
    ts = orders()
    vs = [[P * fs[f] for P, f in zip(L, t, strict=True)] for t in ts]
    total = sum((wedge(*v) for v in vs), sp.zeros(4, 1))
    # For an unequal star the uncontracted W7 sum can be nonzero.
    # The contracted scalar still vanishes at this background.
    assert not any(C * total), words
    Ai = exterior(tuple(A)).inv()
    out = []
    for f, j in product(range(9), range(4)):
        z = 0
        for t, v in zip(ts, vs, strict=True):
            if f not in t:
                continue
            i = t.index(f)
            vv = v.copy()
            vv[i] = L[i] * ID[:, j]
            z += (C * wedge(*vv))[0]
        out.append(z)
    out.extend(list(total))
    for i, j in product(range(4), repeat=2):
        D = ID[:, i] * ID[j, :]
        for kind in (0, 1):
            ds = [dw(w, kind, D) for w in words]
            z = 0
            for t, v in zip(ts, vs, strict=True):
                for k, Ld in enumerate(ds):
                    if not any(Ld):
                        continue
                    vv = v.copy()
                    vv[k] = Ld * fs[t[k]]
                    z += (C * wedge(*vv))[0]
            # Include the variation of the heavy compensator Cs.
            if species == "s":
                z -= (C * exterior(tuple(D)) * Ai * total)[0]
            out.append(z)
    return sp.Matrix(out)


def cls(f):
    return 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2


def bg(v):
    A, B, C, fs = background(v)
    for i, x in enumerate((1, 2, 3), start=1):
        A[i, 4] = A[4, i] = x
    return A, -A, C, fs


def family(H):
    R = sp.zeros(72, 16)
    for i in range(16):
        R[40 + 2 * i, i] = 1
        R[41 + 2 * i, i] = -1
    M = H * R
    assert rank(M) == 8
    directions = [sp.eye(4)[:, i] * sp.eye(4)[3, :] for i in range(3)]
    directions += [sp.eye(4)[:, 3] * sp.eye(4)[i, :] for i in range(3)]
    directions += [sp.diag(1, 1, 1, 0), sp.diag(0, 0, 0, 1)]
    Z = sp.Matrix.hstack(*(v.reshape(16, 1) for v in directions))
    assert rank(Z) == 8 and not any((M * Z).applyfunc(sp.simplify))
    print("opposite adjoint tangent kernel: all six star edges and two diagonals", flush=True)


def unequal_d():
    from opus_b46_su9_w5_effective import EX as EX9
    from opus_b46_su9_w5_effective import exterior as exterior9

    A9 = sp.diag(4, 4, 4, 8, 8, 0, 0, 0, -28)
    for k, x in enumerate((1, 2, 3), 5):
        A9[k, 8] = A9[8, k] = x
    B9 = -A9
    assert A9 == A9.T and A9.trace() == B9.trace() == 0
    A3 = exterior9(A9)
    assert A3.rank() == 84
    C = sp.eye(84).row(EX9[5, 6, 7])
    assert not any(C * (A3 + exterior9(B9)))
    # The canonical D cancellation is unchanged: both adjoints
    # are Hermitian, and F norms and the two C's are unchanged.
    d = sp.zeros(4)
    for j in ASS.values():
        d[j, j] += sp.Rational(2, 3)
    assert d == 2 * sp.diag(1, 1, 1, 0)
    # A gauge-invariant observable per flavor proves genuine
    # symmetry breaking, not a basis change of the star.
    norms = [(A9[:, j].T * A9[:, j])[0] for j in (5, 6, 7)]
    assert norms == [1, 4, 9]
    print("unequal star exact D/F3, rank A3=84, distinct gauge-invariant norms", norms, flush=True)


def unequal_hessian():
    A, B, _, _ = bg(4)
    A, B = A[1:, 1:], B[1:, 1:]
    fs = [sp.eye(4)[:, ASS[f]] for f in range(9)]
    M = fm(A, B, ASS, parallel=True)
    F0 = (M * COEFF).applyfunc(sp.simplify)
    assert not any(F0)
    cols = []
    for f, j in product(range(9), range(4)):
        vv = fs.copy()
        vv[f] = vv[f] + sp.eye(4)[:, j]
        cols.append(
            ((fm(A, B, ASS, parallel=True, vectors=vv) * COEFF) - F0).applyfunc(sp.simplify)
        )
    Hf = sp.Matrix.hstack(*cols)
    H = Hf[:36, :].row_join(Hf[36:, :].T).col_join(Hf[36:, :].row_join(sp.zeros(36)))
    null = DomainMatrix.from_Matrix(H).convert_to(K).nullspace().to_Matrix()
    assert rank(H) == 32
    print("asymmetric H5 rank", rank(H), flush=True)
    return A, B, fs, H, null


def w7(A, B, fs, H, null):
    P, names = [], []
    for w in words3():
        nA = sum(k == 0 for v in w for k in v)
        species = "t" if nA % 2 else "s"
        P.append(gradient_general(A, B, fs, w, species))
        names.append((species, w))
    for leg, kind in product(range(3), (0, 1)):
        w = tuple((kind,) if i == leg else () for i in range(3))
        for tr in ((0, 0), (0, 1), (1, 1)):
            nA = sum(k == 0 for k in tr) + (kind == 0)
            species = "t" if nA % 2 else "s"
            P.append(gradient_general(A, B, fs, w, species))
            names.append((species, w, tr))
    G = sp.Matrix.hstack(*P)
    obs = (null * G).applyfunc(sp.simplify)
    print("W7 direct rank", rank(G), "obstruction", rank(obs), flush=True)
    print(
        "obstructed direct word labels",
        [n for j, n in enumerate(names) if any(obs[:, j])],
        flush=True,
    )
    assert rank(G) == 5 and rank(obs) == 1
    if rank(obs):
        i = next(i for i in range(obs.rows) if any(obs.row(i)))
        j0 = next(j for j in range(obs.cols) if obs[i, j])
        weights = [sp.simplify(obs[i, j] / obs[i, j0]) for j in range(obs.cols)]
        assert all(w in (0, 1, -1) for w in weights)
        print(
            "normalized obstruction row",
            [(n, v) for n, v in zip(names, weights, strict=True) if v],
            flush=True,
        )
        for j, (n, v) in enumerate(zip(names, weights, strict=True)):
            if v:
                assert obs[:, j] == (obs[:, j0] * v).applyfunc(sp.simplify)
                species, word = n
                lens = tuple(map(len, word))
                assert sorted(lens) == [0, 1, 2]
                assert set(word[lens.index(2)]) == {0, 1}
                assert word[lens.index(1)] == ((0,) if species == "s" else (1,))
                assert v == (-1) ** sum(lens[a] > lens[b] for a, b in ((0, 1), (0, 2), (1, 2)))
        assert sum(bool(v) for v in weights) == 24
        # Explicit simple neutral tangent, no gauge or numerical
        # projection ambiguity. This is a relative C/adj variation.
        t = sp.zeros(72, 1)
        for k, v in (
            (38, 1),
            (39, 2),
            (40, -2),
            (42, -4),
            (44, -6),
            (46, -56),
            (48, 1),
            (50, 2),
            (52, 3),
            (54, 28),
        ):
            t[k] = v
        assert not any((H * t).applyfunc(sp.simplify))
        assert (t.T * G[:, j0])[0] == -52
        assert (t.T * G).applyfunc(sp.simplify) == -52 * sp.Matrix([weights])
        print("explicit null tangent pairs with the 24 words by -52 times sign", flush=True)
    # Derivative of the W5 Y source entering heavy elimination.
    Sgrad = sp.zeros(4, 72)
    for f, j in product(range(9), range(4)):
        z = sp.zeros(4, 1)
        for t in orders():
            if f not in t:
                continue
            i = t.index(f)
            for k in range(3):
                vv = [fs[g] for g in t]
                vv[i] = sp.eye(4)[:, j]
                vv[k] = B * vv[k]
                z += OM ** ((-k) % 3) * wedge(*vv)
        Sgrad[:, 4 * f + j] = z
    GG = G.row_join(Sgrad.T)
    print(
        "W7 heavy rank",
        rank(Sgrad),
        "obstruction",
        rank(null * Sgrad.T),
        "combined",
        rank(null * GG),
        flush=True,
    )
    assert rank(Sgrad) == 3 and rank(null * Sgrad.T) == 0 and rank(null * GG) == 1
    # Subtract the obstruction pivot to span its kernel and verify
    # that the physically unknown heavy term is also repairable.
    repaired = sp.Matrix.hstack(*(G[:, j] - weights[j] * G[:, j0] for j in range(G.cols)))
    repaired = repaired.row_join(Sgrad.T)
    assert rank(null * repaired) == 0 and rank(H.row_join(repaired)) == 32
    print("compatible W7 source space rank", rank(repaired), flush=True)
    return G, Sgrad.T


def w6(A, B, fs):
    rows, vectors = [], []
    for i, ts in FIBRES.items():
        for k in (0, 1):
            cs = (k == 0) if i not in (2, 5, 8) else (k != 0)
            row, vec = sp.zeros(1, 72), sp.zeros(4, 1)
            for t in ts:
                if i in (2, 5, 8):
                    for leg in range(3):
                        rr, v = one(A, B, fs, t, leg, k, cs)
                        assert not any(rr) and not any(v)
                else:
                    rep = next(a for a in range(3) if sum(cls(f) == a for f in t) == 2)
                    t = tuple(f for f in t if cls(f) == rep) + tuple(f for f in t if cls(f) != rep)
                    for leg in range(2):
                        rr, v = one(A, B, fs, t, leg, k, cs)
                        row += (-1) ** leg * rr
                        vec += (-1) ** leg * v
            rows.append(row)
            vectors.append(vec)
    assert all(not any(r) for r in rows) and all(not any(v) for v in vectors)
    print("unequal W6 all 18 symmetric derivatives and uncontracted vectors zero", flush=True)


def w8_symbolic(fs):
    A = sp.zeros(4)
    A[3, 3] = sp.Symbol("d")
    for j, x in enumerate(sp.symbols("x y z")):
        A[j, 3] = A[3, j] = x
    mats = A, -A
    C = sp.eye(4).row(EX[0, 1, 2])

    def apply(w, v):
        for k in reversed(w):
            v = mats[k] * v
        return v

    for i, ts in FIBRES.items():
        for w in words3():
            z = 0
            for t in ts:
                if i in (2, 5, 8):
                    ts0 = (t,)
                else:
                    rep = next(a for a in range(3) if sum(cls(f) == a for f in t) == 2)
                    t = tuple(f for f in t if cls(f) == rep) + tuple(f for f in t if cls(f) != rep)
                    ts0 = (t, (t[1], t[0], t[2]))
                for tt in ts0:
                    z += (C * wedge(*[apply(w0, fs[f]) for w0, f in zip(w, tt, strict=True)]))[0]
            assert sp.expand(z) == 0
    print(
        "W8 symbolic all nine S fibers and 80 words vanish for arbitrary real star edges",
        flush=True,
    )


def masses():
    for v in (4, 8):
        H, Gp, Gm = hessian(v, bg=bg, raw=True)
        M = (H * COEFF).reshape(17, 14)
        assert not any((M * Gm).applyfunc(sp.simplify))
        assert not any((Gp.T * M).applyfunc(sp.simplify))
        assert rank(M) == 5
    E, bg3, ff = forms()
    for es in ((1, 1, 1), (1, 2, 3)):
        A = sp.diag(4, 4, 4, 8, 8, 0, 0, 0, -28)
        for k, x in enumerate(es, 5):
            A[k, 8] = A[8, k] = x
        for vv in ((0, 1), (0, 3), (3, 4)):
            plus = {tuple(i for i in range(5) if i not in vv): 1}
            for k in range(5, 9):
                minus = {vv + (k,): 1}
                val = 0
                for tri in TRI:
                    vs = ff(tuple(sorted(tri, key=cls)))
                    for i, j in permutations(range(4), 2):
                        fs = [bg3] * 4
                        fs[i] = plus
                        fs[j] = minus
                        val += polynomial(fs, vs, A, A)
                assert val == 0
    print(
        "unequal W5 masses rank5; individual W9 witness summed across triangles zero",
        flush=True,
    )


if __name__ == "__main__":
    _, _, _, H0, _ = neutral_hessian()
    family(H0)
    unequal_d()
    A, B, fs, H, null = unequal_hessian()
    w7(A, B, fs, H, null)
    w6(A, B, fs)
    w8_symbolic(fs)
    masses()
