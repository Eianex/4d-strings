"""Exploratory noncentral Wilson families preserving the B46 marked roots."""

from collections import Counter
from itertools import product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_multi_even import fold, phase_matrices, right_inverse_mod2
from opus_b46_right_semidirect import basis2, bits, mask, span2
from opus_b46_wilson_odd_even import _int_row_reduce, fixed
from sympy.matrices.normalforms import hermite_normal_form as hnf

# isort: split
from strings4d import front_b46 as b46

# isort: split
from strings4d.niemeier_completion import massless_untwisted_roots


def data():
    m, _, o, G, co, M, _, _ = setup(0)
    rr = []
    for al, d in massless_untwisted_roots(m):
        p = sp.Matrix([list(al) + [0] * 6]) * M
        ch = tuple(p * G * o.I.basis.T)
        if (
            d == 6
            and any(ch)
            and (
                all(ch[i] == 0 for i in (0, 2, 3, 5))
                or ch in ((0, 0, -1, 0, 0, 0), (0, 0, 1, 0, 0, 0))
            )
        ):
            rr.append(p)
    R = sp.Matrix.vstack(*rr)
    V = sp.Matrix(b46.nullspace_mod((R * G).tolist(), 2))
    assert R.rows == 48 and R.rank() == 14 and V.rows == 16
    T = o.A
    K = co * sp.diag(m.element**3, sp.eye(6)) * M
    return o, G, T, K, R, V


def isotropic_orbits(G, T, K, V, maxrank=3):
    def nn(x):
        return np.array(x.tolist(), dtype=np.int64)

    g, t, k, v = map(nn, (G, T, K, V))
    a = np.array(list(product(range(2), repeat=16)), dtype=np.int64) @ v % 2
    assert len({mask(x) for x in a}) == 65536
    ok = a[np.einsum("ij,jk,ik->i", a, g, a) % 4 == 0]
    eligible = {mask(x) for x in ok}
    tt = dict(zip(map(mask, ok), map(mask, ok @ t % 2), strict=True))
    kk = dict(zip(map(mask, ok), map(mask, ok @ k % 2), strict=True))
    seen = set()
    spaces = set()
    hist = Counter()
    for x in eligible - {0}:
        if x in seen:
            continue
        orb = {x}
        todo = [x]
        while todo:
            y = todo.pop()
            for u in (tt[y], kk[y]):
                if u not in orb:
                    orb.add(u)
                    todo.append(u)
        seen |= orb
        s = span2(basis2(orb))
        if s <= eligible:
            r = len(s).bit_length() - 1
            hist[r] += 1
            if len(orb) > 1 and r <= maxrank:
                spaces.add(s)
    print("isotropic orbit span ranks", hist, "spaces", Counter(len(s) for s in spaces), flush=True)
    return spaces


def stable_folds(B, G, T, K):
    def n(x):
        return np.array(x.tolist(), dtype=np.int64)

    r = B.rows
    bb, gg = n(B), n(G)
    R = n(right_inverse_mod2(bb @ gg % 2))
    a = np.array(list(product(range(2), repeat=r)))
    lookup = {mask(x): v for x, v in zip(a @ bb % 2, a, strict=True)}
    ts = [n(T), n(K)]
    for C in phase_matrices(B, G):
        u = bb + 2 * n(C.T) @ R
        good = True
        for t in ts:
            w = u @ t
            aa = np.array([lookup[mask(v)] for v in w % 2])
            d = w - aa @ u
            assert np.all(d % 2 == 0)
            if np.any((d // 2) @ gg @ bb.T % 2):
                good = False
                break
        if good:
            P, R0 = fold(B, C, G)
            assert all(v.is_Integer for v in list(P * T * P.inv()) + list(P * K * P.inv()))
            yield C, P, R0


def geometry(P, o, G, T, K):
    pi = P.inv()
    t, k = P * T * pi, P * K * pi
    ib = o.I.basis
    stats = []
    for j, e in ((1, 0), (2, 0), (2, 1)):
        lat = fixed(t**j * k**e) * P
        mat = lat * G * ib.T * o.I.Ginv
        den = sp.ilcm(*[v.q for v in mat])
        jmat = hnf((den * mat).T.applyfunc(int)) / den
        stats.append((str((lat * G * lat.T).det()), tuple(jmat)))
    gl = P * o.gram_l * P.T
    den = sp.ilcm(*[v.q for v in gl])
    _, U, r = _int_row_reduce((den * gl).tolist())
    RR = sp.Matrix(U[r:]) * P
    gr = RR * G * RR.T
    assert RR.rows == 6
    return tuple(stats), int(abs(gr.det()))


def main():
    o, G, T, K, R, V = data()
    spaces = isotropic_orbits(G, T, K, V, maxrank=3)
    counts = Counter()
    keys = {}
    for s in sorted(spaces, key=lambda v: (len(v), sorted(v))):
        B = sp.Matrix([list(map(int, bits(x, 28))) for x in basis2(s)])
        assert all(v % 2 == 0 for v in B * G * R.T)
        for C, P, R0 in stable_folds(B, G, T, K):
            g = geometry(P, o, G, T, K)
            if g not in keys:
                keys[g] = (B, C, P, R0)
                print("new geometry", g, "B", B, "C", C, flush=True)
            counts[g] += 1
    assert sum(counts.values()) == 80 and sorted(counts.values()) == [10, 10, 10, 50]
    assert all(k[1] == 12 for k in keys)
    print(
        "stable folds",
        sum(counts.values()),
        "keys",
        len(keys),
        "counts",
        sorted(counts.values()),
        flush=True,
    )
    return keys


def witness():
    o, G, T, K, R, V = data()
    B = sp.zeros(2, 28)
    for i, ix in enumerate(((10, 12, 14, 18), (10, 13, 14, 16, 17))):
        for j in ix:
            B[i, j] = 1
    C = sp.zeros(2)
    P, _ = fold(B, C, G)
    assert all(v.is_Integer for v in list(P * T * P.inv()) + list(P * K * P.inv()))
    assert all(v % 2 == 0 for v in B * G * R.T)
    for a in (T, K):
        assert {
            mask(x) for x in np.array(B.tolist(), dtype=int) @ np.array(a.tolist(), dtype=int) % 2
        } <= span2([mask(v) for v in B.tolist()])
    assert any(v % 2 for v in B * (T - sp.eye(28)))
    m, _, _, _, _, M, _, _ = setup(0)
    inherited = [
        sp.Matrix([list(al) + [0] * 6]) * M for al, d in massless_untwisted_roots(m) if d == 6
    ]
    assert len(inherited) == 72
    assert all(v.is_Integer for v in sp.Matrix.vstack(*inherited) * P.inv())
    return o, G, T, K, P, B, C


def root_profile(P, o, G, T):
    """Exact norm-two enumeration with unimodular LLL preconditioning."""
    # isort: split
    from strings4d.front_a3 import _lll
    # isort: split
    from strings4d.leech import short_vectors_exact

    gr = P * o.gram_r * P.T
    den = sp.ilcm(*[v.q for v in gr])
    _, U, r = _int_row_reduce((den * gr).tolist())
    LL = sp.Matrix(U[r:]) * P
    H = LL * G * LL.T
    assert H.rows == 22 and H.det() == 12
    U = sp.Matrix(_lll(np.array(H.tolist(), dtype=float)).tolist())
    assert all(v.is_Integer for v in U) and abs(U.det()) == 1
    H = U * H * U.T
    roots = [v for v in short_vectors_exact(H.tolist(), 2) if any(v)]
    rr = sp.Matrix(roots)
    assert all((rr.row(i) * H * rr.row(i).T)[0] == 2 for i in range(rr.rows))
    p = rr * U * LL
    # Connected components of the nonorthogonality graph of roots.
    gg = np.array((rr * H * rr.T).tolist(), dtype=int)
    remaining = set(range(len(roots)))
    cc = []
    comps = []
    while remaining:
        i = remaining.pop()
        seen = {i}
        todo = [i]
        while todo:
            j = todo.pop()
            new = remaining.intersection(np.flatnonzero(gg[j]))
            remaining -= new
            seen |= new
            todo.extend(new)
        a = sorted(seen)
        comps.append(p[a, :])
        cc.append((p[a, :].rank(), len(a)))
    vals = Counter()
    for i in range(p.rows):
        q = p.row(i) * G * o.I.basis.T
        vals[
            (
                str((q * o.I.Ginv * q.T)[0]),
                min(j for j in range(1, 7) if p.row(i) * T**j == p.row(i)),
            )
        ] += 1
    print("root components", sorted(cc), "projection and orbit lengths", vals, flush=True)
    return sorted(cc), vals, comps


def root_certificate():
    from opus_b46_affine_all import ZEDS, frame

    o, G, T, K, P, B, C = witness()
    for z in ZEDS:
        cc, vals, _ = root_profile(frame(z)[0], o, G, T)
        assert sum(n for r, n in cc) == 96
    cc, vals, comps = root_profile(P, o, G, T)
    assert sum(n for r, n in cc) == 510
    print("new non-equivalent parent with 510 norm-two roots", flush=True)
    return cc, comps


def current_certificate():
    """Identify the enhanced untwisted current algebra in the witness."""
    # isort: split
    from strings4d.niemeier_completion import component_roots

    o, G, T, K, P, _, _ = witness()
    cc, vals, comps = root_profile(P, o, G, T)
    assert cc == [(2, 6), (4, 24), (8, 240), (8, 240)]
    h = sp.Matrix([o.h])
    order = []
    for X in comps:
        mapped = [Y for Y in comps if (X * T).col_join(Y).rank() == Y.rank() == X.rank()]
        assert len(mapped) == 1
        Y = mapped[0]
        if X.rows == 240:
            assert X != Y
            A = T**2
        else:
            assert X == Y
            A = T
            xp = X * P.inv()
            assert all(v.is_Integer for v in xp)
            L = hnf(xp.T.applyfunc(int)).T
            assert L.rows == X.rank()
            # D4/A2 Weyl criterion: trivial action on the discriminant.
            act = L * (P * T * P.inv()) * L.T * (L * L.T).inv()
            assert act * L == L * (P * T * P.inv())
            gram = L * P * G * P.T * L.T
            assert all(v.is_Integer for v in gram.inv() * (act - sp.eye(L.rows)))
        row = list(X.T.rref()[1])
        W = X[row, :]
        M = W * A * W.T * (W * W.T).inv()
        assert M * W == W * A
        counts = Counter()
        for i in range(X.rows):
            p = X.row(i)
            d = min(j for j in range(1, 7) if p * T**j == p)
            if (d * h * G * p.T)[0].is_Integer:
                counts[d] += 1
        order.append((X.rows, tuple(sorted(counts.items())), M.charpoly().as_expr().factor()))
    print("components and surviving roots", order, flush=True)
    assert sorted((n, c) for n, c, _ in order) == [
        (6, ((3, 6),)),
        (24, ((3, 24),)),
        (240, ((6, 228),)),
        (240, ((6, 228),)),
    ]
    # E8 monodromy is inner and of order 3. Classify by the closed
    # fundamental affine alcove: s_i nonnegative and marks·s <= 3,
    # s0=3-marks·s. The invariant roots pair integrally with V.
    roots = component_roots("E", 8)
    marks = max(roots, key=sum)
    possible = Counter()
    for s in product(range(2), repeat=8):
        if sum(a * b for a, b in zip(marks, s, strict=True)) > 3:
            continue
        kept = [r for r in roots if sum(a * b for a, b in zip(r, s, strict=True)) % 3 == 0]
        possible[len(kept)] += 1
        if len(kept) == 72:
            assert sp.Matrix(kept).rank() == 8
    assert possible == {240: 1, 126: 1, 84: 1, 78: 1, 72: 1}
    print("order-three E8 alcove root counts", possible, "=> A8 at level 2", flush=True)
    # Six roots in a rank-four inner D4 order-three centralizer:
    # enumerate all phase homomorphisms on the simple roots.
    dr = component_roots("D", 4)
    types = Counter()
    for s in product(range(3), repeat=4):
        kept = [r for r in dr if sum(a * b for a, b in zip(r, s, strict=True)) % 3 == 0]
        if len(kept) == 6:
            types[sp.Matrix(kept).rank()] += 1
    assert types == {2: 32, 3: 24}
    print(
        "D4 six-root centralizers", types, "=> A2 or A1 cubed, spectator not resolved", flush=True
    )
    # The spectator type remains unresolved by dimension alone.
    return order


if __name__ == "__main__":
    keys = main()
    o, G, T, K, R, V = data()
    for B, _C, P, _R0 in keys.values():
        cc, _, _ = root_profile(P, o, G, T)
        assert sum(n for r, n in cc) == (510 if B.rows == 2 else 318)
    root_certificate()
    current_certificate()
