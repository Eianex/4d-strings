"""Noncommuting pure-right Wilson groups on B46 (pin 8a7f6b8)."""

from collections import Counter
from itertools import product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_multi_even import fold, phase_matrices
from opus_b46_wilson_odd_even import _int_row_reduce, fixed


def basis2(space):
    out = []
    for x in sorted(space):
        if x not in {0}:
            for y in out:
                x = min(x, x ^ y)
            if x:
                out.append(x)
                out.sort(reverse=True)
    return out


def span2(rows):
    s = {0}
    for x in rows:
        s |= {x ^ y for y in s}
    return frozenset(s)


def bits(x, n):
    return np.array([(x >> i) & 1 for i in range(n)], dtype=np.int64)


def mask(v):
    return sum(int(x % 2) << i for i, x in enumerate(v))


def right_data():
    m, _, o, G, co, M, _, _ = setup(0)
    d = sp.ilcm(*[v.q for v in o.gram_l])
    _, U, r = _int_row_reduce((d * o.gram_l).tolist())
    R = sp.Matrix(U[r:])
    assert R.rows == 6 and R * o.gram_l == sp.zeros(6, 28)
    T = o.A
    K = co * sp.diag(m.element**3, sp.eye(6)) * M
    t = R * T * R.T * (R * R.T).inv()
    assert t * R == R * T and R * K == R
    return o, G, T, K, R, t


def binary_spaces(RG, t):
    n = RG.rows
    g = np.array(RG.tolist(), dtype=np.int64)
    t = np.array(t.tolist(), dtype=np.int64)
    eligible = {x for x in range(1 << n) if (bits(x, n) @ g @ bits(x, n)) % 4 == 0}
    action = {x: mask(bits(x, n) @ t) for x in eligible}
    seeds = []
    for x in eligible - {0}:
        orbit = {x}
        while action[x] not in orbit:
            x = action[x]
            orbit.add(x)
        s = span2(basis2(orbit))
        if s <= eligible:
            seeds.append(s)
    spaces = {frozenset({0})}
    for s in set(seeds):
        for v in list(spaces):
            w = frozenset(a ^ b for a in v for b in s)
            if w <= eligible:
                spaces.add(w)
    return sorted(spaces, key=lambda v: (len(v), sorted(v))), action


def geometry(P, o, G, T, K):
    pi = P.inv()
    t, k = P * T * pi, P * K * pi
    if not all(v.is_Integer for v in list(t) + list(k)):
        return None
    h = sp.Matrix([o.h]) * pi
    assert all(v.is_Integer for v in 6 * h)
    # Right-folded pure-left lattice must remain exactly L.
    d = sp.ilcm(*[v.q for v in P * o.gram_r * P.T])
    _, U, r = _int_row_reduce((d * P * o.gram_r * P.T).tolist())
    L = sp.Matrix(U[r:]) * P
    d = sp.ilcm(*[v.q for v in o.gram_r])
    _, U, r = _int_row_reduce((d * o.gram_r).tolist())
    old = sp.Matrix(U[r:])
    from sympy.matrices.normalforms import hermite_normal_form as hnf

    assert hnf((2 * L).T.applyfunc(int)) == hnf((2 * old).T.applyfunc(int))
    ib = o.I.basis
    stats = []
    for j, e in ((1, 0), (2, 0), (2, 1), (3, 0), (0, 1), (3, 1)):
        lat = fixed(t**j * k**e) * P
        mat = lat * G * ib.T * o.I.Ginv
        den = sp.ilcm(*[v.q for v in mat])
        jmat = hnf((den * mat).T.applyfunc(int)) / den
        stats.append((str((lat * G * lat.T).det()), tuple(jmat)))
    return tuple(stats)


def main():
    o, G, T, K, R, t = right_data()
    spaces, act = binary_spaces(R * G * R.T, t)
    count = Counter()
    keys = {}
    for s in spaces[1:]:
        r = len(s).bit_length() - 1
        ns = any(act[x] != x for x in s)
        B = sp.Matrix([list(map(int, bits(x, 6))) for x in basis2(s)]) * R
        assert B.rows == r
        for C in phase_matrices(B, G):
            P, _ = fold(B, C, G)
            g = geometry(P, o, G, T, K)
            if g is None:
                count[r, ns, "unstable"] += 1
                continue
            count[r, ns, "stable"] += 1
            keys.setdefault(g, []).append((s, C, P, ns))
    sc = Counter((len(s).bit_length() - 1, any(act[x] != x for x in s)) for s in spaces)
    assert sc == {
        (0, False): 1,
        (1, False): 3,
        (2, False): 1,
        (2, True): 3,
        (3, True): 9,
        (4, True): 3,
    }
    assert count == {
        (1, False, "stable"): 3,
        (2, False, "stable"): 2,
        (2, True, "unstable"): 6,
        (3, True, "unstable"): 72,
        (4, True, "unstable"): 192,
    }
    assert len(keys) == 1
    print("spaces", sc, flush=True)
    print("folds", count, "geometries", len(keys), flush=True)
    for g, v in keys.items():
        print("geometry", len(v), sum(x[-1] for x in v), g, flush=True)
    return keys


if __name__ == "__main__":
    main()


def e8_complement_certificate():
    """Any even rank-six lattice of this discriminant form is D4+A2."""
    from itertools import combinations

    e8_roots = set()
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            v = [0] * 8
            v[i], v[j] = a, b
            e8_roots.add(tuple(v))
    e8_roots.update(v for v in product((-1, 1), repeat=8) if sum(v) % 4 == 0)
    assert len(e8_roots) == 240
    rr = np.array(sorted(e8_roots), dtype=np.int64)
    # Coordinates are doubled. Norm 4 = sum of squares 16.
    source = (4, 0, 0, 0, 0, 0, 0, 0)
    seen = {source}
    front = [source]
    while front:
        x = np.array(front.pop(), dtype=np.int64)
        xx = rr @ x
        assert np.all(xx % 4 == 0)
        images = x[None, :] - (xx // 4)[:, None] * rr
        for y in map(tuple, images):
            if y not in seen:
                seen.add(y)
                front.append(y)
    # Independently enumerate the full norm-four shell, not just its orbit.
    target = set()
    for i in range(8):
        for a in (-4, 4):
            x = [0] * 8
            x[i] = a
            target.add(tuple(x))
    for ix in combinations(range(8), 4):
        for ss in product((-2, 2), repeat=4):
            x = [0] * 8
            for i, s in zip(ix, ss, strict=True):
                x[i] = s
            target.add(tuple(x))
    for i in range(8):
        for s in product((-1, 1), repeat=8):
            x = list(s)
            x[i] *= 3
            if sum(x) % 4 == 0:
                target.add(tuple(x))
    assert len(target) == 2160 and target == seen
    seconds = [v for v in target if v[0] == -2]
    assert len(seconds) == 280
    for v in seconds:
        r = rr[(rr[:, 0] == 0) & (rr @ np.array(v) == 0)]
        assert len(r) == 30
        # The 24 roots in the unused four positions are D4; the 6
        # on the three other nonzero positions are A2 (signed).
        used = [i for i in range(1, 8) if v[i]]
        unused = [i for i in range(1, 8) if not v[i]]
        assert len(used) == 3 and len(unused) == 4
        assert sum(not np.any(x[used]) for x in r) == 24
        assert sum(not np.any(x[unused]) for x in r) == 6
    print(
        "E8: complete orbit 2160 norm-four vectors, 280 partners, all complement D4+A2", flush=True
    )


def discr_and_spin():
    """Right-only conjugacy and a compensation for improper right transport."""
    from opus_b46_even_equivalence import central, gamma_map

    from strings4d import front_b39 as b39
    from strings4d import front_b45 as b45
    from strings4d.leech_plane import find_anti_isometry, right_lattice

    gn, th = right_lattice()
    gki = sp.Matrix([[4, -2], [-2, 4]])
    assert find_anti_isometry(gki, gn) is not None
    d = gn.inv()

    def modkey(x):
        return tuple(v % 1 for v in x)

    classes = {modkey(sp.Matrix([x]) * d) for x in product(range(6), repeat=6)}
    assert len(classes) == 12
    norms = Counter((sp.Matrix([x]) * gn * sp.Matrix(x))[0] % 2 for x in classes)
    assert norms[0] == 1
    print("right discriminant norms", norms, flush=True)
    cats = Counter()
    for a in b45.right_centraliser():
        key = tuple(modkey(sp.Matrix([x]) * a) for x in sorted(classes))
        cats[key, int(a.det())] += 1
    assert len(cats) == 12 and set(cats.values()) == {18}
    assert Counter(s for _, s in cats) == {-1: 6, 1: 6}
    # Independent Weyl conjugacy check (A2 3-cycles and D4 Coxeter).
    for kind, n, theta in (("A", 2, th[:2, :2]), ("D", 4, th[2:, 2:])):
        W = [sp.Matrix(a.tolist()) for a in b39.weyl_group(kind, n)]
        p = theta.charpoly().all_coeffs()
        cls = {tuple(w) for w in W if w.charpoly().all_coeffs() == p}
        conj = {tuple(w * theta * w.inv()) for w in W}
        assert cls == conj
        print("right Weyl class", kind, n, len(cls), flush=True)
    m, _, o, G, co, M, _, _ = setup(0)
    F = sp.Matrix.vstack(m.ku, m.kw)
    rs = b45.right_centraliser()
    for w in central():
        f = F[:, :4] * w
        U = f * F[:, :4].T * (F[:, :4] * F[:, :4].T).inv()
        if U.det() != -1:
            continue
        z = next(z for z in central() if F[:, 4:8] * z == U * F[:, 4:8])
        mat = sp.diag(w, z, sp.eye(16))
        assert F * mat == U * F
        for r in rs:
            if r.det() != -1:
                continue
            R = co * sp.diag(mat, r) * M
            if not all(v.is_Integer for v in R):
                continue
            R = gamma_map(0, 0, mat, r)
            assert o.I.basis[[1, 4, 2, 3], :] * R == o.I.basis[[1, 4, 2, 3], :]
            print(
                "odd right completion compensated by first-two-block reflection",
                "F action",
                U,
                "right action",
                r,
                flush=True,
            )
            return
    raise AssertionError("no orientation compensation")


def affine_complete():
    """For the original geometry the full H^1 equals the fixed-pair subgroup."""
    from opus_b46_affine_all import fixed_pairs, frame, relations

    from strings4d import front_b46 as b46

    z = (0,) * 6
    P, T, K, gram = frame(z)
    N, _, L, H = relations(z)
    assert H.det() == 1728
    eye = sp.eye(28)
    ker = np.array(b46.nullspace_mod((T - eye).row_join(K - eye).T.tolist(), 2), dtype=np.int64)
    bs = np.array(list(product(range(2), repeat=len(ker)))) @ ker % 2
    fs = np.array(fixed(T).tolist(), dtype=np.int64)
    cs = np.array(list(product(range(3), repeat=6))) @ fs % 3
    nb = np.array(N.tolist(), dtype=np.int64)
    a = np.unique(np.hstack((3 * bs, 9 * bs)) @ nb % 6, axis=0)
    b = np.unique(np.hstack((np.zeros_like(3 * bs), 3 * bs)) @ nb % 6, axis=0)
    c = np.unique(np.hstack((2 * cs, 6 * cs)) @ nb % 6, axis=0)
    d = np.unique((a[:, None, :] + b[None, :, :]).reshape(-1, 34) % 6, axis=0)
    allclasses = np.unique((d[:, None, :] + c[None, :, :]).reshape(-1, 34) % 6, axis=0)
    assert len(allclasses) == H.det()
    from math import gcd, lcm

    pairs = fixed_pairs(z)
    assert len(pairs) == 64
    for v in pairs.values():
        for j, e in product(range(6), range(2)):
            if not (j or e):
                continue
            n = lcm(6 // gcd(6, j), 2 // gcd(2, e))
            f = fixed(T**j * K**e)
            h = sp.Matrix([v[:28]]) * j + sp.Matrix([v[28:]]) * e
            q = h * gram * f.T / 6
            assert (n * (q * (f * gram * f.T).inv() * q.T)[0] / 2).is_Integer
    print("all 1728 affine cohomology classes represented, 64 inherited viable keys", flush=True)


if __name__ == "__main__":
    e8_complement_certificate()
    discr_and_spin()
    affine_complete()
    main()
