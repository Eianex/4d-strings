"""Exact F19 compatibility tests for two direct neutral W18 coefficients."""

import json
from pathlib import Path

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_star_f9 import W7_REP
from opus_b46_su9_star_f10_d2 import K, coeff, extend, matrix_map, ring, solver
from opus_b46_su9_star_f12_channels import model
from opus_b46_su9_star_quadratic import dm, simp
from opus_b46_su9_star_s3 import PERMS
from opus_b46_su9_star_series import Series, terms5
from opus_b46_su9_star_w7_flat import orders


def orbit(S, *, mixed=False):
    """Odd orbit of a marked A_s² leg and three identical neutral TRI factors."""
    p, r = PERMS

    def compose(a, b):
        return tuple(a[b[i]] for i in range(9))

    group = (tuple(range(9)), p, r, compose(p, r), compose(r, p), compose(p, compose(r, p)))
    signs = (1, -1, -1, 1, 1, -1)
    w = S.word((0, 0))
    val = S.R.zero
    tri = orders()[0]
    for g, sg in zip(group, signs, strict=True):
        t = tuple(g[i] for i in tri)
        orient = (-1) ** sum(ASS[t[i]] > ASS[t[j]] for i in range(3) for j in range(i + 1, 3))
        v = [S.fs[i] for i in t]
        v3 = S.wedge(*v)
        a = S.cv(orient) * S.dot(S.Cs, v3)
        c = S.cv(orient) * S.dot(S.C, v3) if mixed else a
        b = S.cv(orient) * S.dot(S.Cs, S.wedge(S.mv(w, v[0]), *v[1:]))
        val += S.cv(sg) * S.mul(S.mul(c, c), S.mul(a, b))
    return val


def run():
    data, args, W9 = model()
    A, B, fs, H, _ = data
    G, Q, J = args[-3:]
    path = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    seed = json.loads(path.read_text())
    R0, _ = ring("q", K)

    def decode(v):
        return R0.from_dict(
            {(int(j),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for j, b in v.items()}
        )

    m0 = decode(seed["modulus"])
    ds = [[R0(K.from_sympy(x)) for x in args[0]], [decode(x) for x in seed["d2"]]]
    extend(data, args, R0, ds, 4, W9, modulus=m0)
    D1, D2, D3 = ds[:3]
    R, _, *us = ring(",".join(["q", *(f"x{i}" for i in range(72))]), K)

    def lift(v):
        return R.from_dict({(k[0], *(0,) * 72): c for k, c in v.items()})

    m = lift(m0)
    S = Series(
        A, B, fs, [[lift(a) for a in v] for v in (D1, D2, D3)] + [us], 5, parameters=R, modulus=m
    )

    def gradient(W, k):
        out = [R0.zero] * 72
        for ex, x in W.get((k,), R.zero).rem(m).items():
            assert sum(ex[1:]) <= 1
            if sum(ex[1:]):
                i = ex[1:].index(1)
                out[i] += R0.from_dict({(ex[0],): x})
        return [v.rem(m0) for v in out]

    def mp(M):
        return matrix_map(M, R0)

    ward, qt = mp(G.T), mp(Q.T)
    h, j = solver(H, R0), solver(J, R0)
    jt_kernel = mp(dm(J.T).nullspace().to_Matrix())
    V = Series(A, B, fs, [D1, D2], 5, parameters=R0, modulus=m0)
    v5, v7 = V.gradient(terms5()), V.gradient(W7_REP)

    def response(a, b, n):
        T = Series(A, B, fs, [D1, D2, a, b], 5, parameters=R0, modulus=m0)
        g5, g7 = T.gradient(terms5()), T.gradient(W7_REP)
        jets = (coeff(T, g5, n), coeff(V, v5, n), coeff(T, g7, n - 2), coeff(V, v7, n - 2))
        return [(u - v + w - x).rem(m0) for u, v, w, x in zip(*jets, strict=True)]

    results = []
    for mixed in (False, True):
        W = orbit(S, mixed=mixed)
        g0, g1 = gradient(W, 4), gradient(W, 5)
        assert not any(ward(g0)) and not any(jt_kernel(qt(g0)))
        a = mp(Q)(j([-x for x in qt(g0)]))
        a4 = response(a, [R0.zero] * 72, 4)
        b = h([-(x + y).rem(m0) for x, y in zip(a4, g0, strict=True)])
        a5 = response(a, b, 5)
        raw = [(x + y).rem(m0) for x, y in zip(a5, g1, strict=True)]
        assert not any(ward(raw))
        result = jt_kernel(qt(raw))
        assert [i for i, x in enumerate(result) if x] == [0, 1, 2, 7, 8, 9, 10]
        assert all(not x or set(x) == {(0,)} for x in result)
        results.append(result)
    sample = -sp.Rational(3831017031878400, 271818611107) + sp.Rational(
        550777442342400, 271818611107
    ) * sp.sqrt(-3)
    assert all(r[0] == R0(K.from_sympy(sample)) for r in results)
    minor = results[0][0] * results[1][1] - results[1][0] * results[0][1]
    assert minor
    print(
        "Nonzero two-row F19 response minor at both roots:", K.to_sympy(minor.const()), flush=True
    )

    # Homogeneous late d12 shifts have the same low response as d2 shifts,
    # translated by ten powers of t; verify it on the full affine chart.
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    R2, _, *zs = ring(",".join(["q", *(f"z{i}" for i in range(N.cols))]), K)

    def embed(v):
        return R2.from_dict({(k[0], *(0,) * N.cols): x for k, x in v.items()})

    z0 = matrix_map(N, R2)(zs)
    affine = [[embed(v) for v in D1], [embed(v) + u for v, u in zip(D2, z0, strict=True)]]
    extend(data, args, R2, affine, 5, W9, modulus=embed(m0))
    print(f"All {N.cols} late d12 directions pass the homogeneous neutral equations", flush=True)


if __name__ == "__main__":
    run()
