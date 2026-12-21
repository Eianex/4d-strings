"""Third neutral jet of minimum W16 hub reps and both Q5 leaves."""

import json
from itertools import product

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_star_f9 import W7_REP
from opus_b46_su9_star_f10_d2 import K, coeff, extend, matrix_map, ring, solver
from opus_b46_su9_star_f12_channels import model
from opus_b46_su9_star_f15_higher import exterior_frame, fast_wedge
from opus_b46_su9_star_quadratic import dm
from opus_b46_su9_star_series import Series, terms5
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_star_w16_neutral import q5
from opus_b46_su9_star_w18_transfer import SEED


def run(seed=SEED):
    data, args, W9 = model()
    A, B, fs, H, _ = data
    G, Q, J = args[-3:]
    R0, _ = ring("q", K)

    def decode(v):
        return R0.from_dict(
            {(int(i),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for i, b in v.items()}
        )

    js = json.loads(seed.read_text())
    m0 = decode(js["modulus"])
    ds = [[R0(K.from_sympy(x)) for x in args[0]], [decode(x) for x in js["d2"]]]
    extend(data, args, R0, ds, 4, W9, modulus=m0)
    D1, D2, D3 = ds[:3]
    R, _, *xs = ring(",".join(["q", *(f"x{i}" for i in range(72))]), K)

    def emb(x):
        return R.from_dict({(k[0], *(0,) * 72): v for k, v in x.items()})

    m = emb(m0)
    S = Series(
        A, B, fs, [[emb(z) for z in v] for v in (D1, D2, D3)] + [xs], 7, parameters=R, modulus=m
    )
    _, L = exterior_frame(A)
    outofN = matrix_map(L.inv()[2:, :], R0)
    sw = fast_wedge(S)
    tri = orders()

    def invariant(C):
        z = S.R.zero
        for t in tri:
            s = (-1) ** sum(ASS[t[i]] > ASS[t[j]] for i in range(3) for j in range(i + 1, 3))
            z += S.cv(sp.Rational(s, 6)) * S.dot(C, sw(((), (), ()), t))
        return S.tr(z)

    It, Is = invariant(S.C), invariant(S.Cs)
    sq = S.mul(Is, Is)
    h0 = [S.mul(x, S.mul(sq, Is)) for x in S.C]
    hv = [S.mul(y, S.mul(sq, It)) - x for x, y in zip(h0, S.Cs, strict=True)]
    print("third-jet test series built", flush=True)

    def gradient(z, k):
        v = [R0.zero] * 72
        for ix, w in z.get((k + 4,), R.zero).rem(m).items():
            assert sum(ix[1:]) <= 1
            if sum(ix[1:]):
                i = ix[1:].index(1)
                v[i] += R0.from_dict({(ix[0],): w})
        return v

    R2, _, t = ring("q,x", K)

    def lift(x):
        return R2.from_dict({(k[0], 0): v for k, v in x.items()})

    m2 = lift(m0)
    base = [[lift(z) for z in v] for v in (D1, D2, D3)]

    def old(a, b, c, n):
        ds2 = [
            base[0],
            [u + t * lift(x) for u, x in zip(base[1], a, strict=True)],
            [u + t * lift(x) for u, x in zip(base[2], b, strict=True)],
            [t * lift(x) for x in c],
        ]
        S2 = Series(A, B, fs, ds2[:n], n, parameters=R2, modulus=m2)
        U2 = Series(A, B, fs, ds2[: n - 2], n - 2, parameters=R2, modulus=m2)
        g5 = coeff(S2, S2.gradient(terms5()), n)
        g7 = coeff(U2, U2.gradient(W7_REP), n - 2)
        return [
            R0.from_dict({(k[0],): v for k, v in (a + b).rem(m2).items() if k[1] == 1})
            for a, b in zip(g5, g7, strict=True)
        ]

    def plus(u, v):
        return [(a + b).rem(m0) for a, b in zip(u, v, strict=True)]

    def neg(u):
        return [-x for x in u]

    h, j, qt, q = solver(H, R0), solver(J, R0), matrix_map(Q.T, R0), matrix_map(Q, R0)
    PX = dm(J.T).nullspace().to_Matrix() * Q.T
    assert all(
        not args[0][4 * f + j] and not any(PX[:, 4 * f + j]) for f, j in product(range(9), range(3))
    )
    for C in (S.C, S.Cs):
        v = S.mm([C], S.mat(L[:, :2]))[0]
        assert all(not z.get((k,), R.zero).const() for z, k in product(v, (0, 1)))
    P = matrix_map(PX, R0)
    ward = matrix_map(G.T, R0)
    zero = [R0.zero] * 72
    for species in ("s", "t"):
        leaf = S.mv(S.Ai, q5(S, species))
        for k in range(4):
            vals = [
                R0.from_dict({(j[0],): v for j, v in z.items() if not sum(j[1:])})
                for z in coeff(S, leaf, k)
            ]
            assert not any(outofN(vals)), (species, k)
            if k < 2:
                assert not any(vals)
        for t0, hub in enumerate((h0, hv)):
            w = S.dot(hub, leaf)
            g0, g1, g2, g3 = [gradient(w, k) for k in range(4)]
            assert not any(ward(g0))
            a = h(neg(g0))
            r1 = plus(g1, old(a, zero, zero, 3))
            a = plus(a, q(j(neg(qt(r1)))))
            b = h(neg(plus(g1, old(a, zero, zero, 3))))
            r2 = plus(g2, old(a, b, zero, 4))
            b = plus(b, q(j(neg(qt(r2)))))
            c = h(neg(plus(g2, old(a, b, zero, 4))))
            r3 = plus(g3, old(a, b, c, 5))
            assert not any(ward(r3)), (species, t0)
            obs = P(r3)
            assert not any(obs), (species, t0, obs)
            print("W16 tree, zero F19 response", species, t0, flush=True)


if __name__ == "__main__":
    run()
