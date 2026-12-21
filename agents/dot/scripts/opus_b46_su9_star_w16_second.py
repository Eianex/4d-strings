"""Two independent W16 hub responses to the F18 neutral equations."""

import json
from pathlib import Path

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f9 import W7_REP
from opus_b46_su9_star_f10_d2 import K, coeff, matrix_map, ring, solver
from opus_b46_su9_star_f12_channels import w6_rows
from opus_b46_su9_star_quadratic import certificate, dm
from opus_b46_su9_star_series import Series, terms5
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_star_w16_neutral import q5


def gradients(data, R0, m0, D1, D2):
    """Mark a variation by t³ x; read the linear coefficients at t³,t⁴,t⁵."""
    R, _, *variables = ring(",".join(["q", *(f"x{i}" for i in range(72))]), K)

    def put(v):
        return R.from_dict({(k[0], *(0,) * 72): c for k, c in v.items()})

    m = put(m0)
    T = Series(
        *data[:3],
        [[put(t) for t in D1], [put(t) for t in D2], variables],
        5,
        parameters=R,
        modulus=m,
    )

    def i_of(C):
        # Ordered triples have distinct rectas. Weight each by the
        # background volume sign, so the sum over its S3 orbit is invariant.
        z = T.R.zero
        for t in orders():
            s = (-1) ** sum(ASS[t[i]] > ASS[t[j]] for i in range(3) for j in range(i + 1, 3))
            z += T.cv(sp.Rational(s, 6)) * T.dot(C, T.wedge(*(T.fs[f] for f in t)))
        return T.tr(z)

    It = i_of(T.C)
    Is = i_of(T.Cs)
    G = T.mv(T.Ai, q5(T, "s"))
    sq = T.mul(Is, Is)
    basis = {
        "base": T.mul(T.dot(T.C, G), T.mul(sq, Is)),
        "difference": T.mul(sq, T.mul(T.dot(T.Cs, G), It) - T.mul(T.dot(T.C, G), Is)),
    }
    out = {}
    for name, p in basis.items():
        vals = []
        for k in (3, 4, 5):
            outk = [R0.zero for _ in range(72)]
            for ex, a in p.get((k,), R.zero).rem(m).items():
                assert sum(ex[1:]) <= 1
                if sum(ex[1:]):
                    i = ex[1:].index(1)
                    outk[i] += R0.from_dict({(ex[0],): a})
            vals.append([u.rem(m0) for u in outk])
        out[name] = vals
    return out


def response(data, args, R, m, D1, D2, name, gs):
    A, B, fs, H, _ = data
    G, Q, J = args[-3:]
    ward = matrix_map(G.T, R)
    qt = matrix_map(Q.T, R)
    h = solver(H, R)
    j = solver(J, R)
    q = matrix_map(Q, R)
    null_j = matrix_map(dm(J.T).nullspace().to_Matrix(), R)
    g0, g1, g2 = gs
    nz = [sum(bool(v) for v in g) for g in gs]
    assert nz == {"base": [27, 36, 54], "difference": [0, 0, 33]}[name]
    print(name, "nonzero gradient rows", nz, flush=True)

    def old(a, b):
        # Shift the whole linearized calculation by eight degrees:
        # d11 becomes t³ a and d12 becomes t⁴ b, with no quadratic
        # contribution from these two perturbations through t⁵.
        T = Series(A, B, fs, [D1, D2, a, b], 5, parameters=R, modulus=m)
        V = Series(A, B, fs, [D1, D2], 5, parameters=R, modulus=m)
        g5, h5 = T.gradient(terms5()), V.gradient(terms5())
        g7, h7 = T.gradient(W7_REP), V.gradient(W7_REP)
        return [
            [
                (a - b + c - d).rem(m)
                for a, b, c, d in zip(
                    coeff(T, g5, n),
                    coeff(V, h5, n),
                    coeff(T, g7, n - 2),
                    coeff(V, h7, n - 2),
                    strict=True,
                )
            ]
            for n in (4, 5)
        ]

    zero = [R.zero] * 72
    a = h([-x for x in g0])
    d4, _ = old(a, zero)
    b1 = [(x + y).rem(m) for x, y in zip(d4, g1, strict=True)]
    assert not any(ward(b1)) and not any(null_j(qt(b1)))
    a = [x + y for x, y in zip(a, q(j([-x for x in qt(b1)])), strict=True)]
    d4, _ = old(a, zero)
    b = h([-(x + y).rem(m) for x, y in zip(d4, g1, strict=True)])
    _, d5 = old(a, b)
    b2 = [(x + y).rem(m) for x, y in zip(d5, g2, strict=True)]
    assert not any(ward(b2)) and not any(null_j(qt(b2)))
    b = [x + y for x, y in zip(b, q(j([-x for x in qt(b2)])), strict=True)]
    _, d5 = old(a, b)
    h([-(x + y).rem(m) for x, y in zip(d5, g2, strict=True)])
    print(name, "neutral repair through F18 verified", flush=True)

    def raw_quadratic(u):
        S = Series(A, B, fs, [u], 2, parameters=R, modulus=m)
        return coeff(S, w6_rows(S), 2)

    rho = [
        (x - y - z).rem(m)
        for x, y, z in zip(
            raw_quadratic([x + y for x, y in zip(D1, a, strict=True)]),
            raw_quadratic(D1),
            raw_quadratic(a),
            strict=True,
        )
    ]
    assert not any(rho)
    print(name, "shifted W6 at t^12 nonzero rows", [i for i, x in enumerate(rho) if x], flush=True)
    return rho


def main():
    data = unequal_hessian()
    args = certificate(*data)
    seed = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    payload = json.loads(seed.read_text())
    R, _ = ring("q", K)

    def decode(v):
        return R.from_dict(
            {(int(j),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for j, b in v.items()}
        )

    m = decode(payload["modulus"])
    D1 = [R(K.from_sympy(a)) for a in args[0]]
    D2 = [decode(a) for a in payload["d2"]]
    for name, g in gradients(data, R, m, D1, D2).items():
        response(data, args, R, m, D1, D2, name, g)


if __name__ == "__main__":
    main()
