"""Adjoint transfer for first-jet neutral W18 compatibility, on the F18 prefix."""

import json
from pathlib import Path

import sympy as sp
from opus_b46_su9_star_f9 import W7_REP
from opus_b46_su9_star_f10_d2 import K, coeff, matrix_map, ring
from opus_b46_su9_star_f12_channels import model
from opus_b46_su9_star_quadratic import dm, simp
from opus_b46_su9_star_series import Series, terms5


def rightinv(M):
    _, cols = dm(M).rref()
    B = M[:, list(cols)]
    _, rows = dm(B.T).rref()
    out = sp.zeros(M.cols, M.rows)
    inv = dm(B[list(rows), :]).inv().to_Matrix()
    for i, c in enumerate(cols):
        for j, r in enumerate(rows):
            out[c, r] = inv[i, j]
    assert not any(simp(M * out * M - M))
    return out


SEED = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"


def transfer(seed=SEED):
    data, args, _ = model()
    A, B, fs, H, _ = data
    _, Q, J = args[-3:]
    P = dm(J.T).nullspace().to_Matrix() * Q.T
    PD, QD = dm(P), dm(Q)
    sz = 72
    js = json.loads(seed.read_text())

    def evaluate(U, full):
        dim = U.cols
        R, q, *xs = ring(",".join(["q", *(f"x{i}" for i in range(dim))]), K)

        def lift(v):
            return R.from_dict(
                {
                    (int(i), *(0,) * dim): K([sp.QQ.convert(sp.Rational(a)) for a in b])
                    for i, b in v.items()
                }
            )

        d1 = [R(K.from_sympy(a)) for a in args[0]]
        d2 = [lift(v) for v in js["d2"]]
        assert all(not x or x.degree(0) <= 1 for x in d2)
        Ux = matrix_map(U, R)(xs)
        S = Series(
            A, B, fs, [d1, d2 if full else [R.zero] * sz, Ux], 5 if full else 4, parameters=R
        )
        g = S.gradient(terms5())

        def derivative(ps, k):
            M = sp.zeros(sz, dim)
            for i, p in enumerate(ps):
                for ix, v in p.items():
                    if sum(ix[1:]) == 1 and ix[0] == k:
                        M[i, ix[1:].index(1)] = K.to_sympy(v)
            return dm(M)

        assert derivative(coeff(S, g, 3), 0) == dm(H) * dm(U)
        L = derivative(coeff(S, g, 4), 0)
        if not full:
            return L
        Z = Series(A, B, fs, [[R.zero] * sz, [R.zero] * sz, Ux], 3, parameters=R)
        h = Z.gradient(W7_REP)
        M0 = derivative(coeff(S, g, 5), 0) + derivative(coeff(Z, h, 3), 0)
        M1 = derivative(coeff(S, g, 5), 1)
        return L, M0, M1

    print("Projected Hessian contractions start", flush=True)
    LP, MP0, MP1 = (x.transpose() for x in evaluate(P.T, True))
    print("Projected gradients computed", flush=True)
    JI, HI = rightinv(J), dm(rightinv(H))
    _, active = dm(J).rref()
    A0 = -Q[:, list(active)]
    A0D = dm(A0)
    AR = dm(JI[list(active), :]) * QD.transpose()
    LA0 = evaluate(A0, False)
    assert QD.transpose() * LA0 == -dm(J[:, list(active)])
    V = LP * HI
    C0 = (MP0 * A0D - V * LA0) * AR - V
    C1 = MP1 * A0D * AR
    print("transfer shapes", PD.shape, C0.shape, C1.shape, "q-rank", C1.rank(), flush=True)
    return data, args, (PD.to_Matrix(), C0.to_Matrix(), C1.to_Matrix())


def series(data, args, T):
    R, q, *xs = ring(",".join(["q", *(f"x{i}" for i in range(16))]), K)
    P, C0, C1 = T
    a = [R(K.from_sympy(d)) + x for d, x in zip(args[0], matrix_map(P.T, R)(xs), strict=True)]
    b = [x + q * y for x, y in zip(matrix_map(C0.T, R)(xs), matrix_map(C1.T, R)(xs), strict=True)]

    class Lin(Series):
        def mul(self, a, b):
            out = {}
            for (i,), x in a.items():
                for (j,), y in b.items():
                    if i + j > self.n:
                        continue
                    if i == 0:
                        v = y * x.const()
                    elif j == 0:
                        v = x * y.const()
                    else:
                        xc, yc = x.const(), y.const()
                        v = x * yc + y * xc - R(xc * yc)
                    k = (i + j,)
                    out[k] = out.get(k, R.zero) + v
            return self.R.from_dict({k: x for k, x in out.items() if x})

    S = Lin(*data[:3], [a, b], 2, parameters=R)
    return S, R, q
