"""F12 on the affine d3 chart at fixed d1,d2 and tuned W9."""

from opus_b46_su9_star_f10_d2 import K, coeff, extend, matrix_map, ring, solver
from opus_b46_su9_star_f12_channels import (
    FIBRES,
    Series,
    dressed_wedge,
    exterior_frame,
    point,
    q6,
    short,
    simp,
    source,
    spectator_triads,
    sumw,
    terms5,
    w6_rows,
    words3,
)
from opus_b46_su9_star_quadratic import dm


def d3_family(data, args, W9, point0):
    A, B, fs, H, _ = data
    _, Q, J = args[-3:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    R, *y = ring(",".join(f"y{i}" for i in range(N.cols)), K)
    assert N.cols == 16
    ds = [[R(K.from_sympy(x)) for x in v] for v in point0[:4]]
    dv = matrix_map(N, R)(y)

    def quadratic(u):
        S = Series(A, B, fs, [u], 2, parameters=R)
        return coeff(S, S.gradient(terms5()), 2)

    oldq = quadratic(ds[0])
    newq = quadratic(dv)
    cross = quadratic([a + b for a, b in zip(ds[0], dv, strict=True)])
    delta4 = solver(H, R)([a + b - c for a, b, c in zip(oldq, newq, cross, strict=True)])
    ds[2] = [a + b for a, b in zip(ds[2], dv, strict=True)]
    ds[3] = [a + b for a, b in zip(ds[3], delta4, strict=True)]
    extend(data, args, R, ds, 7, W9)

    S = Series(A, B, fs, ds[:5], 6, parameters=R)
    w = w6_rows(S)
    base = Series(A, B, fs, point0[:5], 6)
    expected = base.extract(w6_rows(base), 6)
    assert all(expected[:18]) and not any(expected[18:])
    assert not any(v for n in range(6) for v in coeff(S, w, n))
    assert coeff(S, w, 6) == [R(K.from_sympy(v)) for v in expected]

    # The only higher channels that see the varied d3/d4 at F12:
    # W8 and the heavy sources Q5,Q6, all at the fourth jet.
    _, L = exterior_frame(A)
    P = matrix_map(L.inv()[2:, :], R)
    U = Series(A, B, fs, ds[:4], 4, parameters=R)
    Q5 = sumw(
        [[U.cv(c) * v for v in dressed_wedge(U, t, w)] for t, w, s, c in terms5() if s == "s"]
    )
    for n in range(5):
        assert not any(P(coeff(U, Q5, n)))
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for v in q6(U, mono, ts):
            for n in range(5):
                assert not any(P(coeff(U, v, n)))
        for w in [*words3(), *short(), ((), (), ())]:
            v = source(U, ts, w, mono)
            out = [U.dot(c, v) for c in (U.C, U.Cs)]
            for n in range(5):
                assert not any(coeff(U, out, n))
    print(
        "F12 neutral and all changed spectator channels checked across 16 d3 directions", flush=True
    )


if __name__ == "__main__":
    d3_family(*point())
