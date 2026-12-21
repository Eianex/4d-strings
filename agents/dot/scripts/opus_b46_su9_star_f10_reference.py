"""F10 on the formal reference trajectory (W7=g0, W9 neutral zero)."""

from itertools import product

import sympy as sp
from opus_b46_su9_star_all_flavors import FIBRES
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_f9 import W7_REP, dressed_wedge, spectator_triads, sumw
from opus_b46_su9_star_f9_spectator_general import exterior_frame
from opus_b46_su9_star_quadratic import certificate, dm, simp, solve
from opus_b46_su9_star_series import Series, terms5
from opus_b46_su9_star_w7_flat import words3


def full_neutral(data, ds, order):
    S = Series(*data[:3], ds, order)
    g5 = S.extract(S.gradient(terms5()), order)
    g7 = S.extract(S.gradient(W7_REP), order - 2) if order >= 2 else sp.zeros(72, 1)
    return g5 + g7


def lift(data, args, ds):
    A, B, fs, H, null = data
    _, _, _, _, G, Q, J = args
    n = len(ds) + 1  # ds runs from d1 through d_{n-1}
    src = simp(full_neutral(data, ds, n))
    assert (dm(G.T) * dm(src)).is_zero_matrix
    fix = simp(Q * solve(J, -simp(Q.T * src)))
    assert (dm(H) * dm(fix)).is_zero_matrix
    dd = list(ds)
    dd[-1] += fix
    res = simp(full_neutral(data, dd, n))
    assert (dm(null) * dm(res)).is_zero_matrix
    dnew = solve(H, -res)
    dd.append(dnew)
    print("neutral repair degree", n, "nonzero shifts", len(fix.values()), len(dnew.values()))
    return dd


def source(s, ts, w, mono):
    vv = [dressed_wedge(s, t, w) for t in ts]
    if not mono:
        vv.extend(dressed_wedge(s, (t[1], t[0], t[2]), w) for t in ts)
    return sumw(vv)


def verify_spectators(A, B, fs, ds):
    S = Series(A, B, fs, ds[:4], 4)
    T = Series(A, B, fs, ds[:2], 2)
    U = Series(A, B, fs, [], 0)
    _, L = exterior_frame(A)
    det_projection = L.inv()[2:, :]
    n6 = n8 = n10 = 0
    low = [((), (), ())]
    low.extend(
        tuple((k,) if i == j else () for i in range(3)) for j, k in product(range(3), (0, 1))
    )
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for k in (0, 1):
            cs = (k != 0) if mono else (k == 0)
            sides = []
            if mono:
                for j in range(3):
                    w = tuple((k,) if j == n else () for n in range(3))
                    sides.append(dressed_wedge(S, ts[0], w))
            else:
                vv = []
                for t in ts:
                    a = dressed_wedge(S, t, ((k,), (), ()))
                    b = dressed_wedge(S, t, ((), (k,), ()))
                    vv.append([x - y for x, y in zip(a, b, strict=True)])
                sides.append(sumw(vv))
            for vec in sides:
                assert not S.dot(S.Cs if cs else S.C, vec)
                assert not any(S.extract(vec, 0)) and not any(S.extract(vec, 1))
                assert not any(det_projection * S.extract(vec, 2))
                n6 += 1
        for w in [*words3(), *low]:
            vec = source(T, ts, w, mono)
            assert not T.dot(T.C, vec) and not T.dot(T.Cs, vec)
            assert not any(det_projection * T.extract(vec, 0))
            n8 += 2
        # A and B differ just by a sign at leading order; account
        # for every distribution, including word lengths left by traces.
        for n in range(6):
            for i0 in range(n + 1):
                for i1 in range(n + 1 - i0):
                    w = ((0,) * i0, (0,) * i1, (0,) * (n - i0 - i1))
                    assert not U.dot(U.C, source(U, ts, w, mono))
                    n10 += 1
    assert (n6, n8, n10) == (30, 1566, 504)
    print("F10 spectator controls: W6 fourth, W8 second, Q6/Q8 and W10 leading jets vanish")


def run(data, args, D2, D3):
    d = args[0]
    ds = lift(data, args, [d, D2, D3])
    ds = lift(data, args, ds)
    S = Series(*data[:3], ds, 5)
    F5 = S.gradient(terms5())
    F7 = S.gradient(W7_REP)
    for k in range(6):
        res = S.extract(F5, k)
        if k >= 2:
            res += S.extract(F7, k - 2)
        assert not any(simp(res))
    verify_spectators(*data[:3], ds)
    print("reference F10 complete with neutral W9 zero")


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    D2, D3 = representative(*data, *args)
    run(data, args, D2, D3)
