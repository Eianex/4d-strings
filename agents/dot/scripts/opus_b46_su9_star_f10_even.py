"""Even-jet λ=0 branch: all spectator F10 sources are zero."""

from itertools import product

import sympy as sp
from opus_b46_su9_star_all_flavors import FIBRES
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import variations
from opus_b46_su9_star_f9 import dressed_wedge, spectator_triads, sumw
from opus_b46_su9_star_f9_heavy_general import qjet
from opus_b46_su9_star_f9_spectator_general import exterior_frame, shifts
from opus_b46_su9_star_f10_reference import source, verify_spectators
from opus_b46_su9_star_quadratic import certificate, simp
from opus_b46_su9_star_series import Series
from opus_b46_su9_star_w7_flat import words3


def check_w6(s, projection, direction, vector=False):
    for i, tt in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, tt)
        for k in (0, 1):
            cs = (k != 0) if mono else (k == 0)
            if mono:
                vv = [
                    dressed_wedge(s, ts[0], tuple((k,) if j == n else () for n in range(3)))
                    for j in range(3)
                ]
            else:
                vec = []
                for t in ts:
                    x = dressed_wedge(s, t, ((k,), (), ()))
                    y = dressed_wedge(s, t, ((), (k,), ()))
                    vec.append([a - b for a, b in zip(x, y, strict=True)])
                vv = [sumw(vec)]
            for j, x in enumerate(vv):
                assert not s.dot(s.Cs if cs else s.C, x), (direction, i, k, j, "W6")
                if vector:
                    assert not any(simp(projection * s.extract(x, 1))), (direction, i, k, j, "Q6")


def run(data, args, var):
    A, B, fs, *_ = data
    V = shifts(A, args[-2], var).row_join(args[0])
    _, L = exterior_frame(A)
    pr = L.inv()[2:, :]
    low = [((), (), ())]
    low.extend(
        tuple((k,) if z == j else () for z in range(3)) for k, j in product(range(2), range(3))
    )
    for j in range(V.cols):
        S = Series(A, B, fs, [V[:, j]], 1)
        q, _ = qjet(data, [V[:, j]], 1)
        assert not any(simp(pr * q)), ("Q5", j)
        check_w6(S, pr, j, vector=True)
        for i, tt in FIBRES.items():
            mono = i in (2, 5, 8)
            ts = spectator_triads(i, tt)
            for w in [*words3(), *low]:
                x = source(S, ts, w, mono)
                assert not S.dot(S.C, x) and not S.dot(S.Cs, x), ("W8", j, i, w)
        print("even λ=0 F10 linear direction", j, flush=True)
    for i in range(V.cols):
        for j in range(i, V.cols):
            t = V[:, i] if i == j else V[:, i] + V[:, j]
            check_w6(Series(A, B, fs, [t], 2), pr, (i, j))
    # W10 and Q8 leading tests only depend on the unchanged background.
    verify_spectators(A, B, fs, [sp.zeros(72, 1)] * 4)
    print("λ=0: six linear directions, 21 quadratic coefficient controls pass F10", flush=True)


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    run(data, args, variations(*data, *args))
