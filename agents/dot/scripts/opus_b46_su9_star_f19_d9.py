"""Late neutral/W6 repairs and all-word formal F19–F22 checks."""

import argparse
import json
from itertools import product
from pathlib import Path

import sympy as sp
from opus_b46_su9_star_all_flavors import FIBRES
from opus_b46_su9_star_f9 import spectator_triads
from opus_b46_su9_star_f10_d2 import K, coeff, extend, matrix_map, ring, solver
from opus_b46_su9_star_f12_channels import model
from opus_b46_su9_star_f15_d5 import d2_response, from_fixture
from opus_b46_su9_star_f15_higher import exterior_frame, short_struct, structural_long
from opus_b46_su9_star_f17_d7 import PIVOTS
from opus_b46_su9_star_f18_d8 import encode, rows6
from opus_b46_su9_star_quadratic import dm, simp
from opus_b46_su9_star_series import Series
from opus_b46_su9_star_w7_flat import orders


def promote(seed, output=None, *, target=19):
    data, args, W9 = model()
    js = json.loads(seed.read_text())
    # The affine d2 response is constant; use the reference at q=0
    # rather than rebuilding the original validated reference branch.
    ref2 = sp.Matrix(
        [
            K.to_sympy(K([sp.QQ.convert(sp.Rational(a)) for a in v.get("0", ["0"])]))
            for v in js["d2"]
        ]
    )
    cal = (data, args, W9, (args[0], ref2))
    _, R, ds, m = from_fixture(
        seed, order=target - 1, calibration=cal, stop=15 if target == 22 else None
    )
    N, D = d2_response(cal, PIVOTS)
    k, n = target - 10, target - 6
    b = rows6(data, R, ds, m, n)
    assert not any(v for r in b[:-1] for v in r)
    assert [i for i, v in enumerate(b[-1]) if v] == list(range(18))
    y = solver(D, R)([-x for x in b[-1]])
    print(f"The 18 unrepaired U rows are in the same rank-four d{k} image", flush=True)
    js[f"free_d{k}"] = {str(i): encode(x) for i, x in zip(PIVOTS, y, strict=True) if x}
    ds = ds[:k]
    ds[-1] = [a + b for a, b in zip(ds[-1], matrix_map(N, R)(y), strict=True)]
    extend(data, args, R, ds, k + 5, W9, modulus=m)
    assert not any(v for r in rows6(data, R, ds, m, n) for v in r)
    print(f"Neutral t^{k + 5} and all W6 through t^{n} verified", flush=True)
    if output is not None:
        output.write_text(json.dumps(js, separators=(",", ":")) + chr(10))
    return data, R, ds, m


def tangent(data, args):
    """These four late shifts cannot change any all-word W10 certificate."""
    A, B, fs = data[:3]
    Q, J = args[-2:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    R, *v = ring(",".join(f"x{i}" for i in range(len(PIVOTS))), K)
    S = Series(A, B, fs, [matrix_map(N[:, list(PIVOTS)], R)(v)], 1, parameters=R)
    H, L = exterior_frame(A)
    h, hi = S.mat(H), S.mat(H.inv())

    def zero(x):
        return not any(x.values())

    for X in (S.A, S.B):
        M = S.mm(S.mm(hi, X), h)
        assert all(zero(M[i][j]) for i, j in product((2, 3), (0, 1)))
        assert all(zero(x) for x in (M[2][3], M[3][2], M[3][3] - M[2][2]))
    for C in (S.C, S.Cs):
        assert all(zero(x) for x in S.mm([C], S.mat(L[:, :2]))[0])
    f = [S.mv(hi, x) for x in S.fs]
    for i, t0 in [(0, None), *FIBRES.items()]:
        if t0 is None:
            ts = orders()
        else:
            mono = i in (2, 5, 8)
            ts = spectator_triads(i, t0)
            if not mono:
                ts = [*ts, *[(t[1], t[0], t[2]) for t in ts]]
        for k, u in product(range(3), range(4)):
            j, a = [z for z in range(3) if z != k]
            x = sum(
                (
                    S.mul(
                        f[t[k]][u],
                        S.mul(f[t[j]][2], f[t[a]][3]) - S.mul(f[t[j]][3], f[t[a]][2]),
                    )
                    for t in ts
                ),
                S.R.zero,
            )
            assert not any(coeff(S, [x], 1)), (i, k, u)
    print(
        "All four d9 directions preserve the W10 flag and alternating tensors to first order",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", choices=("raw", "tangent", "long", "short", "all"), default="raw"
    )
    parser.add_argument("--write-fixture", type=Path)
    parser.add_argument("--order", type=int, choices=(19, 20, 21, 22), default=19)
    opt = parser.parse_args()
    file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    if opt.check == "raw":
        promote(file, opt.write_fixture, target=opt.order)
    elif opt.check == "tangent":
        data, args, _ = model()
        tangent(data, args)
    elif opt.check == "long":
        jet = opt.order - 12
        vals = from_fixture(file, order=opt.order - 2, stop=jet + 1)
        structural_long(*vals, opt.order)
    else:
        stop = opt.order - 7 if opt.check == "short" else None
        vals = from_fixture(file, order=opt.order, stop=stop)
        short_struct(*vals, opt.order)
        print(f"Verified F{opt.order} short sources and endpoints", flush=True)


if __name__ == "__main__":
    main()
