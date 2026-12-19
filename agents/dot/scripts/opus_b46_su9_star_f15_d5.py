"""Remove the bare W6 F15 obstruction by varying four free d5 coordinates."""

import json
import sys
from pathlib import Path

import sympy as sp
from opus_b46_su9_star_f10_d2 import K, coeff, extend, matrix_map, ring, solver
from opus_b46_su9_star_f12_channels import Series, model, point, simp, w6_rows
from opus_b46_su9_star_f14_conic import chart, conic, quotient_lift, ring_for, w6co
from opus_b46_su9_star_quadratic import dm


def d2_response(calibration=None, columns=None):
    """Compute the translation-invariant W6 response on the whole affine d2 chart."""
    data, args, W9, ref = point() if calibration is None else calibration
    Q, J = args[-2:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    if columns is not None:
        N = N[:, list(columns)]
    R, *p = ring_for("u", N.cols)
    ds = [
        [R(K.from_sympy(a)) for a in ref[0]],
        [R(K.from_sympy(a)) + v for a, v in zip(ref[1], matrix_map(N, R)(p), strict=True)],
    ]
    extend(data, args, R, ds, 5, W9)
    for k in range(3, 6):
        assert all(v == v.const() for v in w6co(data, R, ds, k)), k
    D = sp.zeros(30, N.cols)
    for i, v in enumerate(w6co(data, R, ds, 6)):
        for k, c in v.items():
            assert sum(k) <= 1
            if any(k):
                D[i, k.index(1)] = K.to_sympy(c)
    assert dm(D).rank() == 4
    return N, D


def conic_w6_repair(data, args, W9, ds, u, image, c, N, D):
    """Solve and check the response on the entire F14 raw W6 conic."""
    R, _, _ = ring("q,v", K)

    def cv(a):
        p = sp.Poly(a, u[2], u[3], domain=K)
        return R.from_dict({k: K.from_sympy(x) for k, x in p.terms()})

    m = cv(c.as_expr())
    x = [cv(image.get(t, t)).rem(m) for t in u]
    ds = quotient_lift(ds, R, m, x)
    seed = [d.copy() for d in ds[:5]]
    extend(data, args, R, ds, 8, W9, modulus=m)
    b = [v.rem(m) for v in w6co(data, R, ds, 9)]
    assert [i for i, p in enumerate(b) if p] == list(range(18))
    y = solver(D, R)([-x for x in b])
    assert [i for i, p in enumerate(y) if p] == [1, 2, 7, 9]
    seed[-1] = [a + b for a, b in zip(seed[-1], matrix_map(N, R)(y), strict=True)]
    extend(data, args, R, seed, 8, W9, modulus=m)
    assert not any(v.rem(m) for v in w6co(data, R, seed, 9))
    print("All 30 W6 sources vanish at F15 after the d5 shift on the whole conic", flush=True)
    return R, seed, m, y


def at_two_roots(data, args, W9, ds, m, stop=10):
    """At v=0 test the neutral repair and all earlier W6 jets at both roots."""
    R, _ = ring("q", K)

    def restrict(p):
        return R.from_dict({k[:1]: a for k, a in p.items() if not k[1]})

    mod = restrict(m)
    jets = [[restrict(d) for d in v] for v in ds]
    extend(data, args, R, jets, stop, W9, modulus=mod)
    verify_w6(data, R, jets, mod)
    print("Neutral F15 and every W6 jet pass at both quadratic roots", flush=True)
    return R, jets, mod


def verify_w6(data, R, jets, mod, last=9):
    S = Series(*data[:3], jets[: last - 1], last, parameters=R, modulus=mod)
    w = w6_rows(S)
    for k in range(last + 1):
        assert not any(v.rem(mod) for v in coeff(S, w, k)), k


def from_fixture(path, *, order=15, calibration=None, stop=None):
    """Regenerate the two-root witness from d2 and the compact free-jet coordinates."""
    if calibration is None:
        data, args, W9 = model()
        ref = (args[0],)
    else:
        data, args, W9, ref = calibration
    payload = json.loads(path.read_text())
    R, _ = ring("q", K)

    def decode(v):
        return R.from_dict(
            {(int(j),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for j, b in v.items()}
        )

    m = decode(payload["modulus"])
    d2 = [decode(v) for v in payload["d2"]]
    assert len(d2) == len(ref[0]) and m.degree() == 2 and m.LC == K.one
    Q, J = args[-2:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    delta = matrix_map(N, R)
    jets = [[R(K.from_sympy(v)) for v in ref[0]], d2]
    extend(data, args, R, jets, 5, W9, modulus=m)
    for k in range(5, order - 9):
        x = [decode(payload[f"free_d{k}"].get(str(j), {})) for j in range(N.cols)]
        jets[-1] = [a + b for a, b in zip(jets[-1], delta(x), strict=True)]
        extend(data, args, R, jets, k + 1, W9, modulus=m)
    target = order - 5 if stop is None else stop
    assert target >= len(jets)
    extend(data, args, R, jets, target, W9, modulus=m)
    if stop is None:
        verify_w6(data, R, jets, m, last=order - 6)
        print(f"Exact fixture: neutral F{order} and every W6 jet pass", flush=True)
    else:
        print(f"Exact fixture: neutral prefix through t^{target}", flush=True)
    return data, R, jets, m


def promote_w6(data, args, W9, R, jets, m, N, D):
    """F16 bare W6 check, now opening the free d6 instead of d5."""
    r = [p.rem(m) for p in w6co(data, R, jets, 10)]
    assert [i for i, p in enumerate(r) if p] == list(range(18))
    y = solver(D, R)([-x for x in r])
    assert [i for i, p in enumerate(y) if p] == [1, 2, 7, 9]
    ds = [x.copy() for x in jets[:6]]
    ds[-1] = [a + b for a, b in zip(ds[-1], matrix_map(N, R)(y), strict=True)]
    extend(data, args, R, ds, 11, W9, modulus=m)
    verify_w6(data, R, ds, m, last=10)
    print("Neutral F16 and every W6 jet pass after the d6 shift at both roots", flush=True)
    return ds


if __name__ == "__main__":
    order = 16 if "--next" in sys.argv else 15
    if "--fixture" in sys.argv:
        file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
        data, R, ds, m = from_fixture(file, order=order)
    else:
        data, args, W9, R, ds = chart()
        u, fixed, c = conic(w6co(data, R, ds, 8), generic=True)
        N, D = d2_response()
        R, ds, m, _ = conic_w6_repair(data, args, W9, ds, u, fixed, c, N, D)
        if "--raw-only" in sys.argv:
            raise SystemExit(0)
        R, ds, m = at_two_roots(data, args, W9, ds, m)
        if order == 16:
            ds = promote_w6(data, args, W9, R, ds, m, N, D)
    if "--full" in sys.argv:
        from opus_b46_su9_star_f15_higher import (
            long_direct,
            long_maps,
            short_rows,
            threshold_leaves,
        )

        short_rows(data, R, ds, m, order)
        long_maps(data, R, ds, m, order)
        long_direct(data, R, ds, m, order)
        threshold_leaves(data)
