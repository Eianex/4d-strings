"""Exact integrand and boundary data for the remaining R474 coefficient a."""

from itertools import combinations

from astra20_subtracted_sphere import (
    A,
    T,
    current_a2,
    current_d4,
    full_singlets,
    left_norms,
    packet_signs,
    projected_reps,
    right_screen,
    sp,
)

OPS = (8, 10, 31, 51, 54, 65)


def check_spectrum(y, spec):
    model, *_ = A._model()
    v = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    signs = packet_signs(
        v,
        OPS,
        OPS[:3],
        projected_reps(model, both=True),
        right_screen(model, v, witnesses=True),
        {tuple(x) for x in current_a2()},
        {tuple(x) for x in current_d4()},
    )
    lft = sp.Matrix([v[i][0] for i in OPS]) / T.SCALE
    gl = lft * sp.Matrix(T.LF.tolist()) * lft.T
    assert gl * sp.ones(6, 1) == sp.zeros(6, 1) and list(gl.diagonal()) == [2] * 6
    assert [
        gl[i, j] for i, j in ((4, 2), (4, 0), (4, 5), (3, 2), (3, 0), (3, 5), (5, 2), (5, 0))
    ] == [sp.Rational(k, 6) for k in (-10, 1, 2, 2, -5, -4, -2, -4)]
    assert gl[3, 4] == 0
    edges = list(combinations(range(6), 2))
    ll = tuple(gl[i, j] for i, j in edges)
    assert [(cut, q) for cut, q in left_norms(v, OPS) if q <= 2] == [
        ((31, 54), sp.Rational(2, 3)),
        ((8, 31, 54), sp.Rational(5, 3)),
        ((8, 51, 65), sp.Rational(5, 3)),
    ]
    cutdata = []
    total = 0
    x, y0, z, M = sp.symbols("x y z M")
    # x=54, y=51, z=65; 8=1, 10=infinity, 31=0.
    coords = (1, M, 0, y0, x, z)
    for rr, phase in signs.items():
        delta = [
            (i, j, new - old) for (i, j), old, new in zip(edges, ll, rr, strict=True) if new != old
        ]
        assert all(q.is_integer for _, _, q in delta)
        assert all(sum(q for i, j, q in delta if k in (i, j)) == 0 for k in range(6))
        # Work with exact rational functions and then take the gauge limit.
        rat = sp.prod((coords[i] - coords[j]) ** q for i, j, q in delta)
        total += phase * sp.limit(rat, M, sp.oo)
        both = dict(zip(edges, (a + b for a, b in zip(ll, rr, strict=True)), strict=True))
        margins = [
            (
                tuple(OPS[i] for i in cut),
                2 * (len(cut) - 1) + sum(both[i, j] for i, j in combinations(cut, 2)),
            )
            for n in (2, 3)
            for cut in combinations(range(6), n)
            if n == 2 or 0 in cut
        ]
        cutdata.append([(cut, m) for cut, m in margins if m <= 0])
    assert sorted(cutdata) == [[], [((31, 54), sp.Rational(-1, 3))]]
    expected = x * (x * y0 - x - y0 + z) / (y0 * (x - 1) * (x - z))
    total = sp.cancel(total)
    assert total in (sp.cancel(expected), sp.cancel(-expected))
    assert sp.denom(total).subs(y0, x) != 0  # no mixed pole after combining
    assert sp.cancel(expected - (x / (x - z) - x / (y0 * (x - 1)))) == 0
    assert sp.cancel(sp.limit(expected / x, x, 0) - (z - y0) / (y0 * z)) == 0
    print("a: exact rational factor (up to sign):", sp.factor(expected), flush=True)
    print("one negative radial boundary, (31,54); no zero-mass pole", flush=True)


if __name__ == "__main__":
    check_spectrum(*full_singlets())
