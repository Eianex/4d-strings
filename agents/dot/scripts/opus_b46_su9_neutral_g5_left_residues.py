"""Exact modular check of the two crossed left Cauchy residues.

Momenta in the reflected D8 frame, at the same balanced vertex lift as
opus_b46_su9_neutral_g5_algebraic. The residue is of the rational left block,
not a pole of the complete massless sphere amplitude.
"""

from fractions import Fraction as F
from math import prod

from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_neutral_g5_algebraic import Mod, integral_frame, run
from opus_b46_su9_neutral_g5_blocks import data
from opus_b46_su9_neutral_g5_left import charges

RADICAL = (F(1, 2), F(1, 2), F(1, 2), F(1, 2), F(-1, 2), F(1, 2), F(1, 2), F(-1, 2))
VER = (1, -1, 0, 0, 0, 0, 0, 0)
BALANCED = (
    2 * ((-2, -3, -1, -2, 0, -2, 0, 0),)
    + 2 * ((0, 1, 1, 0, 0, 0, 0, 0),)
    + 4 * ((0, 1, 0, 0, 0, 1, 0, 0),)
    + 4 * ((0, 1, 0, 1, 0, 0, 0, 0),)
)
ORDINARY = (
    (0, -1, 0, 1, 0, 0, 0, 0),
    (1, 0, 0, -1, 0, 0, 0, 0),
    (0, -1, 1, 0, 0, 0, 0, 0),
    (1, 0, -1, 0, 0, 0, 0, 0),
    VER,
    VER,
)
PRIME = 100000081


def unfold(v):
    u = sum(a * b for a, b in zip(RADICAL, v, strict=True))
    return tuple(F(a) - u * b for a, b in zip(v, RADICAL, strict=True))


def interpolate(xs, ys, x, field):
    return (
        sum(
            y * prod(field.div(x - t, z - t) for t in xs if t != z)
            for z, y in zip(xs, ys, strict=True)
        )
        % field.p
    )


def test_frame():
    saved, right, mom, shift = rebuild(with_shift=True)
    f, o, q, *_ = charges(saved, data(saved, right, mom), shift)
    assert integral_frame([q[i] for i in (*f, *o)]) == list((*BALANCED, *ORDINARY))


def residues(ordinary):
    field = Mod(PRIME)
    q = tuple(map(unfold, BALANCED))
    X = tuple(map(unfold, ORDINARY))
    R = unfold(VER)
    eps = F(1, 10000)
    branch = tuple(F(m, 10) + s * eps for m in (-8, -5, -2, 1, 4, 7) for s in (-1, 1))
    ca, cb = ordinary[0], ordinary[2]

    def P(z):
        return prod(field.c(z - a) for a in branch) % PRIME

    def numerator(a, b):
        z = list(ordinary)
        z[1], z[3] = a, b
        f = run(branch, z, q, X, field, physical=True, quiet=True)
        return f * P(a) * P(b) * field.c(a - ca) * field.c(b - cb) % PRIME

    def interp(xs, ys, x):
        return interpolate(tuple(map(field.c, xs)), ys, field.c(x), field)

    ax = tuple(F(j) for j in range(4, 10))
    ay = tuple(F(-j) for j in range(4, 10))
    vals = [[numerator(x, y) for y in ay] for x in ax]
    a1 = tuple(interp(ay, row, cb) for row in vals)
    both = field.div(interp(ax, a1, ca), P(ca) * P(cb) % PRIME)
    direct = run(
        branch,
        [ca, cb, ordinary[4], ordinary[5]],
        q,
        [R] * 4,
        field,
        physical=True,
        odd=(0, 1),
        quiet=True,
    )
    s1 = field.div(
        interp(ax, [row[0] for row in vals], ca), P(ca) * P(ay[0]) * field.c(ay[0] - cb) % PRIME
    )
    s2 = field.div(interp(ay, vals[0], cb), P(ax[0]) * P(cb) * field.c(ax[0] - ca) % PRIME)
    d1 = run(
        branch,
        [ca, cb, ay[0], *ordinary[4:]],
        q,
        [R, X[2], X[3], R, R],
        field,
        physical=True,
        odd=(0, 2),
        quiet=True,
    )
    d2 = run(
        branch,
        [ca, ax[0], cb, *ordinary[4:]],
        q,
        [X[0], X[1], R, R, R],
        field,
        physical=True,
        odd=(1, 2),
        quiet=True,
    )
    # Independent interpolation checks, including both variables together.
    x1, y1 = F(12), F(-13)
    assert interp(ax, [row[0] for row in vals], x1) == numerator(x1, ay[0])
    assert interp(ay, vals[0], y1) == numerator(ax[0], y1)
    assert interp(ax, [interp(ay, row, y1) for row in vals], x1) == numerator(x1, y1)
    ratios = tuple(field.div(a, b) for a, b in zip((s1, s2, both), (d1, d2, direct), strict=True))
    assert ratios == (PRIME - 2, PRIME - 2, 4)
    print(
        "rational residues, single/single/double", s1, s2, both, "merged ratios", ratios, flush=True
    )
    return s1, s2, both


def parity_regression():
    field = Mod(PRIME)
    q = tuple(map(unfold, BALANCED))
    X = tuple(map(unfold, ORDINARY))
    R = unfold(VER)
    eps = F(1, 10000)
    branch = tuple(F(m, 10) + s * eps for m in (-8, -5, -2, 1, 4, 7) for s in (-1, 1))
    profiles = (
        ((32, 27, 19, 16, 12, 10), X, (1, 3), 95419122),
        ((37, 28, 21, 17, 14, 9), X, (1, 3), 5441741),
        ((37, 21, 17, 14, 9), (R, X[2], X[3], R, R), (0, 2), 77625914),
        ((37, 21, 14, 9), (R,) * 4, (0, 1), 79608149),
    )
    for coords, roots, odd, target in profiles:
        pts = tuple(F(j, 10) for j in coords)
        for parity in (True, False):
            value = run(
                branch, pts, q, roots, field, physical=True, odd=odd, quiet=True, parity=parity
            )
            assert value == target, (coords, parity, value)
        print("Walsh projection agrees with direct sheet sum", target, flush=True)


if __name__ == "__main__":
    import sys

    if "--parity-only" in sys.argv:
        parity_regression()
        raise SystemExit(0)
    if "--check-frame" in sys.argv:
        test_frame()
    out = []
    for z in ((32, 27, 19, 16, 12, 10), (37, 28, 21, 17, 14, 9)):
        out.append(residues(tuple(F(j, 10) for j in z)))
    assert out == [(81735428, 63462996, 22250036), (29131263, 93605682, 18432353)]
