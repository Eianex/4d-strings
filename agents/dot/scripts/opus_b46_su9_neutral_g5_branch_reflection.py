"""Noncentrally symmetric branch tests for the left principal-divisor transport."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from flint import acb, ctx
from opus_b46_su9_neutral_g5_algebraic import Arb, run
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS


def branch_g(b):
    return (b[0] - b[1]) ** 10 / prod(((x - b[0]) * (x - b[1])) ** 3 for x in b[2:10])


def reflect(b):
    return tuple(-z for z in reversed(b))


def transport(b):
    """The branch-only factor left after restoring the four C numerators."""
    gap = ((b[10] - b[11]) / (b[0] - b[1])) ** 10
    return gap * prod(((x - b[0]) * (x - b[1]) / ((x - b[10]) * (x - b[11]))) ** 3 for x in b[2:10])


def left(B, x):
    a, c, b, d, z, w = x
    rr = run(B, [c, a, d, b, z, w], LROOTS, OROOTS, Arb, physical=True, quiet=True)
    fac = (a - c) * (b - d) * prod(u - v for u in (a, b) for v in B)
    fac *= prod(u - v for u in (c, d, z, w) for v in B[2:])
    return rr * fac


def branch_exponent(i, j):
    """Exponent of b_i-b_j in Lambda, with branch-order indices."""
    if (i, j) == (0, 1):
        return -10
    if (i, j) == (10, 11):
        return 10
    if i < 2 and 2 <= j < 10:
        return 3
    if j >= 10 and 2 <= i < 10:
        return -3
    return 0


def physical_weights():
    """Restore the monodromy branch monomial from the pinned lattice frame."""
    import sympy as sp
    from opus_b46_su9_neutral_g5_algebraic import monodromy
    from opus_b46_su9_neutral_g5_left import charges
    from opus_b46_su9_neutral_g5_right_pair_ball import inputs
    from opus_b46_su9_right_frame import right_engines

    d, info = inputs()
    lattice, models, old, _ = right_engines()
    # The branches here are the already pinned 18 external charge labels.
    # No enumeration of unrelated massless states is needed for their exponents.
    saved = (lattice[:6], old[0].I.basis, old[0].I.Ginv, None, None, None, None)
    left_data = charges(saved, d, sp.Matrix([models[0].h]))
    f, ordinary, q, *_ = left_data
    assert list(f) == info["branch_indices"] and list(ordinary) == info["ordinary_indices"]
    Q = sp.Matrix([q[i] for i in (*f, *ordinary)])
    reference = sp.Matrix([*LROOTS, *OROOTS])
    assert Q * Q.T == reference * reference.T
    L, R = monodromy(saved, d, left_data)
    assert all(R[i, j] == F(info["right_base"][i][j]) for i, j in combinations(range(18), 2))
    E = L - R
    residual = []
    for i, j in combinations(range(12), 2):
        a, b = f[i], f[j]
        c, d = f[11 - i], f[11 - j]
        assert R[a, b] == R[c, d]
        assert E[a, b].is_Integer and E[c, d].is_Integer
        want = -10 if (i, j) == (0, 1) else 3 if i < 2 <= j else 0
        assert E[a, b] == want
        value = E[c, d] - E[a, b] + branch_exponent(i, j)
        if value:
            residual.append((i, j, value))
    return residual


def fix_three_check():
    """Holomorphic part of the anti-involution in the (0,1,infinity) chart."""
    import sympy as sp

    x = sp.symbols("x2:11", nonzero=True)
    y = sp.Matrix([x[-1] / x[9 - j] for j in range(2, 10)] + [x[-1]])
    assert all(
        sp.cancel(a.subs(dict(zip(x, y, strict=True)), simultaneous=True) - b) == 0
        for a, b in zip(y, x, strict=True)
    )
    D = sp.factor(y.jacobian(x).det())
    assert sp.cancel(D - x[-1] ** 8 / sp.prod(z**2 for z in x[:-1])) == 0
    return D


def cutoff_orbits():
    """Reflection orbits of the projected, three-flavour marginal divisors."""
    cuts = {frozenset(x) for x in product(range(4), range(4, 8), range(8, 12))}

    def moved(x):
        return frozenset(11 - i for i in x)

    orbits = {frozenset((T, moved(T))) for T in cuts}
    assert all(moved(T) in cuts and moved(T) != T for T in cuts)
    assert (len(cuts), len(orbits)) == (64, 32)
    return len(cuts), len(orbits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weights", action="store_true")
    args = parser.parse_args()
    ctx.prec = 176
    a, c, b, d, z, w = [
        acb(rat(F(x)), rat(F(y)))
        for x, y in (
            ("1/3", "1/13"),
            ("2/5", "1/31"),
            ("-7/20", "-1/61"),
            ("-5/13", "-2/23"),
            ("31/100", "2/45"),
            ("-31/100", "-3/37"),
        )
    ]
    ordinary = (a, c, b, d, z, w)
    moved = (-b, -d, -a, -c, -w, -z)
    for t in range(3):
        B = [acb(rat(F(2 * j - 11, 20))) for j in range(12)]
        if t == 1:
            B[3] += rat(F(23, 1000))
            B[10] -= rat(F(17, 1000))
        elif t == 2:
            B[2] += acb(rat(F(1, 100)), rat(F(9, 1000)))
            B[8] += acb(rat(F(-11, 1000)), rat(F(2, 100)))
        R = reflect(B)
        expected = transport(B)
        assert expected.overlaps(branch_g(R) / branch_g(B))
        original = left(B, ordinary)
        target = left(R, moved)
        assert not original.contains(0)
        assert target.overlaps(expected * original)
        print(
            t,
            "transport from direct blocks",
            target / original,
            "from divisor",
            expected,
            flush=True,
        )

    print("Fixed-three holomorphic Jacobian:", fix_three_check(), flush=True)
    print("Marginal divisors and reflection orbits:", cutoff_orbits(), flush=True)
    if args.weights:
        residual = physical_weights()
        print(
            "Residual exponents after restoring the 66 branch-pair weights:", residual, flush=True
        )


if __name__ == "__main__":
    main()
