"""Nonzero local W18 pair integrals with all exterior points fixed."""

import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from math import inf, prod
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import acb, arb, ctx, fmpq, fmpq_poly
from opus_b46_su9_neutral_g5_cubic_gram import gram, rat
from opus_b46_su9_neutral_g5_left_triple import Laurent
from opus_b46_su9_neutral_g5_local_pair import (
    CASES,
    LROOTS,
    OROOTS,
    POINT,
    factors,
    geometry,
    inputs,
    opt_coeff,
    run,
)
from opus_b46_su9_neutral_g5_local_pair_integer import exterior_normalization, right_exact
from sympy import sqrt_mod


class QSeries(Laurent):
    """Same certified precision rules as the residue-field engine, over Q."""

    def __init__(self, terms):
        self.terms = terms

    def zero(self):
        return inf, fmpq_poly([]), inf

    def c(self, value):
        if isinstance(value, tuple):
            return value
        u = F(value)
        return (0, fmpq_poly([fmpq(u.numerator, u.denominator)]), inf) if u else self.zero()

    def div(self, a, b):
        va, ua, pa = a
        vb, ub, pb = b
        assert ub and pb == inf
        if va == inf:
            return a
        if len(ub) == 1:
            return self.norm(va - vb, ua / ub[0], pa - vb)
        d = [1 / ub[0]]
        for n in range(1, self.terms):
            d.append(-sum(ub[i] * d[n - i] for i in range(1, min(n + 1, len(ub)))) / ub[0])
        return self.norm(va - vb, ua * fmpq_poly(d), min(pa - vb, va - vb + self.terms))


def left_exact(job):
    S, original = job
    a, c = 23, 5
    _, info = inputs()
    xyz = geometry(S, (a, c), original)
    f, o = [info[k] for k in ("branch_indices", "ordinary_indices")]
    fld = QSeries(6)
    points = [fld.monomial(x, int(i in S)) for i, x in enumerate(xyz)]
    v, u, p = run(
        [points[i] for i in f],
        [points[i] for i in o],
        LROOTS,
        OROOTS,
        fld,
        physical=True,
        quiet=True,
    )
    assert p > -9 and v == -9
    raw = u[0]
    fac = prod(a - xyz[i] for i in f if i in S) * prod(c - xyz[i] for i in f[2:] if i in S)
    b_dist = xyz[5 if 3 in S else 0]
    z = raw * fac / (c - b_dist)
    return F(int(z.numerator), int(z.denominator))


def aligned_points():
    out = list(POINT)
    out[3], out[7] = out[7], out[3]
    out[16], out[17] = out[17], out[16]
    return tuple(out)


def contraction_coefficients(L, slope, const):
    ctx.dps = 48
    nodes = (-7, -3, 2)
    A = gram(nodes, F(1, 2), 0)[0][0]
    C = gram(nodes, F(5, 6), 1)
    sq = arb(3).sqrt()
    r0 = acb(rat(const[0]), sq * rat(const[1])).conjugate()
    r1 = acb(rat(slope[0]), sq * rat(slope[1])).conjugate()
    vals = []
    for b in (-3, -7):
        a, b2 = (C[1][k] - b * C[0][k] for k in (0, 1))
        vals.append(A * (r0 * a + r1 * b2))
    print("Cubic interval coefficients divided by L:", vals, flush=True)
    print("Aligned sum divided by L_X:", vals[0] + rat(L[1] / L[0]) * vals[1], flush=True)

    def has_sign(z):
        return not z.real.contains(0) or not z.imag.contains(0)

    assert all(has_sign(v) for v in vals)
    assert has_sign(vals[0] + rat(L[1] / L[0]) * vals[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-alignment", action="store_true")
    args = parser.parse_args()
    data, info = inputs()
    with ProcessPoolExecutor(max_workers=2) as pool:
        future = [
            pool.submit(left_exact, job)
            for job in zip(CASES, (POINT, aligned_points()), strict=True)
        ]
        eps, co = opt_coeff(data[3])
        right = factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
        with TemporaryDirectory() as d:
            engine = Path(d) / "right-exact"
            src = Path(__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
            subprocess.run(
                ["g++", "-O3", "-std=c++17", str(src), "-lgmpxx", "-lgmp", "-o", str(engine)],
                check=True,
            )
            z0, z1 = [
                right_exact(engine, data, info, right, CASES[0], (23, c), POINT) for c in (5, 6)
            ]
            prime = 1009
            disc = int(sqrt_mod(-3, prime))

            def m(part):
                return part.numerator * pow(part.denominator, -1, prime) % prime

            assert [(m(x) + disc * m(y)) % prime for x, y in (z0, z1)] == [119, 478]
            if args.verify_alignment:
                w0, w1 = [
                    right_exact(engine, data, info, right, CASES[1], (23, c), aligned_points())
                    for c in (5, 6)
                ]
                sx = exterior_normalization(info, CASES[0], POINT)
                sy = exterior_normalization(info, CASES[1], aligned_points())
                for x, y in ((z0, w0), (z1, w1)):
                    assert tuple(sx * u for u in x) == tuple(sy * v for v in y)
                print("Aligned right polynomial identical.")
            slope = tuple(y - x for x, y in zip(z0, z1, strict=True))
            const = tuple(x - 5 * y for x, y in zip(z0, slope, strict=True))
        L = [job.result() for job in future]
    assert all(L)
    print("L", L, flush=True)
    print("R slope", slope, "R const", const, flush=True)
    d = slope[0] ** 2 + 3 * slope[1] ** 2
    assert d
    r = (
        -(const[0] * slope[0] + 3 * const[1] * slope[1]) / d,
        -(const[1] * slope[0] - const[0] * slope[1]) / d,
    )
    assert r == (F(-193, 61), F(-270, 61))
    print("R root", r, flush=True)
    # Use the slope only as an overall nonzero factor. The right
    # polynomial divided by the slope has coefficients (-root, 1).
    contraction_coefficients(L, (F(1), F(0)), tuple(-x for x in r))


if __name__ == "__main__":
    main()
