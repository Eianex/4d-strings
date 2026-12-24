"""Simultaneous right shells of a crossed bubble and one joining ordinary."""

import argparse
import subprocess
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from opus_b46_su9_neutral_g5_nested_witness import case, matrix
from opus_b46_su9_neutral_g5_right import factors, opt_coeff
from opus_b46_su9_neutral_g5_right_pair import inputs

T = {0, 2, 5}
ORDINARY = {3, 7, 11, 15, 16, 17}


LEFT_EXPECTED = {
    1009: (381, 444, 10, 128, 603, 830, 971, 972),
    1021: (438, 432, 881, 501, 149, 14, 640, 442),
}
RIGHT_EXPECTED = {
    1009: (320, 547, 722, 812, 246, 748, 217, 340),
    1021: (960, 987, 910, 129, 786, 128, 129, 641),
}


def left_check():
    import opus_b46_su9_neutral_g5_angular_jet as aj
    from opus_b46_su9_neutral_g5_left_triple import Laurent
    from opus_b46_su9_neutral_g5_nested_witness import POINT
    from opus_b46_su9_neutral_g5_radial import run as radial

    info, L, data, saved, shift = aj.context()
    shapes = [(T | X, j) for X in ({3, 17}, {7, 16}) for j in sorted(ORDINARY - X)]
    floors = radial(
        saved,
        None,
        None,
        shift,
        external=data,
        probe=[tuple(sorted(S | {j})) for S, j in shapes],
        all_pictures=True,
    )
    assert all(v == (F(1), F(2)) for v in floors.values())
    f, o = (info[k] for k in ("branch_indices", "ordinary_indices"))
    for prime in (1009, 1021):
        for test, (S, j) in enumerate(shapes):
            U = S | {j}
            d1 = F(1, 2) - len(S) - sum(F(L[i, ix]) for i, ix in combinations(sorted(S), 2))
            d2 = 1 - len(U) - sum(F(L[i, ix]) for i, ix in combinations(sorted(U), 2))
            assert d1 == -9 and d2.denominator == 1
            d1, d2 = int(d1), int(d2)

            positions = [a - POINT[0] if i in S else a for i, a in enumerate(POINT)]

            def line(m, prime=prime, S=S, U=U, d1=d1, d2=d2, positions=positions):
                fld = Laurent(prime, 36)
                z = [
                    fld.monomial(a, m * int(i in S) + int(i in U)) for i, a in enumerate(positions)
                ]
                v, u, prec = aj.run(
                    [z[i] for i in f],
                    [z[i] for i in o],
                    aj.LROOTS,
                    aj.OROOTS,
                    fld,
                    physical=True,
                    quiet=True,
                    direct_walsh=True,
                )

                def coefficient(k):
                    assert k < prec
                    return int(u[k - v]) if u and k >= v else 0

                assert v >= m * d1 + d2
                return coefficient

            a3, a4 = line(3), line(4)
            base = a3(3 * d1 + d2)
            assert base == a4(4 * d1 + d2)
            jet = (a3(3 * (d1 + 1) + d2) - a4(4 * d1 + d2 + 3)) % prime
            logder = -sum(F(L[i, j]) * positions[i] / positions[j] for i in S)
            ld = logder.numerator * pow(logder.denominator, -1, prime) % prime
            value = (jet + ld * base) % prime
            assert value == LEFT_EXPECTED[prime][test]
            print(prime, sorted(S - T), j, d2, base, jet, value, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left-only", action="store_true")
    args = parser.parse_args()
    if args.left_only:
        left_check()
        return
    data, info = inputs()
    _, legs, p, G, roots = data
    eps, co = opt_coeff(G)
    right = factors(legs, p, G, roots, (11, 15, 3), eps, co[0])
    source = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
    with TemporaryDirectory() as work:
        exe = Path(work) / "right"
        subprocess.run(["g++", "-std=c++20", "-O3", str(source), "-o", str(exe)], check=True)
        for prime in (1009, 1021):
            header, order = matrix(data, right, prime)
            for k, X in enumerate(({3, 17}, {7, 16})):
                for test, i in enumerate(sorted(ORDINARY - X)):
                    inner = T | X
                    n, v = case(
                        exe,
                        right,
                        header,
                        order,
                        info,
                        inner | {i},
                        prime,
                        inner=inner,
                        outer_h=F(2),
                    )
                    assert n == (95256 if i in (16, 17) else 163296)
                    assert v == RIGHT_EXPECTED[prime][4 * k + test]
                    print(prime, sorted(X), i, n, v, flush=True)


if __name__ == "__main__":
    main()
