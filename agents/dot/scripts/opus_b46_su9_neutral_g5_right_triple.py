"""Leading right W18 five-point sewing term, exactly in a residue field."""

import argparse
import subprocess
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp
from opus_b46_su9_neutral_g5_right import factors, opt_coeff
from opus_b46_su9_neutral_g5_right_pair_ball import inputs


def case(engine, dat, info, right, selected, omit, prime, coords):
    _, legs, pp, G, _ = dat
    opts, C, K = right
    disc = int(sp.sqrt_mod(-3, prime))
    assert disc * disc % prime == prime - 3

    def red(v):
        q = F(v)
        return q.numerator * pow(q.denominator, -1, prime) % prime

    def map_c(v):
        re, im = sp.expand_complex(v).as_real_imag()
        return (red(sp.simplify(re)) + disc * red(sp.simplify(im / sp.sqrt(3)))) % prime

    counts = tuple(int(-1 - sum(h[j] for _, _, h in legs)) for j in range(3))
    sc = lcm(*(x.denominator for p in pp for x in p))
    target = tuple(int(-sum(p[j] for p in pp) * sc) for j in range(6))
    order = sorted(range(18), key=lambda j: (len(opts[j]), j))
    lines = [str(prime), " ".join(map(str, counts + target))]
    for i in order:
        lines.append(str(len(opts[i])))
        for a, (j, r) in enumerate(opts[i]):
            key = tuple(int(j == k) for k in range(3)) + tuple(int(sc * v) for v in r)
            lines.append(" ".join(map(str, (*key, map_c(C[i, a])))))
    internal = set(selected)
    assert not internal.intersection(omit[:2])
    for i in internal:
        # Unraised scalar: h = (p² + H² - q_φ(q_φ+2))/2, q_φ=-1.
        momentum = sp.Matrix([pp[i]])
        assert ((momentum * G * momentum.T)[0] + sum(t**2 for t in legs[i][2]) + 1) / 2 == 1
    for i, j in combinations(order, 2):
        lo, hi = sorted((i, j))
        for a, b in product(range(len(opts[i])), range(len(opts[j]))):
            s, e = K[lo, hi, a, b] if i < j else K[lo, hi, b, a]
            is_pair = {lo, hi} <= internal
            delta = (
                coords[lo] - coords[hi]
                if is_pair
                else ((0 if lo in internal else coords[lo]) - (0 if hi in internal else coords[hi]))
            )
            assert delta % prime
            lines.append(f"{e if is_pair else 0} {s * pow(delta, e, prime) % prime}")
    got = subprocess.run(
        [str(engine)], input="\n".join(lines) + "\n", check=True, text=True, capture_output=True
    )
    a = [tuple(map(int, row.split())) for row in got.stdout.splitlines()]
    base = sum(F(info["right_base"][i][j]) for i, j in combinations(sorted(internal), 2))
    min_e, count, value = a[0]
    print(selected, omit, prime, "hR", base + min_e + len(selected), "min", a[:4], flush=True)
    return base + min_e + len(selected), count, value


CASES = ((0, 2, 5, 3, 17), (0, 2, 5, 7, 16))
POINT = (-7, 37, 2, 5, 11, -3, 19, 17, 7, 29, 3, 31, 43, 47, 53, 59, 61, 23)
LEFT_BASE = (F(9, 2), F(9, 2))


def verify_frame(dat, info):
    from opus_b46_su9_neutral_g5_algebraic import monodromy
    from opus_b46_su9_neutral_g5_left import charges
    from opus_b46_su9_right_frame import right_engines

    lattice, models, old, _ = right_engines()
    saved = lattice[:6], old[0].I.basis, old[0].I.Ginv, None, None, None, None
    L, R = monodromy(saved, dat, charges(saved, dat, sp.Matrix([models[0].h])))
    assert all(R[i, j] == F(info["right_base"][i][j]) for i, j in combinations(range(18), 2))
    for S, expected in zip(CASES, LEFT_BASE, strict=True):
        weights = [L[i, j] for i, j in combinations(sorted(S), 2)]
        print("Exact left base", S, weights, sum(weights), flush=True)
        assert sum(weights) == expected


def main():
    from opus_b46_su9_neutral_g5_left_triple import control, left_example

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-frame", action="store_true")
    args = parser.parse_args()
    control()
    dat, info = inputs()
    if args.verify_frame:
        verify_frame(dat, info)
    eps, co = opt_coeff(dat[3])
    omit = (11, 15, 3)
    right = factors(dat[1], dat[2], dat[3], dat[4], omit, eps, co[0])
    with TemporaryDirectory() as d:
        src = Path(__file__).with_suffix(".cpp")
        engine = Path(d) / "right_triple"
        subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", str(engine)], check=True)
        for S, base in zip(CASES, LEFT_BASE, strict=True):
            for prime in (1009, 1021):
                h, count, v = case(engine, dat, info, right, S, omit, prime, POINT)
                assert h == F(3, 2) and v
                term = left_example(info, S, prime, POINT, 16)
                assert base + term[0] + len(S) == F(1, 2)
                print(
                    "Nonzero product of chiral witnesses modulo prime:",
                    int(term[1][0]) * v % prime,
                    flush=True,
                )


if __name__ == "__main__":
    main()
