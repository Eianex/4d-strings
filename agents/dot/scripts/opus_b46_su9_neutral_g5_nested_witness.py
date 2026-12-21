"""Finite-field witnesses for the right coefficient at both nested floors."""

import argparse
import subprocess
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp
from opus_b46_su9_neutral_g5_nested_right import T
from opus_b46_su9_neutral_g5_right import factors, opt_coeff
from opus_b46_su9_neutral_g5_right_triple import POINT, inputs

SHELLS = {(11, 16): 93312, (11, 17): 93312, (15, 16): 93312, (15, 17): 93312, (16, 17): 288360}
LEFT = {
    1009: (65, 343, 876, 351, 963),
    1021: (173, 959, 888, 928, 217),
}
STRIDE = 128


def matrix(data, right, prime):
    _, legs, p, _, _ = data
    opts, C, _ = right
    root = int(sp.sqrt_mod(-3, prime))

    def red(v):
        q = F(v)
        return q.numerator * pow(q.denominator, -1, prime) % prime

    counts = tuple(int(-1 - sum(h[j] for _, _, h in legs)) for j in range(3))
    target = tuple(int(-6 * sum(row[j] for row in p)) for j in range(6))
    order = sorted(range(18), key=lambda j: (len(opts[j]), j))
    lines = [str(prime), " ".join(map(str, counts + target))]
    for i in order:
        lines.append(str(len(opts[i])))
        for a, (j, r) in enumerate(opts[i]):
            key = tuple(int(j == k) for k in range(3)) + tuple(int(6 * v) for v in r)
            re, im = sp.expand_complex(C[i, a]).as_real_imag()
            v = (red(sp.simplify(re)) + root * red(sp.simplify(im / sp.sqrt(3)))) % prime
            lines.append(" ".join(map(str, (*key, v))))
    return lines, order


def case(engine, right, header, order, info, S, prime, *, inner=T, outer_h=F(3, 2)):
    opts, _, K = right
    segment = tuple(0 if i in inner else 1 if i in S else 2 for i in range(18))
    lines = list(header)
    # Independent Laurent powers of q1 (T) and q2 (S), packed without aliasing.
    low1 = high1 = 0
    for i, j in combinations(order, 2):
        lo, hi = sorted((i, j))
        m = max(segment[lo], segment[hi])
        delta = (POINT[lo] if segment[lo] == m else 0) - (POINT[hi] if segment[hi] == m else 0)
        assert delta % prime
        degrees = []
        for a, b in product(range(len(opts[i])), range(len(opts[j]))):
            s, e = K[lo, hi, a, b] if i < j else K[lo, hi, b, a]
            packed = e * ((m == 0) + STRIDE * (m <= 1))
            lines.append(f"{packed} {s * pow(delta, e, prime) % prime}")
            degrees.append(e)
        if m == 0:
            low1 += min(degrees)
            high1 += max(degrees)
    assert high1 - low1 < STRIDE
    exact = []
    for A, h in ((inner, F(3, 2)), (S, outer_h)):
        base = sum(F(info["right_base"][i][j]) for i, j in combinations(sorted(A), 2))
        d = h - len(A) - base
        assert d.denominator == 1
        exact.append(int(d))
    assert low1 <= exact[0] <= high1
    wanted = exact[0] + STRIDE * exact[1]
    result = subprocess.run(
        [str(engine)], input="\n".join(lines) + "\n", capture_output=True, check=True, text=True
    )
    parsed = {d: (n, v) for d, n, v in (map(int, s.split()) for s in result.stdout.splitlines())}
    return parsed[wanted]


def left_witness(info, left_base, S, prime):
    from opus_b46_su9_neutral_g5_left_triple import LROOTS, OROOTS, Laurent, run

    fld = Laurent(prime, 12)
    z = [fld.monomial(a, int(i in T) + int(i in S)) for i, a in enumerate(POINT)]
    f, o = (info[key] for key in ("branch_indices", "ordinary_indices"))
    want = sum(
        F(3, 2) - len(A) - sum(F(left_base[i, j]) for i, j in combinations(sorted(A), 2))
        for A in (T, S)
    )
    assert want.denominator == 1
    v, u, prec = run(
        [z[i] for i in f],
        [z[i] for i in o],
        LROOTS,
        OROOTS,
        fld,
        physical=True,
        quiet=True,
        direct_walsh=True,
    )
    assert v >= want and prec > want
    return want, int(u[0]) if u and v == want else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left-only", action="store_true")
    args = parser.parse_args()
    if args.left_only:
        from opus_b46_su9_neutral_g5_angular_jet import context

        info, left_base, *_ = context()
        for prime in (1009, 1021):
            for pair, expected in zip(SHELLS, LEFT[prime], strict=True):
                power, value = left_witness(info, left_base, T | set(pair), prime)
                assert power == (-15 if pair == (16, 17) else -13)
                assert value == expected
                print(pair, prime, "left", power, value, flush=True)
        return
    data, info = inputs()
    _, legs, p, G, roots = data
    eps, coeff = opt_coeff(G)
    right = factors(legs, p, G, roots, (11, 15, 3), eps, coeff[0])
    source = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
    with TemporaryDirectory() as tmp:
        engine = Path(tmp) / "nested"
        subprocess.run(["g++", "-std=c++20", "-O3", str(source), "-o", str(engine)], check=True)
        for prime in (1009, 1021):
            header, order = matrix(data, right, prime)
            for pair, expected in SHELLS.items():
                n, value = case(engine, right, header, order, info, T | set(pair), prime)
                assert (n, value) == (expected, 0)
                print(pair, prime, n, value, flush=True)


if __name__ == "__main__":
    main()
