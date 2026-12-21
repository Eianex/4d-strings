"""Exact right-polynomial phase action of the three W18 branch flavours."""

import subprocess
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp
from opus_b46_su9_neutral_g5_right import factors, opt_coeff
from opus_b46_su9_neutral_g5_right_pair_ball import inputs

PICS = (11, 15, 3)
MAPS = {
    (0, 2, 1): (8, 1, 2, 11, 12, 7, 6, 5, 0, 9, 10, 3, 4, 13),
    (1, 0, 2): (0, 3, 2, 1, 4, 6, 5, 7, 9, 8, 10, 11, 13, 12),
    (1, 2, 0): (9, 3, 2, 11, 13, 7, 5, 6, 0, 8, 10, 1, 4, 12),
}
PHASE = {(0, 2, 1): (True, 2), (1, 0, 2): (True, 6), (1, 2, 0): (False, 4)}
OTHER = {(0, 2, 1): (2, 6, 10), (1, 0, 2): (2, 6, 10), (1, 2, 0): (0, 4, 8)}


def histogram(engine, sigma, dat, info, opts, C, K):
    _, legs, p, G, roots = dat
    branch, ordinary = info["branch_indices"], info["ordinary_indices"]
    lam = {i: F(1, 2) if j in (1, 3) else F(5, 6) for j, i in enumerate(ordinary)}
    labels = [(j, r) for j, rr in enumerate(roots) for r in rr]
    index = {v: k for k, v in enumerate(labels)}
    P = sp.Matrix.hstack(*(sp.Matrix([*r, *[int(j == k) for k in range(3)], 1]) for j, r in labels))
    V = sp.Matrix.hstack(
        *(
            sp.Matrix([*q, *h, -1])
            + (sp.Matrix([0] * 6 + [sp.Rational(1, 2)] * 4) if i in PICS[:2] else sp.zeros(10, 1))
            for i, (q, (_, _, h)) in enumerate(zip(p, legs, strict=True))
        )
    )
    matrix = sp.Matrix.hstack(V, P)
    basis = matrix.rref()[1]
    metric = sp.diag(G, sp.eye(3), sp.Matrix([[-1]]))
    assert len(basis) == 10
    pi = list(range(18))
    for j, i in enumerate(branch):
        pi[i] = branch[4 * sigma[j // 4] + j % 4]
    target_map = MAPS[sigma]
    image = sp.Matrix.hstack(V[:, pi], P[:, target_map])
    T = image[:, basis] * matrix[:, basis].inv()
    assert T * matrix == image and T.T * metric * T == metric and T[:, 9] == sp.eye(10)[:, 9]

    target = tuple(-sum(v[j] for v in p) for j in range(6))
    counts = tuple(int(-1 - sum(h[j] for _, _, h in legs)) for j in range(3))
    charge = sp.Matrix([*target, *counts, 15])
    scale = lcm(*(x.denominator for v in p for x in v))
    order = sorted(range(18), key=lambda j: (len(opts[j]), j))
    zeta = [sp.cos(sp.pi * i / 6) + sp.I * sp.sin(sp.pi * i / 6) for i in range(12)]
    images, magnitude = {}, {}
    phases = {True: {}, False: {}}

    for i, choices in enumerate(opts):
        for a, opt in enumerate(choices):
            j = index.get(opt)
            new = labels[target_map[j]] if j is not None else opt
            b = opts[pi[i]].index(new)
            images[i, a] = b
            for conj in (False, True):
                old = sp.conjugate(C[i, a]) if conj else C[i, a]
                q = sp.simplify(sp.expand_complex(C[pi[i], b] / old))
                square = sp.simplify(q * sp.conjugate(q))
                exponent = next(k for k in range(-4, 5) if sp.Rational(3) ** k == square)
                if j is not None:
                    assert magnitude.setdefault(j, exponent) == exponent
                else:
                    assert exponent == 0
                unit = sp.simplify(q / sp.sqrt(square))
                hit = [k for k, w in enumerate(zeta) if sp.simplify(unit - w) == 0]
                assert len(hit) == 1
                phases[conj][i, a] = hit[0]
    assert len(magnitude) == 14
    covector = P.T.gauss_jordan_solve(sp.Matrix([magnitude[j] for j in range(14)]))[0]
    assert (charge.T * covector)[0] == 0

    def degree(i, j):
        if i not in ordinary and j not in ordinary:
            return 0
        base = F(info["right_base"][min(i, j)][max(i, j)])
        fixed = -lam[i] if j in branch else -lam[j] if i in branch else F(0)
        e = base - fixed
        assert e.denominator == 1
        return int(e)

    def pair(i, j, a, b):
        return K[i, j, a, b] if i < j else K[j, i, b, a]

    suffix = []
    for i, j in combinations(order, 2):
        assert degree(i, j) == degree(pi[i], pi[j])
        for a, b in product(range(len(opts[i])), range(len(opts[j]))):
            s, e = pair(i, j, a, b)
            t, e1 = pair(pi[i], pi[j], images[i, a], images[j, b])
            assert e == e1
            crossed = (i < j) != (pi[i] < pi[j])
            sign = s * t * (-1) ** ((e + degree(i, j)) if crossed else 0)
            suffix.append(str(6 if sign == -1 else 0))

    for conj in (False, True):
        lines = ["18", " ".join(map(str, counts + tuple(int(v * scale) for v in target)))]
        for i in order:
            lines.append(str(len(opts[i])))
            for a, (j, r) in enumerate(opts[i]):
                key = tuple(int(j == k) for k in range(3)) + tuple(int(scale * v) for v in r)
                lines.append(" ".join(map(str, (*key, phases[conj][i, a]))))
        ans = subprocess.run(
            [str(engine)],
            input="\n".join(lines + suffix) + "\n",
            capture_output=True,
            check=True,
            text=True,
        )
        actual = list(map(int, ans.stdout.split()))
        conj_correct, exponent = PHASE[sigma]
        expected = [0] * 12
        if conj == conj_correct:
            expected[exponent] = 3110400
        else:
            for j in OTHER[sigma]:
                expected[j] = 1036800
        assert actual == expected
        print(sigma, "conjugate", conj, actual, flush=True)


def main():
    dat, info = inputs()
    _, legs, p, G, roots = dat
    eps, co = opt_coeff(G)
    opts, C, K = factors(legs, p, G, roots, PICS, eps, co[0])
    with TemporaryDirectory() as d:
        path = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_reflection.cpp")
        engine = Path(d) / "histogram"
        subprocess.run(
            ["g++", "-O3", "-Wall", "-Wextra", "-std=c++17", str(path), "-o", str(engine)],
            check=True,
        )
        for sigma in MAPS:
            histogram(engine, sigma, dat, info, opts, C, K)


if __name__ == "__main__":
    main()
