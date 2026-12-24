"""Exact phase transport under reflecting the ordinary and labelled branch coordinates."""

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
SWAPS = ((0, 9), (1, 11), (4, 13), (6, 7))
MAGNITUDE_COVECTOR = sp.Matrix([0, 0, -2, 2, 2, -2, -2, 0, 2, 0])


def exact_input(dat, info):
    _, legs, p, G, R = dat
    metric = sp.diag(G, sp.eye(3), sp.Matrix([[-1]]))
    V = [
        sp.Matrix([*q, *h, -1])
        + (sp.Matrix([0] * 6 + [sp.Rational(1, 2)] * 4) if j in PICS[:2] else sp.zeros(10, 1))
        for j, (q, (_, _, h)) in enumerate(zip(p, legs, strict=True))
    ]
    labels = [(j, r) for j, rr in enumerate(R) for r in rr]
    P = [sp.Matrix([*r, *[int(j == k) for k in range(3)], 1]) for j, r in labels]
    f = info["branch_indices"]
    rev = dict(zip(f, reversed(f), strict=True))
    pi = {j: rev.get(j, j) for j in range(18)}
    sigma = {k: k for k in range(len(P))}
    for a, b in SWAPS:
        sigma[a], sigma[b] = b, a

    original = sp.Matrix.hstack(*V, *P)
    image = sp.Matrix.hstack(*(V[pi[i]] for i in range(18)), *(P[sigma[i]] for i in range(len(P))))
    columns = list(original.rref()[1])
    assert len(columns) == 10
    T = image[:, columns] * original[:, columns].inv()
    assert T.T * metric * T == metric and T * T == sp.eye(10)
    assert T * original == image and T[:, 9] == sp.eye(10)[:, 9]
    assert len(P) == 14
    print("Rank-ten isometry and fixed ghost direction verified.", flush=True)

    eps, co = opt_coeff(G)
    opts, C, K = factors(legs, p, G, R, PICS, eps, co[0])
    index = {o: j for j, o in enumerate(labels)}
    image_option = {}
    phase = {}
    zetas = [sp.cos(sp.pi * i / 6) + sp.I * sp.sin(sp.pi * i / 6) for i in range(12)]
    for i, oo in enumerate(opts):
        for a, label in enumerate(oo):
            j = index[label] if label[0] >= 0 else None
            dst = labels[sigma[j]] if j is not None else label
            b = opts[pi[i]].index(dst)
            image_option[i, a] = b
            quotient = sp.simplify(sp.expand_complex(C[pi[i], b] / sp.conjugate(C[i, a])))
            sq = sp.simplify(quotient * sp.conjugate(quotient))
            e = int((P[j].T * MAGNITUDE_COVECTOR)[0]) if j is not None else 0
            assert sq == sp.Rational(3) ** e
            unit = sp.simplify(quotient / sp.sqrt(sq))
            found = [k for k, z in enumerate(zetas) if sp.simplify(unit - z) == 0]
            assert len(found) == 1
            phase[i, a] = found[0]

    scale = lcm(*(x.denominator for v in p for x in v))
    target = tuple(-sum(v[j] for v in p) for j in range(6))
    counts = tuple(int(-1 - sum(h[j] for _, _, h in legs)) for j in range(3))
    charge = sp.Matrix([*target, *counts, 15])
    assert (charge.T * MAGNITUDE_COVECTOR)[0] == 0
    assert sum(V, sp.zeros(10, 1)) + charge == -2 * sp.eye(10)[:, 9]
    order = sorted(range(18), key=lambda j: (len(opts[j]), j))
    lines = ["18", " ".join(map(str, counts + tuple(int(v * scale) for v in target)))]
    for i in order:
        lines.append(str(len(opts[i])))
        for a, (j, r) in enumerate(opts[i]):
            key = tuple(int(j == k) for k in range(3)) + tuple(int(scale * v) for v in r)
            lines.append(" ".join(map(str, (*key, phase[i, a]))))

    base = info["right_base"]
    ordinary = info["ordinary_indices"]
    lam = {j: (F(1, 2) if i in (1, 3) else F(5, 6)) for i, j in enumerate(ordinary)}

    def degree(i, j):
        if i not in ordinary and j not in ordinary:
            return 0
        wt = -lam[i] if j in f else -lam[j] if i in f else F(0)
        e = F(base[min(i, j)][max(i, j)]) - wt
        assert e.denominator == 1
        return int(e)

    def pair(i, j, a, b):
        return K[i, j, a, b] if i < j else K[j, i, b, a]

    for x, y in combinations(order, 2):
        i, j = sorted((x, y))
        g = degree(i, j)
        assert g == degree(pi[i], pi[j])
        for a, b in product(range(len(opts[x])), range(len(opts[y]))):
            ai, bi = (a, b) if x == i else (b, a)
            sg, e = pair(i, j, ai, bi)
            t, f_exp = pair(pi[i], pi[j], image_option[i, ai], image_option[j, bi])
            assert e == f_exp
            sign = sg * t * (-1) ** ((e + g) if pi[i] < pi[j] else 0)
            assert sign in (1, -1)
            lines.append(str(6 if sign == -1 else 0))
    return "\n".join(lines) + "\n"


def main():
    with TemporaryDirectory() as td:
        src = Path(__file__).with_suffix(".cpp")
        engine = Path(td) / "phase"
        subprocess.run(
            ["g++", "-O3", "-Wall", "-Wextra", "-std=c++17", str(src), "-o", str(engine)],
            check=True,
        )
        ans = subprocess.run(
            [str(engine)], input=exact_input(*inputs()), capture_output=True, check=True, text=True
        )
    counts = list(map(int, ans.stdout.split()))
    print("Phase histogram, powers of exp(i*pi/6):", counts, flush=True)
    assert counts == [0] * 10 + [3110400, 0]


if __name__ == "__main__":
    main()
