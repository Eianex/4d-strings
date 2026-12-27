"""Exact integral electric charge test on color singlets, all real Y."""

import argparse
import pickle
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import sympy as sp
from opus_e6_mixed_hypercharge import affine_forms
from opus_e6_monodromy2_hypercharge import branches
from opus_e6_repetition_hypercharge import multiplets, signed_index

from strings4d.leech import _int_row_reduce


def congruence(M, c):
    # integer left kernel of rational M. the image of R^n in T^m
    # is a connected rational subtorus, annihilator ker_Z(M^T).
    if not M.cols:
        return all(x.q == 1 for x in c)
    L = sp.ilcm(*(x.q for x in M))
    _, U, r = _int_row_reduce((M * L).tolist())
    U = sp.Matrix(U)
    assert U[r:, :] * M == sp.zeros(M.rows - r, M.cols)
    return all(x.q == 1 for x in U[r:, :] * c)


def one(job):
    j, diag = job
    a, groups, tested, good, count, nodes, sols = diag
    result = []
    for C, W in sols:
        N, K, O = multiplets(j, groups, C, W, 420, return_basis=True)
        I = signed_index(O)
        cs, v0, D = affine_forms(I, N.cols, return_map=True)
        # all actual color singlet representations; all weights differ by integers.
        pairs = {(q, sp.Rational(w, 2)) for (u, v, w), rs in O.items() if not (u or v) for q in rs}
        Q = sp.Matrix([q for q, w in sorted(pairs)])
        off = sp.Matrix([w for q, w in sorted(pairs)])
        A = Q * D
        c = Q * v0 + off
        if not congruence(A, c):
            result.append((a, C, W, "parent fail", 0, 0))
            continue
        sol = branches(cs, D.cols)
        assert sol
        ok = 0
        for trans in sol:
            Z = sp.Matrix(trans)
            ok += congruence(A * Z[:, 1:], c + A * Z[:, 0])
        print(a, C, W, "branches", len(sol), "integral", ok, flush=True)
        result.append((a, C, W, "leaf pass" if ok else "leaf fail", len(sol), ok))
    print(a, Counter(x[3] for x in result), flush=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input", help="trusted local output of toral script")
    p.add_argument("scan", help="trusted local output of hypercharge script")
    args = p.parse_args()
    with open(args.input, "rb") as f:
        data = pickle.load(f)
    with open(args.scan, "rb") as f:
        ds = pickle.load(f)
    with ProcessPoolExecutor(max_workers=8) as p:
        result = sum(p.map(one, zip(data, ds)), [])
    assert Counter(x[3] for x in result) == {"leaf pass": 240, "parent fail": 72}
    assert sum(x[4] for x in result) == 34224 and sum(x[5] for x in result) == 240
    print(
        "summary",
        Counter(x[3] for x in result),
        "branches",
        sum(x[4] for x in result),
        "passed",
        sum(x[5] for x in result),
        flush=True,
    )
