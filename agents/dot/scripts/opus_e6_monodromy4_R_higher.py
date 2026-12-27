"""All-norm triality integrality on the equal-nonabelian-level embeddings."""

import argparse
import pickle
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import sympy as sp
from opus_e6_mixed_hypercharge import affine_forms
from opus_e6_monodromy2_hypercharge import branches
from opus_e6_monodromy4_integrality import congruence
from opus_e6_repetition_hypercharge import multiplets, signed_index
from sympy.matrices.normalforms import hermite_normal_form


def one(job):
    j, diag = job
    a, groups, tested, good, count, nodes, sols = diag
    qset = sp.Matrix(sorted({tuple(q) for S in j[1].values() for q, r, p in S})).T
    den = sp.ilcm(*(t.q for t in qset))
    L = hermite_normal_form((den * qset).applyfunc(sp.Integer)) / den
    out = Counter()
    save = []
    for C, W in sols:
        k3 = sum(groups[i][1] for i in C)
        k2 = sum(groups[i][1] * (1 if z == 1 else 4) for i, z in W.items())
        if (k3, k2) != (2, 2):
            continue
        N, K, O = multiplets(j, groups, C, W, 420, return_basis=True)
        I = signed_index(O)
        cs, v0, D = affine_forms(I, N.cols, return_map=True)
        cr = sp.zeros(2, 14)
        wr = sp.zeros(1, 14)
        for i, e in C.items():
            cr += groups[i][2] if e == 1 else groups[i][2][::-1, :]
        for i, e in W.items():
            wr += groups[i][2][:1, :] if e == 1 else 2 * (groups[i][2][:1, :] + groups[i][2][1:, :])
        A = L.T * N * D
        offset = L.T * (N * v0 + wr.T / 2 + (cr[0, :] + 2 * cr[1, :]).T / 3)
        if not congruence(A, offset):
            out["parent fail"] += 1
            continue
        nfound = 0
        for trans in branches(cs, D.cols):
            Z = sp.Matrix(trans)
            if not congruence(A * Z[:, 1:], offset + A * Z[:, 0]):
                continue
            b0 = v0 + D * Z[:, 0]
            D1 = D * Z[:, 1:]
            xs = [
                (q, n)
                for q, n in O[1, 0, 1].items()
                if (sp.Matrix([q]) * b0)[0] == -sp.Rational(5, 6) and not any(sp.Matrix([q]) * D1)
            ]
            xb = [
                (q, n)
                for q, n in O[0, 1, 1].items()
                if (sp.Matrix([q]) * b0)[0] == sp.Rational(5, 6) and not any(sp.Matrix([q]) * D1)
            ]
            # Every Q-like multiplet's Y must be fixed in the integral branch:
            # it cannot move into the X class at other real parameter values.
            assert all(
                not any(sp.Matrix([q]) * D1) for rep in ((1, 0, 1), (0, 1, 1)) for q in O[rep]
            )
            assert (
                len(xs) == len(xb) == 1
                and xs[0][1] == xb[0][1] == 1
                and xs[0][0] == tuple(-x for x in xb[0][0])
            )
            nfound += 1
            save.append((C, W, b0, D1))
        assert nfound == 1
        out["integral branch X fixed"] += 1
    print(a, out, flush=True)
    return out, save


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input", help="trusted toral output")
    p.add_argument("scan", help="trusted embedding audit output")
    args = p.parse_args()
    with open(args.input, "rb") as f:
        data = pickle.load(f)
    with open(args.scan, "rb") as f:
        ds = pickle.load(f)
    with ProcessPoolExecutor(max_workers=8) as p:
        result = list(p.map(one, zip(data, ds)))
    print("total", sum((x[0] for x in result), Counter()), flush=True)
    assert sum((x[0] for x in result), Counter()) == {
        "integral branch X fixed": 48,
        "parent fail": 24,
    }
