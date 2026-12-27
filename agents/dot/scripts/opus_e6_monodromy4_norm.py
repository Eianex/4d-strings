"""Enumerate every minimum-level SM hypercharge of monodromy 4."""

import argparse
import pickle
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import sympy as sp
from opus_e6_mixed_hypercharge import VALUES, affine_forms
from opus_e6_monodromy2_hypercharge import branches
from opus_e6_repetition_hypercharge import multiplets, signed_index


def one(job):
    j, diag = job
    a, groups, tested, good, count, nodes, sols = diag
    result = []
    for C, W in sols:
        N, K, O = multiplets(j, groups, C, W, 420, return_basis=True)
        I = signed_index(O)
        cs, v0, D = affine_forms(I, N.cols, return_map=True)
        sol = branches(cs, D.cols)
        assert sol
        cand = {}
        for trans in sol:
            Z = sp.Matrix(trans)
            b = v0 + D * Z[:, 0]
            D1 = D * Z[:, 1:]
            if D1.cols:
                b -= D1 * (D1.T * K * D1).inv() * D1.T * K * b
            ky = (2 * b.T * K * b)[0]
            cand[tuple(b)] = ky
        lo = min(cand.values())
        k3 = sum(groups[i][1] for i in C)
        k2 = sum(groups[i][1] * (1 if z == 1 else 4) for i, z in W.items())
        cr = sp.zeros(2, 14)
        wr = sp.zeros(1, 14)
        for i, e in C.items():
            cr += groups[i][2] if e == 1 else groups[i][2][::-1, :]
        for i, e in W.items():
            wr += groups[i][2][:1, :] if e == 1 else 2 * (groups[i][2][:1, :] + groups[i][2][1:, :])
        minima = {}
        for bt, ky in cand.items():
            if ky != lo:
                continue
            b = sp.Matrix(bt)
            y = N * b
            for rep, rs in I.items():
                co = Counter()
                for q, n in rs.items():
                    co[(sp.Matrix([q]) * b)[0]] += n
                assert {q: n for q, n in co.items() if n} == {
                    sp.Rational(x): n for x, n in VALUES.get(rep, {}).items()
                }
            bad = Counter()
            colorless = Counter()
            for S in j[1].values():
                for (q, r, p), n in S.items():
                    # Include every helicity for the global electric/triality test.
                    q = sp.Matrix(q)
                    c = cr * q
                    w = (wr * q)[0]
                    triality = (c[0] + 2 * c[1]) % 3
                    el = (y.T * q)[0] + w / 2
                    if (el + triality / 3).q != 1:
                        bad[triality, el] += n
            # Count actual SU3 singlet multiplets with fractional electric charge.
            for (u, v, w), rs in O.items():
                if u or v:
                    continue
                for q, n in rs.items():
                    Y = (sp.Matrix([q]) * b)[0]
                    if (Y + sp.Rational(w, 2)).q != 1:
                        colorless[Y, w] += n
            minima[bt] = (tuple(y), bad, colorless)
        result.append((a, C, W, k3, k2, lo, minima, len(sol)))
        print(
            a,
            C,
            W,
            "levels",
            k3,
            k2,
            lo,
            "minima",
            len(minima),
            "colorless",
            Counter(sum(v[2].values()) for v in minima.values()),
            "integral",
            sum(not v[1] for v in minima.values()),
            flush=True,
        )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input", help="trusted local output of toral script")
    p.add_argument("scan", help="trusted local output of hypercharge script")
    p.add_argument("--output")
    args = p.parse_args()
    with open(args.input, "rb") as f:
        data = pickle.load(f)
    with open(args.scan, "rb") as f:
        ds = pickle.load(f)
    with ProcessPoolExecutor(max_workers=8) as p:
        result = sum(p.map(one, zip(data, ds)), [])
    if args.output:
        with open(args.output, "wb") as f:
            pickle.dump(result, f)
    assert len(result) == 312
    assert sum(len(mm) for _, _, _, _, _, _, mm, _ in result) == 9696
    assert Counter(
        (k3, k2, lo) for a, C, W, k3, k2, lo, mm, n in result for m in mm.values() if not m[1]
    ) == {(2, 2, sp.Rational(10, 3)): 48, (2, 6, sp.Rational(10, 3)): 48}
    print(
        "summary",
        Counter((k3, k2, lo, len(mm)) for a, C, W, k3, k2, lo, mm, n in result),
        flush=True,
    )
    print(
        "integral",
        Counter(
            (k3, k2, lo) for a, C, W, k3, k2, lo, mm, n in result for m in mm.values() if not m[1]
        ),
        flush=True,
    )
    print(
        "no colorless fractionals",
        Counter(
            (k3, k2, lo) for a, C, W, k3, k2, lo, mm, n in result for m in mm.values() if not m[2]
        ),
        flush=True,
    )
