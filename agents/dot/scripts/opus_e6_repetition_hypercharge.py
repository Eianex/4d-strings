"""Exact first-moment obstruction to hypercharge in the rank-14 reconstruction.

Input: trusted local pickle produced by opus_e6_repetition_toral.py.
Every color/weak embedding passing the nonabelian index is tested, with
no restriction on the norm of the hypercharge or its denominator.
"""

import argparse
import pickle
from collections import Counter, defaultdict

import sympy as sp
from opus_e6_repetition_embeddings import decomp, one

Q = (1, 0, 1)
D = (1, 0, 0)
E = (0, 0, 0)
L = (0, 0, 1)
W4 = (0, 0, 3)
W5 = (0, 0, 4)
TARGET = {Q: sp.S.Half, D: -1, E: 6, L: -3}


def multiplets(job, groups, color, weak, expected_gross=312, return_basis=False):
    _, spec, gram, _ = job
    g = sp.Matrix(gram.tolist())
    constraints = []
    for i in color:
        constraints += (groups[i][2] * g).tolist()
    for i, inc in weak.items():
        rr = groups[i][2] * g
        constraints += rr[:1, :].tolist() if inc == 1 else rr.tolist()
    root_rows = sp.Matrix(constraints)
    null = sp.Matrix.hstack(*root_rows.nullspace())
    assert root_rows * null == sp.zeros(root_rows.rows, null.cols)

    labels = sp.zeros(3, g.rows)
    for i, orientation in color.items():
        h = groups[i][2]
        labels[:2, :] += h if orientation == 1 else h[::-1, :]
    for i, inc in weak.items():
        h = groups[i][2]
        labels[2, :] += h[:1, :] if inc == 1 else 2 * (h[:1, :] + h[1:, :])
    assert labels.rank() == 3

    # A commuting Cartan generator is y = null * v, for arbitrary v.
    # We keep all central coefficients null.T * q while subtracting
    # actual SU(3) x SU(2) characters. No guess of an abelian basis
    # or field-by-field assignment of Y is used.
    weights = defaultdict(Counter)
    gross = 0
    for sector in spec.values():
        for (q, r, _), n in sector.items():
            if r[0] != -sp.S.Half:
                continue
            p = sp.Matrix(q)
            lab = tuple(labels * p)
            assert all(x.q == 1 for x in lab)
            cen = tuple(null.T * p)
            weights[cen][tuple(map(int, lab))] += n
            gross += n
    assert gross == expected_gross
    result = defaultdict(Counter)
    for cen, dist in weights.items():
        for rep, n in decomp(dist).items():
            result[rep][cen] += n
    assert (
        sum(
            (a + 1) * (b + 1) * (a + b + 2) * (c + 1) // 2 * sum(rs.values())
            for (a, b, c), rs in result.items()
        )
        == gross
    )
    return (null, null.T * g * null, result) if return_basis else (null.cols, result)


def signed_index(out):
    index = {}
    for a, b, c in set(out) | {(b, a, c) for a, b, c in out}:
        if a < b:
            continue
        r = out[a, b, c].copy()
        for q, n in out[b, a, c].items():
            r[tuple(-x for x in q)] -= n
        index[a, b, c] = {q: n for q, n in r.items() if n}
    # Nonabelian chiral index must still match the earlier screen.
    assert {k: sum(v.values()) for k, v in index.items() if sum(v.values())} == {
        Q: 3,
        D: -6,
    }
    return index


def certificate(width, index):
    mom = {
        k: sp.Matrix([sum(z[i] * n for z, n in rs.items()) for i in range(width)])
        for k, rs in index.items()
    }
    v = lambda k: mom.get(k, sp.zeros(width, 1))  # noqa: E731
    # Three exact dependence witnesses. All rows represent signed
    # first moments, not absolute electric charge sums.
    witnesses = (
        ({Q: 8, E: 1}, 10),
        ({Q: 18, W4: -1, E: 1}, 15),
        ({Q: 4, W5: 3}, 2),
    )
    for k, (comb, residual) in enumerate(witnesses, 1):
        if not any(sum((n * v(t) for t, n in comb.items()), sp.zeros(width, 1))):
            assert sum(n * TARGET.get(t, 0) for t, n in comb.items()) == residual
            # Verify rank inconsistency independently of this concise certificate.
            keys = sorted(set(mom) | set(TARGET))
            a = sp.Matrix.vstack(*(v(t).T for t in keys))
            b = sp.Matrix([TARGET.get(t, 0) for t in keys])
            assert a.row_join(b).rank() == a.rank() + 1
            return k, a.rank(), residual
    raise AssertionError("No obstruction in this embedding")


def run(path):
    with open(path, "rb") as f:
        data = pickle.load(f)
    counts = Counter()
    for job in data:
        a, groups, _, _, _, good = one(job)
        for color, weak, _ in good:
            width, out = multiplets(job, groups, color, weak)
            k, rank, residual = certificate(width, signed_index(out))
            counts[k, rank, residual] += 1
            print(a, color, weak, k, rank, residual, flush=True)
    assert counts == {(1, 1, 10): 20, (2, 2, 15): 20, (3, 1, 2): 20}
    print("Certificates:", counts, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="trusted local pickle produced by the toral script")
    run(parser.parse_args().input)
