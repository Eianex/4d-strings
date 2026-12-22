"""One exact SM-index, electrically integral, D/F-matter-flat witness."""

import argparse
import pickle
from collections import Counter, defaultdict

import sympy as sp
from opus_e6_mixed_hypercharge import VALUES
from opus_e6_repetition_embeddings import decomp, one
from opus_e6_repetition_hypercharge import multiplets, signed_index


def check(job):
    a, groups, _, _, _, good = one(job, expected_roots=30)
    color, weak = {3: -1}, {2: 1}
    assert (color, weak) in [(c, w) for c, w, _ in good]
    Y = sp.Matrix(
        [
            0,
            -sp.Rational(5, 3),
            -sp.S.Half,
            -sp.Rational(1, 3),
            -sp.Rational(2, 3),
            sp.Rational(3, 2),
            -1,
            -1,
            1,
            0,
            0,
            0,
            0,
            0,
        ]
    )
    _, spec, gram, _ = job
    G = sp.Matrix(gram.tolist())
    assert (2 * Y.T * G * Y)[0] == sp.Rational(10, 3)
    assert groups[3][1] == groups[2][1] == 2
    assert [(i, tuple(h * G * Y)) for i, (_, _, h) in enumerate(groups)] == [
        (0, (0, 0)),
        (1, (0, 0)),
        (2, (0, -1)),
        (3, (0, 0)),
        (4, (0, 0)),
    ]
    N, _, reps = multiplets(job, groups, color, weak, 420, return_basis=True)
    b, p = N.gauss_jordan_solve(Y)
    assert not len(p)
    for rep, rs in signed_index(reps).items():
        co = Counter()
        for q, n in rs.items():
            co[(sp.Matrix([q]) * b)[0]] += n
        assert {k: n for k, n in co.items() if n} == {
            sp.Rational(x): n for x, n in VALUES.get(rep, {}).items()
        }
    C, W = groups[3][2][::-1, :], groups[2][2]
    T8 = W[0, :] + 2 * W[1, :]
    R = sp.Matrix.vstack(C, W[0, :])
    for S in spec.values():
        for q, r, p in S:
            q = sp.Matrix(q)
            c = C * q
            w = (W * q)[0]
            assert ((Y.T * q)[0] + w / 2 + (c[0] + 2 * c[1]) / 3).q == 1

    # Resolve actual chiral SM singlets at fixed sector, spin and
    # central charge. Their q is unique in the full Cartan.
    hist = defaultdict(Counter)
    for sec, S in spec.items():
        for (q, r, p), n in S.items():
            if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
                continue
            q = sp.Matrix(q)
            if (Y.T * q)[0]:
                continue
            cen = tuple(N.T * q)
            lab = tuple(map(int, R * q))
            hist[sec, tuple(map(sp.Rational, r)), cen][lab] += n
    support = sp.Matrix(
        [
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
            [0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0],
            [0, -1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1],
            [0, 1, -1, 0, -1, -1, -1, 0, 1, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, -1, 0, -1, 0, 0, 0, 0, 0],
        ]
    ).T
    sector = (0, 0, 0, 0, 0, 3, 3)
    r0 = (-sp.S.Half, sp.S.Half, sp.S.Half, -sp.S.Half)
    r3 = (-sp.S.Half, 0, sp.S.Half, 0)
    for i, sec in enumerate(sector):
        q = support[:, i]
        assert not any(R * q) and not (Y.T * q)[0]
        rs = decomp(hist[sec, r0 if sec == 0 else r3, tuple(N.T * q)])
        assert rs[0, 0, 0] == 1
    assert tuple(T8 * support) == (0, 0, 0, 0, 0, 2, -2)
    assert support.rank() == 5 and not any(support * sp.ones(7, 1))
    roots = {
        tuple(map(sp.Rational, q))
        for (q, r, p), n in spec[0].items()
        if r[0] == 1 and not any(r[1:]) and any(q)
    }
    assert all(
        tuple(support[:, i] - support[:, j]) not in roots
        for i in range(7)
        for j in range(i)
        if sector[i] == sector[j]
    )
    # Some broken root pairs could lock, so do not equate root
    # survival with rank alone. Seven positive roots have no
    # accessible target state from any VEV, hence survive.
    weights = defaultdict(set)
    for sec, S in spec.items():
        for q, r, p in S:
            weights[sec, tuple(map(sp.Rational, r))].add(tuple(map(sp.Rational, q)))
    survivors = []
    for alpha in roots:
        if alpha < tuple(-t for t in alpha):
            continue
        if not any(
            tuple(q + t * x for q, x in zip(support[:, i], alpha))
            in weights[sec, r0 if sec == 0 else r3]
            for i, sec in enumerate(sector)
            for t in (-1, 1)
        ):
            survivors.append(alpha)
    assert len(survivors) == 7
    # Equal |v|^2 yields all 14 diagonal D=0 and the above root-pair
    # exclusion yields every off-diagonal canonical D=0.
    # All support R2=0: H-momentum vetoes every support-only W term.
    # An external F source must have R2=-1 (untwisted plane 2);
    # R2=0 exceeds picture budget, fractional R2 fails integrality.
    # All 48 possible external charges are outside the entire
    # rational span of the seven VEV charges: no completions.
    count = Counter()
    for sec, S in spec.items():
        for (q, r, p), n in S.items():
            if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r) or r[2] != -sp.S.Half:
                continue
            count["plane2"] += n
            q = sp.Matrix(q)
            assert support.row_join(-q).rank() > support.rank()
    assert count == {"plane2": 48}
    print(a, "support", support.T, "F screen", count, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input", help="trusted local pickle from opus_e6_monodromy4_toral")
    with open(p.parse_args().input, "rb") as f:
        data = pickle.load(f)
    check(next(j for j in data if j[0] == (0, 0, 1, 0, 1, 1)))
