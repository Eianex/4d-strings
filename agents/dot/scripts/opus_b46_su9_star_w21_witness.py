"""Nonzero formal W17 fourth jets in the six twisted spectator fibres."""

import json
from itertools import product
from pathlib import Path

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS, FIBRES
from opus_b46_su9_star_f9 import dressed_wedge
from opus_b46_su9_star_f10_d2 import K, extend, ring
from opus_b46_su9_star_f12_channels import model
from opus_b46_su9_star_f15_higher import exterior_frame
from opus_b46_su9_star_s3 import PERMS
from opus_b46_su9_star_series import Series


def leading_geometry(A):
    """Check Cartan patterns of the W21 direct contact at background."""
    x = A[:3, 3]
    _, L = exterior_frame(A)
    off = sp.Matrix([[0, x[2], -x[1], x[0]]])
    assert not any(off * L[:, :2])

    e = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    z = (0,) * 4

    def diff(a, b):
        return tuple(v - w for v, w in zip(e[a], e[b], strict=True))

    def neg(v):
        return tuple(-x for x in v)

    edges = [diff(i, 3) for i in range(3)]
    choices = [z, *edges, *(neg(v) for v in edges)]
    for v in product(choices, repeat=4):
        total = tuple(sum(xs) for xs in zip(*v, strict=True))
        if total == z:
            p = tuple(v.count(w) for w in edges)
            assert p == tuple(v.count(neg(w)) for w in edges)
            assert len(set(p)) < 3  # some transposition fixes squared arms
        for i in range(3):
            target = tuple((1 if j != i else -2) if j < 3 else 0 for j in range(4))
            if total == target:
                assert v.count(neg(edges[i])) == 2
                assert all(v.count(edges[j]) == 1 for j in range(3) if j != i)
    print("All W21 leading direct arm patterns have an odd stabilizer", flush=True)


def twisted(T, R, m, *, adjoints=0):
    p, q = PERMS

    def compose(a, b):
        return tuple(a[b[i]] for i in range(9))

    group = (tuple(range(9)), p, q, compose(p, q), compose(q, p), compose(p, compose(q, p)))
    sign = (1, -1, -1, 1, 1, -1)
    # Three repetitions of the same neutral TRI and one minimal
    # spectator triangle; ordered wedges are transported without sorting.
    tri = (0, 3, 6)
    species = (0, 0, 0, 1)
    xs = (T.C, T.Cs)
    result = {}
    for i in (12, 15, 18, 21, 23, 26):
        labels = (FIBRES[i][0], tri, tri, tri)
        assert all(len({ASS[f] for f in t}) == 3 for t in labels)
        val = T.R.zero
        for g, eps in zip(group, sign, strict=True):
            block = T.cv(eps)
            for j, (c, t) in enumerate(zip(species, labels, strict=True)):
                rot = tuple(g[f] for f in t)
                words = ((0,) * adjoints, (), ()) if j == 0 else ((), (), ())
                wedge = dressed_wedge(T, rot, words)
                block = T.mul(block, T.dot(xs[c], wedge))
            val += block
        jet = 4 if not adjoints else 2
        assert not any(val.get((j,), R.zero).rem(m) for j in range(jet)), i
        z = val.get((jet,), R.zero).rem(m)
        assert z and set(z) == {(0,)}, i
        result[i] = K.to_sympy(z.const())
        print(i, f"W{17 + adjoints} t^{jet} coefficient", result[i], flush=True)
    return result


def run():
    data, args, W9 = model()
    file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    payload = json.loads(file.read_text())
    R, _ = ring("q", K)

    def decode(v):
        return R.from_dict(
            {(int(j),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for j, b in v.items()}
        )

    m = decode(payload["modulus"])
    ds = [[R(K.from_sympy(x)) for x in args[0]], [decode(x) for x in payload["d2"]]]
    extend(data, args, R, ds, 5, W9, modulus=m)
    T = Series(*data[:3], ds[:4], 4, parameters=R, modulus=m)
    leading_geometry(data[0])
    twisted(T, R, m)
    twisted(T, R, m, adjoints=2)


if __name__ == "__main__":
    run()
