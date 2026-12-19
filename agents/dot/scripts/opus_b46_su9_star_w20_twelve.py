"""First forbidden 12F spectator jets beyond F19 in the standard lift."""

import json
from itertools import combinations_with_replacement, product
from pathlib import Path

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS, FIBRES
from opus_b46_su9_star_f9 import dressed_wedge, spectator_triads, sumw
from opus_b46_su9_star_f10_d2 import K, coeff, extend, matrix_map, ring
from opus_b46_su9_star_f12_channels import model, q6
from opus_b46_su9_star_f15_higher import exterior_frame, structural_long
from opus_b46_su9_star_s3 import PERMS, colors, wedgeperm
from opus_b46_su9_star_series import Series, terms5


def geometry():
    """Cartan support and odd stabilizers for the next direct jets."""
    e = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    z = (0,) * 4

    def diff(a, b):
        return tuple(x - y for x, y in zip(e[a], e[b], strict=True))

    def neg(w):
        return tuple(-x for x in w)

    def add(*vs):
        return tuple(sum(a) for a in zip(*vs, strict=True))

    p, q = PERMS
    group = (p, q, tuple(p[q[p[i]]] for i in range(9)))
    assert len({tuple(colors(g)) for g in group}) == 3
    for i in range(3):
        (g,) = [g for g in group if colors(g)[i] == i]
        assert all(g[f] == f for f in ASS if ASS[f] == i)
        ids = (3, 2, 1)
        assert wedgeperm(colors(g), 3, -1)[ids[i], ids[i]] == 1

    f_moves = [diff(3, i) for i in range(3)]
    c_moves = [neg(v) for v in f_moves]
    ground_adj = [z, *f_moves, *c_moves]
    any_adj = [diff(i, j) for i, j in product(range(4), repeat=2)]
    # At t¹ an F, C, or one of the two adjoints can vary. For U no
    # such combination balances two depleted minority directions.
    sinks = [(2, -1, -1, 0), (-1, 2, -1, 0), (-1, -1, 2, 0)]
    with_matter_move = {
        add(v, a, b) for v, a, b in product(f_moves + c_moves, ground_adj, ground_adj)
    }
    with_adj_move = {add(a, b) for a, b in product(any_adj, ground_adj)}
    assert all(neg(s) not in with_matter_move | with_adj_move for s in sinks)

    # In a balanced fibre an off-line F/C variation needs one edge
    # of the same label and one diagonal. Adj variations need either
    # opposed edges of the same label or two diagonals. At most one
    # distinguished P label is ever used.
    for v, a, b in product(f_moves + c_moves, ground_adj, ground_adj):
        if add(v, a, b) == z:
            assert sorted((a, b)) == sorted((z, neg(v)))
    for a, b in product(any_adj, ground_adj):
        if add(a, b) == z:
            assert a == neg(b)

    # With no adjoints, at third jet of a balanced contact all
    # departures can only be one matched pair and one axial C.
    for vals in combinations_with_replacement([z, *f_moves, *c_moves], 3):
        if add(*vals) == z:
            n = [v for v in vals if any(v)]
            assert not n or (len(n) == 2 and n[0] == neg(n[1]))
    print("W17 cubic-jet and W19 first-jet support/stabilizer hypotheses verified", flush=True)


def leaves(data, R, ds, m):
    """Threshold Q5/Q6 cannot feed the leading or first hub jets."""
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    P = matrix_map(L.inv()[2:, :], R)
    Kframe = matrix_map(L[:, :2].T, R)
    T = Series(A, B, fs, ds[:3], 3, parameters=R, modulus=m)
    vs = []
    for species in ("s", "t"):
        vs.append(
            sumw(
                [
                    [T.cv(c) * val for val in dressed_wedge(T, t, w)]
                    for t, w, s, c in terms5()
                    if s == species
                ]
            )
        )
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        vs.extend(q6(T, mono, spectator_triads(i, t0)))
    assert len(vs) == 32
    for v in vs:
        g = T.mv(T.Ai, v)
        for k in (0, 1):
            assert not any(x.rem(m) for x in coeff(T, g, k))
        for k in (2, 3):
            assert not any(x.rem(m) for x in P(coeff(T, g, k)))
    for C in (T.C, T.Cs):
        assert all(not any(x.rem(m) for x in Kframe(coeff(T, C, k))) for k in (0, 1))
    for f, i in ASS.items():
        assert all(not coeff(T, [T.fs[f][j]], 1)[0].rem(m) for j in range(3))
        assert not T.fs[f][i].get((0,), R.zero) - R.one
    # Upgraded leaves Q7/Q8 are among the same neutral/spectator
    # word sums. At t⁰ and t¹ the structural test puts them in N.
    structural_long(data, R, ds, m, 20, jet=1)
    print("All 32 minimum leaves in N through t³; upgraded leaves in N through t¹", flush=True)


def run():
    geometry()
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
    extend(data, args, R, ds, 4, W9, modulus=m)
    leaves(data, R, ds, m)


if __name__ == "__main__":
    run()
