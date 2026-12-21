"""Nonzero u quartics, leading F correspondence, and nonzero u quintics."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product

import sympy as sp
from opus_model_b_higher import Search, current_norms
from opus_model_b_yukawa import F, S, add, dot, f5, f6, lift

from strings4d import front_a8 as a8

SOURCES = {39: 22, 51: 32, 58: 35}


def verify(data, s):
    st = list(data)
    q = Search(data, s, f6.a5_of(f6.MODEL_B[0]))
    ph = [a8._fr((dot(data[x][:3], S[:3])-(x[2][1]+s[1])/3) % 1) for x in st]

    def allowed(ix):
        return (sum(q.pack[i] for i in ix) == 0
                and sum(st[i][0] for i in ix) % 6 == 0
                and sum(ph[i] for i in ix) % 1 == a8.PHI_W
                and q.screen(tuple(sorted(q.types[i] for i in ix))) == "allowed")

    def blocks(ix):
        fix = (0, 1, 2)
        left = sp.Matrix([q.wv[i] for i in ix])
        left = left*left.T*sp.Rational(36, q.qden**2)
        lg = tuple(left[a, b] for a, b in combinations(range(4), 2))
        block, = [b for b in q.blocks(ix)
                  if all(k == int(j == 3) for j, (_, _, k) in enumerate(b))]
        rg = q.gram(ix, block, fix)
        assert lg == (-48, 6, -30, -30, 6, -48)
        assert rg == (-12, -30, -30, -30, -30, -12)
        # Absolute radial convergence in all three possible degenerations.
        assert min(2+F(lv+rv, 36) for lv, rv in zip(lg, rg, strict=True)) == F(1, 3)
        return block

    current = current_norms()
    roots = current[0, 1]
    quartics = {}
    count = Counter()
    for i, j in product(SOURCES, (31,)):
        out = []
        for x, y in combinations_with_replacement(q.sing, 2):
            ix = (i, j, x, y)
            if not allowed(ix):
                continue
            fx = (SOURCES[i], 50, x, y)
            assert allowed(fx)
            a, b = blocks(ix), blocks(fx)
            assert a == b
            h, qr, pc = a[3]
            assert h == (1, 0, 0) and pc == 1
            assert roots[tuple(z//6 for z in qr[3:])] == sp.Rational(1, 2)
            # The first two fermion exponentials have equal total full
            # charges in both correlators (and the same spin/ghost charges).
            # The associative ordered cocycle ratio is therefore confined
            # to their first multiplication, independent of x,y.
            assert add(st[i][1], st[j][1]) == add(st[fx[0]][1], st[50][1])
            assert add(st[i][2], st[j][2]) == add(st[fx[0]][2], st[50][2])
            assert add(data[st[i]], data[st[j]]) == add(data[st[fx[0]]], data[st[50]])
            assert st[i][0] == st[j][0] == st[fx[0]][0] == st[50][0] == 2
            # Left/right exponent at variable z gives
            # |z|^(-5/3)|1-z|^(-5/3)(1-z).
            # The reflection z -> 1-z makes this integral exactly half
            # the strictly positive, finite symmetric complex beta.
            count[tuple(z//6 for z in qr[3:])] += 1
            out.append((x, y))
        quartics[i] = out
    assert {i: len(v) for i, v in quartics.items()} == {39: 9, 51: 9, 58: 9}
    assert sorted(count.values()) == [9, 9, 9]
    # No lower-order F-source and no other quartic F term for these X
    # anywhere among the 75 singlet fields, even outside a chosen support.
    for i, j in SOURCES.items():
        assert not any(sum(q.pack[k] for k in (j, x)) == 0
                       and sum(st[k][0] for k in (j, x)) % 6 == 0
                       and sum(ph[k] for k in (j, x)) % 1 == a8.PHI_W
                       for x in q.sing)
        assert not any(allowed((j, *batch))
                       for batch in combinations_with_replacement(q.sing, 2))
        terms = {batch for batch in combinations_with_replacement(q.sing, 3)
                 if allowed((j, *batch))}
        assert terms == {tuple(sorted((50, *p))) for p in quartics[i]}
        assert all(j not in batch for batch in terms)
    print("27 physical u quartics and 27 proportional F-source coefficients.")
    print("All degree-4 F terms for 22/32/35 exhaustively paired.")
    # The next three entries (sector-3 u versus mirror31) first occur
    # at degree five. Two blocks at fixed picture are conjugate Gram
    # patterns under swapping the integrated points; Cauchy-Schwarz proves
    # strict dominance of the diagonal integral for equal coefficient norms.
    quintics = {}
    one, two = q.index(1), q.index(2)
    for i in (163, 168, 171):
        out = []
        target = (-q.pack[i]-q.pack[31], (-q.sec[i]-q.sec[31]) % 6)
        for (p, h), aa in one.items():
            for bb in two.get((target[0]-p, (target[1]-h) % 6), []):
                for xx in aa:
                    if xx[-1] > bb[0]:
                        continue
                    ix = (i, 31, *xx, *bb)
                    if not allowed(ix):
                        continue
                    left = sp.Matrix([q.wv[z] for z in ix])
                    left = left*left.T*sp.Rational(36, q.qden**2)
                    pairs = list(combinations(range(5), 2))
                    lg = tuple(left[a, b] for a, b in pairs)
                    assert lg == (-18, -18, -18, -18, -30, -30, 6, 6, -30, -30)
                    assert q.norm_min(ix) == F(7, 3)
                    fix = (0, 1, 2)
                    bs = [b for b in q.blocks(ix)
                          if all(k == int(j not in fix) for j, (_, _, k) in enumerate(b))]
                    assert len(bs) == 2
                    perm = (0, 1, 2, 4, 3)
                    rg = tuple(left[perm[a], perm[b]] for a, b in pairs)
                    assert rg != lg
                    assert {q.gram(ix, b, fix) for b in bs} == {lg, rg}
                    assert lg[pairs.index((1, 3))] != lg[pairs.index((1, 4))]
                    squares = []
                    for block in bs:
                        c = []
                        for hv, qr, pc in block:
                            if pc:
                                axis = next(a for a, v in enumerate(hv) if v)
                                c.append(current[axis, hv[axis]][tuple(z//6 for z in qr[3:])])
                        squares.append(sp.prod(c))
                    assert squares == [sp.Rational(1, 2)]*2
                    out.append(ix)
        quintics[i] = out
    assert {i: len(v) for i, v in quintics.items()} == {163: 18, 168: 18, 171: 18}
    print("54 nonzero u quintics, strict Cauchy-Schwarz with two blocks.")
    return quartics, quintics


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    verify(data, s)


if __name__ == "__main__":
    check()
