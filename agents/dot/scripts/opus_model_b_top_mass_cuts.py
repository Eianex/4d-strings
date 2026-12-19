"""Finite top-participant mass cut list and five nonzero Higgs witnesses."""

from collections import Counter
from itertools import combinations

import sympy as sp
from opus_model_b_higher import Search, current_norms
from opus_model_b_yukawa import F, S, dot, f5, f6, lift

from strings4d import front_a8 as a8

FORCED = frozenset((50, 229, 233, 250, 320, 332))
PHYSICAL = {
    32: (215, 1, 32),
    324: (215, 283, 250, 324, 332),
    330: (215, 284, 250, 320, 330),
    318: (215, 285, 250, 318, 332),
    327: (215, 286, 250, 320, 327),
}


def mass_cuts(q, ph):
    st = q.st
    p215 = [j for j in a8.states_with(st, ph, a8.LAB["Hd"])
            if a8.sm_component(st[j][1]) == a8.neg_component(a8.sm_component(st[215][1]))]
    p74 = [j for j in a8.states_with(st, ph, (-1, False, F(-2, 3)))
           if a8.sm_component(st[j][1]) == a8.neg_component(a8.sm_component(st[74][1]))]
    pairs = [(215, j) for j in p215] + [(74, j) for j in p74] + [(8, i) for i in (23, 26, 36)]
    bad = {}
    counts = {}
    for n in range(3, 8):
        v = n-2
        a, b = q.index(v//2), q.index(v-v//2)
        counter = Counter()
        for i, j in pairs:
            k = (-q.pack[i]-q.pack[j], (-q.sec[i]-q.sec[j]) % 6)
            for (p, h), aa in a.items():
                for bb in b.get((k[0]-p, (k[1]-h) % 6), []):
                    for x in aa:
                        if x and bb and x[-1] > bb[0]:
                            continue
                        ix = (i, j, *x, *bb)
                        if sum(ph[z] for z in ix) % 1 != a8.PHI_W:
                            continue
                        if q.screen(tuple(sorted(q.types[z] for z in ix))) != "allowed":
                            continue
                        pool = frozenset((*x, *bb))-FORCED
                        counter[i] += 1
                        if not any(z <= pool for z in bad):
                            for z in list(bad):
                                if pool < z:
                                    bad.pop(z)
                            bad[pool] = ix
        counts[n] = counter
    return bad, counts


def verify(data, s):
    st = list(data)
    q = Search(data, s, f6.a5_of(f6.MODEL_B[0]))
    ph = [a8._fr((dot(data[x][:3], S[:3])-(x[2][1]+s[1])/3) % 1) for x in st]
    bad, counts = mass_cuts(q, ph)
    assert counts == {3: {215: 1}, 4: {}, 5: {215: 109, 74: 18},
                      6: {215: 145, 74: 72}, 7: {74: 219, 8: 108}}
    assert Counter(map(len, bad)) == {1: 9, 2: 36, 3: 73, 4: 44, 5: 36}
    assert {next(iter(z)) for z in bad if len(z) == 1} == {
        32, 324, 330, 318, 327, 333, 321, 334, 322,
    }
    norms = current_norms()
    for i, ix in PHYSICAL.items():
        assert bad[frozenset((i,))] == ix
        n = len(ix)
        fix = (0, 1, 2) if n == 3 else (0, 1, 3)
        left = sp.Matrix([q.wv[j] for j in ix])
        left = left*left.T*sp.Rational(36, q.qden**2)
        lg = tuple(left[a, b] for a, b in combinations(range(n), 2))
        block, = [b for b in q.blocks(ix)
                  if all(k == int(j not in fix) for j, (_, _, k) in enumerate(b))]
        assert q.gram(ix, block, fix) == lg
        if n == 5:
            assert q.norm_min(ix) == F(7, 3)
        for h, qr, pc in block:
            if pc:
                axis = next(a for a, x in enumerate(h) if x)
                if axis == 1:
                    assert qr[:3] == (-6, 0, 6)
                else:
                    assert norms[axis, h[axis]][tuple(x//6 for x in qr[3:])] > 0
    print("counts", counts, "minimal subsets", Counter(map(len, bad)))
    print("Physical Higgs coefficients:", PHYSICAL)


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    verify(data, s)


if __name__ == "__main__":
    check()
