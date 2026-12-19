"""Model B: gauge-strict support with family top sextic, but massive Higgs partners."""

from collections import Counter, defaultdict
from itertools import combinations, product

import sympy as sp
from opus_model_b_higher import Search, current_norms
from opus_model_b_vacuum_audit import root_pairs
from opus_model_b_yukawa import S, add, dot, f5, f6, lift, scale

from strings4d import front_a8 as a8

VEVS = (50, 95, 130, 139, 194, 229, 233, 250, 269, 271, 307, 319, 320, 324, 332)
D_POINT = (60, 1, 1, 1, 13, 1, 11, 18, 18, 12, 6, 6, 6, 12, 6)
KERNEL = (0, -1, -1, -1, -1, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0)
HIGGS = ((214, 282, 269, 307, 320), (214, 285, 250, 319, 332),
         (215, 283, 250, 324, 332), (220, 281, 269, 307, 324))


def verify(data, s):
    st = list(data)
    q = Search(data, s, f6.a5_of(f6.MODEL_B[0]))
    ph = [a8._fr((dot(data[x][:3], S[:3])-(x[2][1]+s[1])/3) % 1) for x in st]
    t, d = f6.MODEL_B
    roots = {r for rs in f6.gauge_factors("diagonal", f6.a5_of(t), d).values() for r in rs}
    assert set(VEVS) <= set(a8.neutral_singlets(st, s))
    assert a8.T20 in [st[i][1] for i in VEVS]
    assert not root_pairs(st, data, VEVS, roots)
    m, k = a8._kernel_vector(VEVS, st)
    assert k == list(KERNEL)
    assert m*sp.Matrix(D_POINT) == -sp.Matrix(a8.anomalous_direction(st, s))
    assert all(n > 0 for n in D_POINT)
    for _, w, _ in st:
        # Even without twist, no integral nonnegative gauge completion.
        assert not a8.completions(scale(-1, w), m, k)
    # Verify exact unbroken root generators including possible locking.
    index = {x: j for j, x in enumerate(st)}
    targets = defaultdict(set)
    for i in VEVS:
        sec, w, r = st[i]
        for a in roots:
            x = sec, add(w, a), r
            if x in index and data[x] == data[st[i]]:
                assert dot(w, a) == -1
                targets[index[x]].add(a)
    broken = {a for a in roots if any(dot(a, st[i][1]) for i in VEVS)}
    forced = set()
    while True:
        singles = {next(iter(r-forced)) for r in targets.values() if len(r-forced) == 1}
        if not singles:
            break
        forced.update(singles)
    assert len(broken) == 36 and forced == broken
    assert a8.fractional_states(VEVS, st, ph) == (54, 0)

    def completions(fixed, r_rule=True):
        return [(*fixed, *(i for i, n in zip(VEVS, mi, strict=True) for _ in range(n)))
                for deg, mi in a8.terms_all_orders(fixed, VEVS, st, ph, (m, k), r_rule)
                if deg >= 3]

    # The previously certified quartic kills only the extra Q5.
    assert not any(completions((8, i)) for i in (23, 26, 36))
    assert completions((8, 287)) == [(8, 287, 50, 233)]
    assert completions((23, 74, 215), False) == [(23, 74, 215, 250, 320, 332)]
    q.verify_sphere()  # Family sextic: nonzero physical sphere coefficient.
    hu = [i for i in a8.states_with(st, ph, a8.LAB["Hu"])
          if a8.sm_component(st[i][1]) == a8.sm_component(st[215][1])]
    hd = [i for i in a8.states_with(st, ph, a8.LAB["Hd"])
          if a8.sm_component(st[i][1]) == a8.neg_component(a8.sm_component(st[215][1]))]
    hgraph = {}
    for i, j in product(hu, hd):
        for ix in completions((i, j)):
            if q.screen(tuple(sorted(q.types[x] for x in ix))) == "allowed":
                assert (i, j) not in hgraph
                hgraph[i, j] = ix
    assert set(hgraph) == {(19, 200), (54, 338), (214, 282), (214, 285),
                          (215, 283), (218, 124), (220, 281)}
    assert all(hgraph[ix[:2]] == ix for ix in HIGGS)
    # Each Higgs mass below has a unique diagonal, convergent sphere block.
    norms = current_norms()
    for ix in HIGGS:
        assert q.norm_min(ix) == sp.Rational(7, 3)
        left = sp.Matrix([q.wv[i] for i in ix])
        left = left*left.T*sp.Rational(36, q.qden**2)
        lg = tuple(left[i, j] for i, j in combinations(range(5), 2))
        fix = (0, 1, 3)
        block, = [b for b in q.blocks(ix)
                  if all(k == int(j not in fix) for j, (_, _, k) in enumerate(b))]
        assert q.gram(ix, block, fix) == lg
        for h, qr, pc in block:
            if pc:
                axis = next(i for i, a in enumerate(h) if a)
                if axis == 1:
                    assert qr[:3] == (-6, 0, 6)
                else:
                    assert norms[axis, h[axis]][tuple(x//6 for x in qr[3:])] > 0
    # The three massive H_u have disjoint partners and only nonzero isolated
    # mass entries; no generic-rank assumption is needed.
    family = Counter()
    for i, j, h in product((23, 26, 36), a8.states_with(st, ph, a8.LAB["u"]),
                           a8.states_with(st, ph, a8.LAB["Hu"])):
        cp = [a8.sm_component(st[x][1]) for x in (i, j, h)]
        if any(sum(t[0][q] for t in cp) for q in range(3)) or sum(t[1] for t in cp):
            continue
        for ix in completions((i, j, h)):
            status = q.screen(tuple(sorted(q.types[x] for x in ix)))
            family[h, len(ix), status] += 1
    assert family == {(215, 8, "allowed"): 1, (220, 8, "allowed"): 1,
                      (54, 5, "H"): 3, (215, 6, "allowed"): 1,
                      (220, 6, "allowed"): 1, (214, 8, "allowed"): 2,
                      (214, 6, "allowed"): 2}
    print("D/F verified; family top:", family, "Higgs edges", hgraph)


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    verify(data, s)


if __name__ == "__main__":
    check()
