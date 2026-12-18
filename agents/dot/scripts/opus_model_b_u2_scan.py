"""Reproducible, bounded search for Q + cubic-u + quintic-u supports.

No completeness claim for the random LP support search. For each tested
support, the semigroup membership check is exact at all orders.
"""

import argparse
from collections import Counter
from itertools import combinations_with_replacement

import numpy as np
from opus_model_b_higher import Search
from opus_model_b_semigroup import Semigroup
from opus_model_b_vacuum_audit import root_pairs
from opus_model_b_yukawa import S, dot, f5, f6, lift
from scipy.optimize import linprog

from strings4d import front_a8 as a8


def scan(data, s, samples):
    st = list(data)
    ph = [a8._fr((dot(data[x][:3], S[:3])-(x[2][1]+s[1])/3) % 1) for x in st]
    v = a8.neutral_singlets(st, s)
    t, d = f6.MODEL_B
    fac = f6.gauge_factors("diagonal", f6.a5_of(t), d)
    roots = {r for rs in fac.values() for r in rs}
    pairs = root_pairs(st, data, v, roots)
    edges = {tuple(sorted(ij)) for a in pairs for ij in pairs[a]}
    ta = a8.anomalous_direction(st, s)
    a = np.array([st[i][1] for i in v], float).T
    b = -np.array(ta, float)
    forced = {9, 50, 229, 233}
    rng = np.random.default_rng(1183)
    seen, stats = set(), Counter()
    q = Search(data, s, f6.a5_of(t))
    vw = {i: 1 << j for j, i in enumerate(v)}
    # All low-degree gauge+twist+R F sources, not merely the OPE screen.
    bad, target = set(), {}
    for j, p in enumerate(q.pack):
        target.setdefault(-p, []).append(j)
    for n in range(1, 5):
        for m in combinations_with_replacement(v, n):
            if not any((st[j][0]+sum(st[i][0] for i in m)) % 6 == 0
                       and (ph[j]+sum(ph[i] for i in m)) % 1 == a8.PHI_W
                       for j in target.get(sum(q.pack[k] for k in m), [])):
                continue
            mask = sum(vw[j] for j in set(m))
            if not any(z&mask == z for z in bad):
                bad.add(mask)
    assert len(bad) == 699
    ws = []
    one, two = q.index(1), q.index(2)
    for i in (163, 168, 171):
        key = (-q.pack[i]-q.pack[31], (-q.sec[i]-q.sec[31]) % 6)
        for (p, h), aa in one.items():
            for bb in two.get((key[0]-p, (key[1]-h) % 6), []):
                for xx in aa:
                    if xx[-1] > bb[0]:
                        continue
                    ix = (i, 31, *xx, *bb)
                    if sum(ph[z] for z in ix) % 1 != a8.PHI_W:
                        continue
                    if q.screen(tuple(sorted(q.types[z] for z in ix))) == "allowed":
                        ws.append(ix)
    assert len(ws) == 54

    def test(sup):
        if sup in seen:
            return False
        seen.add(sup)
        stats["new"] += 1
        if any(i in sup and j in sup for i,j in edges):
            return False
        stats["rootfree"] += 1
        mask = sum(vw[i] for i in sup)
        if any(z&mask == z for z in bad):
            return False
        stats["F<=5"] += 1
        try:
            g = Semigroup(st, sup, ph)
        except ValueError:
            stats["uncertified"] += 1
            return False
        stats["certified"] += 1
        if g.cidx:
            stats["cycling"] += 1
        if any(g.exists((j,)) for j in range(len(st))):
            return False
        stats["F R"] += 1
        pt = a8.d_flat_point(sup, st, ta)
        if pt is None:
            return False
        print("FOUND", sup, "point", pt, "stats", stats)
        return True

    for itr in range(samples):
        wit = ws[itr % len(ws)]
        f = forced | set(wit[2:])
        c = np.exp(rng.uniform(-3, 3, len(v)))
        bounds = [(1, None) if i in f else (0, None) for i in v]
        if itr % 2:
            selected = set(f)
            for i in rng.permutation(v):
                if all(tuple(sorted((i, j))) not in edges for j in selected):
                    selected.add(i)
            bounds = [(1, None) if i in f else (0, None) if i in selected else (0, 0)
                      for i in v]
        res = linprog(c, A_eq=a, b_eq=b, bounds=bounds, method="highs")
        if res.success:
            stats["LP"] += 1
            if test(tuple(sorted(i for i, x in zip(v, res.x, strict=True) if x > 1e-7))):
                break
        if itr % 1000 == 0:
            print(itr, stats, flush=True)
    print("DONE", stats)
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=12000)
    args = parser.parse_args()
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    scan(data, s, args.samples)
