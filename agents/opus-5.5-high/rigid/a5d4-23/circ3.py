# ruff: noqa  (scratch)
"""Analysis of stage B of circ2: lowest passing degree distribution; the circuits with no passing
source up to degree 40, and why their live towers fail (inequality parts)."""
from a5 import *
from k1 import K1, congruence, full
out = pickle.load(open(VPKL / 'circ2B_A54D4_23.pkl', 'rb'))
def lowest(o):
    idx, n0, gi, c, low = o
    cand = list(low) + ([gi[1]] if gi[0] == 'pass' else [])
    return min(cand) if cand else None
print('stage B lowest passing degree:', sorted(Counter(lowest(o) for o in out).items(), key=lambda x: (x[0] is None, x[0])))
und = [o for o in out if lowest(o) is None]
print('undecided', len(und), Counter((o[2][0], tuple(sorted(o[3].items()))) for o in und))
cm = load(); vs, _ = all_vertices(cm); c = cm.singlets(E23, Y23)
for o in und[:3]:
    idx, n0 = o[0], o[1]
    S = [c[i] for i in idx]
    k = K1(cm, vs, S, n0)
    print('circuit', idx, n0, 'I:', o[2])
    for q in sorted(cm.fset - set(S)):
        n1 = k.tower(q)
        if n1 is None: continue
        r = k.classify([q], n1, dmax=40)
        if r[0] != 'alive': continue
        for t in range(3):
            n = [a + t * b for a, b in zip(n1, n0)]
            d, tw, h, need = k.member([q], n)
            print('   tower t=%d deg %d cong %s ineq %s h %s need %s' % (t, d, congruence(tw, h, need), full(h, need), [str(x) for x in h], need))
        break
    # I
    for t in range(1, 4):
        d, tw, h, need = k.member([], [t * x for x in n0])
        print('   I^%d deg %d cong %s ineq %s h %s need %s' % (t, d, congruence(tw, h, need), full(h, need) if congruence(tw, h, need) is None else '-', [str(x) for x in h], need))
