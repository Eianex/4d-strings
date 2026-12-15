# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Stabiliser peel of the Y solutions of a logged support (ycone pickle entry)."""
import vi, ysm, vac, pickle, random, sys
from fractions import Fraction as F
from embs import EMBS
name = sys.argv[1]; it = int(sys.argv[2])
e = vi.Emb(EMBS[name]); D = len(e.H)
S = pickle.load(open(f'local/scratch/vithree/ycone_{name}_0.pkl', 'rb'))['log'][it][0]
G = ysm.groups_of(vi.data()['states'], lambda q: tuple(int(x) for x in e.hw(q)), e.tc)
sols, st = ysm.search(G, D, [list(e.eff[i][1]) + [F(0)] for i in S], 100000)
print('S', S, len(sols), st)
for R in sols[:int(sys.argv[3]) if len(sys.argv) > 3 else 2]:
    Rr, piv = ysm.rref(R, D + 1)
    c = [F(0)] * D
    for i, p in enumerate(piv): c[p] = Rr[i][D]
    Y = [sum(c[k] * e.H[k][j] for k in range(D)) for j in range(22)]
    N = [i for i in range(len(e.eff)) if sum(a * b for a, b in zip(e.eff[i][1], c)) == 0]
    rnd = random.Random(1)
    vecs = [{q: x * F(rnd.randint(1, 97), rnd.randint(1, 89)) for q, x in e.eff[i][2].items()} for i in N]
    out, peel = vac.graded_stab(e, vecs, Y)
    print('Y', ' '.join(map(str, Y)), 'kY', 2 * vi.ip(Y, Y), 'N', len(N), 'dim', sum(out.values()), peel)
    print('   extra weights', sorted((w[:3], str(w[3]), k) for w, k in out.items() if w[:3] not in ((0, 0, 0),) and abs(w[0]) + abs(w[1]) == 0))
