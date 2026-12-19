# ruff: noqa  (scratch)
"""Couplings of the 7-vev vacuum with the library (sorted multiplets): mass matrices and their
generic rank, never-massive multiplets, Yukawas and B/L-violating operators of the light fields."""
import sys, time
from collections import Counter
from fractions import Fraction as f
import itertools
import networkx as nx
import strings4d.rigid_a5d4_23 as R
DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30
t0 = time.time()
cm = R.load(); verts = R.all_vertices(cm)
S = [cm.singlets(R.E23, R.Y23)[i] for i in R.S23]
IDX = tuple(int(x) for x in sys.argv[2].split(",")) if len(sys.argv) > 2 else R.S23
N0 = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else R.W23_VEV
S = [cm.singlets(R.E23, R.Y23)[i] for i in IDX]
import strings4d.rigid_wl_three as T
print("support", IDX, N0, "stabiliser", T.stabiliser(cm.M, R.E23, S), "conflict-free", cm.conflict_free(S))
k = R.vacuum(cm, verts, idx=IDX, n0=N0); mu = R.multiplets(cm, S)
print("all-order dead:", R.all_order_dead(R.vacuum(cm, verts, extra=False, idx=IDX, n0=N0)), flush=True)
Q = mu[3, 3, 2, f(1, 6)]; U = mu[-3, -3, 1, f(-2, 3)]; D = mu[-3, -3, 1, f(1, 3)]
Ub = mu[3, 3, 1, f(2, 3)]; Db = mu[3, 3, 1, f(-1, 3)]
Hd = mu[1, 1, 2, f(-1, 2)]; Hu = mu[1, 1, 2, f(1, 2)]; E = mu[1, 1, 1, f(1)]; Eb = mu[1, 1, 1, f(-1)]
c = lambda fs, mv=0: R.coupling(k, fs, min_vevs=mv, dmax=DMAX)
def mm(A, B, name):
    ent = {(i, j): c([x, y], 1) for i, x in enumerate(A) for j, y in enumerate(B)}
    G = nx.Graph(); G.add_nodes_from([('a', i) for i in range(len(A))] + [('b', j) for j in range(len(B))])
    G.add_edges_from((('a', i), ('b', j)) for (i, j), r in ent.items() if r[0] == 'pass')
    rk = len(nx.bipartite.maximum_matching(G, top_nodes=[('a', i) for i in range(len(A))])) // 2
    Gx = G.copy(); Gx.add_edges_from((('a', i), ('b', j)) for (i, j), r in ent.items() if r[0] == 'alive')
    rkx = len(nx.bipartite.maximum_matching(Gx, top_nodes=[('a', i) for i in range(len(A))])) // 2
    nev_a = [i for i in range(len(A)) if all(ent[i, j][0] in ('none', 'dead') for j in range(len(B)))]
    nev_b = [j for j in range(len(B)) if all(ent[i, j][0] in ('none', 'dead') for i in range(len(A)))]
    lows = sorted(r[1] for r in ent.values() if r[0] == 'pass')
    print(f'{name}: {len(A)}x{len(B)} rank {rk} (with undecided entries {rkx}); entries {dict(Counter(r[0] for r in ent.values()))}; lowest {lows[:6]}; never-massive rows {nev_a} cols {nev_b}', flush=True)
    return ent, nev_a, nev_b
eD = mm(Db, D, '(3,3)_-1/3 x (3b,3b)_1/3'); eU = mm(Ub, U, '(3,3)_2/3 x (3b,3b)_-2/3')
eH = mm(Hd, Hu, 'Y=-1/2 x Y=+1/2 doublets'); eE = mm(Eb, E, '(1,1)_-1 x (1,1)_+1')
hu, hd, dl, ul = eH[2], eH[1], eD[2], eU[2]
print('never-massive: Hu', hu, 'Hd/L', hd, 'd^c', dl, 'u^c', ul, f'{time.time()-t0:.0f}s')
for j in hu:
    print('  top Q u^c H_u[%d]:' % j, [c([Q[0], u, Hu[j]]) for u in U])
print('  top with any H_u, any u^c:', Counter(r for u in U for h in Hu for r in [c([Q[0], u, h])]))
print('  top with any H_u, light u^c:', Counter(c([Q[0], U[b], h])[1] for b in ul for h in Hu if c([Q[0], U[b], h])[0] == 'pass'))
for i in hd:
    print('  bottom/QLd Q d^c H_d[%d] with light d^c:' % i, [c([Q[0], D[b], Hd[i]]) for b in dl])
print('  Q d^c (H_d or L) with light d^c, any doublet:', Counter(r for b in dl for x in Hd for r in [c([Q[0], D[b], x])] if r[0] == 'pass'))
print('  u^c d^c d^c, light u^c and d^c:', [(a, b, cc, c([U[a], D[b], D[cc]])) for a in ul for b, cc in itertools.combinations_with_replacement(dl, 2)])
print('  QQQL any doublet:', Counter(c([Q[0], Q[0], Q[0], x])[0] for x in Hd))
print('  u^c u^c d^c e^c light u^c, d^c, any e^c:', Counter(r for a in ul for b in dl for e in E for r in [c([U[a], U[a], D[b], e])]))
print('  L L e^c lowest, any:', sorted(r[1] for x, y in itertools.combinations_with_replacement(Hd, 2) for e in E for r in [c([x, y, e])] if r[0] == 'pass')[:5])
print('done', f'{time.time()-t0:.0f}s')
