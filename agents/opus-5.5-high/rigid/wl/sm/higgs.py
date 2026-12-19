# ruff: noqa
"""Doublet mass graph (mu terms), light doublets, and which H_u enter the allowed top Yukawas."""
import sys, pickle
from collections import defaultdict
import networkx as nx
from smv import *
mi, which, src = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
dmax = int(sys.argv[4]) if len(sys.argv) > 4 else 8
V = Vac(mi, which); M = V.M
S = V.S0 if src == 'old' else pickle.load(open(src, 'rb'))['S']
vac = Vacuum(V, S, dmax)
by = defaultdict(list)
for q in vac.mult:
    if q not in vac.Sset:
        a, b, c, y = V.sm(q); by[(a, b, c), y].append(q)
Hd, Hu = by[(0, 0, 1), Fr(-1, 2)], by[(0, 0, 1), Fr(1, 2)]
G = nx.Graph(); G.add_nodes_from([('d', i) for i in range(len(Hd))] + [('u', j) for j in range(len(Hu))])
mu = {}
for i, x in enumerate(Hd):
    for j, y in enumerate(Hu):
        d, n, r = vac.term([x, y], min_vevs=1)
        if d is not None:
            G.add_edge(('d', i), ('u', j)); mu[i, j] = d
print('mu-type terms (Hd i, Hu j): degree', mu)
mt = nx.bipartite.maximum_matching(G, top_nodes=[('d', i) for i in range(len(Hd))])
print('generic rank', len(mt) // 2, 'Hd with no mass term', [i for i in range(len(Hd)) if G.degree[('d', i)] == 0],
      'Hu with no mass term', [j for j in range(len(Hu)) if G.degree[('u', j)] == 0])
c3 = (0, 1) if mi == 13 else (1, 0)
Q = by.get(((*c3, 1), Fr(1, 6)), []); u = by.get(((c3[1], c3[0], 0), Fr(-2, 3)), [])
ty = defaultdict(list)
for a, q in enumerate(Q):
    for b, uu in enumerate(u):
        for j, h in enumerate(Hu):
            d, n, r = vac.term([q, uu, h])
            if d is not None:
                ty[j].append((a, b, d))
print('top-Yukawa couplings by Hu index:', dict(ty))
print('twists Hu', [V.twist[h] for h in Hu], 'Hd', [V.twist[h] for h in Hd])
