# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Dump, for the test: the failing cores of a ycone log (as one component charge per field) and the
simple roots of the centraliser (as root triples (factor, i, j))."""
import vi, sys, re, cent
from embs import EMBS
name = sys.argv[1]; log = sys.argv[2]
e = vi.Emb(EMBS[name])
cores = [tuple(int(x) for x in re.findall(r'\d+', l.split('core', 1)[1])[1:])
         for l in open(log) if l.strip().startswith('core')]
fmt = lambda q: ' '.join(str(x) for x in q)
print('_CORES_' + name + ' = (')
for c in cores:
    print('    (' + ', '.join(repr(fmt(min(e.eff[i][2]))) for i in c) + ',),')
print(')')
cc = cent.centraliser(e)
sr = cent.simple_roots(e, cc)
ri = vi.root_index()
trip = []
for lam in sr:
    r = next(r for r in vi.all_roots() if e.tc(r) == lam)
    trip.append(ri[r])
print('_SIMPLE_' + name + ' =', tuple(trip))
print('# centraliser: rank', len(e.H), 'roots', sum(cc.values()))
