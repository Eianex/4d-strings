# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import sys, time, pickle
from fractions import Fraction as F
import alib, cent2
import test_rigid_vi_three as vt

name = sys.argv[1]
e = alib.emb(name) if name in vt._WEAK else alib.Blocks(eval(sys.argv[2]))
if name in vt._WEAK:
    hops = [[(r, F(1))] for c in e.col for r in (c, vt._neg(c))]
    hops += [[(r, F(1)) for r in e.wk], [(vt._neg(r), F(1)) for r in e.wk]]
else:
    hops = [[(r, F(1))] for c in e.col for r in (c, vt._neg(c))] + [e.jp, e.jm]
t = time.time()
cc = cent2.centraliser(e, hops)
print(name, 'roots', sum(k for k, _ in cc.values()), 'mult>1', sum(1 for k, _ in cc.values() if k > 1),
      round(time.time() - t))
sr = cent2.simple_roots(cc, len(e.t))
print('simple', len(sr), [vt._root_index()[cc[lam][1][0]] for lam in sr])
pickle.dump((cc, sr), open(f'{alib._S}/cent_{name}.pkl', 'wb'))
