# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import sys
from fractions import Fraction as F
import dhit, cent2
import test_rigid_vi_three as vt
for i in map(int, sys.argv[1:]):
    em,eff,D,groups,gam=dhit.setup(dhit.C[i])
    hops=[[(r,F(1)) for r in em.ops[a]] for a in range(3)]+[[(vt._neg(r),F(1)) for r in em.ops[a]] for a in range(3)]
    cc=cent2.centraliser(em,hops); lams=cent2.simple_roots(cc,D)
    tr=[vt._root_index()[cc[l][1][0]] for l in lams]
    assert all(em.tc(cc[l][1][0])==l for l in lams)
    print(i, D, len(eff), sum(k for k,_ in cc.values()), tr, flush=True)
