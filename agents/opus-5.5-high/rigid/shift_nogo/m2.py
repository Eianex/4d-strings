# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import base, test_rigid_vi_three as vt
from collections import Counter
st,gi,L,ch=vt._data()
ms=vt._multiplets()
for a,b in ((True,False),(False,True),(True,True)):
    s=base.make_sigma(a,b)
    mp={q:s(q) for q in st}
    assert set(mp.values())==set(st)
    msets={frozenset(m) for m in ms}
    print(a,b,'multiplets map',all(frozenset(mp[q] for q in m) in msets for m in ms),'L fixed',s(L)==L,
      Counter((st[q][0],st[mp[q]][0]) for q in st))
