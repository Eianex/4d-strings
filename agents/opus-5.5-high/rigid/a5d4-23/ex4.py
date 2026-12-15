# ruff: noqa  (scratch)
from a5 import *
from nonab import multiplet_ids, invariant_component
cm = load(); M = cm.M
cands = cm.singlets(E23, Y23); S = [cands[i] for i in S23]
mid = multiplet_ids(cm); facs = M.factors()
print('vev multiplet ids', [mid[s] for s in S], 'multiplet sizes', [sum(1 for q in cm.fset if mid[q]==mid[s]) for s in S])
for k, d, psi, ms, r in V.sources(cm, S, 6):
    if r != 'pass': continue
    fs = [psi] + [S[i] for i in ms]
    print(d, ms, 'psi multiplet', mid[psi], invariant_component(cm, fs, facs, mid))
