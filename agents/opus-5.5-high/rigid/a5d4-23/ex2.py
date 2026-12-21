# ruff: noqa  (scratch)
"""Degree-5 rule-passing sources of the 7-vev kernel-1 vacuum: details."""
from a5 import *
from strings4d.class_v_sources import factor_allowed
from strings4d.a8_masses import h_total
cm = load(); M = cm.M
cands = cm.singlets(E23, Y23); S = [cands[i] for i in S23]
vs, _ = all_vertices(cm)
srcs = V.sources(cm, S, 6)
print(Counter((k, d, r) for k, d, _, _, r in srcs))
fac = M.factors()
print('factors', [len(c) for c in fac])
def reps(q):
    return tuple(sum(1 for r in c if M.ip(q, r) > 0) for c in fac)   # number of positive inner products per factor ~ nontrivial
for k, d, psi, ms, r in srcs:
    if r != 'pass': continue
    fs = [psi] + [S[i] for i in ms]
    print('deg', d, 'vevs', ms, 'twists', [cm.twist[q] for q in fs], 'H', [tuple(map(str, cm.hmom[q])) for q in fs])
    print('    h_total', [str(x) for x in h_total(*[vs[q][0] for q in fs])], 'rights', [vs[q][0].right for q in fs])
    print('    psi Y', M.ip(psi, Y23), 'SM labels', [int(M.ip(psi, v)) for v in E23], 'factor charges', [reps(q) for q in fs])
