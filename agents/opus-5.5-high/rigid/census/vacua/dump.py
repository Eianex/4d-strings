# ruff: noqa  (scratch)
"""Print exact test data (embedding, Y, support indices into sorted candidates, n0) for a support.
argv: tag ri seed support_index [suffix]"""
import sys, pickle
from cv import *
import strings4d.rigid_census_vacua as V
tag, ri, seed, si = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
suf = sys.argv[5] if len(sys.argv) > 5 else ''
R = pickle.load(open(str(HERE / f'hyp_{tag}_K0') + '.pkl', 'rb'))[ri]
sup = pickle.load(open(str(HERE / f'vac2_{tag}_{ri}_s{seed}') + suf + '.pkl', 'rb'))[si]
name, pi, a = MODELS[tag]
X = Census(name, pi, a); M = X.M
e, Y = X.embs[R['emb']], R['Y']
print('E =', [[str(x) for x in v] for v in e])
print('Y =', [str(x) for x in Y])
print('kY', 2 * M.ip(Y, Y))
S = sup['S']
cands = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e) and M.ip(q, Y) == 0))
print('ncand', len(cands))
print('idx', [cands.index(s) for s in S])
print('n0', sup['n0'])
print('kernel', sup['kernel'])
print('U', list(X.plane['u'])); print('W', list(X.plane['w'])); print('A', a)
