# ruff: noqa  (scratch)
from a5 import *
res = pickle.load(open(VPKL / 'a38_res_s3.pkl', 'rb'))
si, S, n0, st, gio, c, low = res[0]
p = pickle.load(open(PKL / 'census_A38.pkl', 'rb'))['planes'][8]
a = (0, 0, 0, 2, 4, 1, 2, 0, 0, 2, 0, 2, 2, 1, 4, 0, 0, 0, 0, 0, 0, 0)
cm = V.CensusModel('A3^8', [int(x) for x in p['u']], [int(x) for x in p['w']], a)
rec = pickle.load(open(HERE / '..' / 'census' / 'vacua' / 'hyp_A38_9_K0.pkl', 'rb'))[0]
from cv import Census, MODELS
X = Census(*MODELS['A38_9']); e, Y = X.embs[rec['emb']], rec['Y']
cands = cm.singlets(e, Y)
print('ncand', len(cands)); print('idx', [cands.index(s) for s in S]); print('n0', n0)
print('E', [[str(x) for x in v] for v in e]); print('Y', [str(x) for x in Y])
print('U', [int(x) for x in p['u']]); print('W', [int(x) for x in p['w']])
print(gio, c, low[:8])
