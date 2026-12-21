# ruff: noqa  (scratch)
"""A3^8 #9 (k_Y = 11/3, integer charges): rules on the kernel-1 supports of vac2 (seed 2),
hidden-group charges of the coloured states, all-order source classification."""
from a5 import *
import strings4d.rigid_a5d4_23 as R
t0 = time.time()
p = pickle.load(open(PKL / 'census_A38.pkl', 'rb'))['planes'][8]
a = (0, 0, 0, 2, 4, 1, 2, 0, 0, 2, 0, 2, 2, 1, 4, 0, 0, 0, 0, 0, 0, 0)
print('U', list(p['u'])); print('W', list(p['w']))
cm = V.CensusModel('A3^8', list(p['u']), list(p['w']), a); M = cm.M
print('fields', len(M.fields), 'distinct', len(cm.fset), 'anomalous', any(cm.L), f'{time.time()-t0:.0f}s', flush=True)
vs = R.all_vertices(cm)
print('charges with vertices', len(vs), 'all fields covered', all(q in vs for q in cm.fset), 'vertex counts', Counter(len(v) for v in vs.values()), f'{time.time()-t0:.0f}s', flush=True)
rec = pickle.load(open(HERE / '..' / 'census' / 'vacua' / 'hyp_A38_9_K0.pkl', 'rb'))[0]
from cv import Census, MODELS
X = Census(*MODELS['A38_9'])
e, Y = X.embs[rec['emb']], rec['Y']
assert X.fset == cm.fset
print('E', [[str(x) for x in v] for v in e]); print('Y', [str(x) for x in Y]); print('kY', 2 * M.ip(Y, Y))
print('net', V.net_families(M, e, Y) == T.target(3, 1))
mult = V.multiplets(M, e, Y)
print('fractional multiplets', sum(m for (nm, y), m in mult.items() if V.fractional(nm, y)))
SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 2
sups = pickle.load(open(HERE / '..' / 'census' / 'vacua' / f'vac2_A38_9_0_s{SEED}.pkl', 'rb'))
seen = set(); res = []
for si, sup in enumerate(sups):
    if sup['kernel'] != 1 or frozenset(sup['S']) in seen: continue
    seen.add(frozenset(sup['S']))
    S, n0 = sup['S'], sup['n0']
    assert X.conflict_free(S)
    st = T.stabiliser(M, e, S)
    k = R.KernelOne(cm, vs, S, n0)
    src, gio = k.sources(dmax=30)
    c = Counter(v[0] for v in src.values()); low = sorted(v[1] for v in src.values() if v[0] == 'pass')
    print(f'support {si}: {len(S)} vevs, |n0| = {sum(n0)}, stabiliser {st}, I: {gio}, towers {len(src)}: {dict(c)}, lowest passing {low[:8]}  {time.time()-t0:.0f}s', flush=True)
    res.append((si, S, n0, st, gio, dict(c), low))
# hidden charges of coloured states in the first support's unbroken group
S = res[0][1]
ub = [r for r in M.roots if all(M.ip(r, q) == 0 for q in S)]
facs = M.factors(ub)
col = next(c for c in facs if e[0] in c); weak = next(c for c in facs if e[2] in c)
hid = [c for c in facs if c is not col and c is not weak]
print('unbroken factor sizes', [len(c) for c in facs], 'hidden', [len(c) for c in hid])
tab = Counter()
for q in M.fields:
    lab = tuple(int(M.ip(q, v)) for v in e)
    colr = 'c' if lab[0] or lab[1] else '1'
    hch = tuple(int(any(M.ip(q, r) for r in c)) for c in hid)
    tab[colr, 'd' if lab[2] else 's', M.ip(q, Y), hch] += 1
for kk, v in sorted(tab.items(), key=str): print('  ', kk, v)
pickle.dump(res, open(VPKL / f'a38_res_s{SEED}.pkl', 'wb'))
