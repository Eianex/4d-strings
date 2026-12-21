# ruff: noqa  (scratch scan script)
"""Survey of Wilson-line backgrounds: A2(2) planes F in a Niemeier lattice, up to a per-component
invariant; for each: root system of I = F^perp, central shift classes mod I*, order-6 level-matched
classes up to sign. Usage: python survey.py NAME [max_pairs_per_u]. Output: survey_NAME.pkl + log."""
import sys, time, pickle
from collections import Counter
from pathlib import Path
import numpy as np
import sympy as sp
import strings4d.rigid_wilson_lines as W

name = sys.argv[1]
out = Path(__file__).with_name(f"survey_{name.replace('^', '')}.pkl")
t0 = time.time()
basis, form = W.lattice(name)
f = np.array(form.tolist(), dtype=float)
rts = W.roots_of(name).astype(float)
# component blocks
blocks, i = [], 0
while i < 24:
    j = i + 1
    while j < 24 and (np.any(f[i:j, j:]) or np.any(f[j:, i:j])):
        j += 1
    blocks.append((i, j)); i = j
n4 = W.norm4_vectors(name)
print(name, 'roots', len(rts), 'norm4', len(n4), 'blocks', len(blocks), f'{time.time()-t0:.0f}s', flush=True)
rcomp = np.array([next(k for k, (a, b) in enumerate(blocks) if np.any(r[a:b])) for r in rts])

def comp_norms(V, U=None):
    U = V if U is None else U
    return np.stack([np.einsum('ij,jk,ik->i', V[:, a:b], f[a:b, a:b], U[:, a:b]) for a, b in blocks], 1)

ru = rts @ f @ n4.T  # roots x n4
def u_inv(k):
    cn = comp_norms(n4[k:k+1])[0]
    per = []
    for c in range(len(blocks)):
        ips = Counter(np.round(np.abs(ru[rcomp == c, k]), 6))
        per.append((round(cn[c], 6), tuple(sorted(ips.items()))))
    return tuple(sorted(per))
uinv = {}
for k in range(len(n4)):
    key = u_inv(k)
    uinv.setdefault(key, k)
print('u classes', len(uinv), flush=True)
pairs = {}
for key, k in uinv.items():
    ip = n4 @ f @ n4[k]
    js = np.nonzero(np.abs(ip + 2) < 1e-9)[0]
    cu = comp_norms(n4[[k]])[0]
    cv = comp_norms(n4[js])
    cuv = comp_norms(n4[js], np.repeat(n4[[k]], len(js), 0))
    perp = (np.abs(ru[:, [k]]) < 1e-9) & (np.abs(ru[:, js]) < 1e-9)  # roots x js
    for idx, j in enumerate(js):
        per = []
        for c in range(len(blocks)):
            per.append((round(cu[c], 6), round(cv[idx, c], 6), round(cuv[idx, c], 6), int(perp[rcomp == c, idx].sum())))
        pk = tuple(sorted(per))
        if pk not in pairs:
            pairs[pk] = (k, int(j))
print('pair classes', len(pairs), f'{time.time()-t0:.0f}s', flush=True)
res = []
for pk, (k, j) in pairs.items():
    try:
        m = W.model(name, n4[k], n4[j])
    except AssertionError as e:
        print('skip', pk, e); continue
    b1, g1 = W.invariant_data(m)
    dyn = W.dynkin(name, m)
    rq = W.root_charges(name, m)
    reps = W.central_shift_classes(rq, g1)
    ords = Counter(W.order(a, g1) for a in reps)
    o6 = [a for a in reps if W.order(a, g1) == 6 and W.level_matched(a, g1)]
    o6s = W.classes_up_to_sign(o6, g1)
    row = dict(pk=pk, u=n4[k], w=n4[j], dynkin=dyn, nroots=len(rq.tolist()), classes=len(reps), orders=dict(ords), o6lm=len(o6), o6s=o6s)
    res.append(row)
    print(' '.join(dyn), '| roots', row['nroots'], '| classes', len(reps), dict(sorted(ords.items())), '| o6 lm', len(o6), 'up to sign', len(o6s), f'{time.time()-t0:.0f}s', flush=True)
    pickle.dump(res, open(out, 'wb'))
print('done', f'{time.time()-t0:.0f}s')
