# ruff: noqa  (scratch)
"""SM multiplets of a hypercharge split by their charge under the unbroken hidden group (roots
fixed by all D-alive candidates, outside colour and weak). argv: tag K ri."""
import sys, pickle
from collections import Counter
from cv import *
import strings4d.rigid_census_vacua as V
tag, K, ri = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
R = pickle.load(open(str(HERE / f'hyp_{tag}_K{K}') + '.pkl', 'rb'))[ri]
X = Census(*MODELS[tag]); M = X.M
e, Y, alive = X.embs[R['emb']], R['Y'], R['alive']
ub = [r for r in M.roots if all(M.ip(r, q) == 0 for q in alive)]
facs = M.factors(ub)
sm = [c for c in facs if e[0] in c or e[2] in c]
hid = [c for c in facs if c not in sm]
print('hidden factors (roots):', [len(c) for c in hid])
out = Counter()
for q in M.fields:
    lab = tuple(int(M.ip(q, v)) for v in e)
    if min(lab) < 0: continue
    y = M.ip(q, Y)
    nm = V.NAMES[lab]
    if nm == '(1,1)' and y == 0: continue
    # highest weight for the hidden group too: <q, positive simple roots> >= 0 is not needed for
    # counting; count weights charged / uncharged under each hidden factor
    ch = tuple(int(any(M.ip(q, r) != 0 for r in c)) for c in hid)
    out[nm, y, ch] += 1
for k, v in sorted(out.items(), key=str):
    print(' ', k, v)
# hidden-group multiplet sizes: SM highest weights joined by hidden roots (same twist, H-momentum)
hr = [r for c in hid for r in c]
cs = Counter()
seen = set()
fs = sorted(set(M.fields))
for q in fs:
    if q in seen: continue
    lab = tuple(int(M.ip(q, v)) for v in e)
    if min(lab) < 0: continue
    comp, stack = {q}, [q]
    while stack:
        p = stack.pop()
        for r in hr:
            p2 = tuple(x + y for x, y in zip(p, r))
            if p2 in X.fset and p2 not in comp and X.twist[p2] == X.twist[p] and X.hmom[p2] == X.hmom[p]:
                comp.add(p2); stack.append(p2)
    seen |= comp
    y = M.ip(q, Y); nm = V.NAMES[lab]
    if nm == '(1,1)' and y == 0: continue
    cs[nm, y, len(comp)] += 1
print('SM multiplets by hidden-multiplet size (weights):')
for k, v in sorted(cs.items(), key=str):
    print(' ', k, v)
