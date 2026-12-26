# ruff: noqa
"""Own selection rules against the exact cubic couplings of the engine, every field type, both ways (task allorders-scan).
Run in agents/opus-5.5-high: python scripts/FILE KEY...   (labels KEY.pkl, KEY.rule.json and KEY.amp.pkl in the working folder ../../local/ao)"""
import collections, itertools, json, pickle, sys
import numpy as np
from e62f_set_rules import Content
for K in sys.argv[1:]:
    L = f'../../local/ao/{K}.pkl'
    c = Content(L, 0)
    h = json.load(open(f'../../local/ao/{K}.rule.json')); amp = pickle.load(open(f'../../local/ao/{K}.amp.pkl', 'rb'))
    sm = np.array(c.d['sm'], dtype=np.int64); g = np.rint(c.d['gram']).astype(np.int64)
    def proj(q):
        l = [2 * (q @ g @ s) // int(s @ g @ s) for s in sm]
        return tuple((6 * q - 2 * (2 * l[0] + l[1]) * sm[0] - 2 * (l[0] + 2 * l[1]) * sm[1] - 3 * l[2] * sm[2]).tolist())
    at = {}
    for j in range(len(c.comp)): at.setdefault((tuple(int(x) for x in c.g[j]), tuple(c.p[j].tolist()), tuple(int(x) for x in c.r[j])), []).append(j)
    st = [at.get((tuple(f[0]), proj(np.array(f[1], dtype=np.int64)), tuple(-int(x) for x in f[5])), []) for f in amp['f']]
    comp = {}
    for i, x in enumerate(st):
        for j in x: comp.setdefault(j, []).append(i)
    n = collections.Counter(); bad = []
    for *t, v in h['cubic']:
        mine = any(c.allowed(list(f)) and c.exists(list(f)) for f in itertools.product(*(st[i] for i in t)))
        n[('engine nonzero' if v > 1e-9 else 'engine zero', 'own yes' if mine else 'own NO')] += 1
        if v > 1e-9 and not mine: bad.append(tuple(sorted(c.type[st[i][0]] for i in t)))
    # the other way: every own cubic term (all components) must be in the engine list
    eng = {tuple(sorted(t)) for *t, v in h['cubic']}
    own = miss = 0
    N = len(c.comp)
    lab = {}
    for j in range(N): lab.setdefault(tuple(c.p[j].tolist()), []).append(j)
    for a in range(N):
        for b in range(a, N):
            for k in lab.get(tuple((-c.p[a] - c.p[b]).tolist()), []):
                if k >= b and c.allowed([a, b, k]) and c.exists([a, b, k]):
                    own += 1
                    if not any(tuple(sorted(z)) in eng for z in itertools.product(comp.get(a, []), comp.get(b, []), comp.get(k, []))): miss += 1
    print(K, 'legs', sum(x is not None for x in c.legs), 'of', sum(t != '1' for t in c.type), '|', dict(n), 'forbidden types', dict(collections.Counter(bad)), '| own cubic terms', own, 'not in the engine list', miss, flush=True)
