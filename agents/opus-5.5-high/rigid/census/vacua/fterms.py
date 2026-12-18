# ruff: noqa  (scratch)
"""Degree-bounded exact F-term sources of the supports in vac2_<tag>_<ri>_s<seed>.pkl: every
psi * prod phi^n (psi any field not in S) and every vev-only prod phi^n (n in the kernel) with
total degree <= DMAX that is gauge invariant (exact charge sums), then the rules (twist, H at
cubic order, block). Reports the lowest degree of a rule-passing source. argv: tag ri seed DMAX [which]."""
import sys, time, pickle, itertools
from collections import Counter, defaultdict
from cv import *
t0 = time.time()
tag, ri, seed, DMAX = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
WHICH = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else None
sups = pickle.load(open(str(HERE / f'vac2_{tag}_{ri}_s{seed}') + '.pkl', 'rb'))
X = Census(*MODELS[tag]); M = X.M
for si, sup in enumerate(sups):
    if WHICH is not None and si not in WHICH:
        continue
    S = sup['S']; k = len(S)
    Sset = set(S)
    half = defaultdict(list)                     # charge sum -> multisets (tuples of indices)
    for d in range(0, DMAX // 2 + 1):
        for ms in itertools.combinations_with_replacement(range(k), d):
            v = tuple(sum(S[i][j] for i in ms) for j in range(22))
            half[v].append(ms)
    zero = tuple(0 for _ in range(22))

    def monomials(target, maxdeg):
        """multisets ms of vev indices with sum = target, len <= maxdeg."""
        out = set()
        for v1, l1 in half.items():
            v2 = tuple(a - b for a, b in zip(target, v1))
            l2 = half.get(v2)
            if not l2: continue
            for m1 in l1:
                for m2 in l2:
                    if len(m1) + len(m2) <= maxdeg:
                        out.add(tuple(sorted(m1 + m2)))
        return out

    res = Counter()
    first = None
    passing = []
    # vev-only
    for ms in monomials(zero, DMAX):
        if not ms: continue
        r = X.rules([S[i] for i in ms])
        res[('vev-only', len(ms), r)] += 1
        if r == 'pass':
            passing.append(('vev-only', len(ms), None, ms))
    for q in M.fields:
        if q in Sset: continue
        for ms in monomials(tuple(-x for x in q), DMAX - 1):
            if len(ms) < 2: continue                 # bilinears psi.phi absent
            r = X.rules([q] + [S[i] for i in ms])
            res[('psi', len(ms) + 1, r)] += 1
            if r == 'pass':
                passing.append(('psi', len(ms) + 1, q, ms))
    low = min((p[1] for p in passing), default=None)
    print(f'== support {si}: {len(S)} vevs, kernel {sup["kernel"] if "kernel" in sup else "?"}; lowest rule-passing source degree (<= {DMAX}): {low}  {time.time()-t0:.0f}s', flush=True)
    for key_, v in sorted(res.items(), key=lambda kv: (kv[0][1], kv[0][0], kv[0][2])):
        print('   ', key_, v)
    sup['fterms'] = dict(DMAX=DMAX, counts=res, passing=passing)
pickle.dump(sups, open(str(HERE / f'vac2_{tag}_{ri}_s{seed}') + '.pkl', 'wb'))
print('done', f'{time.time()-t0:.0f}s')
