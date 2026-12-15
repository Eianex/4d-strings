# ruff: noqa  (scratch)
"""All-order F-term sources of the kernel-1 supports in vac2_<tag>_<ri>_s<seed>.pkl.
Kernel 1: the vev-only monomials are I^k (I = prod phi^n0), and the gauge-invariant terms
psi * prod phi^n of a field psi form one tower n = n1 + t n0 (t = 0, 1, 2, ...). Members of
degree 2 (bilinears) are skipped. The rules are applied to the first KMAX members of degree >= 3.
argv: tag ri seed KMAX."""
import sys, time, pickle
from collections import Counter
from fractions import Fraction as Fr
from math import ceil
from cv import *
t0 = time.time()
tag, ri, seed, KMAX = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
BLOCK = int(sys.argv[6]) if len(sys.argv) > 6 else 1
sups = pickle.load(open(str(HERE / f'vac2_{tag}_{ri}_s{seed}') + '.pkl', 'rb'))
X = Census(*MODELS[tag]); M = X.M


def tower(S, n0, q):
    eqs = [(tuple(s[j] for s in S), -q[j]) for j in range(22)]
    sol = T.solve_affine(eqs, len(S))
    if sol is None:
        return None
    npart, nb = sol
    j = min(range(len(S)), key=lambda i: n0[i])
    for m in range(n0[j]):
        t = (m - npart[j]) / n0[j]
        if all((a + t * b).denominator == 1 for a, b in zip(npart, n0)):
            tmin = max(-a / b for a, b in zip(npart, n0))
            tt = t + ceil(tmin - t)
            return [int(a + tt * b) for a, b in zip(npart, n0)]
    return None


summary = []
ONLY = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 and sys.argv[5] != 'all' else None
for si, sup in enumerate(sups):
    if sup['kernel'] != 1 or (ONLY is not None and si not in ONLY):
        continue
    S, n0 = sup['S'], sup['n0']
    assert all(sum(k * s[j] for k, s in zip(n0, S)) == 0 for j in range(22)) and min(n0) > 0
    Sset = set(S)
    gio = []
    for k in range(1, KMAX + 1):
        term = [s for s, c in zip(S, n0) for _ in range(k * c)]
        gio.append((len(term), X.rules(term, BLOCK)))
    rows = []
    for q in M.fields:
        if q in Sset:
            continue
        n1 = tower(S, n0, q)
        if n1 is None:
            continue
        prof = []
        t = 0
        while len(prof) < KMAX:
            n = [a + t * b for a, b in zip(n1, n0)]
            if sum(n) >= 2:
                term = [q] + [s for s, c in zip(S, n) for _ in range(c)]
                prof.append((len(term), X.rules(term, BLOCK)))
            t += 1
        rows.append((q, n1, prof))
    passing = [(min(d for d, r in prof if r == 'pass'), q) for q, n1, prof in rows if any(r == 'pass' for _, r in prof)]
    gpass = [d for d, r in gio if r == 'pass']
    # F-flat through degree flat: every source of degree <= flat fails a rule (exact for the
    # members checked; a tower with no passing member among the first KMAX counts from the
    # degree after its last checked member)
    bounds = [min([d for d, r in prof if r == 'pass'], default=prof[-1][0] + sum(n0)) for q, n1, prof in rows]
    bounds += [min(gpass, default=gio[-1][0] + sum(n0))]
    flat = min(bounds) - 1
    print(f'== support {si}: {len(S)} vevs, |n0| = {sum(n0)}, n0 = {n0}; GIO powers I^k rules {[r for _, r in gio]}')
    print(f'   fields with a source tower: {len(rows)}; with a rule-passing member (first {KMAX}): {len(passing)}; '
          f'lowest passing degrees {sorted(d for d, _ in passing)[:10]}; lowest passing I^k degree {gpass[:1]}; F-flat through degree {flat}  {time.time()-t0:.0f}s', flush=True)
    if ONLY is not None and BLOCK:
        for q, n1, prof in rows:
            print('     psi twist', X.twist[q], [f'{d}:{r}' for d, r in prof])
    sup['towers'] = dict(gio=gio, rows=rows, passing=passing)
    summary.append((-flat, len(passing), si))
    sup['flat'] = flat
pickle.dump(sups, open(str(HERE / f'vac2_{tag}_{ri}_s{seed}') + ('' if BLOCK else '_nb') + '.pkl', 'wb'))
print('summary (-F-flat degree, rule-passing fields, support):', sorted(summary)[:15])
print('done', f'{time.time()-t0:.0f}s')
