# ruff: noqa  (scratch)
"""All-order F-term sources of a kernel-1 support (no FI term). With S of rank |S| - 1 and its
positive primitive kernel vector n0 (the D-flat weights), the vev-only monomials are exactly the
powers I^k of the GIO I = prod phi^n0, and for any field psi the gauge-invariant terms
psi * prod phi^n form one tower n = n1 + t n0 (t >= t_min integer) or none. The rules (twist, H,
block) are applied to the first KMAX members of each tower. argv: tag record-index [KMAX]."""
import sys, time, pickle
from collections import Counter
from fractions import Fraction as Fr
from math import floor, ceil
from cv import *
t0 = time.time()
tag, ri = sys.argv[1], int(sys.argv[2])
KMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 8
V = pickle.load(open(HERE / f'vac_{tag}_{ri}.pkl', 'rb'))
X = Census(*MODELS[tag]); M = X.M
S, n0 = V['S'], [int(x) for x in V['w']]
assert V['kernel'] == 1


def tower(q):
    """(n1, t_min) with n = n1 + t n0 integer >= 0 for integer t >= 0 solving sum n s = -q, or None."""
    eqs = [(tuple(s[j] for s in S), -q[j]) for j in range(22)]
    sol = T.solve_affine(eqs, len(S))
    if sol is None:
        return None
    npart, nb = sol
    assert len(nb) == 1
    j = min(range(len(S)), key=lambda i: n0[i])
    t1 = None
    for m in range(n0[j]):
        t = (m - npart[j]) / n0[j]
        if all((a + t * b).denominator == 1 for a, b in zip(npart, n0)):
            t1 = t; break
    if t1 is None:
        return None
    tmin = max(Fr(-a, 1) / b for a, b in zip(npart, n0))
    k = ceil(tmin - t1)
    t = t1 + k
    n1 = [int(a + t * b) for a, b in zip(npart, n0)]
    assert min(n1) >= 0 and min(x - y for x, y in zip(n1, n0)) < 0
    return n1


def rule_profile(base, n1):
    out = []
    for k in range(KMAX):
        n = [a + k * b for a, b in zip(n1, n0)]
        term = list(base) + [s for s, c in zip(S, n) for _ in range(c)]
        out.append((len(term), X.rules(term)))
    return out


Sset = set(S)
deg0 = sum(n0)
print('==', tag, ri, 'support', len(S), '|n0| =', deg0, 'n0', n0, flush=True)
gio = rule_profile([], n0)
print('I^k (k = 1..):', [(d, r) for d, r in gio], flush=True)
src = []
for q in M.fields:
    if q in Sset:
        continue
    n1 = tower(q)
    if n1 is None:
        continue
    prof = rule_profile([q], n1)
    src.append((q, n1, prof))
print('fields with a source tower:', len(src), f'{time.time()-t0:.0f}s')
first = Counter()
for q, n1, prof in src:
    d0 = prof[0][0]
    fp = next((d for d, r in prof if r == 'pass'), None)
    first[(d0, fp)] += 1
    print('  psi', X.twist[q], 'deg', d0, 'rules', [r for _, r in prof])
print('(lowest degree, first rule-passing degree within KMAX):', sorted(first.items(), key=str))
pickle.dump(dict(gio=gio, src=src), open(HERE / f'towers_{tag}_{ri}.pkl', 'wb'))
print('done', f'{time.time()-t0:.0f}s')
