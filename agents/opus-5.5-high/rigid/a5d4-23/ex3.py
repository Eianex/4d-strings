# ruff: noqa  (scratch)
"""Why the tower members of the 7-vev vacuum fail the block rule; GIO powers."""
from a5 import *
from rules import why
cm = load(); M = cm.M
cands = cm.singlets(E23, Y23); S = [cands[i] for i in S23]
vs, _ = all_vertices(cm)
n0 = list(W23_VEV)

print('n0', n0, 'twists', [cm.twist[s] for s in S])
vert = [vs[s][0] for s in S]
for k in range(1, 4):
    term = [v for v, c in zip(vert, n0) for _ in range(k * c)]
    r, h, need = why(term)
    print('I^%d' % k, r, [str(x) for x in h], need)
import strings4d.rigid_wl_three as T
from math import ceil
def tower(q):
    eqs = [(tuple(s[j] for s in S), -q[j]) for j in range(22)]
    sol = T.solve_affine(eqs, len(S))
    if sol is None: return None
    npart, nb = sol
    j = min(range(len(S)), key=lambda i: n0[i])
    for m in range(n0[j]):
        t = (m - npart[j]) / n0[j]
        if all((a + t * b).denominator == 1 for a, b in zip(npart, n0)):
            tmin = max(-a / b for a, b in zip(npart, n0))
            tt = t + ceil(tmin - t)
            return [int(a + tt * b) for a, b in zip(npart, n0)]
    return None
Sset = set(S)
for q in sorted(cm.fset - Sset):
    n1 = tower(q)
    if n1 is None: continue
    out = []
    for t in range(4):
        n = [a + t * b for a, b in zip(n1, n0)]
        if sum(n) < 2: continue
        fs = [q] + [s for s, c in zip(S, n) for _ in range(c)]
        tw = sum(cm.twist[f] for f in fs) % 6
        r = 'twist' if tw else why([vs[f][0] for f in fs])[0]
        out.append((len(fs), r))
    print('psi tw', cm.twist[q], 'n1', n1, out)
