# ruff: noqa  (scratch)
"""SM content of a hypercharge: every multiplet (highest weight of SU(3) x SU(2)), its Y, and
whether its electric charges are fractional (colour singlets: Q not integer; triplets: Q + 1/3
not integer for a 3, Q - 1/3 for a 3bar). argv: tag K record-index."""
import sys, pickle
from collections import Counter
from fractions import Fraction as Fr
from cv import *
tag, K, ri = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
R = pickle.load(open(str(HERE / f'hyp_{tag}_K{K}') + '.pkl', 'rb'))[ri]
X = Census(*MODELS[tag]); M = X.M
e, Y = X.embs[R['emb']], R['Y']
NAMES = {(0, 0, 0): '(1,1)', (0, 0, 1): '(1,2)', (1, 0, 0): '(3,1)', (0, 1, 0): '(3b,1)', (1, 0, 1): '(3,2)', (0, 1, 1): '(3b,2)'}
mult = Counter()
for q in M.fields:
    lab = tuple(int(M.ip(q, v)) for v in e)
    if min(lab) < 0:
        continue
    y = M.ip(q, Y)
    assert lab in NAMES, lab
    mult[NAMES[lab], y] += 1


def frac(name, y):
    c = Fr(name.count('2') and 1, 2) if '2)' in name else Fr(0)   # T3 max
    Q = y + c
    if name.startswith('(1'):
        return Q.denominator != 1
    if name.startswith('(3b'):
        return (Q - Fr(1, 3)).denominator != 1
    return (Q + Fr(1, 3)).denominator != 1


print('==', tag, 'k_Y', R['kY'], 'Y', [str(x) for x in Y])
tot = Counter()
for (name, y), m in sorted(mult.items(), key=lambda kv: (kv[0][0], kv[0][1])):
    if name == '(1,1)' and y == 0:
        tot['SM singlets Y=0'] += m; continue
    f = frac(name, y)
    tot['fractional' if f else 'integer'] += m
    print(f'  {name}_{y}: {m}' + ('  FRACTIONAL' if f else ''))
print(dict(tot))
