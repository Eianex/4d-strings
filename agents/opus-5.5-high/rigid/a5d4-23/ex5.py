# ruff: noqa  (scratch)
"""Colour x hidden SU(3) structure of A5^4D4 #23 in the 7-vev vacuum: are there bifundamentals with
Y = 0 (weak singlets), and how does each coloured multiplet transform under SU(3)_h?"""
from a5 import *
cm = load(); M = cm.M
cands = cm.singlets(E23, Y23); S = [cands[i] for i in S23]
ub = [r for r in M.roots if all(M.ip(r, q) == 0 for q in S)]
fac_ub = M.factors(ub); facG = M.factors()
col = next(c for c in fac_ub if E23[0] in c); weak = next(c for c in fac_ub if E23[2] in c)
hid = [c for c in fac_ub if c is not col and c is not weak]
print('unbroken factors', [len(c) for c in fac_ub])
h3 = next(c for c in hid if len(c) == 6)
G_of = lambda c: [i for i, g in enumerate(facG) if set(c) <= set(g)]
print('colour inside G factor', G_of(col), 'size', [len(facG[i]) for i in G_of(col)])
print('hidden SU(3) inside G factor', G_of(h3), [len(facG[i]) for i in G_of(h3)])
print('weak inside', G_of(weak), [len(facG[i]) for i in G_of(weak)])
for c in hid:
    print('hidden factor', len(c), 'inside G', G_of(c), [len(facG[i]) for i in G_of(c)])
a1, a2 = M.chain(h3)[:2] if len(M.chain(h3)) >= 2 else (None, None)
ch = M.chain(h3); print('hidden chain len', len(ch))
def hrep(q):
    l = (M.ip(q, ch[0]), M.ip(q, ch[1]))
    if l in {(1, 0), (-1, 1), (0, -1)}: return '3h'
    if l in {(0, 1), (1, -1), (-1, 0)}: return '3bh'
    if l == (0, 0): return '1h' if not any(M.ip(q, r) for r in h3) else 'other'
    return 'other' + str(l)
def crep(q):
    l = (M.ip(q, E23[0]), M.ip(q, E23[1]))
    if l in {(1, 0), (-1, 1), (0, -1)}: return '3c'
    if l in {(0, 1), (1, -1), (-1, 0)}: return '3bc'
    return '1c' if l == (0, 0) and not any(M.ip(q, r) for r in col) else 'otherc'
def wrep(q): return 'd' if M.ip(q, E23[2]) else 's'
tab = Counter()
for q in M.fields:
    tab[crep(q), hrep(q), wrep(q), M.ip(q, Y23)] += 1
for k, v in sorted(tab.items(), key=str): print(' ', k, v)
print('weights with colour and Y = 0:', [k for k in tab if k[0] != '1c' and k[3] == 0])
print('hidden-charged colour singlets:', {k: v for k, v in tab.items() if k[0] == '1c' and k[1] != '1h'})
# SU(6) factors of the unbroken group: who is charged?
for c in hid:
    if len(c) == 30:
        print('SU(6) factor: charged weights', Counter((crep(q), wrep(q), M.ip(q, Y23)) for q in M.fields if any(M.ip(q, r) for r in c)))
# colour SU(3) and hidden SU(3) at the same Kac-Moody level: roots of norm 2
print('root norms colour, hidden', {M.ip(r, r) for r in col}, {M.ip(r, r) for r in h3})
# Is there a G-root (broken) relating colour and hidden: the G factor containing both
