# ruff: noqa
import sys
from collections import Counter, defaultdict
from common import *
dyn, a = THREE[int(sys.argv[1])]
M, d = load(dyn, a)
chains, embs = M.embeddings()
e = embs[tuple(map(int, sys.argv[2].split(',')))]
al, be, ga = e
# roots of the commutant: orthogonal to al, be, ga
H = [r for r in M.roots if M.ip(r, al) == 0 and M.ip(r, be) == 0 and M.ip(r, ga) == 0]
Hf = M.factors(H)
print('H factors', [len(c) for c in Hf])
Hch = [M.chain(c) for c in Hf]
print('H ranks', [len(c) for c in Hch])
# center: orthogonal to al,be,ga and H simple roots
cen = T.nullspace([M.gvec(v) for v in [al, be, ga] + [r for c in Hch for r in c]], 22)
print('center dim', len(cen))
groups = defaultdict(Counter)
for q in M.fields:
    lab = (int(M.ip(q, al)), int(M.ip(q, be)), int(M.ip(q, ga)))
    z = tuple(M.ip(q, b) for b in cen)
    hl = tuple(tuple(int(M.ip(q, r)) for r in c) for c in Hch)
    groups[lab, z][hl] += 1
print('distinct (SM weight, centre charge)', len(groups))
# count H-multiplets: number of H-dominant weights roughly
cnt = Counter()
for (lab, z), w in groups.items():
    if lab[0] >= 0 and lab[1] >= 0 and lab[2] >= 0:
        dom = sum(v for hl, v in w.items() if all(x >= 0 for c in hl for x in c))
        cnt[lab[:2] != (0, 0), lab[2]] += dom
print('dominant H weights (coloured?, 2T3):', cnt)
print('--- multiplets: (SU3xSU2 labels, centre charge) -> H weights (only highest of each H irrep, via Racah-Speiser-free peel)')
for (lab, z), w in sorted(groups.items(), key=lambda kv: (kv[0][0][:2] == (0, 0), kv[0])):
    if not (lab[0] >= 0 and lab[1] >= 0 and lab[2] >= 0): continue
    if lab[:2] != (0, 0) and lab[:2] not in ((1, 0), (0, 1)): print('weird', lab)
    if lab[:2] == (0,0) and lab[2] == 0 and len(sys.argv) < 4: continue
    tops = [hl for hl in w if all(x >= 0 for c in hl for x in c)]
    print(lab, [str(x) for x in z], sum(w.values()), 'dominant:', tops)
