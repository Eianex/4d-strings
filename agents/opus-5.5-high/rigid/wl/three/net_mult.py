# ruff: noqa
"""Net SU(3) x SU(2) x H multiplets (H = commutant non-abelian group) with centre charges."""
import sys
from collections import Counter, defaultdict
from common import *


def net_multiplets(M, e, show_singlets=False):
    al, be, ga = e
    Hch = T.commutant_group(M, e)
    cen = T.nullspace([M.gvec(v) for v in [al, be, ga] + [r for c in Hch for r in c]], 22)
    raw = Counter()
    for q in M.fields:
        lab = (int(M.ip(q, al)), int(M.ip(q, be)), int(M.ip(q, ga)))
        hl = tuple(int(M.ip(q, r)) for c in Hch for r in c)
        z = tuple(M.ip(q, b) for b in cen)
        raw[lab + hl, z] += 1
    net = Counter()
    for (w, z), m in raw.items():
        net[w, z] += m
        net[tuple(-x for x in w), tuple(-x for x in z)] -= m
    # dominant net weights for SU3 x SU2 x H: Racah-Speiser would be exact; here dominant weights
    out = Counter()
    for (w, z), m in net.items():
        if m > 0 and all(x >= 0 for x in w):
            out[w, z] += m
    return Hch, cen, out


if __name__ == '__main__':
    dyn, a = THREE[int(sys.argv[1])]
    M, d = load(dyn, a)
    chains, embs = M.embeddings()
    e = embs[tuple(map(int, sys.argv[2].split(',')))]
    Hch, cen, out = net_multiplets(M, e)
    print('H ranks', [len(c) for c in Hch], 'centre dim', len(cen))
    for (w, z), m in sorted(out.items(), key=lambda kv: (kv[0][0][:2] == (0, 0), kv[0][0][2] == 0, kv[0])):
        if w[:3] == (0, 0, 0) and len(sys.argv) < 4: continue
        print(w[:3], w[3:], [str(x) for x in z], m)
