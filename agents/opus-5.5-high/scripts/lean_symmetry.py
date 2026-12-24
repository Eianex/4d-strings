# ruff: noqa: E501
"""alist_symmetry.py (branch local-alist-hidden @ c27e1a94) with hidden factors of rank three (task lean-fine, points 1 and 5).

New: `subgroups` also lists the regular SU(2), SU(2) x SU(2) and SU(3) subgroups without hypercharge of a simply laced factor larger than SU(3); the whole SU(4) is not in
the list if it holds part of Y. The factor that contains the weak SU(2) (an SU(3) in E62FC0CF2572 and F7127FEAD9A5) is never a hidden factor: it must break.
Run: python FILE DEFS.json OUT.json [CAP]
"""

import itertools
import sys

import alist_symmetry as al


def options(n, x, y):
    s, f = x.s, x
    if len(s) == 1:
        return [None, *([(f"SU(2)#{n}", [[s[0]]])] if not y(s[0]) else [])]
    pos = {tuple(int(v) for v in r) for r in s}
    while True:  # simply laced: sums of positive roots that are roots
        new = {tuple(a + b for a, b in zip(p, q, strict=True)) for p in pos for q in s if tuple(p) != tuple(q)}
        new = {p for p in new - pos if abs(float(ip(p, p)) - float(f.nrm[0])) < 1e-3}
        if not new:
            break
        pos |= new
    pos = [al.np.array(p) for p in sorted(pos)]
    out = [None]
    free = [r for r in pos if not y(r)]
    if len(s) == 2 and len(free) == len(pos):
        out.append((f"SU(3)#{n}", [[s[0], s[1]]]))
    out += [(f"SU(2) in factor#{n} of rank {len(s)}", [[r]]) for r in free]
    if len(s) > 2:
        have = {tuple(p.tolist()) for p in free}
        for a, b in itertools.combinations(free, 2):
            if tuple((a + b).tolist()) in have:
                out.append((f"SU(3) in factor#{n} of rank {len(s)}", [[a, b]]))
            elif abs(float(ip(a, b))) < 1e-3:
                out.append((f"SU(2)^2 in factor#{n} of rank {len(s)}", [[a], [b]]))
    return [None if o is None else (o[0], o[1] if isinstance(o[1][0], list) else [o[1]]) for o in out]


LAT = []


def ip(a, b):
    return LAT[0].ip(al.np.array(a, float), al.np.array(b, float))


def subgroups(factors, y):
    for c in itertools.product(*[options(n, x, y) for n, x in enumerate(factors)]):
        c = [x for x in c if x]
        if c:
            yield " x ".join(x[0] for x in c), [z for x in c for z in x[1]]


if __name__ == "__main__":
    load = al.rf.load

    def keep(*a):
        f = load(*a)
        LAT.append(f.lat)
        return f

    scan = al.ws.scan
    al.ws.scan = lambda g, n, block: scan(g, n, block // 2)  # less memory
    al.rf.load, al.subgroups = keep, subgroups
    al.main(*sys.argv[1:])
