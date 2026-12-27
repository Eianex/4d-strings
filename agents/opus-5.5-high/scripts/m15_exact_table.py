# ruff: noqa: E501
r"""The 28 F equations of M15 by independent terms (task m15-exact, part 1).

A term that is another one times a neutral product of vevs is the same term with a correction: 1 + small = 0 has no solution.  An equation therefore needs two terms, none a multiple of the other, or a neutral product of size one.
For every equation: first term, the number of independent terms by degree and how many are calculated and not zero, the lowest degree of the second independent one, and whether a second calculated one exists.
Non-vanishing of a term that is not calculated: 'free' = no zero by the exact rule of the pieces (coefficient_rule_pictures, at most two twist fields), 'many' = four or more twist fields (no test), to degree MOST.
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json TOP MOST OUT.json
"""

import json
import sys

import m15_exact as mx
import numpy as np
from generic_count_zeros import Rule


def independent(es):
    keep = []
    for e in sorted(es, key=lambda e: (sum(e), e)):
        if not any((q <= np.array(e)).all() for q in keep):
            keep.append(np.array(e))
    return keep


def main(labels, fields, cache, top, most, out):
    p = mx.problem(labels, fields, cache, int(top))
    b, rule, c = mx.Branch(p), Rule(fields, cache), p.t.c
    res = {}
    for f, es in b.T.items():
        k = independent(es)
        known = [bool(es[tuple(map(int, e))]) for e in k]
        deg = [int(e.sum()) + 1 for e in k]
        near = []
        for e, q, d in zip(k, known, deg, strict=True):
            if q or d > int(most) or len(near) >= 12:
                continue
            fl = [c.name.index(f), *(p.t.on[a] for a in np.repeat(np.arange(b.n), e))]
            near.append([d, b.word(e), rule([tuple(c.q[j].tolist()) for j in fl])])
        res[f] = {"terms": len(es), "independent": {str(d): [deg.count(d), sum(a for a, x in zip(known, deg, strict=True) if x == d)] for d in sorted(set(deg))}, "calculated": [[d, b.word(e)] for e, q, d in zip(k, known, deg, strict=True) if q][:8], "number calculated": sum(known),
                  "second": deg[1] if len(deg) > 1 else None, "first not calculated": near}
        print(f, res[f]["number calculated"], "second at degree", res[f]["second"], res[f]["independent"], [x for x in near if sum(known) < 2][:6], flush=True)
    rule.save()
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
