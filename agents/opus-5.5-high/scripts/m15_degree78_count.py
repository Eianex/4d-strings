# ruff: noqa: E402, E501, I001
r"""Number of terms of the integrand of every leading product of the zero of m15-exact that is not calculated, by assignment of pictures (task m15-degree78, items 3 and 4).

A product with a complete assignment without terms is exactly zero.  The least number of terms is the cost of one evaluation of the integrand.  The terms are counted by their N-even momenta, without building them.
Four twist fields: assignments of m15_degree78_four_twist (no excited twist field).  Six twist fields: not covered (genus 2).
Run: python FILE LABELS FIELDS CACHE OUT.json
"""

import itertools
import json
import sys
from collections import Counter

import m15_exact_coefficients as mx

mx.register()
import m1_m4_vacuum as mv
import m15_degree78_four_twist as ft
import numpy as np
from generic_count_zeros import Rule


def main(labels, fields, cache, out):
    rows = json.loads((mx.rx.DATA / "m15_exact_zero.json").read_text())["judged"]["away"]
    ru, c = Rule(fields, cache), mv.Model(labels).c
    amp = ru.amp
    al, form, memo, res = amp.al, ft.form_of(amp), {}, []
    key = lambda v: tuple(np.round(v).astype(int).tolist())  # noqa: E731

    def steps(i, q, s, even):
        k = i, q, s, even
        if k not in memo:
            memo[k] = Counter(key(al.e(t[1]) if even else t[1]) for t in amp.terms(i, q, s, not even))
        return memo[k]

    def add(a, b):
        z = Counter()
        for (u, n), (v, m) in itertools.product(a.items(), b.items()):
            z[tuple(x + y for x, y in zip(u, v, strict=True))] += n * m
        return z

    def total(fs):
        z = Counter({(0,) * al.b.shape[1]: 1})
        for f in fs:
            z = add(z, f)
        return z

    for x in sorted((x for x in rows if not x["calculated"]), key=lambda x: (x["degree"], -x["share"])):
        ids = [ru.at[tuple(c.q[c.name.index(z)].tolist())][0] for z in (x["F"], *x["vevs"].split())]
        t, e = [i for i in ids if al.tw[i]], [i for i in ids if not al.tw[i]]
        got = []
        if len(t) == 2:
            for first in sorted(set(e)):
                r = list(e)
                r.remove(first)
                s = total([steps(first, -1, 0, True)] + [steps(i, 0, 0, True) for i in r])
                for a, b in (t, t[::-1]):
                    got.append(s.get(key(amp.K0 - amp.tket(a, 1)[0] - amp.tket(b, -1)[0]), 0))
        elif not t:
            for p in sorted(set(itertools.permutations(ids, 3))) if len(ids) < 10 else sorted(set(itertools.permutations(ids, 3)))[::7]:
                r = list(ids)
                for i in p:
                    r.remove(i)
                # the last momentum is fixed by the sum: only its list is searched
                s = total([steps(p[0], -0.5, 1, False), steps(p[1], -0.5, -1, False)] + [steps(i, 0, 0, False) for i in r])
                got.append(sum(n * s.get(tuple(int(round(float(u))) - v for u, v in zip(amp.K0, m, strict=True)), 0) for m, n in steps(p[2], -1, 0, False).items()))
                if got[-1] == 0:
                    break
        elif len(t) == 4:
            s = total([steps(i, 0, 0, True) for i in e])
            for o in sorted(set(itertools.permutations(t))):
                need = amp.K0 - amp.tket(o[0], 1)[0] - amp.tket(o[1], -1)[0] - al.vec(o[3])
                z = [(s.get(key(need - m), 0), q is not None) for m, _, _, q in form.zero(o[2])]
                if not any(n for n, _ in z):
                    got.append(0)
                elif not any(n and q for n, q in z):
                    got.append(sum(n for n, _ in z))
        res.append({"F of": x["F"], "vevs": x["vevs"], "degree": x["degree"], "share": x["share"], "twist fields": len(t), "terms, least": min(got) if got else None, "assignments": len(got)})
        print(x["degree"], len(t), x["F"], x["vevs"], x["share"], min(got) if got else None, flush=True)
        json.dump(res, open(out, "w"), indent=0)
    for d in sorted({r["degree"] for r in res}):
        for t in (0, 2, 4, 6):
            z = [r for r in res if r["degree"] == d and r["twist fields"] == t]
            if z:
                n = [r["terms, least"] for r in z if r["terms, least"] is not None]
                print("degree", d, "twist", t, "products", len(z), "with assignment", len(n), "exactly zero", sum(k == 0 for k in n), "least terms: smallest, median", (min(n), float(np.median(n))) if n else None)


if __name__ == "__main__":
    main(*sys.argv[1:])
