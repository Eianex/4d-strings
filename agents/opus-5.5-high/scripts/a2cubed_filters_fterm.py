# ruff: noqa: E501
"""F = 0 for a set of vevs with the rules of a2cubed_51_check_rules.py (a2cubed-filters): terms of W made of the set, and terms X S^k that
give an F equation to a neutral field X outside it, up to K vevs. An equation with one single term cannot vanish with every vev on.
Then the generic rank: the equations (terms of lowest order and one more) as linear forms in log of the vevs.
Run: python FILE KEY PROTECT.json INDEX KMAX
"""

import json
import sys
from collections import Counter

import a2cubed_51_check_rules as ru
import numpy as np


def main(key, src, i, k):
    c = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
    s = json.load(open(src, encoding="utf8"))["sets"][int(i)]
    on = [tuple(z) for z in s["set"]]
    comps = [c.neutral[z] for z in on]
    k = int(k)
    f = ru.Finder(c, comps, (k + 1) // 2)
    w = {n: len(f.terms([], n)) for n in range(3, k + 2) if n <= 2 * ((k + 1) // 2)}
    print(key, "set", i, "vevs", len(on), "terms of W made of the set, by number of fields", w, flush=True)
    eq, low = {}, Counter()
    for z, j in c.neutral.items():
        if z in on or s["phases"][str(z)]:
            continue
        for n in range(2, k + 1):
            t = f.terms([j], n)
            if t:
                eq[z] = n, [Counter(x) for x in t], [Counter(x) for x in f.terms([j], n + 1)] if n < k else []
                break
        low[eq[z][0] if z in eq else None] += 1
    print("invariant neutral fields outside the set: lowest order of their F equation", dict(low))
    one = [(z, n) for z, (n, t, m) in eq.items() if len(t) + len(m) == 1]
    print("equations", len(eq), "with one single term up to one more vev:", one)
    ix = {j: a for a, j in enumerate(comps)}
    rows = []
    for z, (n, t, m) in eq.items():
        v = np.array([[x[j] for j in ix] for x in (*t, *m)], float)
        rows.append(v[1:] - v[0])
        print("  ", z, "order", n, "terms", len(t), "+", len(m))
    # equations are solvable with every vev on, for generic coefficients, if one ratio per equation can be chosen independently
    rng = np.random.default_rng(0)
    if rows and all(len(r) for r in rows):
        m = np.array([rng.normal(size=len(r)) @ r for r in rows])
        print("generic rank of the equations in log vevs", np.linalg.matrix_rank(m, 1e-9), "of", len(m), "| free vevs after D = 0:", len(on) - np.linalg.matrix_rank(c.q[comps].astype(float)))


if __name__ == "__main__":
    main(*sys.argv[1:])
