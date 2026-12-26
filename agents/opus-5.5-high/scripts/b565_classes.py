# ruff: noqa: E501
"""Classes of the matter parities of a content that are D-flat with a cubic top (task b565-walk).

A character is its value on every field. Two are in one orbit if reflections by neutral hidden roots (the Weyl group left by the Standard Model) carry one into the other.
Orbits with the same numbers (invariant fields, terms of W of degree 3 to 6, parities of the charged multiplets) make one class; one character per orbit is kept.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KEY OUT.json
"""

import json
import sys
import time
from collections import Counter

import a2cubed_51_check_rules as ru
import a2cubed_alist_ceiling as ce
import a2cubed_alist_walk as aw
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import numpy as np


def main(key, out):
    t0, v = time.time(), pr.Vac(key)
    c, r = v.c, v.ru
    cubic = [t for t in v.cubic if all(q[2] != t[2] or q[0] == t[0] or q[1] == t[1] or q == t for q in v.cubic)]
    print(key, "cubic", v.cubic, "rank 1", cubic, "pairs", Counter(r.name.values()), flush=True)
    rt, _ = aw.roots(r)
    print("hidden roots", len(rt), "with 6Y", [y for _, y, _ in rt], flush=True)
    keys = sorted(r.top)
    q = np.array([r.q[r.top[k]] for k in keys])
    at = {(k[0], tuple(x)): i for i, (k, x) in enumerate(zip(keys, q, strict=True))}
    perm = []
    for a, y, _ in rt:
        if not y:
            w = 2 * (q @ r.g @ a) // (a @ r.g @ a)
            perm.append(np.array([at.get((k[0], tuple(x - n * a)), -1) for k, x, n in zip(keys, q, w, strict=True)]))
            assert (perm[-1] >= 0).all()
    ch = [z for z in al.characters(c, 2) if al.TYPE.get((2, z[1], z[2]))]
    print("characters", len(ch), round(time.time() - t0), "s", flush=True)
    orb, rows, n = {}, [], 0
    for chi, _, _ in ch:
        val, even = al.even(c, chi, 2)
        ph = ce.phases(c, val, 2)
        x = {k: int(val[i]) for k, i in c.top.items()}
        tops = [t for t in cubic if (x[t[0]], x[t[1]], x[t[2]]) == (ph["Q"], ph["u"], ph["Hu"])]
        if not tops:
            continue
        one = al.flat_one(c, even)
        if not one and (one is None or not al.flat_all(c, even)):
            continue
        n += 1
        a = tuple(x[k] for k in keys)
        if a in orb:
            rows[orb[a]]["characters"] += 1
            continue
        todo = [a]
        orb[a] = len(rows)
        while todo:
            b = np.array(todo.pop())
            for p in perm:
                z = tuple(b[p].tolist())
                if z not in orb:
                    orb[z] = len(rows)
                    todo.append(z)
        f = ru.Finder(r, [r.neutral[k] for k, _ in even], 3)
        w = [len(f.terms([], d)) for d in range(3, 7)]
        charged = Counter((r.name[k], x[k]) for k in keys if r.name[k] != "1")
        rows.append({"key": key, "chi": chi.tolist(), "characters": 1, "even fields": len(even), "W": w, "phases": ph, "tops": tops, "flat": "one component" if one else "all generators", "parities": {f"{a}{b}": n for (a, b), n in sorted(charged.items())}, "net N": 0})
    cls = {}
    for z in rows:
        s = json.dumps([z["even fields"], z["W"], z["parities"], z["phases"]])
        z["class"] = cls.setdefault(s, len(cls))
    print("flat with top", n, "orbits", len(rows), "classes", len(cls), round(time.time() - t0), "s")
    for i, z in enumerate(rows):
        print(i, "class", z["class"], z["characters"], z["even fields"], z["W"], z["phases"], z["flat"], z["parities"], [t[2] for t in z["tops"]])
    with open(out, "w", encoding="utf8") as h:
        json.dump(rows, h, separators=(",", ":"))


if __name__ == "__main__":
    main(*sys.argv[1:])
