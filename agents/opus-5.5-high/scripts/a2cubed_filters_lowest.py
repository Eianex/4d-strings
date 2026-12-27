# ruff: noqa: E501
"""Lowest number of vevs of every open entry (pairs, Q d H_d, Q u H_u, L L e) for one set of a2cubed_filters_program.py, up to K = 10; and the light H_d.
Run: python FILE KEY PROGRAM.json INDEX K
"""

import json
import sys

import a2cubed_51_check_rules as ru
import numpy as np


def main(key, src, index, k):
    k = int(k)
    s = json.load(open(src, encoding="utf8"))["sets"][int(index)]
    c = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
    f = ru.Finder(c, [c.neutral[tuple(z)] for z in s["set"]], (k + 1) // 2)
    x = {eval(a): b for a, b in s["phases"].items()}  # noqa: S307
    low = lambda ids, k0=0: next((m for m in range(k0, k + 1) if f.terms(ids, m, first=True)), 99)  # noqa: E731
    p, hu = s["p"], tuple(s["H_u"])
    for o in ("Qb Q", "Xb X", "ub u", "db d", "eb e", "octet octet", "W3 W3", "sixb six", "H L"):
        a, b = (r for r, _ in ru.OPS[o])
        if not c.by.get(a) or not c.by.get(b):
            continue
        r, t = ru.legs(c, o)
        m = np.array([[low([i, j], 1) if (x[q] + x[z]) % p == 0 else -1 for z, j in t] for q, i in r])
        print(o, "(-1: forbidden by the symmetry; 99: none up to", k, ")")
        for (q, _), row in zip(r, m, strict=True):
            print("   ", q, row.tolist())
        print("    columns", [z for z, _ in t])
    lq = ru.legs(c, "Q d L")
    print("Q d H_d, lowest over d, per Q and H_d")
    for h, i in lq[2]:
        if (x[h] + x[hu]) % p == 0:
            print("   ", h, [min([low([j, n, i]) for d, n in lq[1] if (x[q] + x[d] + x[h]) % p == 0] or [99]) for q, j in lq[0]])
    lu = ru.legs(c, "Q u H")
    i = next(i for h, i in lu[2] if h == hu)
    print("Q u H_u", [[low([j, n, i]) if (x[q] + x[d] + x[hu]) % p == 0 else -1 for d, n in lu[1]] for q, j in lu[0]], "Q", [q for q, _ in lu[0]], "u", [q for q, _ in lu[1]])


if __name__ == "__main__":
    main(*sys.argv[1:])
