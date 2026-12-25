# ruff: noqa: E501
"""Per class of b565_classes.py: up to which degree do all terms of W among the even fields have a common rational weight y with y.t = 1? (task b565-walk)

Where it exists, dW = 0 forces W = 0 (Euler), so a set with a term of W fully on cannot solve F = 0 with generic coefficients (local-triality-old, R7344).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.json
"""

import json
import sys

import a2cubed_51_check_rules as ru
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import numpy as np
from b565_sets import weight


def main(path):
    rows = json.load(open(path, encoding="utf8"))
    v = pr.Vac(rows[0]["key"])
    r = v.ru
    for i, z in enumerate(rows):
        _, even = al.even(v.c, np.array(z["chi"]), 2)
        ids = [r.neutral[k] for k, _ in even]
        f = ru.Finder(r, ids, 4)
        pos, terms, out = {q: a for a, q in enumerate(f.ids)}, [], {}
        for d in range(3, 9):
            terms += [[*np.bincount([pos[q] for q in t], minlength=len(ids)).tolist(), 1] for t in f.terms([], d)]
            out[d] = weight(terms, len(ids))
            if not out[d]:
                break
        print(i, len(ids), out, len(terms), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
