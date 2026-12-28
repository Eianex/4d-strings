# ruff: noqa: E501
r"""The cheap test on the products that hold one point up (task m15-balance): the largest products of every F and of every heavy mass, each with the rule (orderings without pieces = coefficient exactly zero).

Then the zeros are removed and the point is measured again without moving it; repeated until no zero is left among the largest products.
Run: python FILE FIELDS.pkl LABELS.pkl CACHE.json TERMS_CLEAN.pkl POINT.pkl OUT.json NAMES [TERMS_OUT.pkl] [MOST]
"""

import json
import pickle
import sys
import time

import m15_flavour as mf
import numpy as np
from m15_balance_zero import Test


def main(fields, labels, cache, terms, point, out, names, terms_out="", most="24"):
    z, x, names = pickle.load(open(terms, "rb")), pickle.load(open(point, "rb"))[1], names.split(",")
    d, t, seen, zeros, rounds = mf.Data(terms), Test(fields, labels, cache), {}, [], []
    show = lambda v: [round(v[0], 3), {k: round(float(y), 2) for k, y in v[2].items() if y > 1e-3}]  # noqa: E731
    for k in range(12):
        rounds.append(show(mf.value(d, x, names, slack=5)))
        print("round", k, rounds[-1], flush=True)
        new = 0
        for tag in [q for q in d.e if q[0] in ("F", "mass") and len(d.e[q])]:
            y = d.e[tag] @ x + d.c[tag]
            keep = np.ones(len(y), bool)
            for i in np.argsort(-y)[:6]:
                if y[i] < y.max() - np.log(20):
                    break
                v = " ".join(d.names[j] for j in np.repeat(np.arange(d.n), np.array(d.e[tag][i], int)))
                key = (" ".join(d.fields[tag]), v)
                if key not in seen:
                    t0 = time.time()
                    try:
                        r = t(*key, int(most))
                    except Exception as err:  # noqa: BLE001  (more than the rule can write: said, not hidden)
                        r = (f"not tested: {type(err).__name__}", 0, 0, time.time() - t0)
                    seen[key] = r
                    print("  ", *key, "degree", len(v.split()) + len(key[0].split()), *r[:3], round(r[3], 1), flush=True)
                if seen[key][0] == "zero" or (seen[key][2] and seen[key][1]):
                    keep[i] = False
                    zeros.append(key)
                    new += 1
            if not keep.all():
                e = z["terms"][tag][1]
                z["terms"][tag] = (z["terms"][tag][0], e[keep])
                d.e[tag], d.c[tag] = d.e[tag][keep], d.c[tag][keep]
        if not new:
            break
    json.dump({"rounds": rounds, "zeros": zeros, "tested": [[*k, *v[:3]] for k, v in seen.items()]}, open(out, "w"), indent=0)
    if terms_out:
        pickle.dump(z, open(terms_out, "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:])
