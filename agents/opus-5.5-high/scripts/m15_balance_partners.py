# ruff: noqa: E501
r"""What can balance F(88.0) and F(117.0) of M15 (task m15-balance): every product of the clean list (to degree 11) with its largest size under D = 0, vevs <= 0.5.

D = 0 is linear in |v|^2 and the logarithm of a product is concave in it: one convex programme per product (m15_flavour_bounds.largest), an upper bound at every step.  Size = product x coefficient (calculated, or the size law).
bound = largest ratio partner / leading term when only D = 0 and vevs <= 0.5 are asked, the leading term being at least S0: ln(partner) - ln(S0).
Run: python FILE TERMS_CLEAN.pkl OUT.json
"""

import json
import sys

import m15_flavour as mf
import m15_flavour_bounds as mb
import numpy as np


def main(terms, out):
    d, res = mf.Data(terms), {}
    for f in ("88.0", "117.0", "35.0"):
        e, c = d.e["F", f], d.c["F", f]
        k = [(("F", f), i) in d.known or x.sum() <= 3 for i, x in enumerate(e)]
        rows = []
        for a, b, q in zip(e, c, k, strict=True):
            v = mb.largest(d, a, 0.5)[0]
            rows.append({"product": " ".join(d.names[i] for i in np.repeat(np.arange(d.n), a.astype(int))), "degree": int(a.sum()) + 1, "coefficient": "calculated" if q else "size law", "ln size at most": round(float(v + b), 2)})
        rows.sort(key=lambda r: -r["ln size at most"])
        res[f] = rows
        print(f, len(rows), *(tuple(r.values()) for r in rows[:9]), sep="\n   ", flush=True)
        json.dump(res, open(out, "w"), indent=0)
    assert np.isfinite([r["ln size at most"] for v in res.values() for r in v]).all()


if __name__ == "__main__":
    main(*sys.argv[1:])
