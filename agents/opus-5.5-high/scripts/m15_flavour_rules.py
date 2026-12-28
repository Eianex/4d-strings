# ruff: noqa: E501, E741
r"""What the symmetry of M15 fixes in its masses before any point is chosen (task m15-flavour): whole numbers only, no vev and no coefficient.

ranks   : is there a matching of the full matrix (light and heavy fields, light Higgs mixture) with three Yukawas?
orders  : power of a common vev in each eigenvalue and mixing when all 51 vevs have one size (every number of vevs counts one)
twins   : entries of different matrices filled by the same products of vevs (equal charges and equal lists, up to the listed degree), masses against masses and Yukawas against couplings of the heavy d
light b : the two cubics without vev Q25 d39 L96 and Q64 d97 L3 give   y_b >= min(max(h96, p97), max(h3, p39))   (sizes; h = parts of H_d, p = light parts of the d fields), so y_b << 1 only if
          A: M(L3 Hb22) << M(L96 Hb22) and d97 is the heavy partner of db71, or B: the opposite Higgs and d39.  Checked at random sizes.
Run: python FILE LABELS.pkl TERMS.pkl OUT.json
"""

import json
import sys
from collections import defaultdict

import m15_flavour as mf
import m15_window as mw
import numpy as np


def twins(labels, d):
    p = mw.zero51(labels, 4, 1)
    at, m, g = p.t.c.name.index, p.ct.m, defaultdict(list)
    other = 0
    for t, f in d.fields.items():
        if t[0] in ("mass", "Y", "T"):
            i = [at(x) for x in f]
            g[tuple(m.x[i].sum(0).tolist()), tuple(m.c.r[i].sum(0).tolist())].append((t, f))
    out = []
    for v in g.values():
        if len(v) > 1:
            z = [sorted(map(tuple, d.e[t])) for t, _ in v]
            if any(z[0] != x for x in z):                                      # equal charges, but the half turn or the hidden invariants tell them apart
                other += 1
                continue
            out.append([(t[1] if t[0] == "mass" else "Yukawa" if t[0] == "Y" else "coupling of a d pair") + " " + " ".join(f) for t, f in v])
    return out, other


def orders(d):
    old, d.c = d.c, {t: 0 * c for t, c in d.c.items()}
    o = mf.Program(d, np.full(d.n, -1.0), ("up", "down", "lepton", "ckm"), 0.1).out
    d.c = old
    f = lambda v: [round(float(-np.log(x)), 2) + 0.0 for x in np.atleast_1d(v)]  # noqa: E731
    return {k: f(np.array(o[k]) / mw.GST) for k in ("up", "down", "lepton")} | {"V_cb, V_ub, V_td": f(o["CKM: cb, ub, td"]), "V_us": f(o["CKM: us"])}


def light_b(d, tries=400, seed=0):
    """Least ln(y_b / g) - ln(bound) over random sizes (it must not be negative beyond the factors of the two cubics), and how often each branch gives y_b < 0.03 g."""
    rng, gap, n = np.random.default_rng(seed), [], {"A": 0, "B": 0, "neither": 0}
    for _ in range(tries):
        l = rng.uniform(-9, np.log(mf.ROOF), d.n)
        pr = mf.Program(d, l, ("down",), 0.01)
        y = np.log(pr.out["down"][0] / mw.GST)
        a, b = pr.top(("mass", "Hd", 0, 0))[0], pr.top(("mass", "Hd", 1, 0))[0]  # with L3, with L96
        h3, h96 = b - max(a, b), a - max(a, b)                                 # the light Higgs is orthogonal to the heavy one
        m = np.array([pr.top(("mass", "d71", j, 0))[0] for j in range(4)])
        p = [np.delete(m, j).max() - m.max() for j in range(4)]
        p = [min(x, 0.0) for x in p]
        bound = min(max(h96, p[3]), max(h3, p[0]))
        gap.append(y - bound)
        if y < np.log(0.03):
            A, B = h96 < np.log(0.04) and p[3] < np.log(0.04), h3 < np.log(0.04) and p[0] < np.log(0.04)
            n["A" if A else "B" if B else "neither"] += 1
    return {"least gap of the logarithms": float(min(gap)), "cases with y_b < 0.03 g": n, "tries": tries}


def main(labels, terms, out):
    d = mf.Data(terms)
    r = {"orders with one common vev": orders(d), "twins, equal charges but different products": twins(labels, d), "light b": light_b(d), "empty to the listed degree": [f"{t[0]} " + " ".join(d.fields[t]) for t in d.e if t[0] in ("Y", "T", "mass") and not len(d.e[t])]}
    r["twins"], r["equal charges but different products"] = r.pop("twins, equal charges but different products")
    json.dump(r, open(out, "w"), indent=0)
    print({k: (len(v) if k == "twins" else v) for k, v in r.items()})
    print([t for t in r["twins"] if not all(x.startswith(("Yukawa", "coupling")) for x in t)])


if __name__ == "__main__":
    main(*sys.argv[1:])
