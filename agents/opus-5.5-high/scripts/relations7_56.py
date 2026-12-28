# ruff: noqa: E501
"""Content 56, light pairs {2 d, e} (k = 1, l = -2): a vacuum with one hidden U(1) unbroken and nu_H = 0 (task relations-7).

relations7_hidden.py finds the unbroken generator u in a gauge where it mixes charges and the steps of a hidden SU(2).  Here it is rotated to a charge h (same eigenvalues, checked), so fields have definite charge:
    vevs = class-0 singlets with h = 0;  equations = F of the class-t singlets with h = 0.
Output: charge h of every kind of field, masses allowed with h unbroken, charges asked by the Yukawas, products in each F and rank of the differences of exponents (as relations7_isolated.py: isolated solutions for free coefficients iff the rank reaches the number of unknowns).
Run: python FILE DEFS CACHE SCRATCH      (reads data/relations7_hidden.json, writes data/relations7_56.json)
"""

import json
import sys
from collections import Counter

import numpy as np
from relations3_hidden import load
from relations3_order9 import Content
from relations4_minors import Degrees
from relations7 import DATA
from relations7_hidden import masses, vev
from relations7_index import prepare
from relations7_isolated import products
from scipy.linalg import null_space

NAME = {(0, 1, 1, 1): "Q", (1, 0, 1, -1): "Q partner", (1, 0, 0, -4): "u", (0, 1, 0, 4): "u partner", (1, 0, 0, 2): "d", (0, 1, 0, -2): "d partner", (0, 0, 1, -3): "L, Hd", (0, 0, 1, 3): "Hu, L partner", (0, 0, 0, 6): "e", (0, 0, 0, -6): "e partner", (0, 0, 0, 0): "singlet"}


def rotate(ct, v):
    """The unbroken generator as a charge: c C + a E+ + b E-  ->  sqrt(c^2 + a b) C for each pair of steps."""
    gen = [np.diag(m) for m in ct.charges] + list(ct.steps)
    ker = null_space(np.array([g @ v for g in gen]).T, rcond=1e-6)
    us = [sum(x * g for x, g in zip(k, gen, strict=True)) for k in ker.T]        # the others are zero: charges that are combinations of others
    i = int(np.argmax([np.abs(m).max() for m in us]))
    u, k = us[i], ker[len(ct.charges):, i]
    h = np.diag(u).copy()
    for i, e in enumerate(ct.steps):
        for j in range(i + 1, len(ct.steps)):
            f = ct.steps[j]
            if np.abs(np.abs(e) - np.abs(f.T)).max() < 1e-9 and max(abs(k[i]), abs(k[j])) > 1e-6:
                com = np.diag(e @ f - f @ e)
                a, b = np.argwhere(np.abs(e) > 1e-9)[0]
                s = 2 / (com[a] - com[b])
                c = (h[a] - h[b]) / 2
                h = h + (np.sqrt(c**2 + k[i] * k[j] / s + 0j) - c) * s * com
    err = np.abs(np.sort_complex(np.round(np.linalg.eigvals(u), 6)) - np.sort_complex(np.round(h, 6))).max()
    assert err < 1e-4, err
    return h


def main(defs, cache, tmp):
    r0 = next(r for r in map(json.loads, open(cache)) if r["key"] == "56")
    c, q = Content(r0), np.array(r0["q"], float)
    ct = prepare(load(defs, "56", tmp))
    neu, res = [int(j) for j in ct.neu], {}
    rows = [r for r in json.loads((DATA / "relations7_hidden.json").read_text())["nu_H = 0"] if r["key"] == "56" and r["dim H"] == 1]
    for r in rows:
        cl = (c.co[:, c.free] @ np.array(r["x"]) + 3 * c.s * c.co[:, c.tors[0]]) % 9
        zero, tee = ([i for i in c.neu if cl[i] == w] for w in (0, 3))
        h = rotate(ct, vev(ct, zero))
        n0, nt = ([j for j, y in zip(neu, h, strict=True) if j in s and abs(y) < 1e-5] for s in (zero, tee))
        assert np.linalg.matrix_rank(c.co[neu][:, c.free]) == len(c.free)
        y = np.linalg.lstsq(c.co[neu][:, c.free].astype(float), h, rcond=None)[0]
        g = (c.co[:, c.free] @ y).real
        ref = next(g[i] for i, t in enumerate(c.type) if t == (1, 0, 0, -4))
        g = np.round(g / ref, 3) + 0.0                                          # u has charge 1
        kinds = {NAME[t]: sorted([k, n] for k, n in Counter(float(g[i]) for i, x in enumerate(c.type) if x == t).items()) for t in sorted(set(c.type)) if t in NAME}
        key = json.dumps(kinds)
        if key in res:
            res[key]["characters"] += 1
            continue
        deg, n, rng = Degrees(ct.m, n0), len(n0), np.random.default_rng(7)
        diff, count = [], []
        for X in nt:
            p = np.array(products(deg, ct.m, X, n, rng, 20))
            count.append(len(p))
            diff.append(rng.normal(size=len(p) - 1) @ (p[1:] - p[0]) if len(p) > 1 else np.zeros(n))
        s = np.linalg.svd(np.array(diff), compute_uv=False)
        res[key] = {"characters": 1, "x": r["x"], "charge h (u = 1)": kinds, "vevs": n, "broken charges": n - (span := n - int(np.linalg.matrix_rank(q[n0]))), "unknowns": span, "F": len(nt), "products found for each F": count, "rank": int((s > 1e-9 * s[0]).sum())} | masses(c, n0, cl)
        print(res[key], flush=True)
    (DATA / "relations7_56.json").write_text(json.dumps({"note": __doc__, "rows": list(res.values())}, indent=0))
    print([v["characters"] for v in res.values()])


if __name__ == "__main__":
    main(*sys.argv[1:])
