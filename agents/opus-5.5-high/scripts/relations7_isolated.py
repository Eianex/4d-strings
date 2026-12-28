# ruff: noqa: E501, E741
"""FC476E787E1E, the stored content with nu = 0: do its F equations have isolated solutions with every vev on? (task relations-7)

For each class-t singlet, several products of the vevs allowed by the 14 charges and by the degree rules of relations4_minors.Degrees (integer programs).
Bernstein's theorem: polynomials with free coefficients have isolated solutions with every variable different from zero iff one difference of exponents can be chosen in each equation so that all are independent.
Test: rank of one random combination of the differences of each F.  The most it can be is unknowns = vevs - rank of their charges.
Limits: hidden nonabelian symmetry relates coefficients and here they count as free; nothing is said of the size of the vevs nor of D = 0.
Run: python FILE DEFS CACHE SCRATCH OUT.json
"""

import json
import sys
from pathlib import Path

import numpy as np
from relations3_hidden import load
from relations3_order9 import Content
from relations4_minors import Degrees
from scipy.optimize import Bounds, LinearConstraint, milp

DATA = Path(__file__).resolve().parents[1] / "data"
KEY = "FC476E787E1E"


def products(g, m, X, n, rng, tries):
    """Exponents of allowed products vev^m X: the least ones for random positive costs, from the second on with one vev drawn at random made to appear."""
    h, rr, out = (m.t - m.x[X]).astype(float), m.c.r[X], set()
    for k in range(tries):
        cost = np.ones(n) if not k else 1 + 2 * rng.random(n)
        lo = np.zeros(n)
        if k:
            lo[rng.integers(n)] = 1
        w = milp(np.r_[cost, np.zeros(len(g.k))], constraints=LinearConstraint(g.a, np.r_[h, np.full(3, -np.inf)], np.r_[h, -6 - rr]), integrality=np.ones(n + len(g.k)),
                 bounds=Bounds(np.r_[lo, np.full(len(g.k), -1e4)], np.r_[np.full(n, 60), np.full(len(g.k), 1e4)]), options={"time_limit": 4})
        if w.x is not None:
            out.add(tuple(np.rint(w.x[:n]).astype(int).tolist()))
    return sorted(out)


def main(defs, cache, tmp, out):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    c, m = Content(cs[KEY]), load(defs, KEY, tmp).m
    rng, res = np.random.default_rng(7), []
    q = np.array(cs[KEY]["q"], float)
    for z in json.loads((DATA / "relations7_fixed.json").read_text())["rows"]:
        cl = (c.co[:, c.free] @ np.array(z["x"]) + 3 * c.s * c.co[:, c.tors[0]]) % 9
        on, tee = ([i for i in c.neu if cl[i] == w] for w in (0, 3))
        g, n = Degrees(m, on), len(on)
        rows, count = [], []
        for X in tee:
            p = np.array(products(g, m, X, n, rng, 25))
            count.append(len(p))
            d = p[1:] - p[0]
            assert not np.abs(d @ q[on]).max(initial=0) > 1e-9, "the differences have no charge"
            rows.append(rng.normal(size=len(d)) @ d if len(d) else np.zeros(n))
        r = np.linalg.svd(np.array(rows), compute_uv=False)
        span = n - np.linalg.matrix_rank(q[on])
        res.append({"x": z["x"], "vevs": n, "F": len(tee), "products found for each F": count, "neutral combinations under the U(1)s": int(span), "unknowns": z["unknowns"], "rank": int((r > 1e-9 * r[0]).sum())})
        print(res[-1], flush=True)
        Path(out).write_text(json.dumps({"note": __doc__, "rows": res}, indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:])
