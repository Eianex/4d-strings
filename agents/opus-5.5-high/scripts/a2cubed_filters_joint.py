# ruff: noqa: E501
"""The filters of a2cubed_filters.py inside one kept symmetry at a time (task a2cubed-filters).

For every stored character of grade A or B with W neutral that treats the three families alike:
  flat    a D = 0 point with the Fayet-Iliopoulos term on the invariant neutral fields, one component at most per hidden multiplet
          (then the D terms of the hidden roots vanish) and every U(1) broken: 'yes' is a proof, 'not found' is not (mixed-integer programme);
  net     singlets of hidden charge minus their partners, by phase: what must stay massless;
  top     cubic Q u H_u of rank 1 whose three fields have the phases of the light Q, u, H_u; same for Q d H_d with the Q of a top.
Run: python FILE OUT.json [ROWS]
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_filters as fl
import a2cubed_proton_sym as ps
import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def flat(g, on, tries=6, seed=1):
    """(status, positions): largest choice of one component per multiplet with D = 0, |v|^2 in [0.02, 1] times one scale."""
    rng = np.random.default_rng(seed)
    n, mult = len(on), [g.comp[g.s[i]][0] for i in on]
    a = g.A[:, on]
    if n < g.r or np.linalg.matrix_rank(a, tol=1e-7) < g.r:
        return "rank", []
    same = np.array([[m == k for m in mult] for k in sorted(set(mult))], float)
    best = "none"
    for k in range(tries):
        cost = np.r_[-1 - (k > 0) * rng.random(n), np.zeros(n + 1)]
        con = [LinearConstraint(np.c_[np.zeros((len(a), n)), a, -g.b], 0, 0), LinearConstraint(np.c_[same, np.zeros((len(same), n + 1))], -np.inf, 1),
               LinearConstraint(np.c_[np.eye(n), -np.eye(n), np.zeros(n)], -np.inf, 0), LinearConstraint(np.c_[-50 * np.eye(n), np.eye(n), np.zeros(n)], -np.inf, 0)]
        z = milp(cost, constraints=con, integrality=np.r_[np.ones(n), np.zeros(n + 1)], bounds=Bounds(np.r_[np.zeros(2 * n), 1e-3], np.r_[np.ones(n), np.full(n, 50), np.inf]),
                 options={"time_limit": 20})
        if z.status == 2:
            return "infeasible with |v|^2 ratios below 50", []
        if z.x is None:
            continue
        p = [i for i, y in zip(on, z.x[:n], strict=True) if y > 0.5]
        r = int(np.linalg.matrix_rank(g.A[:, p], tol=1e-7)) if p else 0
        if r == g.r:
            return "yes", p
        best = f"D = 0 but {g.r - r} U(1) left"
    return best, []


def joint(g, st, n, chi):
    """Best option of one character: {class, flat, net singlets, top, bottom}."""
    k = fl.classify(g, n, chi)
    gen = [(np.array(chi, dtype=object), n)]
    o = [x for x in g.test(gen) if x["grade"] in ("A", "B") and x["phases"]["W"] == (0,)]
    if not o or k == "R" or "splits" in k:
        return None
    x, *_ = g.phases(gen)
    pos = {c: i for i, c in enumerate(g.comp)}
    res = {"class": k}
    p = o[0]["phases"]
    c = Counter(int(x[i][0]) for i in g.s)
    lc = int(p["L"][0][0])
    hu = int(p["Hu"][0])
    # N: L H_u N neutral
    q = -(lc + hu) % n
    res["net N (phase that L H_u N needs)"] = c[q] - c[-q % n] if q else 0
    res["net singlets, any phase"] = max((c[i] - c[-i % n] for i in range(1, n)), default=0)
    res["top"], res["bottom with the Q of a top"] = st(pos, x, o)
    s, on = flat(g, g.even(gen))
    res["flat"], res["vevs"] = s, len(on)
    res["set"] = [list(map(int, g.comp[g.s[i]])) for i in on]
    return res


def tops(st, y):
    """Function (pos, phases, options) -> (y_t / g with the light phases, number of Q_top d H_d with the light phases)."""
    dn = st.triples(st.Q, st.comps((1, 0, 0, 2)), st.comps((0, 0, 1, -3)))

    def f(pos, x, opts):
        ph = lambda c: x[pos[tuple(c)]]  # noqa: E731
        ys, qs = set(), set()
        for o in (z["phases"] for z in opts):
            for h, v in y["top"]:
                if ph(h) != o["Hu"]:
                    continue
                for q, u, s in v:
                    if ph(q) in o["Q"] and ph(u) in o["u"]:
                        ys.add(s)
                        qs.add(tuple(q))
        ho = [(z["phases"]["Hd"], z["phases"]["d"]) for z in opts]
        return sorted(ys, reverse=True), sum(q in qs and any(ph(c) == hd and ph(d) in dd for hd, dd in ho) for q, d, c in dn)
    return f


def main(out, rows=""):
    p = Path(out)
    res = json.loads(p.read_text()) if p.exists() else {}
    want = [int(x) for x in rows.split(",") if x]
    for key, f, fac, rec in fl.known(want):
        keep = [(n, c) for n, c, gr in rec["kept"] if gr in "AB"]
        if not keep or (key in res and not want):
            continue
        t0 = time.time()
        st, g = rt.Study(f), ps.Group(f)
        fun = tops(st, fl.yukawas(st))
        r = [{"n": n, "chi": c, **j} for n, c in keep if (j := joint(g, fun, n, c))]
        res[key] = {"Standard Model a factor": bool(fac), "characters": r}
        c = Counter((x["class"], x["flat"], x["net N (phase that L H_u N needs)"], x["net singlets, any phase"], tuple(x["top"]), x["bottom with the Q of a top"] > 0) for x in r)
        print(key, f"{time.time() - t0:.0f} s", *(f"\n     {n} x {k}" for k, n in c.most_common()), flush=True)
        p.write_text("{" + ",\n".join(json.dumps(k) + ":" + json.dumps(v, separators=(",", ":")) for k, v in res.items()) + "}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
