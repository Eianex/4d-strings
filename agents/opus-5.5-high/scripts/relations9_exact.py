# ruff: noqa: E501
r"""Content 2 (light {2 d, e}, k = 1, 8 charges, no hidden nonabelian group): pointed vacua with the CALCULATED zeros of W taken out (task relations-9).

Cubics and quartics with at most two twist fields are calculated (relations4_exact.quartic, data/relations4_2_quartic.json; 55 quartics with four twist fields are left as allowed).
A product whose coefficient is exactly zero is no term of F and no mass; longer products are still taken as allowed with free coefficients, so the search is optimistic.
sets: the pointed set that has every mass in the count by charges, equation by equation.   hunt: search again without the zeros.
Run: python FILE sets|hunt CACHE SETS LABELS BINARY SECONDS      (data/relations9_exact.json)
"""

import json
import sys
from pathlib import Path

import m1_m4_vacuum as mv
import numpy as np
from generic_count_lib import Model
from relations9_full import Full, minimal, supports
from relations9_general import case, check, hunt
from relations9_lib import Case, Content, contents
from relations9_vertex import pick

DATA = Path(__file__).resolve().parents[1] / "data"
KEY = "2"
BEST = [1, 2, 4, 6, 8, 10, 12, 16, 17, 18, 19, 24, 25, 26, 27, 30, 31, 32, 33, 34]    # every heavy pair, D = 0, pointed; 11 equations of rank 9


class Zeros:
    def __init__(self, cs, labels):
        mv.QUARTIC[KEY] = f"relations4_{KEY}_quartic.json"
        m = Model(labels)
        self.name = [f"{a}.{b}" for a, b in cs[KEY]["comp"]]
        assert m.c.name == self.name
        self.ex, self.memo = mv.Exact(m.c, KEY), {}

    def __call__(self, q, X, e, on=None):
        """Coefficient of X (fields) times the product with exponents E, or None if not calculated."""
        on = q.zero if on is None else on
        fl = [*X, *(on[k] for k in np.repeat(np.arange(len(on)), e))]
        k = tuple(sorted(fl))
        if len(k) > 4:
            return None
        if k not in self.memo:
            v = self.ex(list(k))
            self.memo[k] = None if v == "missing" else float(v)
        return self.memo[k]


def clean(q, g, mass_deg, z):
    """Lists without the calculated zeros: (F of g replaced, masses)."""
    out = 0
    for X, ms in g.F.items():
        ok = [z(q, [X], e) != 0 for e in ms]
        out += len(ok) - sum(ok)
        g.F[X] = ms[np.array(ok, bool)] if len(ms) else ms
    h, mass = Full(q, mass_deg, only="mass"), {}
    lost = 0
    for b, (_, _, A, B, _) in enumerate(q.blocks):
        for i in A:
            for j in B:
                ms = minimal(h.p(-q.f[i] - q.f[j], 1))
                ok = [z(q, [i, j], e) != 0 for e in ms]
                lost += len(ok) - sum(ok)
                mass[b, i, j] = supports(ms[np.array(ok, bool)]) if len(ms) else []
    return mass, out, lost


def main(what, cache, sets, labels, binary, seconds):
    cs = contents(cache)
    c = Content(cs[KEY])
    q = Case(c, pick(json.load(open(sets))[KEY], 1)[0]["x"])
    z = Zeros(cs, labels)
    path = DATA / "relations9_exact.json"
    res = json.loads(path.read_text()) if path.exists() else {"note": __doc__}
    if what == "sets":
        g = Full(q, 4)
        rows, big = {}, Full.products(q, BEST, 8)
        for X in g.F:
            ms = big(-q.f[X], 2)
            if len(ms):
                rows[z.name[X]] = [[" ".join(z.name[q.zero[BEST[k]]] for k in np.repeat(np.arange(len(BEST)), e)), z(q, [X], e, [q.zero[k] for k in BEST])] for e in ms[:12]]
        res["content 2, integers"] = {"charges of the class-0 fields": q.C.tolist(), "names": [z.name[i] for i in q.zero], "sum of all charges": q.T.tolist(), "class-t singlets": {z.name[X]: q.f[X].tolist() for X in q.tee},
                                      "blocks: kind, class, needed, charges of (field + partner)": [[k, w, n, [[(q.f[i] + q.f[j]).tolist() for j in B] for i in A]] for k, w, A, B, n in q.blocks]}
        res["set with every mass"] = {"fields": [z.name[q.zero[k]] for k in BEST], "check by charges": check(q, g, BEST), "F: product, calculated coefficient (None: not calculated)": rows}
        print(res["set with every mass"]["check by charges"])
    else:
        g, _ = case(q, 6, 6)
        mass, a, b = clean(q, g, 9, z)
        print("zeros taken out of F and of the masses", a, b, flush=True)
        o = hunt(q, g, mass, binary, float(seconds), log=True)
        for v in o["stand"]:
            v["fields"] = [z.name[q.zero[k]] for k in v["set"]]
        res["search without the zeros"] = {"zeros in F, masses": [a, b], "seconds": float(seconds)} | {k: o[k] for k in ("heavy pairs", "least missing, F solvable", "least excess of F, all masses", "stand", "rounds")}
        print(o["least missing, F solvable"], o["least excess of F, all masses"], [(len(v["set"]), v["masses short"], v["F felt"], v["rank of the F"], v["neutral combinations"]) for v in o["stand"]])
    path.write_text(json.dumps(res, indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:])
