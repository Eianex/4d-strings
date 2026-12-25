# ruff: noqa: E501
"""wide_proton_exact.py with F = 0 term by term added (task wide-proton).

For every neutral field X, on or off, F_X = sum of c v^n. One term alone cannot cancel, so in a vacuum no F_X has exactly one term that is on. This necessary condition is asked for
all terms with at most KF vevs besides X (all rules), with the conditions of wide_proton_exact.py for pair masses with at most K vevs. W itself vanishes on the vevs when they
satisfy it term by term only if W is charged; that is not asked. `impossible` holds for any coefficients, but only if no term with more than KF vevs is counted on to cancel.
Run: python FILE old|wide DEFINITIONS.json CHECK.jsonl|a2cubed_wide.json POINTS.jsonl OUT.jsonl K KF SECONDS low|every|none KEY:POINT ...
"""

import json
import sys
import time
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import wide_proton_exact as we
import wide_proton_scan as ws
import wide_proton_set as wse
import wide_proton_yukawa as wy


def fterms(m, kmax):
    """{X: [supports of its terms, one for each monomial]}, positions of m.vev."""
    f, g, out = m.f, m.g, {}
    x = wy.Light(f, g, [g.s.index(i) for i in m.vev], kmax)
    for i in g.s:
        k, c = g.comp[i]
        t = {tuple(sorted(v)) for v in x.st.monomials((k,), -f.mult[k]["high"][c], kmax) if x.term((k,), (c,), v, None) != 0}
        if t:
            out[i] = sorted({frozenset(v): 0 for v in t}, key=lambda u: (len(u), sorted(u))), Counter(frozenset(v) for v in t)
    return out


class Vacuum(co.Programme):
    terms = None

    def __init__(self, m):
        super().__init__(m)
        self.n = 0
        shared = {}
        for sup, many in self.terms.values():
            for u in sup:
                if u not in shared:
                    t = shared[u] = self.var(1, 0, 1)[0]
                    for k in u:
                        self.add([t, self.s[k]], [1, -1], -np.inf, 0)
                    self.add([t, *(self.s[k] for k in u)], [1, *[-1] * len(u)], 1 - len(u), np.inf)
            for u in sup:
                if many[u] == 1:  # another term must be on with it
                    self.add([shared[u], *(shared[w] for w in sup if w != u)], [-1, *[1] * (len(sup) - 1)], 0, np.inf)
                    self.n += 1


def alone(m, on, terms):
    k = {m.vev.index(i) for i in on}
    return sum(sum(many[u] for u in sup if u <= k) == 1 for sup, many in terms.values())


def main(mode, defs, table, points, out, kmax, kf, seconds, how, *which):
    known = ps.rows(table) if mode == "old" else {m["key"]: (n, m) for n, m in enumerate(ws.definitions(table, defs))}
    rows = [json.loads(x) for x in open(points, encoding="utf8")]
    for w in which:
        key, n = w.split(":")
        if mode == "old":
            row, oder, pts = int(key), known[int(key)][:2], [r for r in rows if str(r["row"]) == key]
        else:
            row, oder, pts = known[key][0], known[key][1]["engine (order of planes, torsion)"], [p for r in rows if r["key"] == key for p in r["points"]]
        f = rf.load(defs, row, *oder)
        g = ps.Group(f)
        m = wse.model(f, g, key)
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in pts[int(n)]["set"]]))
        tab = we.supports(m, int(kmax))
        for deg in range(int(kf) if how == "every" else 2, int(kf) + 1):
            Vacuum.terms = fterms(m, deg)
            for h in sorted({c[2] for c in m.cubic_up()}):
                t0, plain = time.time(), co.Programme
                co.Programme = Vacuum
                try:
                    s, on = we.programme(m, tab, h, how, float(seconds))
                finally:
                    co.Programme = plain
                rec = {"key": key, "point": int(n), "K": int(kmax), "KF": deg, "H_u": m.name(h), "massless": how, "fields with an F-term": len(Vacuum.terms), "terms": sum(sum(c.values()) for _, c in Vacuum.terms.values()), "answer": str(s), "seconds": round(time.time() - t0)}
                txt = ""
                if on is not None:
                    e = rec["set"] = wse.evaluate(m, [g.s.index(i) for i in on], int(kmax), h)
                    txt = f"vevs {len(on)} lone F-terms {alone(m, on, Vacuum.terms)} missing {e['pairs without mass']} {[wy.short(x) for x in e['Higgs']]} exact {e['exact D-flat']} weight {e.get(we.TOP)}"
                print({k: v for k, v in rec.items() if k != "set"}, txt, round(cm.memory()), "MB", flush=True)
                with open(out, "a", encoding="utf8", newline="\n") as fo:
                    fo.write(json.dumps(rec, separators=(",", ":"), default=lambda v: v.item() if hasattr(v, "item") else str(v)) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
