# ruff: noqa: E501
"""Sets of invariant vevs with real mass terms and the top's H_u protected at every order (task wide-proton, point 3, second step).

The integer programme is Cover.solve of wide_tests_protect.py (branch local-wide-tests), restricted to the neutral components that a protecting symmetry leaves
invariant and to the L that this symmetry allows next to H_u. It asks for D = 0, one integer covector and complete matchings of the coloured pairs by terms with at most
three vevs. Each solution is enlarged with every invariant vev the covector admits and evaluated with all rules up to K vevs (wide_proton_yukawa.Light).
A sample: what is found holds, what is not found is only not found.
Run: python FILE old|wide DEFINITIONS.json CHECK.jsonl|a2cubed_wide.json POINTS.jsonl OUT.jsonl K SECONDS SEEDS KEY-OR-ROW:POINT ...
"""

import json
import sys
import time
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import wide_proton_scan as ws
import wide_proton_set as wse
import wide_proton_six as wx
import wide_proton_yukawa as wy
import wide_tests_protect as wt


class Even(wt.Cover):
    def __init__(self, st, m):
        self.m = m
        ok = [m.g.comp[i] for i in m.vev]
        keep, wt.singlets = wt.singlets, lambda _: ok
        try:
            super().__init__(st)
        finally:
            wt.singlets = keep

    def mu(self, h):
        at = {tuple(c): i for i, c in enumerate(self.m.g.comp)}
        ls = [c for c in self.st.comps(ps.L) if self.m.ok(at[tuple(h)], at[tuple(c)])]
        return wt.charges(self.st, [h]) + (wt.charges(self.st, ls) if ls else np.zeros((0, self.q.shape[1]), object))


def score(e):
    w = min(e["Higgs"], key=lambda w: -sum(min(3, w[k]["rank up to k vevs"][-1]) for k in ("up", "down", "lepton"))) if e["Higgs"] else None
    r = sum(min(3, w[k]["rank up to k vevs"][-1]) for k in ("up", "down", "lepton")) if w else 0
    colour = sum(n for t, n in e["pairs without mass"].items() if t not in ("L", "e", "W"))
    return colour, sum(e["pairs without mass"].values()), -r, sum(sum(max(v) - x for x in v) for v in e["mass ranks by order"].values())


def study(m, st, name, kmax, seconds, seeds, out):
    cov = Even(st, m)
    cov.terms(3)
    at = {tuple(c): i for i, c in enumerate(m.g.comp)}
    pos = {c: k for k, c in enumerate(m.g.s)}
    cub = m.cubic_up()
    rec = {**name, "invariant components": len(m.vev), "cubic up": [[m.name(i) for i in c] for c in cub], "H_u": {}}
    for h in sorted({c[2] for c in cub}):
        t0, stat, best, seen = time.time(), Counter(), None, set()
        hc = m.g.comp[h]
        block = [(h, b) for b in wse.co.sets(m, ps.L) if m.ok(h, b)]
        for seed in range(seeds):
            s, on, y = cov.solve(hc, seed, seconds, masses=True, shy=wt.SHY[seed % len(wt.SHY)])
            stat["programme: " + ("found" if on else "impossible" if s == 2 else f"status {s}")] += 1
            if on is None:
                if s == 2:
                    break
                continue
            val = (cov.q / cov.scale).astype(float) @ y[0]
            ids = {}
            for k in [*on, *(k for k in range(len(val)) if val[k] >= -1e-9)]:
                ids.setdefault(cov.vev[k][0], pos[at[tuple(cov.vev[k])]])
            fl = m.g.flat(sorted(ids.values()))
            if fl is None or pv.roots_left(m.g, fl):
                stat["a U(1) or a root left"] += 1
                continue
            if tuple(fl) in seen:
                continue
            seen.add(tuple(fl))
            e = wse.evaluate(m, fl, kmax, h)
            sc = score(e)
            stat[f"colour, all pairs without mass {sc[0]}, {sc[1]}"] += 1
            if best is None or sc < best[0]:
                best = sc, e, fl
        r = {"statistics": dict(stat), "seconds": round(time.time() - t0)}
        if best:
            c = wse.certificate(m, best[2], block)
            r["best"] = best[1] | {"exact covector": c if c is None else [str(v) for v in c]}
        rec["H_u"][m.name(h)] = r
        b = r.get("best", {})
        print(name, "H_u", m.name(h), r["statistics"], "| missing", b.get("pairs without mass"), "vevs", b.get("vevs"), "orders", b.get("mass ranks by order"), [wy.short(x) for x in b.get("Higgs", [])],
              "weight", b.get("weight of the top's H_u in the massless H_u"), b.get("massless H_u"), b.get("kind"), "exact", b.get("exact D-flat"), bool(b.get("exact covector")), r["seconds"], "s", round(cm.memory()), "MB", flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(rec, separators=(",", ":"), default=lambda v: v.item() if hasattr(v, "item") else str(v)) + "\n")


def main(mode, defs, table, points, out, kmax, seconds, seeds, *which):
    known = ps.rows(table) if mode == "old" else {m["key"]: (n, m) for n, m in enumerate(ws.definitions(table, defs))}
    rows = [json.loads(x) for x in open(points, encoding="utf8")]
    for w in which:
        key, _, sel = w.partition(":")
        if mode == "old":
            row, oder, pts = int(key), known[int(key)][:2], [r for r in rows if str(r["row"]) == key]
        else:
            row, oder, pts = known[key][0], known[key][1]["engine (order of planes, torsion)"], [p for r in rows if r["key"] == key for p in r["points"]]
        f = rf.load(defs, row, *oder)
        g = ps.Group(f)
        m, st = wse.model(f, g, key), rt.Study(f)
        st.content()
        st.up()
        at, seen = {tuple(c): j for j, c in enumerate(g.comp)}, set()
        for n, p in enumerate(pts):
            if (sel and str(n) not in sel.split(",")) or not p.get("set"):
                continue
            gens = pv.kept(g, [g.s.index(at[tuple(c)]) for c in p["set"]])
            m.symmetry(gens)
            if tuple(m.vev) in seen:
                continue
            seen.add(tuple(m.vev))
            o = wx.best(g.test(gens), [n for _, n in gens])
            study(m, st, {"key": key, "point": n, "grade": o["grade"], "kind": wx.kind(o, [n for _, n in gens])}, int(kmax), float(seconds), int(seeds), out)


if __name__ == "__main__":
    main(*sys.argv[1:])
