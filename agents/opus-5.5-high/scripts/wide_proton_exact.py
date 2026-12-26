# ruff: noqa: E501
"""Is there a set of vevs that keeps a symmetry, gives mass to every extra pair with real terms of at most K vevs and keeps the H_u of the cubic top massless?
One mixed integer programme over all sets (task wide-proton, point 3).

Conditions: D = 0 with the Fayet-Iliopoulos term, at most one component of each multiplet, every extra U(1) and root broken, and for every type of pair a complete matching of
entries, each with one term (all rules, <= K vevs) whose vevs are all on. A matrix of full rank has such a matching, so `impossible` holds whatever the coefficients.
The H_u of the cubic top, h, is left out of the matching and must stay massless:
  every: no term h L v^n at any order; one covector (y, n) for each L, as Farkas' lemma allows a different one for each;
  low:   only no term h L with at most K vevs.
`impossible` is the answer of the solver (HiGHS) in floating point; `time` decides nothing. A set that is found is evaluated with wide_proton_set.evaluate.
Run: python FILE old|wide DEFINITIONS.json CHECK.jsonl|a2cubed_wide.json POINTS.jsonl OUT.jsonl K SECONDS KEY:POINT[:SEED] ...
SEED rewards each vev at random, to get other sets: > 0 only `every`, < 0 only `low`.
"""

import itertools
import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import wide_proton_scan as ws
import wide_proton_set as wse
import wide_proton_yukawa as wy

TOP = "weight of the top's H_u in the massless H_u"


def supports(m, kmax):
    """{(a, b): {(component of g, component of g): [minimal sets of positions of m.vev]}} for every type of pair."""
    f, g = m.f, m.g
    at = {tuple(c): j for j, c in enumerate(g.comp)}
    x = wy.Light(f, g, [g.s.index(i) for i in m.vev], kmax)
    st, out = x.st, {}
    for a, b in g.pairs():
        tab = out[a, b] = {}
        for (i, ca), (j, cb) in itertools.product(st.comps(a) if a in st.by else [], st.comps(b) if b in st.by else []):
            qa, qb = f.mult[i]["high"][ca], f.mult[j]["low"][cb]
            sup = {frozenset(v) for v in st.monomials((i, j), -(qa + qb), kmax) if x.term((i, j), (ca, cb), v, [qa, qb]) != 0}
            sup = [u for u in sup if not any(v < u for v in sup)]
            if sup:
                tab[at[i, ca], at[j, cb]] = sup
    return out


def programme(m, tab, h, how, seconds, seed=0):
    g, p = m.g, co.Programme(m)
    if seed:
        p.cost[: len(p.s)] = (-np.random.default_rng(abs(seed)).random(len(p.s))).tolist()
    ls = co.sets(m, ps.L)
    if how == "every":
        for b in ls:
            if m.ok(h, b):
                p.covector([(h, b)])
    for (a, b), t in tab.items():
        side = 0 if a == ps.HU else 1 if b == ps.HU else None
        na, nb = len(co.sets(m, a)), len(co.sets(m, b))
        want = min(na - (side == 0), nb - (side == 1)) - g.eat_type.count(a) * (1 if a != b else 0)
        if side is not None:  # one L, H_d, may stay massless besides
            want = min((na, nb)[side] - 1, (na, nb)[1 - side] - 1) - g.eat_type.count(a)
        rows, cols, every = {}, {}, []
        for (i, j), sup in t.items():
            if side is not None and (i, j)[side] == h:
                if how == "low":
                    for u in sup:
                        p.add([p.s[k] for k in u], 1, -np.inf, len(u) - 1)
                continue
            e, w = p.var(1, 0, 1, 1)[0], p.var(len(sup), 0, 1, 1)
            p.add([e, *w], [1, *[-1] * len(w)], -np.inf, 0)
            for v, u in zip(w, sup, strict=True):
                for k in u:
                    p.add([v, p.s[k]], [1, -1], -np.inf, 0)
            every.append(e)
            rows.setdefault(i, []).append(e)
            cols.setdefault(j, []).append(e)
        if want <= 0:
            continue
        if a == b:  # symmetric: necessary condition only, `want` fields with some entry
            q = p.var(na, 0, 1, 1)
            for v, i in zip(q, co.sets(m, a), strict=True):
                p.add([v, *rows.get(i, []), *cols.get(i, [])], [1, *[-1] * (len(rows.get(i, [])) + len(cols.get(i, [])))], -np.inf, 0)
            p.add(q, 1, na - g.eat_type.count(a), np.inf)
            continue
        if len(every) < want:
            return "impossible", None
        for r in (*rows.values(), *cols.values()):
            p.add(r, 1, 0, 1)
        p.add(every, 1, want, np.inf)
    s, on = wse.broken(m, p, seconds)
    return s, on


def main(mode, defs, table, points, out, kmax, seconds, *which):
    known = ps.rows(table) if mode == "old" else {m["key"]: (n, m) for n, m in enumerate(ws.definitions(table, defs))}
    rows = [json.loads(x) for x in open(points, encoding="utf8")]
    for w in which:
        key, n, *seed = w.split(":")
        seed = int(*seed or [0])
        if mode == "old":
            row, oder, pts = int(key), known[int(key)][:2], [r for r in rows if str(r["row"]) == key]
        else:
            row, oder, pts = known[key][0], known[key][1]["engine (order of planes, torsion)"], [p for r in rows if r["key"] == key for p in r["points"]]
        f = rf.load(defs, row, *oder)
        g = ps.Group(f)
        m = wse.model(f, g, key)
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in pts[int(n)]["set"]]))
        tab = supports(m, int(kmax))
        for h in sorted({c[2] for c in m.cubic_up()}) or [None]:
            for how in (("every",) if seed > 0 else ("low",) if seed else ("low", "every")) if h is not None else ():
                t0 = time.time()
                s, on = programme(m, tab, h, how, float(seconds), seed)
                rec = {"seed": seed, "key": key, "point": int(n), "K": int(kmax), "H_u": m.name(h), "massless": how, "answer": str(s), "seconds": round(time.time() - t0)}
                txt = ""
                if on is not None:
                    e = wse.evaluate(m, [g.s.index(i) for i in on], int(kmax), h)
                    rec["set"] = e
                    txt = f"vevs {len(on)} missing {e['pairs without mass']} {[wy.short(x) for x in e['Higgs']]} {e['kind']} exact {e['exact D-flat']} roots {e['roots left']} weight {e.get(TOP)}"
                print(key, n, "H_u", m.name(h), "massless at", how, "order:", s, txt, rec["seconds"], "s", round(cm.memory()), "MB", flush=True)
                with open(out, "a", encoding="utf8", newline="\n") as fo:
                    fo.write(json.dumps(rec, separators=(",", ":"), default=lambda v: v.item() if hasattr(v, "item") else str(v)) + "\n")
                if s != "found" and "time" not in str(s) and how == "low":
                    break


if __name__ == "__main__":
    main(*sys.argv[1:])
