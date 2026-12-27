# ruff: noqa: E501, B023
"""The records at risk from the exchange sign (sm_exchange.py), repeated with both signs in one run (task old-checks).

study     all neutral fields a symmetry leaves invariant switched on (wide_proton_yukawa.Light): mass ranks by order and Yukawa ranks, old and new sign.
          old|wide DEFS CHECK.jsonl|a2cubed_wide.json POINTS.jsonl OUT.jsonl K KEY ...     POINTS: wide_proton_scan.py (field chi, n) or the stored sets
sets      the same for the stored sets of vevs of data/wide_proton_sets.json (names of their machine: used only if D = 0 closes with the stored |v|^2)
exact     the integer programme of wide_proton_exact.py: the tables of supports with the two signs are compared, and the answers given with each of them
fterm     the same with the necessary condition of F = 0 (wide_proton_fterm.py)
tree      the exhaustive trees of light_vector_exact.py for a model with a right-handed vector: the graphs of terms with the two signs, and the tree with the new one
          MODEL A2CUBED_WIDE.json OUT.jsonl SECONDS CHI:N:KMAX:DUMMY ...    (CHI, N as in light_vector_exact.py)
orders    the stored sets of data/light_vector_sets.json: orders of the masses and Yukawa ranks to K vevs with the two signs      WIDE.json OUT.jsonl K MODEL ...
few       number of terms udd, QLd, LLe, H L with 0 and 1 vev by the rules of e62f_set_rules.py, both signs      LABELS.pkl OUT.jsonl
A result that uses neutral products only, or colour and e pairs, is the same with both signs by construction.
"""

import json
import sys
import time
from fractions import Fraction

import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import sm_exchange as sx
import wide_proton_ceiling as wc
import wide_proton_exact as we
import wide_proton_fterm as wf
import wide_proton_scan as ws
import wide_proton_set as wse
import wide_proton_yukawa as wy


def content(mode, defs, table, key):
    if mode == "old":
        row, oder = int(key), ps.rows(table)[int(key)][:2]
    else:
        n, m = next((n, m) for n, m in enumerate(ws.definitions(table, defs)) if m["key"] == key)
        row, oder = n, m["engine (order of planes, torsion)"]
    f = rf.load(defs, row, *oder)
    return f, ps.Group(f)


def points(mode, path, key):
    rows = [json.loads(x) for x in open(path, encoding="utf8")]
    if mode == "old" and "points" not in rows[0]:
        return [r for r in rows if str(r["row"]) == key]
    r = next(r for r in rows if r["key"] in (key, f"content {key}"))
    return r["points"] + [{"n": q[0], "chi": q[1]} for q in r.get("no exact point", [])]


def both(fun):
    """[old, new]"""
    out = []
    for sx.OLD in (True, False):
        out.append(fun())
    return out


def pack(x):
    return {"missing": x["pairs without mass"], "orders": {k: [int(z) for z in v] for k, v in x["mass ranks by order"].items()}, "Higgs": [[h["kind"], *(h[k]["rank up to k vevs"] for k in ("up", "down", "lepton"))] for h in x["Higgs"]]}


def write(out, r):
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(r, default=lambda v: v.item() if hasattr(v, "item") else str(v)) + "\n")


def study(mode, defs, table, pts, out, k, *keys):
    for key in keys:
        f, g = content(mode, defs, table, key)
        seen, at = set(), {tuple(c): j for j, c in enumerate(g.comp)}
        for n, p in enumerate(points(mode, pts, key)):
            t0 = time.time()
            gens = [(p["chi"], p["n"])] if "chi" in p else pv.kept(g, [g.s.index(at[tuple(c)]) for c in p["set"]])
            s = tuple(wc.invariant(g, gens))
            if s in seen:
                continue
            seen.add(s)
            a, b = both(lambda s=s, f=f, g=g: pack(wy.Light(f, g, list(s), int(k)).study()))
            write(out, {"what": "study", "key": key, "point": n, "invariant": len(s), "grade": p.get("grade"), "old": a, "new": b})
            print(key, n, len(s), p.get("grade"), "SAME" if a == b else "CHANGES", "missing", a["missing"], b["missing"], "L", a["orders"].get("L"), b["orders"].get("L"), *[[h[0], *(r[-1] for r in h[1:])] for h in a["Higgs"]], "|",
                  *[[h[0], *(r[-1] for r in h[1:])] for h in b["Higgs"]], round(time.time() - t0), "s", flush=True)


def sets(mode, defs, table, stored, out, k, *keys):
    for n, r in enumerate(json.load(open(stored, encoding="utf8"))["sets"]):
        if r["key"] not in keys:
            continue
        f, g = content(mode, defs, table, r["key"])
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        names = [tuple(c) for c in r["set"]["set"]]
        v2 = [Fraction(x) for x in r["set"]["|v|^2"]]
        if any(c not in at or at[c] not in g.s for c in names):
            print(r["key"], n, "names not in today's list", flush=True)
            continue
        q = np.array([f.mult[i]["high"][h] for i, h in names], dtype=object)
        d = [sum(v * int(x) for v, x in zip(v2, col, strict=True)) for col in q.T]
        if any(x + int(y) for x, y in zip(d, f.t, strict=True)):
            print(r["key"], n, "D = 0 does not close with today's names", flush=True)
            continue
        s = [g.s.index(at[c]) for c in names]
        a, b = both(lambda s=s, f=f, g=g: pack(wy.Light(f, g, list(s), int(k)).study()))
        write(out, {"what": "sets", "key": r["key"], "line": n, "vevs": len(s), "massless": r["massless"], "old": a, "new": b})
        print(r["key"], n, len(s), "SAME" if a == b else "CHANGES", "missing", a["missing"], b["missing"], "L stored", r["set"]["mass ranks by order"].get("L"), "old", a["orders"].get("L"), "new", b["orders"].get("L"),
              [[h[0], *(x[-1] for x in h[1:])] for h in a["Higgs"]], [[h[0], *(x[-1] for x in h[1:])] for h in b["Higgs"]], flush=True)


def exact(mode, defs, table, pts, out, k, seconds, *which):
    for w in which:
        key, n = w.split(":")
        f, g = content(mode, defs, table, key)
        p = points(mode, pts, key)[int(n)]
        m = wse.model(f, g, key)
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        m.symmetry([(p["chi"], p["n"])] if "chi" in p else pv.kept(g, [g.s.index(at[tuple(c)]) for c in p["set"]]))
        a, b = both(lambda m=m: we.supports(m, int(k)))
        diff = {}
        for t in a:
            for e in {*a[t], *b[t]}:
                x, y = set(a[t].get(e, [])), set(b[t].get(e, []))
                if x != y:
                    diff[m.name(e[0]) + " " + m.name(e[1])] = [[sorted(m.name(m.vev[i]) for i in v) for v in q] for q in (x - y, y - x)]
        print(key, n, "invariant", len(m.vev), "entries", sum(map(len, a.values())), "entries that change (only old, only new)", diff, flush=True)
        for h in sorted({c[2] for c in m.cubic_up()}):
            for how in ("low", "every"):
                z = []
                for tab in (a, b) if diff else (b,):
                    t0 = time.time()
                    s, on = we.programme(m, tab, h, how, float(seconds))
                    z.append([str(s), None if on is None else len(on), round(time.time() - t0)])
                write(out, {"what": "exact", "key": key, "point": int(n), "H_u": m.name(h), "massless": how, "changes": diff, "old, new": z})
                print("   H_u", m.name(h), how, z if diff else ["tables equal", *z], flush=True)


def fterm(mode, defs, table, pts, out, k, kfs, seconds, *which):
    for w in which:
        key, n = w.split(":")
        f, g = content(mode, defs, table, key)
        p = points(mode, pts, key)[int(n)]
        m = wse.model(f, g, key)
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        m.symmetry([(p["chi"], p["n"])] if "chi" in p else pv.kept(g, [g.s.index(at[tuple(c)]) for c in p["set"]]))
        tab = both(lambda m=m: we.supports(m, int(k)))
        for kf in map(int, kfs.split(",")):
            wf.Vacuum.terms = wf.fterms(m, kf)
            for h in sorted({c[2] for c in m.cubic_up()}):
                for how in ("low", "every"):
                    z = []
                    for t in tab:
                        t0, plain = time.time(), wf.co.Programme
                        wf.co.Programme = wf.Vacuum
                        try:
                            s, on = we.programme(m, t, h, how, float(seconds))
                        finally:
                            wf.co.Programme = plain
                        z.append([str(s), None if on is None else len(on), round(time.time() - t0)])
                    write(out, {"what": "fterm", "key": key, "point": int(n), "H_u": m.name(h), "massless": how, "vevs in F": kf, "old, new": z})
                    print(key, n, "H_u", m.name(h), how, "F to", kf, "vevs", z, flush=True)


def tree(model, wide, out, seconds, *which):
    import light_vector_exact as le
    import light_vector_lib as lv

    m = lv.LR(lv.load(model, wide))
    for w in which:
        c, n, k, dummy = w.split(":")
        chi = tuple(map(int, c.split(".")))
        n0 = None if n == "no" else m.partner(next(x for x in m.of(lv.E, 1) if x[0] == int(n)))
        t0 = time.time()
        a, b = both(lambda chi=chi, n0=n0, k=k, d=dummy: le.Tree(m, int(k), chi, n0, int(d), "ql"))
        size = [{g: sum(map(len, t.graph[g].values())) for g in t.graph} for t in (a, b)]
        diff = {g: sorted({(str(e), "old" if s in a.graph[g].get(e, ()) else "new", str([a.D.V[i] for i in sorted(s)])) for e in {*a.graph[g], *b.graph[g]} for s in a.graph[g].get(e, set()) ^ b.graph[g].get(e, set())}) for g in a.graph}
        same = not any(diff.values())
        r = {"what": "tree", "model": model, "case": w, "terms": size, "terms that change": diff}
        if not same or float(seconds) < 0:
            done = b.run(abs(float(seconds)))
            r["new sign"] = {"exhausted": done, "found": len(b.found), **b.stat}
        r["seconds"] = round(time.time() - t0)
        write(out, r)
        print(model, w, "terms", size[0], "graphs equal" if same else f"{sum(map(len, diff.values()))} terms change", r.get("new sign"), r["seconds"], "s", flush=True)


def orders(wide, out, k, *models):
    from pathlib import Path

    import light_vector_lib as lv
    from light_vector_orders import Orders, steps

    data = json.loads((Path(__file__).resolve().parents[1] / "data" / "light_vector_sets.json").read_text(encoding="utf8"))
    for model in models:
        m = lv.LR(lv.load(model, wide))
        at = {}
        for x in m.f.mult:
            for h, q in enumerate(x["high"]):
                at.setdefault((x["id"], tuple(int(v) for v in q)), (x["id"], h))
        for n, s in enumerate(data[model]["sets"]):
            on = [at.get((v["id"][0], tuple(v["432 P_L"]))) for v in s["vevs"]]
            assert None not in on, "labels"

            def look(on=on):
                o = Orders(m, on, int(k))
                v = np.exp(np.random.default_rng(7).normal(size=len(on)) * 0.3)
                r = {}
                for nm, (a, b) in m.blocks().items():
                    r[nm] = steps(o.matrices(o.block(a, b, nm == "Phi"), (len(a), len(b)), v))
                h = at[s["H_u"]["id"][0], tuple(s["H_u"]["432 P_L"])]
                r["lepton terms (L, L, e) by vevs"] = [0] * (int(k) + 1)
                ls = m.of(lv.L)
                for i, x in enumerate(ls):
                    for y in ls[i:]:
                        for z in m.of(lv.E):
                            if any(sum(np.array(m.f.mult[t[0]]["perp"][t[1]]) for t in (x, y, z)) % 6):
                                continue
                            for q in range(int(k) + 1):
                                r["lepton terms (L, L, e) by vevs"][q] += len(three(m, o, (x, y, z), q))
                r["H_u"] = str(h)
                return r

            a, b = both(look)
            write(out, {"what": "orders", "model": model, "set": n, "old": a, "new": b})
            print(model, "set", n, "SAME" if a == b else "CHANGES", a, "" if a == b else b, flush=True)


def three(m, o, comps, k):
    """Terms (three charged components) v^k that exist, tensors included up to four vevs."""
    ids, p = [c[0] for c in comps], sum(m.f.mult[i]["perp"][c] for i, c in comps)
    out = []
    for x in o.monomials(ids, -(p // 6), k):
        full, cc = (*ids, *(o.S[n][0] for n in x)), (*(c for _, c in comps), *(o.S[n][1] for n in x))
        if not m.st.sm_n(full, cc):
            continue
        j = sorted(range(len(full)), key=lambda q: full[q])
        if k > 3 or m.st.ten(tuple(full[q] for q in j), tuple(cc[q] for q in j)):
            out.append(tuple(int(n) for n in x))
    return out


def few(labels, out):
    import itertools

    from e62f_set_rules import Content

    c, by = Content(labels, 0), {}
    for j, t in enumerate(c.type):
        by.setdefault(t, []).append(j)
    at = {}
    for j in by["1"]:
        at.setdefault(tuple(c.p[j].tolist()), []).append(j)
    r = {}
    for op in ("udd", "QLd", "LLe", "HL"):
        cand = sorted({tuple(sorted(x)) for x in itertools.product(*(by.get(k, []) for k in op))})
        for k in (0, 1):
            f = [list(x) for x in cand if k == 0 and not sum(c.p[j] for j in x).any()]
            f += [[*x, n] for x in cand if k == 1 for n in at.get(tuple((-sum(c.p[j] for j in x)).tolist()), [])]
            f = [x for x in f if c.allowed(x)]
            shared = sum(len({c.comp[j][0] for j in x if c.type[j] != "1"}) < len(op) for x in f)
            c.large, c.yes = {}, {}
            r[f"{op} with {k} vevs"] = dict(zip(("pass the rules", "two legs in one multiplet", "old sign", "new sign"), (len(f), shared, *both(lambda f=f: sum(bool(c.exists(x)) for x in f))), strict=True))
    write(out, {"what": "few", "labels": labels.rsplit("/", 1)[-1], **r})
    print(sorted({k: len(v) for k, v in by.items()}.items()), r, flush=True)


if __name__ == "__main__":
    {"few": few, "sets": sets, "study": study, "exact": exact, "fterm": fterm, "tree": tree, "orders": orders}[sys.argv[1]](*sys.argv[2:])
