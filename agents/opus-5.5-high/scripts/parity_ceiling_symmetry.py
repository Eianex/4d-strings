# ruff: noqa: E501
"""Matter parities of a content and, for each, all neutral components it leaves invariant (parity-ceiling).

Complete scan of the order-2 characters of the label group (a2cubed_proton_sym): W neutral, every extra pair and rank-3 Yukawas and mu allowed, udd, QLd, LLe and L H_u forbidden.
The output has the format that protected_two_all_on.py and wide_proton_exact.py read: a "point" is the full set of invariant components, so the bounds hold for every set with that parity.
Run: python FILE a2cubed_wide.json DEFINITIONS_OUT.json OUT.jsonl KEY ...      (a content of the 78: a file with the same format, made by `old`)
     python FILE old a2cubed_definitions.json a2cubed_check.jsonl ROW WIDE_LIKE_OUT.json
"""

import json
import sys

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import wide_proton_scan as ws


def parities(g):
    for block in g.scan(2):
        for chi in block:
            if not chi.any():
                continue
            o = [q for q in g.test([(chi, 2)]) or [] if q["mu"] and min(q["ranks"]) == 3 and not any(q[k] for k in ("udd", "QLd", "LLe", "LHu")) and not any(q["phases"]["W"])]
            if o:
                yield [int(c) for c in chi], o[0]


def reflections(g):
    """Permutations of the components by the reflections in the hidden roots without Standard Model charge."""
    f, at, out = g.f, {}, []
    for k, (i, h) in enumerate(g.comp):
        at[i, tuple(int(v) for v in f.mult[i]["high"][h])] = k
    sm = f.sm
    for r in f.roots:
        ip = f.lat.ip
        if any(abs(ip(r, x)) > 1e-3 for x in sm) or abs(float(ip(r, f.y))) > 1e-3 or any(np.array_equal(abs(r), abs(np.asarray(x))) for x in sm):
            continue
        p = []
        for i, h in g.comp:
            q = f.mult[i]["high"][h]
            p.append(at[i, tuple(int(v) for v in q - int(round(float(2 * ip(q, r) / ip(r, r)))) * r)])
        out.append(p)
    return out


def classes(g, chis):
    """Class number of each character under the hidden Weyl group."""
    x = [tuple(int(v) % 2 for v in g.co @ np.array(c, dtype=object)) for c in chis]
    ref, number, new = reflections(g), {}, 0
    for a in x:
        if a in number:
            continue
        number[a], todo = new, [a]
        while todo:
            b = todo.pop()
            for p in ref:
                c = tuple(b[k] for k in p)
                if c not in number:
                    number[c] = new
                    todo.append(c)
        new += 1
    return [number[a] for a in x], len(ref)


def old(defs, check, row, out):
    d, order = json.load(open(defs, encoding="utf8")), ps.rows(check)[int(row)][:2]
    m = d["models"][int(row)] | {"key": f"content{row}", "passes [P<=18, F3, F4, F5]": [True], "force rule leaves it open": True, "rank": 0, "engine (order of planes, torsion)": list(order)}
    json.dump({"cases": d["cases"], "models": [m, *(m | {"key": f"pad{k}"} for k in range(25))]}, open(out, "w", encoding="utf8"))


def main(wide, defs, out, *keys):
    known = {m["key"]: (n, m) for n, m in enumerate(ws.definitions(wide, defs))}
    for key in keys:
        n, x = known[key]
        f = rf.load(defs, n, *x["engine (order of planes, torsion)"])
        g, seen, pts, left = ps.Group(f), set(), [], []
        chis = [c for c, _ in parities(g)]
        num = len(chis)
        cl, nref = classes(g, chis)
        for chi, c in zip(chis, cl, strict=True):
            on = g.even([(chi, 2)])
            if tuple(on) in seen:
                continue
            seen.add(tuple(on))
            try:
                kept = [k for _, k in pv.kept(g, on)]
            except AssertionError:  # every invariant field on and a U(1) besides hypercharge is still left: excluded at every order
                left.append((c, len(on)))
                continue
            pts.append({"class": c, "n": 2, "chi": chi, "set": [[int(v) for v in g.comp[g.s[p]]] for p in on], "invariant": len(on), "Cartan D-flat": bool(g.flat(on)), "group kept": kept})
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps({"key": key, "divisors": g.div, "parities": num, "invariant fields of those that leave a U(1)": left, "points": pts}, separators=(",", ":")) + "\n")
        print(key, "neutral", len(g.s), "tried", g.tried, "parities", num, "different sets", "classes", max(cl) + 1, "reflections", nref, [(p["class"], p["invariant"], p["Cartan D-flat"], p["group kept"]) for p in pts], "leave a U(1)", left, "eaten", g.eat_type, round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    old(*sys.argv[2:]) if sys.argv[1] == "old" else main(*sys.argv[1:])
