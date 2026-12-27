# ruff: noqa: E501
"""Ceiling for every set of vevs that keeps a given symmetry (task wide-proton).

All neutral components the symmetry leaves invariant are switched on together with generic sizes, and the mass matrices are computed with all rules up to K vevs.
A subset of the vevs is a special value of these variables and the rank of a matrix can only fall at special values, so `missing` pairs here are missing in every
set that keeps this symmetry, up to K vevs. The converse does not hold: the full set need not be D-flat nor avoid mu.
The Yukawa ranks printed are those of the generic point (with the Higgs pair tuned when mu exists), not a bound for other sets.
Run: python FILE old|wide DEFINITIONS.json CHECK.jsonl|a2cubed_wide.json POINTS.jsonl OUT.jsonl K KEY-OR-ROW|all ...
"""

import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import wide_proton_scan as ws
import wide_proton_six as wx
import wide_proton_yukawa as wy


def invariant(g, gens):
    """Positions of g.s with phase 0 under all generators."""
    out = []
    for p, i in enumerate(g.s):
        if all(sum(int(a) * int(b) for a, b in zip(g.co[i], chi, strict=True)) % n == 0 for chi, n in gens):
            out.append(p)
    return out


def main(mode, defs, table, points, out, kmax, *which):
    known = ps.rows(table) if mode == "old" else {m["key"]: (n, m) for n, m in enumerate(ws.definitions(table, defs))}
    rows = [json.loads(x) for x in open(points, encoding="utf8")]
    if mode == "old":
        pts = {}
        for r in rows:
            pts.setdefault(str(r["row"]), []).append(r)
    else:
        pts = {r["key"]: r["points"] + [{"n": q[0], "chi": q[1]} for q in r.get("no exact point", [])] for r in rows}
    try:
        done = {json.loads(x)["key"] for x in open(out, encoding="utf8")}
    except FileNotFoundError:
        done = set()
    for key in which if which != ("all",) else pts:
        if not pts[key] or key in done:
            continue
        row, oder = (int(key), known[int(key)][:2]) if mode == "old" else (known[key][0], known[key][1]["engine (order of planes, torsion)"])
        f = rf.load(defs, row, *oder)
        g = ps.Group(f)
        at, seen, res = {tuple(c): j for j, c in enumerate(g.comp)}, set(), []
        for n, p in enumerate(pts[key]):
            if not p.get("set") and "chi" not in p:
                continue
            t0 = time.time()
            gens = pv.kept(g, [g.s.index(at[tuple(c)]) for c in p["set"]] if p.get("set") else invariant(g, [(p["chi"], p["n"])]))
            s = tuple(invariant(g, gens))
            if s in seen:
                continue
            seen.add(s)
            o = wx.best(g.test(gens), [n for _, n in gens])
            x = wy.Light(f, g, list(s), int(kmax)).study()
            r = {"point": n, "grade": o and o["grade"], "kind": o and wx.kind(o, [n for _, n in gens]), "group": [n for _, n in gens], "invariant components": len(s), "exact point": bool(p.get("set")), **x}
            res.append(r)
            print(key, n, r["grade"], (r["kind"] or "")[:45], r["group"], len(s), "missing in every set", x["pairs without mass"], "orders", x["mass ranks by order"], *(wy.short(h) for h in x["Higgs"]),
                  round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps({"key": key, "K": int(kmax), "symmetries": res}, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
