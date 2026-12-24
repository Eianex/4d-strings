# ruff: noqa: E501
"""Point 1b and 1c of protected-two: which symmetry does each exact D-flat point of wide_proton_scan.py keep, and is it compatible with neutrino masses and mixings?

Labels and characters: a2cubed_proton_{sym,vacuum}.py (exact integers). For each distinct kept group:
 - charges of the light families, H_u, H_d and W; colour, weak and gravity sums (pv.anomalies);
 - an exact symmetry with W neutral that gives two light Q different charges makes the quark mixing matrix block diagonal at every order: excluded by the measured
   V_ub, V_cb. The same for L unless Majorana or N couplings connect them (tested with matchings below);
 - neutrinos: number of light L that can get a mass from L L H_u H_u or from L H_u N with N singlets left massless by the symmetry (net number of each charge).
Needs the scan file of wide-proton (scan_slow.jsonl). Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl OUT.json KEY ...
"""

import json
import sys
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import wide_proton_scan as ws
import wide_proton_six as wx


def look(g, gens, o, x, w, mod):
    p = o["phases"]
    op = lambda *v: tuple((c - sum(t)) % n for c, t, n in zip(w, zip(*v, strict=True), mod, strict=True))  # noqa: E731
    c = Counter(x[i] for i in g.s)
    net = {q: k - c.get(op(q), 0) for q, k in c.items()}
    light = {q: k for q, k in net.items() if k > 0}
    ns = [q for q, k in light.items() for _ in range(k)]
    dirac = ps.rank(p["L"], ns, lambda a, b: op(a, p["Hu"]) == b)
    major = [[all((a[k] + b[k] + 2 * p["Hu"][k] - w[k]) % n == 0 for k, n in enumerate(mod)) for b in p["L"]] for a in p["L"]]
    m = ps.rank(range(3), range(3), lambda i, j: major[i][j])
    return {"net singlets by charge": {str(q): k for q, k in light.items()}, "light L with a Dirac partner": dirac, "rank of L L H_u H_u": m, "Q charges": len(set(p["Q"])), "L charges": len(set(p["L"]))}


def main(defs, wide, scan, out, *keys):
    ms = {m["key"]: (n, m) for n, m in enumerate(ws.definitions(wide, defs))}
    res = {}
    for line in open(scan, encoding="utf8"):
        r = json.loads(line)
        if r["key"] not in keys:
            continue
        n, m = ms[r["key"]]
        _, g = wx.load(defs, n, m["engine (order of planes, torsion)"])
        at, seen, rows = {tuple(c): j for j, c in enumerate(g.comp)}, {}, []
        print(r["key"], "G0", g.div, "W", list(g.w), "content", dict(g.f.content()), "no exact point:", len(r.get("no exact point", [])), flush=True)
        for k, q in enumerate(r["points"]):
            s = [g.s.index(at[tuple(c)]) for c in q["set"]]
            gens = pv.kept(g, s)
            ev = tuple(g.even(gens))
            if ev in seen:
                seen[ev]["points"].append(k)
                continue
            mod = [n for _, n in gens]
            x, w, _, _ = g.phases(gens)
            o = wx.best(g.test(gens), mod)
            opts = Counter((wx.kind(z, mod), z["grade"], z["mu"]) for z in g.test(gens) if z["grade"] in "AB")
            seen[ev] = {"points": [k], "group": mod, "W": list(w), "grade": o["grade"], "kind": wx.kind(o, mod), "options": [[*a, b] for a, b in opts.items()], "mu": o["mu"], "vevs": len(s), "even": len(ev), "roots left": pv.roots_left(g, s),
                        "phases": {a: str(b) for a, b in o["phases"].items()}, "anomalies": pv.anomalies(g, gens), **look(g, gens, o, x, w, mod), "chi": [[[int(v) for v in c], n] for c, n in gens]}
            rows.append(seen[ev])
        for v in rows:
            print("  ", json.dumps({a: b for a, b in v.items() if a != "chi"}), flush=True)
        res[r["key"]] = rows
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"), indent=0, default=int)
    print(round(cm.memory()), "MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
