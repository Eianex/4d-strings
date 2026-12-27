# ruff: noqa: E501
"""Exact D-flat points and symmetry charges of chosen contents of a2cubed-wide as data (task wide-proton), rechecked with integers and fractions.

Every invariant field of the set is given by (multiplet, component) of a2cubed_rank_fields.load, its sector, 6 r_B, P_R and its 22 integer charges (units 1/U), so
that another program needs no index of ours. Checked here again: sum |v|^2 q = - sum over all fields of q (fractions), no root left, group kept by the vevs.
Run: python FILE DEFINITIONS.json a2cubed_wide.json SCAN.jsonl OUT.json KEY ...
"""

import json
import sys
from fractions import Fraction as Fr

import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import wide_proton_scan as ws
import wide_proton_six as wx


def points(f, g, pts):
    at, out, seen = {tuple(c): j for j, c in enumerate(g.comp)}, [], set()
    total = [int(v) for v in f.t]
    for p in pts:
        ids = [at[tuple(c)] for c in p["set"]]
        if tuple(ids) in seen or p["grade"] not in "AB" or p["roots left"]:
            continue
        seen.add(tuple(ids))
        v = [Fr(x) for x in p["|v|^2"]]
        q = [[int(x) for x in f.mult[g.comp[i][0]]["high"][g.comp[i][1]]] for i in ids]
        assert min(v) > 0 and all(sum(a * x[k] for a, x in zip(v, q, strict=True)) == -total[k] for k in range(22)), "D"
        s = [g.s.index(i) for i in ids]
        assert not pv.roots_left(g, s)
        gens = pv.kept(g, s)
        mod = [n for _, n in gens]
        o = wx.best(g.test(gens), mod)
        ph = g.phases(gens)[0]
        every = {}
        for t, x in zip(g.type, ph, strict=True):
            d = every.setdefault(str(t), {})
            d[str(x)] = d.get(str(x), 0) + 1
        out.append({"group kept": mod, "grade": o["grade"], "kind": wx.kind(o, mod), "ranks by phases": o["ranks"], "mu allowed": o["mu"], "forbidden": [k for k in wx.FLAV if not o[k]],
                    "charges of the light fields": {k: [list(x) for x in c] if isinstance(c, list) else list(c) for k, c in o["phases"].items()}, "charges of all components by type (l1, l2, 2T, 6Y)": every,
                    "vevs": [{"field": list(g.comp[i]), "sector": list(f.mult[g.comp[i][0]]["g"]), "6 r_B": list(f.mult[g.comp[i][0]]["rB"]), "P_R": list(f.mult[g.comp[i][0]]["PR"]), "charge": x, "|v|^2": str(a)} for i, x, a in zip(ids, q, v, strict=True)]})
    return out


def main(defs, wide, scan, out, *keys):
    ms = {m["key"]: (n, m) for n, m in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(scan, encoding="utf8"))}
    res = {"note": "|v|^2 in units where sum |v|^2 q = - Tr q (Fayet-Iliopoulos scale); fields as in a2cubed_rank_fields.load(definitions, row, order, torsion); charges in units 1/U, U = " + str(rf.en.U)}
    for k in keys:
        n, m = ms[k]
        f = rf.load(defs, n, *m["engine (order of planes, torsion)"])
        g = ps.Group(f)
        p = points(f, g, rows[k]["points"])
        res[k] = {"case": m["case"], "engine (order of planes, torsion)": m["engine (order of planes, torsion)"], "extra pairs": m["extra pairs (l1, l2, 2T, 6Y)"], "points": p}
        print(k, len(p), sorted({(x["grade"], x["kind"]) for x in p}), [len(x["vevs"]) for x in p])
    with open(out, "w", encoding="utf8", newline="\n") as h:
        h.write("{\n" + ",\n".join(json.dumps(a) + ": " + json.dumps(b, separators=(",", ":")) for a, b in res.items()) + "\n}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
