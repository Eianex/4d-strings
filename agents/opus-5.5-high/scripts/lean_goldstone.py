# ruff: noqa: E501
"""Can a protecting Z3 stay exact while every broken vector gets a mass? Exact charge count for one content (task lean-fine).

A massive vector of root r eats the chiral field E_r phi, which has the Standard Model type of r and, if the vevs are invariant, the Z3 charge of r. The fields E_r phi of
different broken roots are linearly independent when only the Standard Model is left. So for each type and Z3 charge the broken roots cannot be more than
  fields    the massless chiral fields of that type and charge, nor
  reach     (vectors without colour or weak charge) the largest matching of those roots with the fields they reach from invariant neutral fields.
If they are more, a combination of the vectors kills every invariant vev: with D = 0 a charged vector stays massless, or the vevs break the Z3. No matrix element is used.
Characters: all of order 3 with W neutral, three equal families, every pair (eaten ones too) allowed a mass; the scan of a2cubed_proton_sym.py with the eaten fields left
in, which is the condition of a2cubed_filters_all.py. Then the Cartan part of D = 0.
Run: python FILE DEFS.json OUT.json
"""

import json
import sys
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
import wide_proton_scan as ws
import wide_proton_six as wx
from b8_thresholds import guard
from scipy.optimize import linprog


def main(defs, out):
    guard(119)
    with open(defs, encoding="utf8") as fo:
        m = json.load(fo)["models"][0]
    f = rf.load(defs, 0, *m["engine (order of planes, torsion)"])
    g = ps.Group(f)
    lat = f.lat
    at = {(i, tuple(g.high[j].tolist())): j for j, (i, _) in enumerate(g.comp)}
    eat, ety = g.eat, g.eat_type
    roots = []
    for r in f.roots:  # same order and rule as Group.eaten
        l1, l2, t = (round(float(2 * lat.ip(r, x) / lat.ip(x, x))) for x in f.sm)
        y = round(6 * float(lat.ip(r / rf.en.U, f.y)))
        if (l1, l2, t, y) == (0, 0, 0, 0) or min(l1, l2, t) < 0 or y == 0:
            continue
        roots.append((r, (l2, l1, t, -y) if f.flip else (l1, l2, t, y)))
    assert [t for _, t in roots] == ety
    hit = [[(j, at[g.comp[j][0], q]) for j in g.s for q in [tuple((g.high[j] + r).tolist())] if (g.comp[j][0], q) in at] for r, _ in roots]
    g.eat, g.eat_type = np.zeros((0, len(g.div)), object), []
    seen, n = {}, 0
    for chi in ws.scan(g, 3, 1 << 11):
        if int(np.dot(g.w, chi)) % 3 or not ps.canonical(chi, 3):
            continue
        kinds = {k.split(" (")[0] for o in g.test([(chi, 3)]) or [] for k in [wx.kind(o, [3])]}
        kind = next((k for k in kinds if k == "baryon triality" or k.startswith("Z3 of B + L")), None)
        if not kind:
            continue
        n += 1
        c = np.array(chi, dtype=object)
        p = [int(np.dot(g.co[j], c)) % 3 for j in range(len(g.comp))]
        ph = [int(np.dot(e, c)) % 3 for e in eat]
        on = [j for j in g.s if p[j] == 0]
        short = {}
        for (t, q), z in sorted(Counter(zip(ety, ph, strict=True)).items()):
            k = [i for i in range(len(roots)) if (ety[i], ph[i]) == (t, q)]
            have = sum(g.type[j] == t and p[j] == q for j in range(len(p)))
            to = [{b for j, b in hit[i] if p[j] == 0} for i in k]
            assert all(p[b] == q for s in to for b in s)
            reach = ps.rank(k, sorted(set().union(*to)), lambda a, b, k=k, to=to: b in to[k.index(a)]) if t[:3] == (0, 0, 0) else have
            if min(have, reach) < z:
                short[f"{t} charge {q}"] = {"vectors": z, "fields": have, "reach": reach}
        a = g.A[:, [g.s.index(j) for j in on]]
        cart = linprog(np.zeros(a.shape[1]), A_eq=a, b_eq=g.b, bounds=(0, None), method="highs").status == 0
        full = int(np.linalg.matrix_rank(a, tol=1e-7)) == g.r
        q = Counter(p[j] for j in g.s)
        seen.setdefault((kind, len(on), cart, full, abs(q[1] - q[2]), json.dumps(short)), []).append([int(v) for v in chi])
    res = {"key": m["key"], "broken vectors": {str(k): v for k, v in Counter(ety).items()}, "protecting characters (one of each conjugate pair)": n, "classes": []}
    for (kind, inv, cart, full, net, short), v in sorted(seen.items(), key=str):
        r = {"kind": kind, "invariant": inv, "Cartan D = 0 possible": cart, "every U(1) can break": full, "|charge 1 - charge 2| of the neutral fields": net, "vectors that stay massless": json.loads(short), "characters": len(v), "chi": v[0], "all": v}
        res["classes"].append(r)
        print(json.dumps(r))
    ok = [r for r in res["classes"] if r["Cartan D = 0 possible"] and r["every U(1) can break"]]
    res["summary"] = {"characters": n, "with the Cartan part of D = 0": sum(r["characters"] for r in ok), "of them with every vector massive possible": sum(r["characters"] for r in ok if not r["vectors that stay massless"])}
    print(m["key"], res["summary"], f"{cm.memory():.0f} MB")
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
