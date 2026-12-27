# ruff: noqa: E501
"""Characters of order 3 of a wide content that are baryon triality with three equal families and a D-flat set, grouped by hidden reflections (triality-bounds).

Same scan as wide_proton_scan.py. The type is read from the charges of the light fields after adding the multiple of the hypercharge that makes Q neutral: baryon triality has L and H_d
alike and forbids udd, QQQL and uude. `net N`: neutral fields with charge 1 minus those with charge 2 (0: every one may have a Majorana mass).
Class: phases of the components of each multiplet as a multiset, up to the sign of the character.
Run: python FILE DEFS.json a2cubed_wide.json OUT.json KEY ...
"""

import json
import sys
import time
from collections import Counter, defaultdict

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import wide_proton_scan as ws
import wide_proton_six as wx


def main(defs, wide, out, *keys):
    known, res = {m["key"]: (n, m) for n, m in enumerate(ws.definitions(wide, defs))}, {}
    for key in keys:
        t0 = time.time()
        n, x = known[key]
        _, g = wx.load(defs, n, x["engine (order of planes, torsion)"])
        print(key, "G0", g.div, "W", list(g.w), "content", dict(g.f.content()), "eaten", Counter(g.eat_type), "neutral", len(g.s), "without charges", sum(not g.f.mult[a]["high"][h].any() for a, h in (g.comp[i] for i in g.s)), flush=True)
        cls, kinds = defaultdict(list), Counter()
        for chi in ws.scan(g, 3):
            if not ps.canonical(chi, 3):
                continue
            gens = [(chi, 3)]
            o = wx.best(g.test(gens), [3])
            flat = bool(g.flat(g.even(gens)))
            ph, _, _, _ = g.phases(gens)
            net = sum({1: 1, 2: -1}.get(ph[i][0], 0) for i in g.s)
            p = o["phases"]
            tri = o["grade"] in "AB" and len(set(p["Q"])) == len(set(p["L"])) == 1 and p["L"][0] == p["Hd"] and p["W"] == (0,) and not (o["udd"] or o["QQQL"] or o["uude"])
            kinds["triality" if tri else o["grade"], flat, abs(net)] += 1
            if not tri or not flat:
                continue
            sig = []
            for s in (1, 2):
                by = defaultdict(list)
                for i, (a, _) in enumerate(g.comp):
                    by[a].append(s * ph[i][0] % 3)
                sig.append(tuple(tuple(sorted(by[a])) for a in sorted(by)))
            cls[min(sig)].append({"chi": [int(v) for v in chi], "net N": net, "invariant": len(g.even(gens)), "phases": {k: str(v) for k, v in p.items()}, "ranks by symmetry": o["ranks"], "kind": wx.kind(o, [3]), "LLe, QLd, LHu, mu": [o[k] for k in ("LLe", "QLd", "LHu", "mu")]})
        print("  (type, D-flat, |net N|):", dict(kinds), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        res[key] = [{"characters": len(v), **v[0], "all": [c["chi"] for c in v]} for v in sorted(cls.values(), key=lambda v: (abs(v[0]["net N"]), -v[0]["invariant"]))]
        for v in res[key]:
            print("  ", {k: z for k, z in v.items() if k != "all"}, flush=True)
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"), separators=(",", ":"))


if __name__ == "__main__":
    main(*sys.argv[1:])
