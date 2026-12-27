# ruff: noqa: E501, E741
"""Sets of the scans of t3_proton_scan.py to solve: proton safe, at least one up quark coupled in W (task t3-proton).

safe: for one choice of the light Higgs pair the product of a baryon and a lepton coupling of the three families is at most (m_susy / M)^2 for any vevs: udd in the class of W never, and QdL, LLe, L H_u never;
or udd in neither class (W, K).  Half safe: udd or the lepton couplings are missing in W only (the product is m_susy / M times vevs).
safe also needs that no extra d pair carries both a quark-quark and a quark-lepton coupling (t3_proton_rules.pairs).
For every content and list of ranks the sets with fewest sources; lowest degree of an allowed term of each F condition (Model.first).
Run: python FILE OUT.json FORCES.json EACH SCAN.json ...
"""

import json
import sys
from collections import Counter
from pathlib import Path

import k_masses as km
from t2_vacuum import Model
from t3_proton_rules import pairs


def level(o):
    lep = [o[k] for k in ("QdL", "LLe", "LH")]
    w, k = sum(x["W"] for x in lep), sum(x["K"] for x in lep)
    if o["udd"]["W"] + o["udd"]["K"] == 0 or w + k == 0 or o["udd"]["W"] + w == 0:
        return "safe"
    return "half" if o["udd"]["W"] == 0 or w == 0 else "no"


if __name__ == "__main__":
    m, f, each = Model(km.DATA / "t3_vacuum_table.json.gz"), json.loads(Path(sys.argv[2]).read_text()), int(sys.argv[3])
    g, n = {}, Counter()
    for p in sys.argv[4:]:
        for r in json.loads(Path(p).read_text()):
            lv = [(level(y["ops"]), y) for y in r["rules"] if y["up"][0]]
            if any(a == "safe" for a, _ in lv) and r["content"].get("d"):
                r["pairs"] = pairs(km.table_model(m, r["S"]))
                if sum(r["pairs"].values()):
                    lv = [("safe but for the extra d" if a == "safe" else a, y) for a, y in lv]
            n[min((a for a, _ in lv), key=["safe", "safe but for the extra d", "half", "no"].index, default="no top")] += 1
            for a, y in lv:
                if a == "safe":
                    k = json.dumps([r["content"], y["up"][0], y["down"][0], y["lepton"][0]])
                    g.setdefault(k, {})[tuple(r["S"])] = r | {"ranks": [y["up"][0], y["down"][0], y["lepton"][0]], "ops": y["ops"], "scan": Path(p).name}
    print("sets by safety", dict(n), "| classes that are safe", len(g))
    out = []
    for l in g.values():
        for r in sorted(l.values(), key=lambda r: (r["sources"], -r["N"]))[:each]:
            w, xs = m.generates_w(r["S"])
            assert not w
            d = [(m.first(r["S"], x, limit=5) or ("none",))[0] for x in xs]
            out.append({k: r[k] for k in ("S", "N", "content", "weight", "ranks", "ops", "scan", "sources")} | {"degrees": dict(sorted(Counter(map(str, d)).items())), "forces": f.get(json.dumps(r["content"]))})
    out.sort(key=lambda r: (-min(r["ranks"][0], 1), -sum(r["ranks"]), r["weight"]))
    for r in out:
        print(r["weight"], r["content"], "ranks", r["ranks"], "forces", r["forces"], "| on", len(r["S"]), "sources", r["sources"], r["degrees"], "N", r["N"], {k: tuple(v.values()) for k, v in r["ops"].items()}, flush=True)
    Path(sys.argv[1]).write_text(json.dumps(out))
