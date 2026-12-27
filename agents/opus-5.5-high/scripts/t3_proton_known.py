# ruff: noqa: E501, E741
"""The vacua and protected points of T3 found before, seen by proton decay (task t3-proton): family operators, and the extra d pairs that join a quark-quark and a quark-lepton coupling.
Numbers of udd, uude, QdL, LLe, QQQL counted by two routines (t3_proton_rules.study asserts that they agree).   Run: python FILE OUT.json
"""

import json
import sys
from pathlib import Path

import k_masses as km
from t2_vacuum import Model
from t3_proton_pick import level
from t3_proton_rules import families, pairs, rules, study
from t3_vacuum_physics import Physics

if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    ph, out = Physics(m), {}
    l = {k: sorted(map(int, v["point"])) for k, v in json.loads((km.DATA / "t3_small_vacua.json").read_text()).items() if "point" in v}
    p = km.DATA / "t3_vacuum_sets.json"
    d = json.loads(p.read_text())
    l["A torus"] = d["A torus"]
    for k in ("one-pair", "two-pair"):
        l |= {f"{k} {n}": S for n, S in enumerate(d[k])}
    for k, S in l.items():
        study(m, S, ph)
        v = km.table_model(m, S)
        f = families(v)
        out[k] = {"two routines": "agree", "families": f is not None}
        if f:
            r = [x for x in rules(v, True) if x["up"][0]]
            best = min(r, key=lambda x: ["safe", "half", "no"].index(level(x["ops"])), default=None)
            out[k] |= {"level": level(best["ops"]) if best else "no top", "ranks": [best[x][0] for x in ("up", "down", "lepton")] if best else None, "ops": best and {a: list(b.values()) for a, b in best["ops"].items()}, "extra d": pairs(v, f)}
        print(k, out[k], flush=True)
        Path(sys.argv[1]).write_text(json.dumps(out, indent=0))
