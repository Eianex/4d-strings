# ruff: noqa: E501
"""The protected sets of T3 listed by t3_point_index.py and t3_point_scan.py (N >= 0) in which every pair that W leaves massless gets a mass from K (task k-masses).

For each set: k_masses.Vacuum.pairs; kept if every pair of every kind, the light Higgs pair included, has class 0.  Then the forces with all the pairs at 3 TeV and the Yukawa ranks.
Run: python FILE OUT.json LIST.json ...     LIST: [{"S": [...], "N": n}] or [[n, label, all on, [...]]] (outputs of t3_point_index.py and t3_point_scan.py)
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import k_masses as km
from k_masses_scales import run
from t2_vacuum import Model

NAME = {"f": "f", "D": "n", "t": "t", "d": "d", "e": "e", "u": "u", "Q": "Q", "L": "L"}

if __name__ == "__main__":
    t0, m = time.time(), Model(km.DATA / "t3_vacuum_table.json.gz")
    sets, seen = [], set()
    for p in sys.argv[2:]:
        for r in json.loads(Path(p).read_text()):
            n, s = (r["N"], r["S"]) if isinstance(r, dict) else (r[0], r[3])
            if tuple(s) not in seen:
                seen.add(tuple(s))
                sets.append((n, s, Path(p).name))
    stat, keep = Counter(), []
    for i, (n, s, src) in enumerate(sets):
        v = km.table_model(m, s)
        p = v.pairs()
        frac = {k: p[k] for k in ("f", "D", "t") if k in p}
        stat["sets"] += 1
        stat["no fractional pair massless in W"] += not frac
        a = all(r["massless in W"] == r["mass from K"] for r in frac.values())
        b = all(r["massless in W"] == r["mass from K"] for r in p.values())
        stat["every fractional pair in K"] += a
        stat["every pair in K"] += b
        if n >= 1:
            stat["every pair in K, N >= 1"] += b
        if a and not b and "8" not in p and "W" not in p:
            stat["fractional yes, others no"] += 1
        if b:
            c = {k: r["massless in W"] for k, r in p.items()}
            keep.append({"N": n, "content": c, "S": s, "list": src})
        if i % 500 == 0:
            print(i, len(sets), dict(stat), f"{time.time() - t0:.0f} s", flush=True)
    print(dict(stat), f"{time.time() - t0:.0f} s", flush=True)
    best = {}
    for r in keep:
        c = r["content"]
        if "8" in c or "W" in c:
            continue
        k = json.dumps(c, sort_keys=True)
        x = {NAME[z]: q for z, q in c.items() if z != "L"} | ({"L": c["L"] - 1} if c.get("L", 0) > 1 else {})
        r["forces, pairs at 3 TeV"] = run(5 / 3, x, 3e3, 3e3)
        y = km.table_model(m, r["S"]).yukawas()
        y = sorted(({z: q for z, q in o.items() if z != "classes"} for o in y if o["mu"] == "K"), key=lambda o: -(3 * (o["up"][0] > 0) + o["up"][0] + o["down"][0] + o["lepton"][0]))
        r["Yukawa ranks, mu from K"] = y[:1]
        r["higgs"] = c.get("L", 0) >= 1
        rk = sum(y[0][z][0] for z in ("up", "down", "lepton")) if y else 0
        best.setdefault(k, []).append((-r["higgs"], -rk, -r["N"], r))
    out = [dict(sorted(v, key=lambda z: z[:3])[0][3], **{"sets with this content": len(v)}) for v in best.values()]
    out.sort(key=lambda r: (not r["higgs"], not r["forces, pairs at 3 TeV"]["perturbative"], r["forces, pairs at 3 TeV"].get("miss", 99)))
    Path(sys.argv[1]).write_text(json.dumps({"count": dict(stat), "contents": out}))
    for r in out[:40]:
        print(r["content"], "N", r["N"], "sets", r["sets with this content"], r["forces, pairs at 3 TeV"], r["Yukawa ranks, mu from K"], flush=True)
