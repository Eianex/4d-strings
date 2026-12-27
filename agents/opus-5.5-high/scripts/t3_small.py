# ruff: noqa: E501, E741
"""F = D = 0 on the sets of t3_small_list.py: every pair massless in W may get a mass from K (task t3-small).

Same equations and certificate as t3_point_exact.py (all invariants of the hidden group up to degree 5, their products up to degree 9, extra ones of degree 6 and 7 where a condition is unseen).
A field of the set may end at zero: content, group and the class of every pair are computed again on the fields that stay on.
Run: python FILE LIST.json OUT.json SECONDS SECONDS_PER_SET [WEIGHT <=] [cubic]
"""

import json
import sys
import time
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_point_exact import Base, Stab, exact
from t3_small_list import in_k


def worst(r):
    return max(99 if k == "none" else int(k) for k in r["degrees"])


def pick(rows, top, cubic):
    """One set per content, size and list of degrees (the lists hold mirror images), cubic ones first, then by light content and number of sources."""
    seen, out = set(), []
    for r in sorted(rows, key=lambda r: (worst(r) > 3, r["weight"], r["sources"])):
        k = json.dumps([r["content"], len(r["S"]), r["degrees"]], sort_keys=True)
        if k not in seen and r["weight"] <= top and (not cubic or worst(r) == 3):
            seen.add(k)
            out.append(r)
    return out


def at_point(m, stab, r):
    a = np.abs(r["z"])
    on = [i for i, x in zip(r["S"], a, strict=True) if x > 1e-6 * a.max()]
    if m.generates_w(on)[0]:
        return {"on": on, "W": True}
    ok, c = in_k(m, on)
    g = stab(r["S"], r["z"])
    p = km.table_model(m, on).pairs()
    return {"on": on, "content": c, "all in K": ok, "pairs not in K": {k: x["massless in W"] - x["mass from K"] for k, x in p.items() if x["massless in W"] > x["mass from K"]}, "left": g["left"], "U(1)": g["U(1)"], "visible kinds feeling U(1)s": sum(k != "0 0 0 0" for k in g["U(1) felt by"])}


if __name__ == "__main__":
    m, t0 = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time()
    base, stab, path = Base(m), Stab(m), Path(sys.argv[2])
    out = json.loads(path.read_text()) if path.exists() else []
    done = {tuple(r["S"]) for r in out}
    todo = pick(json.loads(Path(sys.argv[1]).read_text()), int(sys.argv[5]) if len(sys.argv) > 5 else 99, "cubic" in sys.argv)
    print(len(todo), "sets", flush=True)
    for n, s in enumerate(todo):
        if tuple(s["S"]) in done:
            continue
        if time.time() - t0 > float(sys.argv[3]):
            print("stopped by time at", n)
            break
        r = exact(base, s["S"], float(sys.argv[4]))
        q = {"n": n, "content of the set": s["content"], "S": s["S"], "sources": s["sources"], "degrees": s["degrees"], "exact": r["exact"], "missing": 0 if r["exact"] else r["missing"]}
        if "z" in r:
            q |= {"state": r["state"], "at the point": at_point(m, stab, r), "extra": r.get("extra", []), "point": {str(i): [repr(float(x.real)), repr(float(x.imag))] for i, x in zip(r["S"], r["z"], strict=True)}}
            if r["exact"]:
                q["smallest"] = r["smallest at v = 0.15, 0.3, 0.08"]
        out.append(q)
        path.write_text(json.dumps(out))
        p = q.get("at the point", {})
        print(n, "EXACT" if r["exact"] else "open", s["content"], len(s["S"]), s["degrees"], "need", q.get("state", {}).get("need"), "missing", q["missing"], "| at the point", len(p.get("on", [])), p.get("content"), "ALL IN K" if p.get("all in K") else "", p.get("pairs not in K"), "left", p.get("left"), "U(1)", p.get("U(1)"), p.get("visible kinds feeling U(1)s"), q.get("smallest"), round(time.time() - t0), "s", flush=True)
