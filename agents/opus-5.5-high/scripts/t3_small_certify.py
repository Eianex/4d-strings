# ruff: noqa: E501, E741
"""60 digits, group, masses and forbidden decays for the vacua of T3 where every pair massless in W gets a mass from K (task t3-small).

Input: output of t3_small.py (points in double precision, exact cubic conditions, transverse).  Output: one entry per vacuum with the point in 55 digits.
Run: python FILE OUT_OF_T3_SMALL.json DATA.json n [n ...]        (n: numbers of the sets there)
"""

import json
import sys
import time
from pathlib import Path

import k_masses as km
import mpmath as mp
import numpy as np
from t2_vacuum import Model
from t3_point_exact import Base, Equations, Stab
from t3_point_fine import fine
from t3_small_list import in_k
from t3_vacuum_physics import Physics


def study(m, stab, ph, r):
    base = Base(m)
    for mono, c in r.get("extra", []):
        base.t.add([tuple(u) for u in mono], np.array(c))
    z = {int(i): complex(float(a), float(b)) for i, (a, b) in r["point"].items()}
    big = max(map(abs, z.values()))
    on = sorted(i for i, x in z.items() if abs(x) > 1e-5 * big)
    p, rep = fine(base, on, np.array([z[i] for i in on]))
    w = np.array([complex(p[i]) for i in on])
    g, t, (ok, c) = stab(on, w), ph.table(on), in_k(m, on)
    k, full = km.table_model(m, on), sorted(r["S"])
    e = Equations(base, full, m.generates_w(full)[1])  # same coefficients as fine: rank counted again at the 60-digit point
    q = e.state(np.array([complex(p.get(i, 0)) for i in full]))[0]
    return {
        "S": sorted(r["S"]), "content": c, "all pairs in K": bool(ok) and not m.generates_w(on)[0], "V": rep["V"], "largest D": rep["largest D"], "largest F": rep["largest F"], "terms": rep["terms"],
        "conditions": q["need"], "rank on S": q["rank"], "smallest singular value": q["smallest"], "hidden generators left": g["left"], "hidden U(1)": g["U(1)"],
        "physics": t, "ranks with K": [{a: b for a, b in y.items() if a != "classes"} for y in k.yukawas()], "extra": r.get("extra", []), "point": {str(i): [mp.nstr(x.real, 55), mp.nstr(x.imag, 55)] for i, x in p.items()},
    }  # fmt: skip


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    st, py, path, t0 = Stab(m), Physics(m), Path(sys.argv[2]), time.time()
    rows, out = {r["n"]: r for r in json.loads(Path(sys.argv[1]).read_text())}, json.loads(path.read_text()) if path.exists() else {}
    for n in map(int, sys.argv[3:]):
        v = study(m, st, py, rows[n])
        out["S" + str(len(out) + 1)] = v
        print(n, json.dumps({k: x for k, x in v.items() if k not in ("S", "extra", "point")}, default=str), round(time.time() - t0), "s", flush=True)
        path.write_text(json.dumps(out, default=str))
