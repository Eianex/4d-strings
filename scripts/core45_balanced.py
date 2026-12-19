"""core-45 (R803-R804): the A1 + D4 + E6 + E8 balanced point with exact rounding.

Stage 1 (~12 min, float): core_twentysix.chiral_weights etc., pickled raw data.
Stage 2: core_fortyfive.balanced_format (exact snapping + certificate) -> bal-A1+D4+E6+E8.json.
Stage 3: every (colour, su(2)_L) embedding of bal_embeddings, both readings:
  u^c filter, three-family search bounded by 1.7 (complete below 1.7), then the core-38
  confined search (charges quantised modulo each hidden centre class) bounded by 1.7.

Usage: python scripts/core45_balanced.py raw | format | sweep
"""

from __future__ import annotations

import importlib.util
import json
import pickle
import sys
import time
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = Path("/home/ubuntu/work/4d-strings/local/core45")
if not OUT.parent.exists():
    OUT = ROOT / "local" / "core45"
OUT.mkdir(parents=True, exist_ok=True)
NAME = "A1+D4+E6+E8"
RAW, JS = OUT / "a1d4e6e8_raw.pkl", OUT / f"bal-{NAME}.json"


def raw_stage() -> None:
    import numpy as np

    from strings4d import core_thirtytwo as m32
    from strings4d import core_trinification as tri
    from strings4d import core_twentysix as c26

    k = c26.BALANCED
    pname = "R520-" + NAME
    c26.POINTS[pname] = {**c26.gepner_block_planes(k), "B3": tri.E8_B3, "B2": m32.E8_B2[NAME]}
    m = c26.point_c21(pname, k)
    if not hasattr(m.ct.fixed_subalgebra, "cache_info"):
        m.ct.ad_matrices = cache(m.ct.ad_matrices)
        m.ct.fixed_subalgebra = cache(m.ct.fixed_subalgebra)
    cw = c26.chiral_weights(pname, k)
    labs = {s: [m.labels(mu, k) for mu in ws] for s, ws in cw.items()}
    gf = m.g0_factors(k)["factors"]
    cart = m.ct.gauge_algebra(k)["cartan"]
    bf = c26.invariant_form(m, k)
    g = np.array([[bf(cart[:, i], cart[:, j]) for j in range(cart.shape[1])]
                  for i in range(cart.shape[1])])
    RAW.write_bytes(pickle.dumps({"cw": cw, "labs": labs, "gf": gf, "g": g}))


def format_stage() -> None:
    from strings4d import core_fortyfive as m45

    raw = pickle.loads(RAW.read_bytes())
    out = m45.balanced_format(NAME, raw["cw"], raw["labs"], raw["gf"], raw["g"])
    JS.write_text(json.dumps(out))
    print(out["factors"], out["anomaly"], out["certificate"])


def _c39():
    spec = importlib.util.spec_from_file_location("core39_census",
                                                  ROOT / "scripts" / "core39_census.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sweep() -> None:
    from fractions import Fraction

    from strings4d import core_thirty as c30
    from strings4d import core_thirtyeight as m38
    from strings4d import core_thirtytwo as m32

    c39 = _c39()
    raw = json.loads(JS.read_text())
    path = OUT / "bal-sweep.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    fd = m38.factor_data(raw)
    res["levels"] = [str(f["level"]) for f in fd]
    for col, weak in m32.bal_embeddings(raw):
        for rd in ("direct", "conj"):
            key = f"{col[0]},{col[1]}/{weak[0]},{weak[1]}|{rd}"
            if key in res:
                continue
            t = time.time()
            pt = m32.bal_point(raw, col, weak)
            if rd == "conj":
                pt = c30.conjugate(pt)
            uc = c39._uc_price_capped(pt)["price"]
            rec = {"uc": None if uc is None else str(uc)}
            if uc is not None and Fraction(uc) <= Fraction(17, 10):
                rec["budget"] = c39._floor_rec(pt, c39.UB, 600, 2_000_000)
            hidden = [f for f in range(len(raw["factors"])) if f not in (col[0], weak[0])]
            conf = m38.confined_scan(raw, col, weak, hidden, rd == "conj", cap=1.7,
                                     window_only=True)
            rec["confined"] = [{"glue": {str(a): b for a, b in r["glue"].items()},
                                "h": str(r["h"]), "kmin": str(r["kmin"]),
                                "exact": None if r["exact"] is None else str(r["exact"]),
                                "on_ladder": r["on_ladder"]} for r in conf]
            rec["seconds"] = round(time.time() - t, 1)
            res[key] = rec
            path.write_text(json.dumps(res, indent=0))
            print(key, rec.get("uc"), (rec.get("budget") or {}).get("floor"),
                  [(r["h"], r["exact"]) for r in rec["confined"]], rec["seconds"], flush=True)


if __name__ == "__main__":
    {"raw": raw_stage, "format": format_stage, "sweep": sweep}[sys.argv[1]]()
