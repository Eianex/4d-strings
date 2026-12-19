"""core-45 (R801, R804): the new class spectra through core-38's filter and the bounded searches.

For every frozen point local/core45/points/<label>-<flip>-<i>.json and every (colour, su(2)_L)
embedding (core_thirtytwo.embeddings), both readings:
  1. core-38's cheap filter (R731): the window values 4/3, 3/2, 5/3 that some centre class of the
     hidden factors (all factors but the colour and su(2)_L ones) allows (window_glue);
  2. the u^c filter (three u^c alone, R601) and the three-family search bounded by 1.7
     (core_thirty.floor with ub, complete below 1.7; no charge condition). Confining only adds
     conditions, so it never lowers this floor (R734): 'none below 1.7' closes the confined
     window too;
  3. at any flat <= 1.7: the R720 audit (core_thirtynine.reading_audit).

Usage: python scripts/core45_spectra.py [labels]
"""

from __future__ import annotations

import importlib.util
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = Path("/home/ubuntu/work/4d-strings/local/core45")
if not OUT.parent.exists():
    OUT = ROOT / "local" / "core45"


def _c39():
    spec = importlib.util.spec_from_file_location("core39_census",
                                                  ROOT / "scripts" / "core39_census.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def hidden_window(path, i3: int, il: int) -> dict:
    from strings4d import core_thirtyeight as m38
    from strings4d import core_thirtytwo as m
    from strings4d import core_twenty as ct

    m.load(path)
    lev = m._factor_levels(path)
    facs = ct.point_b()["factors"]
    hidden = []
    for f, (fa, lv) in enumerate(zip(facs, lev, strict=True)):
        if f in (i3, il) or lv.denominator != 1:
            continue
        t = fa["type"]
        hidden.append((t if t.startswith(("su", "so", "sp")) else t.upper(), int(lv)))
    wg = m38.window_glue(hidden)
    return {"hidden": hidden, "window": {k: {"h": str(v["h"]), "root_free": v["root_free"]}
                                         for k, v in wg.items()}}


def sweep(labels: tuple) -> None:
    from strings4d import core_thirty as c30
    from strings4d import core_thirtynine as m39
    from strings4d import core_thirtytwo as m

    c39 = _c39()
    path_out = OUT / "spectra.json"
    res = json.loads(path_out.read_text()) if path_out.exists() else {}
    for p in sorted((OUT / "points").glob("c*.json")):
        if labels and p.stem.split("-")[0] not in labels:
            continue
        for k, ((a, b), i3, al, il) in enumerate(m.embeddings(p)):
            for rd in ("direct", "conj"):
                key = f"{p.stem}|{i3}/{il}/{k}|{rd}"
                if key in res:
                    continue
                t = time.time()
                rec = hidden_window(p, i3, il)
                pt = m.gen_point(p, a, b, al, i3, il)
                if rd == "conj":
                    pt = c30.conjugate(pt)
                uc = c39._uc_price_capped(pt)["price"]
                rec["uc"] = None if uc is None else str(uc)
                if uc is not None and Fraction(uc) <= Fraction(17, 10):
                    rec["budget"] = c39._floor_rec(pt, c39.UB, 600, 2_000_000)
                    f = rec["budget"]["floor"]
                    if f not in (None, "cap"):
                        rec["audit"] = m39.reading_audit(p, a, b, al, i3, il, rd,
                                                         rec["budget"]["S"])
                rec["seconds"] = round(time.time() - t, 1)
                res[key] = rec
                path_out.write_text(json.dumps(res, indent=0))
                print(key, rec["uc"], (rec.get("budget") or {}).get("floor"),
                      list(rec["window"]), rec["seconds"], flush=True)


if __name__ == "__main__":
    sweep(tuple(sys.argv[1:]))
