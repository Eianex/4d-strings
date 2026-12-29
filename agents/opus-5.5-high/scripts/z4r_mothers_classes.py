# ruff: noqa: E501
r"""Class test (matter 1/4, Higgs 0, W 1/2, extra pairs allowed a mass) of the strings that pass z4r_mothers_cheap.py  (task z4r-mothers, step 2)

As z4r_shift_classes.py, on a chosen list, SU(5) first, without the search with loose pairs.  Output in the format that z4r_shift_hit.py and z4r_shift_vacuum.py read; it continues a stopped run.
Run: python FILE CHEAP.json OUT.json EXE turn|pure [minutes]
"""
import json
import os
import sys
import time
from collections import Counter

import numpy as np
import z4r_shift_classes as zs


def fast_section():
    """Amplitude.section with one stored pseudo-inverse instead of a least squares fit per call; same checks."""
    import higher_couplings_amplitude as ha
    cls = next(c for c in vars(ha).values() if isinstance(c, type) and "section" in vars(c))
    old = cls.section
    cache = {}

    def lstsq(A, d, rcond=None):
        k = (A.shape, A.tobytes())
        if k not in cache:
            cache.clear()
            cache[k] = np.linalg.pinv(A)
        return (cache[k] @ d,)

    class Lin:
        def __getattr__(self, n):
            return lstsq if n == "lstsq" else getattr(np.linalg, n)

    class Np:
        linalg = Lin()

        def __getattr__(self, n):
            return getattr(np, n)
    fake = Np()
    import types
    g = dict(old.__globals__)
    g["np"] = fake
    cls.section = types.FunctionType(old.__code__, g, old.__name__, old.__defaults__, old.__closure__)


def main(src, path, exe, kind, minutes="1000"):
    zs.turn(kind)
    zs.co.vectors = zs.vectors
    zs.fast()
    fast_section()
    lats, t00 = zs.zp.lats(), time.time()
    out = json.load(open(path))["rows"] if os.path.exists(path) else []
    done, tot = {r["row"] for r in out}, Counter()
    rows = [r for r in json.load(open(src))["rows"] if r["pass"] and r["row"] not in done]
    rows.sort(key=lambda r: (-max(g["SU"] for g in r["groups"] if g.get("pass")), r["fields"]))
    for r in rows:
        if time.time() - t00 > 60 * float(minutes):
            print("time over", flush=True)
            break
        t0, lat, h, s, x = time.time(), lats[r["case"]], np.array(r["h"]) / 144, np.array(r["s432"]) / 432, r["sm"][0]
        y = x["sol"][0]
        fl = zs.load(lat, h, s, r["kappa"], x["c"], x["w"], y["Y"])
        acts, m = [], 0
        for want in (("1-++",), tuple(k for k in zs.HALF if k != "1-++")):     # the second half turn only if the first is absent or violates a cubic coupling: in 212 stored cases it never was clean alone
            try:
                new, k = zs.zp.actions(fl, r["case"], h, want=want, s=s)
            except (AssertionError, StopIteration) as e:
                new, k = [], 0
                m = f"no lift: {repr(e)[:60]}"
            acts += new
            m = m + k if isinstance(m, int) else m
            if any(not a["cubic violations"] for a in new):
                break
        res = []
        for a in zs.unique(acts):
            t = {"kind": a["kind"], "with left lattice": a["with left lattice"], "cubic": a["cubic"], "violations": a["cubic violations"], "control": a["control W + 1/2: violations"]} | zs.zc.test(fl, a, exe)
            res.append(t)
        rec = {k: r[k] for k in ("row", "parent", "case", "h", "s432", "kappa", "members", "algebra", "extra pairs [Q, u, d, H, e], others", "forces", "fields", "groups")}
        rec |= {"c": x["c"], "w": x["w"], "Y": y["Y"], "kY": y["kY"], "levels": x["levels"], "half turns": m, "tests": res}
        out.append(rec)
        tot["looked at"] += 1
        tot["no action"] += not res
        tot["clean"] += any(t.get("good") for t in res)
        tot["violated or not lifted"] += isinstance(m, str) or any(t["violations"] for t in res)
        print(r["row"], r["parent"], r["algebra"], "half turns", m, [(t["kind"], t["cubic"], t["violations"], t.get("note"), t.get("parities"), t.get("good"), t.get("planted found"), [z for z in t.get("reach", []) if z.endswith(": 0")]) for t in res],
              "CLEAN" if any(t.get("good") for t in res) else "", dict(tot), round(time.time() - t0), "s", flush=True)
        json.dump({"count": dict(tot), "rows": out}, open(path, "w"), default=str)
    print(dict(tot), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
