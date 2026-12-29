# ruff: noqa: E501, E741
r"""Exact order-3 characters (baryon triality) on the new rows of one_heavy_screen.py, one row for every content  (task one-heavy-lowky, step 3)

Rules of low_ky2_triality.study: allowed Yukawa and Majorana terms, udd forbidden, D = 0 with neutral fields of charge zero.
Run: python one_heavy_triality.py OUT.json TAG SCREEN.json [TAG SCREEN.json ...]
"""
import json
import sys

import low_ky2_triality as T

if __name__ == "__main__":
    out, a = [], sys.argv[2:]
    for tag, path in zip(a[::2], a[1::2], strict=True):
        seen, n = set(), 0
        for o in json.load(open(path)):
            k = (round(o["kY"], 4), o["hidden"], *[o[x] for x in ("Qb", "xu", "xd", "xe", "Hu", "frac", "chirals")])
            if k in seen:
                continue
            seen.add(k)
            try:
                r = T.study(tag, o, 60)[2]
            except MemoryError:
                r = {"models": []}
                print(o["V"], "too many", flush=True)
            n += bool(r["models"])
            if r["models"]:
                b = sorted(r["models"], key=lambda m: (m["without mass"], -m["Majorana"]))[:2]
                out.append({"V": o["V"], "w": o["w"], "kY": o["kY"], "y": o["y"], "best": b})
                print(round(o["kY"], 4), o["V"], o["hidden"], [(m["without mass"], m["Majorana"], m["on known matter"], m["cubic"]) for m in b], flush=True)
                json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"), default=int)
        print(path, "contents", len(seen), "with an order-3 character and D = 0", n, flush=True)
