# ruff: noqa: E501, E741
r"""Small data files of the task one-heavy-lowky from the scratch folder: input rows of the new lists, verdict of each row, children with D = 0

Run: python one_heavy_data.py SCRATCH OUT.json
"""
import json
import re
import sys
from collections import Counter
from pathlib import Path

if __name__ == "__main__":
    S, out = Path(sys.argv[1]), {"screens": {}, "children": {}}
    for f, name in (("a4.scr.json", "N(A4^6) - A2, hidden SU(5) (rows of low-ky-2)"), ("a4s.scr.json", "N(A4^6) - A2, hidden SU(4)"), ("a5.scr.json", "N(A5^4 D4) - A2, no SU(5) in the second A5")):
        rows = []
        for o in json.loads((S / f).read_text()):
            r = {"V": o["V"], "w": o["w"], "kY": o["kY"], "free": o["free"], "hidden": o["hidden"], "extra Q u d e": [o[x] for x in ("Qb", "xu", "xd", "xe")], "loose": o["loose"], "chirals": o["chirals"], "parities": o["parities"], "D = 0": o["with D = 0"]}
            if f != "a4.scr.json":
                r["y"] = [round(y, 7) for y in o["y"]]
            if o["models"]:
                k = Counter(json.dumps([m["Majorana"], m["never massive"], m["U(1) on known matter"], m["on"], m["families"]]) for m in o["models"])
                r["count of (L H_u)^2 two or more"] = [{"parities": n, "count, pairs without mass, U(1) on known matter, fields on, families": json.loads(a)} for a, n in k.items()]
            rows.append(r)
        out["screens"][name] = rows
    for n, f in (("M42", "c42.json"), ("M41", "c41.json"), ("M39", "c39.json")):
        if not (S / f).exists():
            continue
        r = json.loads((S / f).read_text())
        end = [l for l in (S / f.replace("json", "log")).read_text().splitlines() if l.startswith("rows")]
        scan = [re.sub(r"^END ", "", l) for p in sorted(S.glob(f"m{f[1:3]}.[0-9].err")) for l in p.read_text().splitlines()[-1:]]
        out["children"][n] = {"scan": scan, "screen": end, "contents": len(r), "with D = 0": [{k: e[k] for k in ("k", "kY", "free", "hidden", "extra Q u d e, Hu", "fractional", "parities", "with D = 0")} | {"l": [round(x, 4) for x in e["l"]], "models": len(e["models"])} for e in r if e.get("with D = 0")]}
    for k, f in (("count", "count.json"), ("order 3", "tri.json"), ("one alone, near misses", "look.json")):
        if (S / f).exists():
            out[k] = json.loads((S / f).read_text())
    Path(sys.argv[2]).write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print({k: len(v) for k, v in out["screens"].items()}, {k: (v["contents"], len(v["with D = 0"])) for k, v in out["children"].items()}, Path(sys.argv[2]).stat().st_size)
