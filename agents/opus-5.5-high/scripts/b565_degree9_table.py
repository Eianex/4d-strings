# ruff: noqa: E501
"""Summary of the zeros written by b565_degree9_solve.py: by vacuum and route, how many were solved, their supports, masses at consistent order against all terms, and the twelve points.
Run: python FILE ZEROS.jsonl [OUT.jsonl with the solved records only]
"""

import json
import sys
from collections import Counter, defaultdict

import numpy as np

NAMES = ("mu", "top H_u", "colour", "e", "L, W3", "forces", "dim 5", "dim 6", "up", "bottom/top", "tau/bottom", "neutrino")


def main(file, out=None):
    rows = [json.loads(x) for x in open(file, encoding="utf8")]
    by = defaultdict(list)
    for r in rows:
        by[(r.get("vacuum", r["tag"])[-18:], r.get("route", r["degree"]))].append(r)
    for key, rs in sorted(by.items(), key=str):
        ok = [r for r in rs if r.get("solved")]
        line = {"vacuum, route": key, "starts": len(rs), "zeros with V < 1e-50": len(ok)}
        if ok:
            c = [r["numbers"]["consistent"] for r in ok]
            a = [r["numbers"]["all terms"] for r in ok]
            good = [not x["massless"] and x["y_t"] >= 0.4 and x["top weight"] >= 0.9 for x in c]
            line |= {"fields on": sorted(Counter(r["on"] for r in ok).items()), "switched off": dict(Counter(str(r.get("switched off")) for r in ok)), "largest V": max(r["V"] for r in ok),
                     "top, top H_u and all pairs massive (consistent order)": int(sum(good)), "massless, consistent": dict(Counter(str(x["massless"]) for x in c)), "massless, all terms": dict(Counter(str(x["massless"]) for x in a)),
                     "counts differ between the two orders": int(sum(x["massless"] != y["massless"] for x, y in zip(c, a, strict=True)))}
            sel = [x for x, g in zip(c, good, strict=True) if g] or c
            for t in ("y_t", "mu GeV", "forces", "forces, octet and W3 chosen", "log m_S needed, dim 5", "log rate over limit, dim 6", "up/top", "charm/top", "bottom/top", "tau/bottom", "nu3 eV", "lightest d", "lightest L"):
                v = [x[t] for x in sel]
                line[t] = [float(f"{z:.2g}") for z in (min(v), float(np.median(v)), max(v))]
            p = np.array([x["points of the first draw"] for x in sel])
            line["points 2 to 13, share that passes"] = {n: round(float((p[:, i] == 2).mean()), 2) for i, n in enumerate(NAMES)}
            line["points passed, of 12 (F = 0 counted)"] = sorted(Counter(int((q == 2).sum()) + 1 for q in p).items())
        print(json.dumps(line), flush=True)
    if out:
        with open(out, "w", encoding="utf8") as h:
            for r in rows:
                if r.get("solved"):
                    h.write(json.dumps(r, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
