"""One-loop couplings of the D-flat three-family models of rank12_break.py (task rank12-order2).

Formulas and data of e6_dot_three_forces.py: 1/alpha_i(M_s) = k_i x, x = 1/alpha_st,
k = (2, 2, 10/3), M_s = 5.27e17 GeV sqrt(4 pi / x), one superpartner mass, 1 TeV to 1e12 GeV,
no string thresholds. Light content: what rank12_break.py leaves after the breaking; three
families and one Higgs pair (one L + Lbar) are not extra. The miss: largest difference in
1/alpha.
  a: extras at M_s;  b: all extras at one mass;  c: one free mass per type (not predicted);
  d: least number of types that must be below M_s, the rest at M_s, for an exact fit.
Every coloured extra stays above 2.5 TeV, the others above 1 TeV.
Run: python FILE BREAK.jsonl OUT.json
"""

import json
import sys
from itertools import combinations
from pathlib import Path

import e6_dot_three_forces as f
import numpy as np

PAIR = {"Q": f.pair(3, 2, 1), "u": f.U, "d": f.D, "L": f.L, "e": f.E}
K = (2, 2, f.Fr(10, 3))
OTHER = {"(1, 1, 0, 0.0)": ("octet", f.OCT, "o"), "(0, 0, 2, 0.0)": ("triplet", f.TRI, "n")}
XS = np.arange(2, 40, .1)


def extras(t):
    out = {}
    for s, d in PAIR.items():
        a, b = t.get(s, (0, 3))                                  # absent: three conjugates only
        assert abs(a - b) == 3
        n = min(a, b) - (s == "L")
        if n:
            out[s] = (n, d, "c" if s in "Qud" else "n")
    for s, n in t["other"].items():
        name, d, c = OTHER[s]
        out[name] = (n, d, c)
    return out


def least(ex, one=False):
    """(least miss, x) with a free mass per type (or one for all)."""
    if one and ex:
        ex = {"all": (1, tuple(sum(n * d[i] for n, d, _ in ex.values()) for i in range(3)), "c")}
    f.CASES["case"] = (K, ex, None)
    xs, v = f.scan("case", "B", xs=XS, one_susy=True)
    i = int(v.argmin())
    return float(v[i]), float(xs[i])


def main(src, path):
    seen, out = {}, []
    for r in map(json.loads, Path(src).read_text().splitlines()):
        if "after the breaking" not in r:
            continue
        ex = extras(r["after the breaking"])
        key = tuple(sorted((s, n) for s, (n, *_) in ex.items()))
        seen.setdefault(key, []).append([r["lattice"], r["hit"]])
        if len(seen[key]) > 1:
            continue
        a, b, c = least({}), least(ex, True), least(ex)
        few = None
        for m in range(1, len(ex) + 1):
            good = [s for s in combinations(ex, m) if least({t: ex[t] for t in s})[0] <= 0]
            if good:
                few = [m, [list(s) for s in good]]
                break
        out.append({"extras": dict(key), "number": sum(n for _, n in key), "a miss": round(a[0], 3),
                    "b miss, x": [round(max(b[0], 0), 3), round(b[1], 2)],
                    "c signed miss, x": [round(c[0], 3), round(c[1], 2)], "d": few, "key": key})
    for o in out:
        o["models"] = seen[tuple(map(tuple, o.pop("key")))]
    out.sort(key=lambda o: (o["d"][0] if o["d"] else 9, o["number"]))
    Path(path).write_text("[\n" + ",\n".join(json.dumps(o) for o in out) + "\n]\n",
                          encoding="utf8", newline="\n")
    print(len(out), "contents")
    for o in out[:25]:
        print({k: v for k, v in o.items() if k != "models"}, len(o["models"]), o["models"][0])


if __name__ == "__main__":
    main(*sys.argv[1:])
