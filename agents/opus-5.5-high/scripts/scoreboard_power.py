"""Power of the tests (task scoreboard): shares of the invented contents and base rates in the 74 distinct a2cubed.

Run: python scoreboard_power.py <output of scoreboard_invent.py>   writes data/scoreboard_power.json
"""

import itertools
import json
import sys
from math import sqrt
from pathlib import Path

from scipy.stats import fisher_exact

DATA = Path(__file__).resolve().parents[1] / "data"
OK = 0.5


def force_tests(e):
    """Pass or fail of one invented content in each force test."""
    f = e
    return {
        "free, colour floor 2.5 TeV": f["free low 1e+03"] <= OK,
        "free, d and u >= 1e16 GeV": f["free du 1e+03"] <= OK,
        "free, all colour >= 1e16 GeV": f["free all 1e+03"] <= OK,
        "free, d and u >= 1e16 GeV, m_S 1e10": f["free du 1e+10"] <= OK,
        "two chosen copies, rest at M_s, colour floor": (f["copies low"] or 99) <= 2,
        "two chosen copies, rest at M_s, d and u floor": (f["copies du"] or 99) <= 2,
        "natural orders, eps and m_S only": min(f["natural 0"]) <= OK,
        "natural orders, eps, m_S and one copy": min(f["natural 1"]) <= OK,
        "natural orders, eps and one copy, m_S 1e10": f["natural 1"][MS10] <= OK,
    }


def flags(v):
    s, f = v["symmetries"], v["forces"]

    def fits(floor):
        return any(f.get(x, {}).get("miss at 1 TeV", 9) <= OK for x in (floor, floor + ", light vector"))

    z3 = [(n, c) for n in s if n != "matter parity" for c in s[n] if c.startswith("D = 0")]
    good = [(n, c) for n, c in z3 if c.endswith("net 3" if n == "B+L-2Y" else "net 0")]
    return {
        "cubic top": v["yukawas"]["H_u of rank 1"] > 0,
        "Z3 with D = 0": bool(z3),
        "Z3 with D = 0 and good net N": bool(good),
        "parity with D = 0": any(c.startswith("D = 0") for c in s.get("matter parity", {})),
        "forces, colour floor": fits("protected"),
        "forces, d and u floor": fits("parity"),
        "forces, all colour floor": fits("strict"),
        "Standard Model a factor": bool(v["Standard Model a factor"]),
    }


def pairs_of(rows, names):
    out, n = [], len(rows)
    for a, b in itertools.combinations(names, 2):
        m = [[sum(r[a] == x and r[b] == y for r in rows) for y in (True, False)] for x in (True, False)]
        exp = (m[0][0] + m[0][1]) * (m[0][0] + m[1][0]) / n
        out.append({"a": a, "b": b, "both": m[0][0], "expected if independent": round(exp, 1), "fisher p": float(f"{fisher_exact(m)[1]:.2g}")})
    return out


def share(rows):
    n = len(rows)
    return {t: {"pass": (k := sum(r[t] for r in rows)), "of": n, "share": round(k / n, 3), "error": round(sqrt(k * (n - k) / n) / n, 3)} for t in rows[0]}


d = json.loads(Path(sys.argv[1]).read_text())
MS10 = min(range(len(d["m_S"])), key=lambda i: abs(d["m_S"][i] - 1e10)) if "m_S" in d else None
if MS10 is None:
    from scoreboard_invent import MSS

    MS10 = min(range(len(MSS)), key=lambda i: abs(MSS[i] - 1e10))
res = {}
for prior in ("wide", "flat"):
    rows = [force_tests(e) for e in d[prior]]
    res["invented, " + prior] = {"shares": share(rows), "pairs of tests": pairs_of(rows, [t for t in rows[0] if t.startswith(("free, d and u >= 1e16 GeV", "two chosen copies, rest at M_s, d", "natural orders, eps, "))][:4])}
    by = {}
    for lo, hi in ((11, 13), (14, 16), (17, 18)):
        sel = [r for r, e in zip(rows, d[prior], strict=True) if lo <= e["pairs"] <= hi]
        by[f"{lo}-{hi} pairs"] = {t: round(sum(r[t] for r in sel) / len(sel), 3) for t in rows[0]}
    res["invented, " + prior]["by number of pairs"] = by
real = {k: flags(e) for k, e in json.loads((DATA / "a2cubed_filters_all.json").read_text(encoding="utf8")).items() if len(k) < 4 and k not in ("71", "72", "74", "77")}
names = ["cubic top", "Z3 with D = 0 and good net N", "parity with D = 0", "forces, colour floor", "forces, d and u floor", "Standard Model a factor"]
rows = list(real.values())
res["a2cubed"] = {"shares": share(rows), "pairs of tests": pairs_of(rows, names), "all": {
    "top, good Z3, forces with colour floor": [k for k, r in real.items() if r[names[0]] and r[names[1]] and r[names[3]]],
    "top, parity, forces with d and u floor": sum(r[names[0]] and r[names[2]] and r[names[4]] for r in rows)}}
(DATA / "scoreboard_power.json").write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
print(json.dumps(res, indent=0))
