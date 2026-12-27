# ruff: noqa: E501
"""Crossing of the forces window with the exact symmetries, for the 169 entries of A2^3 and the 70 models of wide2.json (task wide2b).

Reads the stored tables only: a2cubed_filters_all.json, wide2_filters.json, the output of a2cubed_filters_all.py for the 47 models (FILTERS.json), forces_window.json
and the complete sets of R7370. A Z3 counts if it protects the proton, D = 0 holds with it and, for B + L - 2Y, the net number of N is +3.
Run: python FILE FILTERS.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

import a2cubed_filters_all as fa

DATA = Path(__file__).resolve().parents[1] / "data"


def main(filters):
    read = lambda p: json.loads(Path(p).read_text(encoding="utf8"))  # noqa: E731
    win, sets = read(DATA / "forces_window.json"), {json.loads(x)["key"] for x in open(DATA / "zero_scan_sets.jsonl", encoding="utf8")}
    ent = dict(read(DATA / "a2cubed_filters_all.json"))
    for f in (DATA / "wide2_filters.json", filters):  # an all-digit key has a "w" in front
        ent |= {k.lstrip("w"): r for k, r in read(f).items() if k.lstrip("w") in win}
    c, both = Counter(), []
    for k, r in ent.items():
        v, inside = fa.verdict(r), win[k]["miss"] <= 0.5
        z3 = [x[:3] for x in v["Z3 + top"] if x[0] != "B+L-2Y" or x[1] == 3]
        c["inside" if inside else "outside", "Z3 with top" if z3 else "no Z3 with top", "parity with top" if v["parity + top"] else "no parity with top"] += 1
        if inside and z3:
            print("window and Z3:", k, win[k], z3)
        if inside and v["parity + top"] and k in sets:
            both.append((k, win[k]["P"], win[k]["S"], win[k]["miss"], "separate factor" if r["Standard Model a factor"] else "larger group"))
    print(len(ent), "entries")
    for x, n in sorted(c.items()):
        print(*x, n, sep=" | ")
    print("window, parity with top and a complete set of R7370 (two different sets of vevs):", *both, sep="\n  ")


if __name__ == "__main__":
    main(*sys.argv[1:])
