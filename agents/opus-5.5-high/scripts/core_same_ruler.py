"""One ruler for M61, M62 and M1: miss of 1/alpha and factor needed (core_m61.miss, need)

One loop, m_S = 1e8 GeV, gauginos and higgsinos at 3 TeV, stored draws of each point.
Written while integrating (R13400).
Run: PYTHONPATH=../../../src:. python core_same_ruler.py    (about three minutes)
"""

import json

import core_m61 as c

both = json.loads((c.D / "core_m1both.json").read_text())
points = {
    "M61": c.S["draws"],
    "M62": json.loads((c.D / "core_m62.json").read_text())["draws"]["point 0"],
    "M1, point of core-fair1": json.loads((c.D / "core_fair1.json").read_text())["A"]["draws"],
    "M1, P1": both["P1"]["draws"],
    "M1, P2": both["P2"]["draws"],
    "M1, P2 to seven fields": both["P2 to 7 fields, draw 1"]["draws"],
}
if __name__ == "__main__":
    for name, draws in points.items():
        rows = [{"8": [], "W": [], **r} for r in draws]
        for f in (1.0, 3.0):
            print(name, "| factor", f, [c.miss(r, f) for r in rows], flush=True)
        print(name, "| factor needed for 0.5", [c.need(r) for r in rows], flush=True)
