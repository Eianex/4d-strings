# ruff: noqa: E501, E741
r"""CORE-7, fourth part: every reading with exactly three net families in the strings Y + Y + h whose sector 1 keeps the left vacuum -1/6  (R10820-R10839).

One string per signature (group, net matter, left vacua) of the list of core_families_h (LIST.json); W^2 = 4, levels 1 or 2 for colour and for the weak force.
For each reading: can light neutral fields join the two copies of a force (locks), where the net quark doublets come from, and how the three are told apart.
    python core_families_three.py LIST.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from core_families import readings
from core_families_h import e6_elements
from core_families_states import build, chirals, irreps, locks, nice, sm_labels

if __name__ == "__main__":
    X, seen, out = {k[2]: k for k in e6_elements()}, set(), []
    for d in json.load(open(sys.argv[1])):
        s = d["group"], d["net"], tuple(d["left vacuum"].values())
        if s in seen or d["left vacuum"]["1"] != -.1667:
            continue
        seen.add(s)
        h = tuple(d["h"][0]), tuple(d["h"][1]), X[d["h"][2][2]], d["t"]
        S = build(*h)
        full = readings(S)
        rows, ch = Counter(), None
        for k3, k2, kY, A, B, W in S.three:
            S.examples["x"] = A, B, W
            if ch is None:
                ch = chirals(S)
                P = np.array([p for _, p, _, _ in ch])
            lab = sm_labels(P, A, B, W)
            c = Counter()
            for y, z in zip(lab, ch, strict=False):
                c[z[0]] += (y == (0, 1, 1, 1)) - (y == (1, 0, 1, 1))
            g = 1 if sum(c.values()) > 0 else -1
            net = irreps(lab)
            extra = sum(v for v in net.values())
            rows[(k3, k2, kY), locks(P, lab, A, B, W), tuple((a, g * n) for a, n in sorted(c.items()) if n), min(net.get((0, 1, 1, 1), 0), net.get((1, 0, 1, -1), 0))] += 1
            if len(rows) == 1 and sum(rows.values()) == 1:
                S.first = nice(net), extra
        N = {str(l): sorted(x[0] for x in c if len(set(x[:5])) == 1 and x[0] and not x[5]) for l, c in full.items()}
        best = [(k, n) for k, n in rows.items() if all(v is None or v for v in k[1])]
        out.append({"h": [h[0], h[1], h[2]], "t": h[3], "group": s[0], "net": s[1], "left vacuum": s[2], "complete families": N, "three": [[*map(str, k), n] for k, n in rows.items()]})
        print(h[0], h[1], h[2][1], h[2][2], h[3], "|", s[0], "|", s[2], "|", N, "| three:", sum(rows.values()), "with light locks:", len(best), flush=True)
        for k, n in sorted(best, key=lambda z: (z[0][3], z[0][0]))[:4]:
            print("      ", k, "x", n, flush=True)
    json.dump(out, open(sys.argv[2], "w"), indent=0)
