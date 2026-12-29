# ruff: noqa: E501, E741
r"""Copies and sectors behind the heavy families of M30, M41 and M42  (task one-heavy-lowky, step 1)

A copy: two fields with the same left momentum p (so the same charges under every gauge group); they differ in the right momentum or in the plane.
For every string: Q, u, H_u grouped by p, with the right charges h; the terms Q u H_u with no value and with one value (all neutral fields, no parity), and how many copies of Q and of u take part in each.
Run: python one_heavy_rule.py OUT.json
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from low_ky_orders import Light
from m33_orders import Terms
from sixth_lattices_tests import model
from sixth_susy_yukawa import Model

DATA = Path(__file__).resolve().parents[1] / "data"


def groups(M, I):
    out = {}
    for i in I:
        out.setdefault(tuple(np.round(360 * M.P[i]).astype(int).tolist()), []).append(int(i))
    return list(out.values())


if __name__ == "__main__":
    s = next(d for d in json.loads((DATA / "sixth_susy.json").read_text())["strings"] if d["label"] == "S1")
    L = {"M30": Model("e6", s["V"], s["c"], s["w"], np.array(s["Y"]))}
    for n, d in zip(("M41", "M42"), json.loads((DATA / "low_ky2_hits.json").read_text()), strict=True):
        L[n] = model("a4", d | {"y": np.array(d["y"]), "V": tuple(d["V"])})
    out = {}
    for n, M in L.items():
        a, T = M.at, Terms(Light(M), [int(i) for i in M.at["N"]], 1)
        G = {k: groups(M, a[k]) for k in ("Q+", "u", "Hu-")}
        r = {"copies": {k: [{"fields": g, "h": [np.round(M.h[i], 3).tolist() for i in g]} for g in v] for k, v in G.items()}, "terms": []}
        for q, u, h in itertools.product(G["Q+"], G["u"], G["Hu-"]):
            for t in (0, 1):
                z = [(x, y, w) for x in q for y in u for w in h if T.coupled((x, y, w), lo=t, top=t).get(t)]
                if z:
                    r["terms"].append({"values": t, "copies of Q, u, H": [len(q), len(u), len(h)], "fields": z, "rank for one H": max(len({(x, y) for x, y, w in z if w == k} and {x for x, _, w in z if w == k}) for k in h)})
                    break
        out[n] = r
        print(n, {k: [(x["fields"], x["h"][0]) for x in v] for k, v in r["copies"].items() if k != "u" or n != "M30"})
        for t in r["terms"][:12]:
            print("    ", t)
    json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"))
