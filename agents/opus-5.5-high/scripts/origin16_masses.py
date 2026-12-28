# ruff: noqa: E501, E741
r"""Quark mass terms of every hypercharge found, order by order, without coefficients (task origin-16).

Input: one or more lists with {class, Y, k_Y} (origin16_whole, origin16_hyper).  For each: D = 0 and breaking of the extra charged bosons (wminus_hyper_all.reach);
up3, down3: Q u H, Q d H with three plane fields;   up4, down4: planes chosen by Q u H s, Q d H s with u, H, s at the points, without and with oscillators;
ubar4: plane ubar (or plane u) with a u (ubar) at the points and two singlets.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.json OUT.json LIST.json ...
"""

import json
import sys
from collections import Counter
from fractions import Fraction

import numpy as np
import origin16_rules as R
import wminus_charges as C
import wminus_hyper_all as HA

SM = np.array([np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0)])


def picks(p, y):
    """Indices of the member of each multiplet that enters Q(up of colour weight c, weak up) u(-c) H(weak down): {name: indices}, and the Q weights."""
    q = np.rint(np.c_[p @ SM.T, 6 * p @ y] * 1000).astype(int)

    def at(*h):
        return np.flatnonzero((q == [1000 * z for z in h]).all(1))

    return {"Q": at(1, 0, 1, 1), "u": at(-1, 0, 0, -4), "d": at(-1, 0, 0, 2), "Hu": at(0, 0, -1, 3), "Hd": at(0, 0, -1, -3), "ub": at(1, 0, 0, 4), "db": at(1, 0, 0, -2), "u_": at(-1, 0, 0, -4), "Hd_": at(0, 0, 1, -3), "s": at(0, 0, 0, 0)}


def show(z):
    """{(plane, oscillators): terms} -> 'planes without oscillators / with'"""
    a = sorted({i + 1 for i, o in z if o == 0})
    b = sorted({i + 1 for i, o in z if o})
    return "".join(map(str, a)) or "-", "".join(map(str, b)) or "-"


def study(e, y):
    w = R.model(e)
    p, tw, f, r = R.states(w)
    g = picks(p, y)
    pl = {k: [i for i in v if tw[i] == 0] for k, v in g.items()}
    have = {tuple(np.rint(6 * p[i]).astype(int)) for k in ("Hu", "Hd", "s") for i in pl[k]}
    out = {}
    q0 = p[pl["Q"][0]]
    for n, a, b in (("up", "u", "Hu"), ("down", "d", "Hd")):
        out[n + "3"] = sum(tuple(np.rint(-6 * (q0 + p[i])).astype(int)) in have for i in pl[a])
        z = R.quartic(p, tw, f, r, q0, g[a], g[b], g["s"])
        out[n + "4"] = show(z)
        out[n + "4 fields"] = len({t[0] for v in z.values() for t in v})
    if pl["ub"]:
        out["ubar4"] = show(R.quartic(p, tw, f, r, p[pl["ub"][0]], g["u_"], g["s"], g["s"]))
        out["ubar3"] = sum(tuple(np.rint(-6 * (p[j] + p[i])).astype(int)) in have for i in pl["u"] for j in pl["ub"])
    if any(tw[i] for i in g["ub"]):
        out["u4"] = [show(R.quartic(p, tw, f, r, p[i], g["ub"], g["s"], g["s"])) for i in pl["u"]]
    cnt = {k: (sum(tw[i] == 0 for i in v), sum((3 if tw[i] == 1 else 9) for i in v if tw[i])) for k, v in g.items() if k[-1] != "_"}
    out["planes/3, points"] = cnt
    return out


if __name__ == "__main__":
    L = json.load(open(sys.argv[1]))
    keep, tab = [], Counter()
    for name in sys.argv[3:]:
        for s in json.load(open(name)):
            e = L[s["class"]]
            y = np.array([float(Fraction(v)) for v in s["Y"]])
            x = study(e, y)
            x["D"] = HA.reach(e, y)
            keep.append({**s, **x})
            u = x["planes/3, points"]["u"], x["planes/3, points"]["ub"]
            tab[s["k_Y"], u, "top 3" if x["up3"] else "-", "up4", *x["up4"], "down3" if x["down3"] else "-", "down4", *x["down4"], x["D"] if x["D"] in ("fine", "no D = 0") else "stays"] += 1
    for k, v in sorted(tab.items(), key=str):
        print(v, *k)
    json.dump(keep, open(sys.argv[2], "w"), default=int)
