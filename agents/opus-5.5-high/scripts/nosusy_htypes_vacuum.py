# ruff: noqa: E501, E741
r"""The one-loop vacuum of the strings in which every direction with D = 0 rises, and the matter that stays massless in it  (task nosusy-htypes).

If every slope is positive the potential m^2 t + D^2 / 2 has its lowest point near the origin and nothing is chosen: a field turns on only if its own mass squared (anomalous U(1) included) is negative.
There: is SU(3) x SU(2) x U(1) unbroken?  Which fermions keep no partner (weights w, -w modulo the span of the vevs, each half apart: scalars that are on are even under the halves)?
`free`: unpaired, charged under the Standard Model, neutral under every hidden simple factor that stays unbroken: nothing at all gives them mass, beyond the three families.
`bound`: the same but charged under an unbroken hidden factor.
Run: python FILE FLAT.json SCAN.json COEF.json OUT.json
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_confine_filter import unpaired
from nosusy_e6_engine import Left
from nosusy_e6_masses import M6, fi
from nosusy_e6_scan import orient
from nosusy_e6_vacuum import lowest
from nosusy_htypes_flat import Mass, scalars
from nosusy_htypes_mass import table
from nosusy_z3_class import algebra


def null(rows, n):
    if not len(rows):
        return np.eye(n)
    s = np.linalg.svd(rows)
    return s[2][int((s[1] > 1e-6).sum()):]


def vacuum(L, V, mass, scale=1.):
    """(weights, m^2 at the origin, amounts t, m^2 at the lowest point, M.massless())."""
    st = M6(L, V).massless()
    W, C, X, _ = scalars(L, V)
    if not len(W):
        return W, np.zeros(0), np.zeros(0), np.zeros(0), st
    T, m = table(X), np.zeros(len(W))
    for i in range(4):
        if (C == i).any():
            m[C == i] = mass(T, i, W[C == i])[0]
    m = m + W @ fi(st)
    t = lowest(W, m)
    t[t < 1e-3] = 0
    return W, m, t, m + W @ (W.T @ t), st


def study(L, V, sols, mass):
    W, m, t, m2, st = vacuum(L, V, mass)
    on = W[t > 0]
    al, k = algebra(st["roots"]), st["fe"][2][:, 0] > 0
    p, half = st["fe"][1][k], st["fe"][0][k][:, 1]
    J = np.kron(np.eye(p.shape[1] // 3), np.ones(3)) / np.sqrt(3)
    B = null(np.vstack([J, on]), p.shape[1])                             # Cartan charges left
    keep = [r for r in st["roots"] if not len(on) or np.abs(on @ r).max() < 1e-6]
    hid = algebra(np.array(keep)) if keep else []
    out = {"V": V, "n": st["n"], "algebra": [x[0] for x in al], "scalars": len(W), "lightest at the origin": round(float(m.min()), 2) if len(m) else None, "on": int((t > 0).sum()), "rank left": len(B),
           "lightest others": round(float(m2[t == 0].min()), 2) if (t == 0).any() else None, "FI": bool(np.abs(fi(st)).max() > 1e-6), "sols": []}
    u = np.zeros(len(p), bool)
    for h in (0, 1):
        u[half == h] = unpaired(p[half == h], [B], np.zeros(p.shape[1])) if (half == h).any() else False
    for c, w, e in sols:
        a, Y = al[w][1], np.array(e["Y"])
        cc, _ = orient(p, al[c][1], a)
        G = np.vstack([cc, a, Y])
        sm = np.abs(p @ G.T).max(1) > 1e-3
        ok = not len(on) or np.abs(on @ G.T).max() < 1e-3
        other = [s for _, s in hid if np.abs(s @ G.T).max() < 1e-3]
        feel = np.abs(p @ np.vstack(other).T).max(1) > .5 if other else np.zeros(len(p), bool)
        out["sols"].append({"kY": e["kY"], "H": e["H"], "SM unbroken": bool(ok), "free": int((u & sm & ~feel).sum()) - 45, "bound": int((u & sm & feel).sum()), "singlets": int((u & ~sm).sum()), "half": e["half"],
                            "fractional free": int((np.abs(p[u & sm & ~feel] @ (Y + a[0] / 2 + (cc[0] + 2 * cc[1]) / 3) - np.round(p[u & sm & ~feel] @ (Y + a[0] / 2 + (cc[0] + 2 * cc[1]) / 3))) > 1e-3).sum())})
    return out


if __name__ == "__main__":
    L, mass = Left("E6E6E6A2A2"), Mass(sys.argv[3])
    good = {tuple(o["V"]): o for o in json.loads(open(sys.argv[1]).read()) if o["sm"] and o["known"] and (o["all"] is None or o["all"] >= 0)}
    out, t0, c = [], time.time(), Counter()
    for o in json.loads(open(sys.argv[2]).read()):
        V = tuple(o["V"])
        if V not in good:
            continue
        c["stable"] += 1
        c["index three"] += any(r["nQ"] == 3 for r in o["sm"])
        sols = [(r["c"], r["w"], e) for r in o["sm"] for e in r["sol"] if (e["fractional"] == 0 and not e["H"]) or (e["H"] and not e["chiral SMxH"])]
        if not sols:
            continue
        c["families"] += 1
        r = study(L, V, sols, mass) | {"slope": good[V]["all"]}
        c["SM unbroken"] += any(s["SM unbroken"] for s in r["sols"])
        out.append(r)
        if len(out) % 20 == 0:
            print(len(out), round(time.time() - t0), "s", dict(c), "least free", min((s["free"] for x in out for s in x["sols"] if s["SM unbroken"]), default=None), flush=True)
            with open(sys.argv[4], "w") as f:
                json.dump(out, f)
    print(dict(c), "least free", sorted((s["free"], s["bound"], x["V"], s["kY"]) for x in out for s in x["sols"] if s["SM unbroken"])[:12])
    with open(sys.argv[4], "w") as f:
        json.dump(out, f)
