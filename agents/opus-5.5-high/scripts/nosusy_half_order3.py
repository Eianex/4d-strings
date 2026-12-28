# ruff: noqa: E501, E741
r"""The right stability condition on the order-3 list: what turns on, what it breaks, how large it is, and the masses of all Higgs doublets  (task nosusy-half).

V(t) = m^2.t + |sum w t|^2 / 2, t = |phi|^2 >= 0 for every weight.  V is bounded below exactly when no direction with sum w t = 0 has a negative slope (R9486); then a field turns on only if its own mass squared
is negative and its size is fixed: |phi|^2 = 2 t M_s^2 / (96 pi^2), whatever g is (the 2 was missing until integration 47, R9793).
Run: python FILE vacua FLAT.json SCAN.json COEF.json OUT.json   |   python FILE doublets FLAT.json SCAN.json COEF.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left
from nosusy_e6_masses import M6, fi
from nosusy_e6_scan import orient
from nosusy_htypes_flat import Mass, scalars
from nosusy_htypes_mass import table
from nosusy_htypes_vacuum import vacuum
from nosusy_z3_class import algebra


def solutions(o):
    return [(r["c"], r["w"], e) for r in o["sm"] for e in r["sol"] if (e["fractional"] == 0 and not e["H"]) or (e["H"] and not e["chiral SMxH"])]


def gens(st, c, w, e):
    al = algebra(st["roots"])
    k = st["fe"][2][:, 0] > 0
    a, Y = al[w][1], np.array(e["Y"])
    cc, _ = orient(st["fe"][1][k], al[c][1], a)
    return cc, a[0], Y


def rank(x):
    return int(np.linalg.matrix_rank(x, tol=1e-4)) if len(x) else 0


def vacua(L, mass, good, scan, path):
    out, c = [], Counter()
    for o in scan:
        s = solutions(o)
        if tuple(o["V"]) not in good or not s:
            continue
        W, _, t, _, st = vacuum(L, tuple(o["V"]), mass)
        on, x = W[t > 0], t[t > 0]
        kinds = set()
        for q in s:
            cc, a, Y = gens(st, *q)
            col = not len(on) or np.abs(on @ cc.T).max() < 1e-3
            em = not len(on) or min(np.abs(on @ (Y + z * a / 2)).max() for z in (1, -1)) < 1e-3
            weak = not len(on) or np.abs(on @ np.array([a, Y]).T).max() < 1e-3
            kinds.add("SM intact" if col and weak else "only colour and electromagnetism left" if col and em else "colour broken" if not col else "electromagnetism broken")
        n1 = W.shape[1] - W.shape[1] // 3 - sum(len(z) for _, z in algebra(st["roots"]))   # W.shape[1]/3 null directions of the A2 frame
        kind = next(k for k in ("SM intact", "only colour and electromagnetism left", "electromagnetism broken", "colour broken") if k in kinds)
        c["nothing on" if not len(on) else kind] += 1
        out.append({"V": o["V"], "kind": kind, "on": len(on), "rank broken": rank(on), "U(1)": n1, "phi/M_s": [round(float(np.sqrt(2 * z / (96 * np.pi**2))), 3) for z in ([x.min(), x.max()] if len(x) else [])]})
    print(len(out), dict(c))
    f = [r["phi/M_s"] for r in out if r["on"]]
    print("strings with something on", len(f), "| smallest |phi|/M_s", min(x[0] for x in f), "| largest per string: from", min(x[1] for x in f), "to", max(x[1] for x in f))
    print("rank broken", sorted(Counter(r["rank broken"] for r in out).items()))
    with open(path, "w") as g:
        g.write("[\n" + ",\n".join(json.dumps(r) for r in out) + "\n]\n")


def doublets(L, mass, flat, scan, path):
    out = []
    for n, o in enumerate(scan):
        s = solutions(o)
        if not s:
            continue
        V = tuple(o["V"])
        W, C, X, _ = scalars(L, V)
        if not len(W):
            continue
        T, m, st = table(X), np.zeros(len(W)), M6(L, V).massless()
        for i in range(4):
            if (C == i).any():
                m[C == i] = mass(T, i, W[C == i])[0]
        T1 = fi(st)
        m = m + W @ T1
        h = np.zeros(len(W), bool)
        for q in s:
            cc, a, Y = gens(st, *q)
            h |= (np.abs(W @ cc.T).max(1) < 1e-3) & (np.abs(np.abs(W @ a) - 1) < 1e-3) & (np.abs(np.abs(W @ Y) - .5) < 1e-3)
        if h.any():
            out.append({"V": o["V"], "stable": V in flat, "FI": bool(np.abs(T1).max() > 1e-6), "doublets": sorted({round(float(x), 2) for x in m[h]})})
        if n % 500 == 0:
            print(n, len(out), flush=True)
    x = np.array([z for r in out for z in r["doublets"]])
    y = np.sort(np.abs(x))
    print("strings", len(out), "doublets", len(x), "negative", int((x < 0).sum()), "different values", len(set(x.tolist())), "| smallest |m^2|", y[:8], "| quartiles", np.percentile(np.abs(x), [10, 25, 50, 75]))
    z = [r for r in out if r["stable"]]
    x = np.array([v for r in z for v in r["doublets"]])
    print("strings where every flat direction rises:", len(z), "doublets", len(x), "negative", int((x < 0).sum()), "smallest", np.sort(np.abs(x))[:5])
    with open(path, "w") as g:
        g.write("[\n" + ",\n".join(json.dumps(r) for r in out) + "\n]\n")


if __name__ == "__main__":
    L, mass = Left("E6E6E6A2A2"), Mass(sys.argv[4])
    flat = {tuple(o["V"]) for o in json.loads(open(sys.argv[2]).read()) if o["sm"] and o["known"] and (o["all"] is None or o["all"] >= 0)}
    scan = json.loads(open(sys.argv[3]).read())
    (vacua if sys.argv[1] == "vacua" else doublets)(L, mass, flat, scan, sys.argv[5])
