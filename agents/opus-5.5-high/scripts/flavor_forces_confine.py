# ruff: noqa: E501, E741
r"""One-loop meeting of the forces when the half charges get their masses from the group that confines them, not from a free number  (task flavor-forces, step 2b)

gain(pair) = -b_Y + b_2 + 2/3 b_3;  the three forces need  sum gain tau = 12 t + (k_Y - 5/3) x - 63.2  > 0,  tau = ln(M_s / M) / 2 pi, x = 1/alpha at M_s.  Only (1,2) with Y = 0 has gain > 0 in these strings.
SU(4) case (M25; a 58 and b 55 with SU(4) unbroken): the fields (1,2)_0 are all in one of 4, 4b and their (1,1)_(+-1/2) partners in the other: no mass that respects the Standard Model.  One common scale, gain 6 - 12/2 = 0.
SU(2) case (c 28, c 5, a 66, b 38): the (1,1)_(+-1/2) can be massive (free masses tau_S); the (1,2)_0 give 3 flavours of every SU(2)_c: Lambda is computed, 3 tau_L = x + sum over flavours tau_S.
   Below Lambda the mesons are three weak triplets and six singlets (Seiberg, N_f = N_c + 1); the triplets have a free mass M_T <= Lambda.
Run: python flavor_forces_confine.py OUT.json
"""
import json
import pathlib
import sys

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from scipy.optimize import linprog

MS = 5.27e17
DATA = json.loads((pathlib.Path(__file__).parents[1] / "data" / "relations16.json").read_text())["window (relations16_window.py)"]
# flavours of every SU(2)_c made of (1,1)_(+-1/2) (doublets / 2), read from flavor_forces_model.py
SU2 = {("A5^4D4 c", 28): [6, 15], ("A7^2D5^2 c", 5): [9], ("A7^2D5^2 a", 66): [3], ("A7^2D5^2 b", 38): [3]}
SU4 = {("A5^4D4 c", 45): (True, 12), ("A7^2D5^2 a", 58): (False, 12), ("A7^2D5^2 b", 55): (False, 12)}


def system(kY, P, x, su2=None, chiral=0, error=.3, susy=91.19):
    """(names, A, b, bounds): error band of the three forces and the conditions of the confining group."""
    g = (4 * np.pi / x)**.5
    t = np.log(MS * g / 91.19) / 2 / np.pi
    s = np.log(susy / 91.19) / 2 / np.pi
    low = np.array([41 / 6, -19 / 6, -7.])                            # Standard Model below the superpartners
    rhs = np.array(ALPHA) - (t - s) * np.array(B) - s * low - x * np.array([kY, 1, 1])
    cols, names, bnd = [], [], []
    for a, b, n in P:
        v = shifts(a) + shifts(b)
        if "(1," in a and " " in a and "or" not in a:
            continue
        if np.abs(v).max():
            names.append(a)
            cols.append(v)
            bnd.append((0, n * t))
    S, D = shifts("(1,1) 3.0") * 2, shifts("(1,2) 0.0") * 2           # per pair
    nS = next((n for a, _, n in P if a.startswith("(1,1)")), 0)
    G, h = [], []
    if su2 is None:
        names += ["half charges, common scale", "other half charges"]
        cols += [chiral * S + chiral / 2 * D, S]
        bnd += [(0, t), (0, (nS - chiral) * t)]
    else:
        for j, f in enumerate(su2):                                    # flavour = 2 pairs of (1,1)_(+-1/2)
            names += [f"S flavours {j}", f"triplets {j}"]
            # D: 3 pairs from M_s to Lambda, tau_L = (x + sum)/3; triplets: b_2 = 2 each, from Lambda to M_T: variable = 3 (tau_T - tau_L)
            cols += [2 * S + D, np.array([0, 2., 0])]                  # 3 pairs D times sum/3
            rhs = rhs - D * x
            bnd += [(0, None), (0, None)]
            n = len(names)
            r1 = np.zeros(n)                                           # S lighter than Lambda would not count: tau_S <= tau_L for the mean of f flavours
            r1[n - 2] = 1 / f - 1 / 3
            G.append(r1)
            h.append(x / 3)
            r2 = np.zeros(n)                                           # M_T >= M_Z
            r2[n - 1], r2[n - 2] = 1 / 3, 1 / 3
            G.append(r2)
            h.append(t - x / 3)
    n = len(names)
    M = np.array(cols).T
    A = np.vstack([M, -M, *[np.r_[v, np.zeros(n - len(v))][None] for v in G]])
    return names, A, np.r_[rhs + error, -rhs + error, h], bnd, t, g


def study(w, su2=None, chiral=0, **k):
    P = [(*a.split(" | "), n[0]) for a, n in w["pairs (n, never massive)"].items()]
    best = None
    ok = []
    for x in np.arange(1, 8.05, .1):
        names, A, b, bnd, t, g = system(w["kY"], P, x, su2, chiral, **k)
        c = np.zeros(len(names))
        c[names.index("d")] = 1
        r = linprog(c, A_ub=A, b_ub=b, bounds=bnd)
        if r.status:
            continue
        ok.append(round(float(x), 1))
        n = next(n for a, _, n in P if a == "d")
        m = MS * g * np.exp(-2 * np.pi * r.fun / n)                    # all d pairs equal = largest mass of the lightest
        if best is None or m > best["lightest d pair at most (GeV)"]:
            best = {"lightest d pair at most (GeV)": float(m), "at 1/a": round(float(x), 1), "solution": dict(zip(names, np.round(r.x, 3).tolist(), strict=True)), "t": round(float(t), 3)}
    return {"range of 1/a": [min(ok), max(ok)] if ok else None, "best": best}


def gap(w, chiral):
    """Largest gain available minus gain needed, in 1/alpha, over 1/alpha from 1 to 8."""
    out = []
    for x in np.arange(1, 8.05, .1):
        t = np.log(MS * (4 * np.pi / x)**.5 / 91.19) / 2 / np.pi
        out.append(-(12 * t + (w["kY"] - 5 / 3) * x + ALPHA[1] + 2 / 3 * ALPHA[2] - ALPHA[0]))
    return max(out)


if __name__ == "__main__":
    out, seen = [], set()
    for w in DATA:
        k = (w["case"], w["kind"])
        if w["kY"] < 3 or w["forces, forced pairs"]["range of 1/a with error 0.3"] is None or not (k in SU2 or k in SU4 and w["all"] == SU4[k][0]) or k in seen:
            continue
        seen.add(k)
        line = {"case": k[0], "kind": k[1], "kY": w["kY"]}
        for lab, kw in (("error 0.3", {}), ("error 2, superpartners 3 TeV", {"error": 2., "susy": 3000.})):
            line[lab] = study(w, SU2.get(k), SU4.get(k, (0, 0))[1], **kw)
        if k in SU4:
            line["gain available minus needed, best 1/a"] = round(gap(w, 12), 2)
        out.append(line)
        print(json.dumps(line, indent=1), flush=True)
    json.dump(out, open(sys.argv[1], "w"))
