# ruff: noqa: E501, E741
r"""Index of the quarks and leptons by half, hidden forces that grow, and the three forces with the matter that stays, no free mass  (task nosusy-nine).

Index: every massless scalar is even under the parity that counts the half, so for any vevs that keep SU(3) x U(1)_em the net number of left-handed fermions of each (colour, charge) IN EACH HALF cannot change.  Non-zero = massless for ever in
perturbation theory, whatever Higgs is turned on.
Forces: 1/a_i(M_Z) = k_i x + sum b_i ln / 2 pi, one loop, M_s = 5.27e17 g GeV.  A: exact spectrum (massless fermions to M_Z, scalars at their masses).  B: matter held by a hidden factor with b > 0 leaves at its Lambda.  C: only the three families
and the scalars at their masses.  One unknown, x.
Run: python FILE TABLE.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_forces import MZ, SM, A
from scipy.optimize import minimize_scalar


def em(net):
    """{(colour, charge): net} of one half from the nets by species (3 / 1 with positive charge)."""
    out = Counter()
    for q, n in net.items():
        if q == "Q":
            out[3, 2 / 3] += n
            out[3, -1 / 3] += n
        elif q in "ud":
            out[3, 2 / 3 if q == "u" else -1 / 3] += n
        elif q == "L":                                                   # stored as (1, 2, +1/2): charges 1 and 0
            out[1, 1.] += n
        elif q == "e":
            out[1, 1.] += n
        else:
            c, w, y = (float(z) for z in q.strip("()").split(","))
            for t in (.5, -.5) if w == 2 else (0.,):
                z = y + t
                if c == 1 and abs(z) < 1e-3:
                    continue
                out[int(c), z] += n if c == 3 or z > 0 else 0
                if c == 1 and z < 0:
                    out[1, -z] -= n
    return {f"{k[0]},{k[1]:.3f}": int(v) for k, v in sorted(out.items()) if v}


def run(k, b_low, scal, steps, x):
    """1/a(M_Z): b_low between M_Z and M_s, scalars below M_s down to their mass, steps = [(b, ln(M_s/Lambda))] removed below Lambda."""
    g2 = 4 * np.pi / x
    L = np.log(5.27e17 * np.sqrt(g2) / MZ)
    v = np.array(k) * x + b_low * L / (2 * np.pi)
    for m, *t in scal:
        if m < .01:                                                      # neutral fields that are on or flat
            assert max(t) < 1e-3
            continue
        v += np.array(t) / 3 * max(-.5 * np.log(g2 * m / (96 * np.pi**2)), 0) / (2 * np.pi)
    for b, l in steps:
        v -= np.array(b) * max(L - l, 0) / (2 * np.pi)
    return v


def miss(k, b_low, scal, steps):
    def f(x):
        return np.abs(run(k, b_low, scal, steps(x), x) - A).max()
    xs = np.r_[np.arange(.5, 60, .25)]
    x0 = xs[np.argmin([f(x) for x in xs])]
    r = minimize_scalar(f, bounds=(max(x0 - .3, .1), x0 + .3), method="bounded")
    return round(float(r.fun), 2), round(float(r.x), 2), run(k, b_low, scal, steps(r.x), r.x).round(1).tolist()


if __name__ == "__main__":
    out = []
    for r in json.loads(open(sys.argv[1]).read()):
        rows, seen = [], {}
        for q in r["sols"]:
            net = [em(h) for h in q["net before, by half"]]
            nf = np.array(q["fermion index SM (T3, T2, Y^2)"])
            k = [1, 1, q["kY"]]
            b = SM + 2 / 3 * (nf - np.array([6, 6, 10]))
            scal = q["scalar index"]
            grow = [(h, t, i) for i, (h, t) in enumerate(zip(q["hidden"], q["b hidden"], strict=True)) if t > .1]
            e = {"kY": q["kY"], "H": q["H"], "index by half": net, "massless coloured by the index": sum(abs(v) for h in net for z, v in h.items() if z[0] == "3"), "massless charged leptons by the index": sum(abs(v) for h in net for z, v in h.items() if z == "1,1.000"),
                 "hidden that grow": [[h, t, q["held by"][i]] for h, t, i in grow], "b of the Standard Model with what stays": b.round(2).tolist()}
            e["A"] = miss(k, b, scal, lambda x: [])

            def steps(x, q=q, grow=grow):
                return [(2 / 3 * np.array(q["index held"][i]), 2 * np.pi * x / t) for _, t, i in grow]
            e["B"] = miss(k, b, scal, steps)
            g2 = 4 * np.pi / e["B"][1]
            e["Lambda in GeV at the x of B"] = {f"{h}#{i}": float(f"{5.27e17 * np.sqrt(g2) * np.exp(-2 * np.pi * e['B'][1] / t):.2g}") for h, t, i in grow}
            e["C"] = miss(k, SM.astype(float), scal, lambda x: [])
            e["C at x = 25: Lambda"] = {f"{h}#{i}": float(f"{5.27e17 * np.sqrt(4 * np.pi / 25) * np.exp(-50 * np.pi / t):.2g}") for h, t, i in grow}
            z = json.dumps([e["kY"], e["H"], e["A"][0], e["C"][0]])
            if z in seen:
                continue
            seen[z] = 1
            rows.append(e)
        out.append({"V": r["V"], "rows": rows})
        print("\n", r["V"])
        for e in rows:
            for a, v in e.items():
                print("    ", a, v)
    with open(sys.argv[2], "w") as h:
        json.dump(out, h)
