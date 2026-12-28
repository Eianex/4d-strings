# ruff: noqa: E501, E741
r"""Which strings give y_top = g and which quartic, by charges  (task relations-12, part 4).

For every hypercharge with three families: couplings Q u H without vevs (all planes or all points: tensor eps, two equal masses); for each H in them
c2 = (1/8)(1 + 1/k_Y) + r/4 with r = the part of its charge outside colour, weak, Y and outside the span of the fields that can be on (neutral under the Standard Model);
number of kinds (different charges) of Q and of u: with one kind of each the charm keeps the mass of the top.
Run: python FILE susy SCAN2.json OUT.json      strings of asym_planes_scan with whole or confinable charges
     python FILE nosusy GOOD.json OUT.json     whole-charge strings of nosusy_e6_good (first list of the pair GOOD, DATA)
"""
import json
import sys
from collections import Counter

import numpy as np

E = 1e-5


def off(x, B):
    """Part of the rows x orthogonal to the rows B."""
    B = np.atleast_2d(B)
    if not len(B) or np.abs(B).max(initial=0) < E:
        return x
    u, s, v = np.linalg.svd(B, full_matrices=False)
    v = v[s > 1e-6 * s[0]]
    return x - (x @ v.T) @ v


def kinds(P, c, w2, Y, y, col, wk):
    """Highest weights with these numbers, one row for each kind."""
    k = (np.abs(P @ Y - y) < 1e-3) & (np.abs(P @ c.T - col).max(1) < E) & (np.abs(P @ w2 - wk) < E)
    return np.unique(np.round(P[k], 4), axis=0)


def study(F, S, c, w2, Y, kY, tagF, tagS):
    """F fermions, S scalars (weights), Y the hypercharge vector.  Tags: sector labels, 0 = plane."""
    sm = np.vstack([c, w2, Y])
    N = S[(np.abs(S @ c.T).max(1) < E) & (np.abs(S @ w2) < E) & (np.abs(S @ Y) < 1e-3)]
    Q = kinds(F, c, w2, Y, 1 / 6, (1, 0), 1)
    u = kinds(F, c, w2, Y, -2 / 3, (0, 1), 0)
    # Q = colour (1,0), weak up; u = colour (0,1): partner of opposite colour is a lowering away; compare the parts outside colour and weak
    nonab = np.vstack([c, w2])
    H = kinds(S, c, w2, Y, .5, (0, 0), 1)
    q, v, h = off(Q, nonab), off(u, nonab), off(H, nonab)
    hits = [(i, j, k) for i in range(len(q)) for j in range(len(v)) for k in range(len(h)) if np.abs(q[i] + v[j] + h[k]).max() < 1e-3]
    out = {"kY": round(float(kY), 4), "kinds Q": len(q), "kinds u": len(v), "kinds H_u": len(h), "couplings": len(hits), "c2": []}
    for k in sorted({t[2] for t in hits}):
        rest = off(H[k:k + 1], sm)
        r0 = float((rest**2).sum())
        r1 = float((off(rest, off(N, sm))**2).sum()) if len(N) else r0
        part = [t for t in hits if t[2] == k]
        plane = "planes" if tagS(H[k]) else "points"
        out["c2"].append({"H": plane, "all forces": round((1 + 1 / kY) / 8 + r0 / 4, 4), "neutral fields on": round((1 + 1 / kY) / 8 + r1 / 4, 4), "r least": round(r1, 4),
                          "Q": len({t[0] for t in part}), "u": len({t[1] for t in part})})
    return out


def susy(path):
    from asym_planes2_strings import String
    from asym_planes_all import second
    from asym_planes_lattice import states
    from asym_planes_scan import colour
    out = []
    for case, ks in json.loads(open(path).read()).items():
        name = case.split()[0]
        c, w2 = colour(name)
        for j, s in enumerate(ks):
            for z in s["sol"]:
                if z["miss"] or String(case, s["x"], z["w"]).confine == "none":
                    continue
                r, k, T = states(name, second(case), [np.array(v) for v in s["x"]])
                w = np.array(z["w"])
                nonab = np.vstack([c, w2])
                P = np.vstack([r[k == 1], T])
                T3 = w2 / 2
                Y = off((w - T3)[None], nonab)[0]
                if round(2 * float(Y @ Y), 2) != round(z["kY"], 2):
                    raise ValueError((2 * Y @ Y, z["kY"]))
                pl = {tuple(np.round(x, 4) + 0.) for x in r[k == 1]}
                best = None
                for sg in (1, -1):                                     # orientation of chirality and of the weights
                    e = study(sg * P, sg * P, c, w2, Y, z["kY"], None, lambda x, sg=sg: tuple(np.round(sg * x, 4) + 0.) in pl)  # noqa: B023
                    if best is None or (e["kinds Q"], e["couplings"]) > (best["kinds Q"], best["couplings"]):
                        best = e
                out.append({"case": case, "kind": j} | best)
    return out


def nosusy(path):
    from nosusy_e6_engine import Left, states
    from nosusy_e6_scan import orient
    from nosusy_z3_class import algebra
    L, out = Left("E6E6E6A2A2"), []
    for _, x in json.loads(open(path).read()):
        s = states(L, x["V"], ("gauge", "fermion", "scalar"))
        al, p, S = algebra(s["gauge"]), s["fermion"][1], s["scalar"][1]
        c, a = al[x["c"]][1], al[x["w"]][1]
        c, _ = orient(p, c, a)
        U = {tuple(np.round(t, 4) + 0.) for t in S[s["scalar"][0][:, 0] == 0]}
        out.append({"V": x["V"]} | study(p, S, c, a[0], np.array(x["Y"]), x["kY"], None, lambda t, U=U: tuple(np.round(t, 4) + 0.) in U))
    return out


if __name__ == "__main__":
    out = {"susy": susy, "nosusy": nosusy}[sys.argv[1]](sys.argv[2])
    ok = [o for o in out if o["couplings"]]
    n = Counter
    print("hypercharges", len(out), " with Q u H without vevs", len(ok))
    print("(kinds of Q, kinds of u) among them", sorted(n((o["kinds Q"], o["kinds u"]) for o in ok).items()))
    print("one kind of Q and of u", sum(o["kinds Q"] == 1 == o["kinds u"] for o in ok))
    print("H from planes / points", n(h["H"] for o in ok for h in o["c2"]))
    print("r = 0 reachable for some H", sum(any(h["r least"] < 1e-3 for h in o["c2"]) for o in ok))
    print("least r values", sorted(n(min(h["r least"] for h in o["c2"]) for o in ok).items())[:12])
    print("by k_Y: strings, with r = 0, and with more than one kind of Q or u", {k: (sum(o["kY"] == k for o in ok), sum(o["kY"] == k and min(h["r least"] for h in o["c2"]) < 1e-3 for o in ok), sum(o["kY"] == k and min(h["r least"] for h in o["c2"]) < 1e-3 and o["kinds Q"] + o["kinds u"] > 2 for o in ok)) for k in sorted({o["kY"] for o in ok})})
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)
