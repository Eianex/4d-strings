# ruff: noqa: E501, E741
r"""Where the candidate string rolls at one loop: colour, electric charge and masses  (task nosusy-sixth, step 4).

Input: masses of nosusy_sixth_masses, hypercharge of nosusy_sixth_census.  Least slope over D = F = 0 (quartic order) with
  all          every scalar
  em           scalars without colour and electric charge (Higgs doublets included, their neutral component)
  singlets     scalars without colour, weak charge and hypercharge
For each direction found: roots left unbroken, and for every colour and electric charge the net number of fermions by class modulo the weights that are on (zero: a mass is allowed at some order).
Run: python FILE LIST.json CENSUS.json MASSES.json OUT.json I J M TORSION
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_sixth_census import Quotient, load
from nosusy_sixth_masses import chiral, flat
from nosusy_sixth_torus import scalars
from origin22_half import factors
from turn_theorem_sixh import Six


def by_class(fer, on, c, q):
    """{(colour weight class, |charge|): [fermions, unpaired]} modulo the weights that are on."""
    Q, n, tot = Quotient(on), Counter(), Counter()
    for _, _, p in fer:
        x = tuple(np.round(c @ p).astype(int).tolist())
        y = round(float(q @ p), 4) + 0.
        if x not in ((1, 0), (-1, 0), (0, 0)) or (x == (0, 0) and abs(y) < 1e-3):
            continue
        s = x[0] or (1 if y > 0 else -1)
        n[(abs(x[0]), round(s * y, 3), Q(s * p))] += s
        tot[abs(x[0]), round(s * y, 3)] += 1
    out = {k: [v, 0] for k, v in tot.items()}
    for (a, y, _), v in n.items():
        out[a, y][1] += abs(v)
    return {f"{'colour' if a else 'no colour'} {y:+}": v for (a, y), v in sorted(out.items())}


def describe(name, w, a, m2, t, s, fer, R, c, wk, q):
    on = w[s]
    left = R[np.abs(R @ on.T).max(1) < 1e-6]                                 # roots neutral under everything that is on (a lower bound of the unbroken group)
    print(f"  {name}: fields", len(s), "| powers", dict(Counter(a[s].tolist())), "| t m2", [(int(a[k]), round(float(m2[k]), 1), round(float(y), 3)) for k, y in zip(s, t, strict=True)])
    r = {"colour broken": bool(np.abs(on @ c.T).max() > 1e-6), "charge broken": bool(np.abs(on @ q).max() > 1e-6), "weak charge on": bool(np.abs(on @ wk).max() > 1e-6), "group left at least": "+".join(n for n, _ in factors(left)) if len(left) else "", "by class": by_class(fer, on, c, q)}
    print("   ", {k: v for k, v in r.items() if k != "by class"})
    print("    fermions, unpaired:", r["by class"], flush=True)
    return r


if __name__ == "__main__":
    i = [int(x) for x in sys.argv[5:]]
    r = next(x for x in json.load(open(sys.argv[1]))["rows"] if x["i"] == i)
    cen = next(x for x in json.load(open(sys.argv[2]))["rows"] if x["i"] == i)
    rows = json.load(open(sys.argv[3]))["rows"]
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
    S = [((a, b), w) for (a, b, *_), (w, _) in scalars(M).items()]
    at = {(*s, *np.round(w, 3) + 0.): k for k, (s, w) in enumerate(S)}
    fer, R, sca, _ = load("six", r)
    from nosusy_sixth_masses import multiplets
    mu = {(s, m[0]): m for s, m in multiplets(S, np.unique(np.round(R, 6), axis=0))}
    for z in rows:
        k = at[(*z["sector"], *np.round(z["w"], 3) + 0.)]
        z["index"] = next(m for (s, _), m in mu.items() if s == tuple(z["sector"]) and k in m)
    w, K, a, m2, F = chiral(M, rows, S, r)
    fac, res = factors(R), []
    for z in cen["sols"]:
        c, wk = fac[z["c"]][1], fac[z["w"]][1][0]
        for y in z["Y"]:
            if not (y["content"] and y["higgs"] and all(y["halves"]) and all(y["classes"])):
                continue
            Y = np.array(y["vector"])
            from nosusy_e6_scan import orient
            c, _ = orient(np.array([p for *_, p in fer]), c, fac[z["w"]][1])
            q = Y + wk / 2
            col, em = np.abs(w @ c.T).max(1) < 1e-6, np.abs(w @ q) < 1e-4
            sing = col & (np.abs(w @ wk) < 1e-6) & (np.abs(w @ Y) < 1e-4)
            print("hypercharge", y["kY"], "| fermions, unpaired, everything neutral on:", by_class(fer, w[col & em], c, q))
            print("  same with singlets only:", by_class(fer, w[sing], c, q))
            hd = col & (np.abs(np.abs(w @ wk) - 1) < 1e-6) & (np.abs(np.abs(w @ Y) - .5) < 1e-4)
            print("  Higgs doublet m2", Counter((int(p), round(float(x), 2)) for p, x in zip(a[hd], m2[hd], strict=True)), "| scalars with colour or charge: least m2", round(float(m2[~(col & em)].min()), 2))
            for name, keep in (("singlets", sing), ("em", col & em), ("colour or charge only", ~(col & em)), ("all", a >= 0)):
                f, s, t, n, done = flat(w, m2, F, keep, cap=20000)
                print(" ", name, int(keep.sum()), "fields | least slope", f, "nodes", n, "complete", done)
                res.append({"set": name, "fields": int(keep.sum()), "slope": f, "complete": done, "kY": y["kY"]})
                if s is not None:
                    res[-1] |= {"on": [[int(a[k]), float(m2[k]), float(x), np.round(w[k], 6).tolist()] for k, x in zip(s, t, strict=True)]} | describe(name, w, a, m2, t, s, fer, R, c, wk, q)
    json.dump({"i": i, "directions": res}, open(sys.argv[4], "w"), default=lambda v: v.item())
