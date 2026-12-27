# ruff: noqa: E501
r"""Masses of the three families, mu, extra pairs and proton at once, by charge classes alone (task controlled-sets, joint viability; no vevs, no coefficients).

On a set with an R character (every vev of class 0, W of class t) a coupling exists in W only if its classes add up to t, a mass in K only if they add up to 0.  For every R character of a content and every way to
give each extra pair its mass from W or from K, the classes of the light states follow by counting, and with them, whatever the vevs are:
  matter   the 3 x 3 matrices of up, down and leptons have a full matching, with H_u + H_d = 0 (mu from K);
  proton   there is no colour triplet d (light, or heavy only by K) with both u d d and Q d L couplings to light states.
Also the anomaly identity mu = 4t + delta_d - delta_e + sum c_p (t - s_p) (scripts/m2_exact_identity.py of the task m2-exact), checked on every case: it must hold.
Run: python FILE OUT.json LABELS.pkl CLASSES.pkl [LABELS.pkl CLASSES.pkl ...]
"""

import itertools
import json
import pickle
import sys
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count

C = {"L": 1, "Q": -1, "d": -1, "e": 1, "u": 0}


def ways(f, fb, t, zero, add, eaten):
    """Ways to pair the FB (class -> number) with the F, each through W (sum t) or K (sum 0): (light F, partners by K, number by K); the EATEN pairs (sum 0) are taken off first."""
    f, fb = Counter(f), Counter(fb)
    for a, b in eaten:
        f[a] -= 1
        fb[b] -= 1
    bs = [b for b in fb if fb[b] > 0]
    for ks in itertools.product(*(range(fb[b] + 1) for b in bs)):
        n, hv = Counter(f), Counter()
        for b, k in zip(bs, ks, strict=True):                      # k of them from K
            n[add(t, b, -1)] -= fb[b] - k
            n[add(zero, b, -1)] -= k
            hv[add(zero, b, -1)] += k
        if min(n.values(), default=0) >= 0:
            yield +n, +hv, sum(ks)


def match(a, b, ok):
    a, b = list(a.elements()), list(b.elements())
    return len(a) == len(b) and any(all(ok(x, y) for x, y in zip(a, q, strict=True)) for q in set(itertools.permutations(b)))


def main(out, *files):
    res = {}
    for lab, cl in zip(files[::2], files[1::2], strict=True):
        ct = Count(Model(lab))
        m, c = ct.m, ct.m.c
        with open(cl, "rb") as h:
            recs = pickle.load(h)
        tot, good, pat, mod3 = Counter(), [], Counter(), Counter()
        for i, rec in enumerate(recs):
            b = m.lattice(ct.neu[rec["on"]])
            red = lambda v, b=b: tuple(int(z) for z in reduce(b, np.array(v)))  # noqa: E731
            t, zero = red(m.t), red(0 * m.t)
            add = lambda x, y, s=1, red=red: red(np.array(x) + s * np.array(y))  # noqa: E731
            n = {}
            for j, ty in enumerate(c.type):
                n.setdefault(ty, Counter())[red(m.x[j])] += 1
            pairs = {}
            for f, fb in (("Q", "Qb"), ("u", "ub"), ("d", "db"), ("e", "eb"), ("L", "H")):
                g = []
                for k, (r, q) in ct.blocks.items():
                    if {m.type[r[0]], m.type[q[0]]} == {f, fb}:
                        ea = ct.gold.get(m.type[r[0]], []) if k not in ("8", "W") else []
                        for v in ea:                               # class of a broken vector: its partner has the opposite one
                            v = red(v)
                            g.append((v, add(zero, v, -1)) if m.type[r[0]] == f else (add(zero, v, -1), v))
                pairs[f] = g
            hs = [h for h in n["H"] if add(zero, h, -1) in n["L"]]
            for h in hs:
                hd = add(zero, h, -1)
                nh = Counter(n["H"])
                nh[h] -= 1
                nl = Counter(n["L"])
                nl[hd] -= 1
                w = {k: list(ways(n[k], n.get(k + "b", {}), t, zero, add, pairs[k])) for k in "Qude"}
                w["L"] = list(ways(nl, +nh, t, zero, add, pairs["L"]))
                yu = add(t, h, -1)
                yd = add(t, hd, -1)
                up = [(q, u) for q in w["Q"] for u in w["u"] if match(q[0], u[0], lambda x, y, yu=yu, add=add: add(x, y) == yu)]
                le = [(a, e) for a in w["L"] for e in w["e"] if match(a[0], e[0], lambda x, y, yd=yd, add=add: add(x, y) == yd)]
                tot["characters and Higgs classes"] += 1
                tot["up matrix can be full"] += bool(up)
                tot["leptons can be full"] += bool(le)
                any_ = Counter()
                for (q, u), d in itertools.product(up, w["d"]):
                    dn = match(q[0], d[0], lambda x, y, yd=yd, add=add: add(x, y) == yd)
                    any_["down full"] |= dn
                    for a, e in le:
                        tr = d[0] + d[1]
                        bad = [x for x in tr if any(add(add(x, y), z) == t and (y != x or d[0][x] > 1 or d[1][x]) for y in d[0] for z in u[0])
                               and any(add(add(x, y), z) == t for y in q[0] for z in a[0])]
                        any_["proton safe"] |= not bad
                        if dn:
                            kk = {k: o[2] for k, o in zip("QudeL", (q, u, d, e, a), strict=True)}
                            z = " ".join(f"{v}{k}" for k, v in kk.items() if v) or "none"
                            pat[z] += 1
                            mod3[(1 + sum(C[k] * v for k, v in kk.items())) % 3] += 1
                            any_["matter full"] = 1
                            # the identity: every light pair by K has s = 0, mu = 0, determinants allowed
                            side = 4 * np.array(t)
                            for k, o in zip("QudeL", (q, u, d, e, a), strict=True):
                                side = side + C[k] * o[2] * np.array(t)
                            any_["identity broken"] |= red(side) != zero
                            if not bad:
                                any_["matter full and proton safe"] = 1
                                kk = {k: o[2] for k, o in zip("QudeL", (q, u, d, e, a), strict=True)}
                                good.append({"class": i, "fields": len(rec["on"]), "excess": rec["excess"], "H_u": h, "pairs from K": kk, "light": {k: [[list(x), v] for x, v in o[0].items()] for k, o in zip("QudeL", (q, u, d, e, a), strict=True)}, "t": t,
                                             "QQQL": any(add(add(x, y), add(z, l)) == t for x in q[0] for y in q[0] for z in q[0] for l in a[0]), "uude": any(add(add(x, y), add(z, l)) == t for x in u[0] for y in u[0] for z in d[0] for l in e[0]),  # noqa: E741
                                             "udd": any(add(add(x, y), z) == t and (x != y or d[0][x] > 1) for x in d[0] for y in d[0] for z in u[0]), "QdL": any(add(add(x, y), z) == t for x in q[0] for y in d[0] for z in a[0])})
                for k, v in any_.items():
                    tot[k] += bool(v)
        res[m.d["key"]] = {"counts": dict(tot), "pairs from K when the three matrices are full": dict(pat), "(1 + nL + ne - nQ - nd) mod 3": dict(mod3), "good": good}
        print(m.d["key"], len(recs), dict(tot), "good", len(good), "| (1 + nL + ne - nQ - nd) mod 3", dict(mod3), "| fewest from K", sorted(pat, key=lambda z: sum(int(x[0]) for x in z.split() if x != "none"))[:6], flush=True)
        for g in sorted(good, key=lambda g: sum(g["pairs from K"].values()))[:4]:
            print("    ", {k: v for k, v in g.items() if k != "light"}, flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
