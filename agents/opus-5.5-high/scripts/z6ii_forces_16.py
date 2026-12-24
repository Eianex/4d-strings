# ruff: noqa: E501
r"""Sample of exact D-flat sets of content 16 of Z2 x Z6-II: masses, light H_u, top, forces (task z6ii-forces).

Kinds of set (z6ii_forces_parity_16.json gives the largest invariant sets):
  Q, d, e, LH: a Z2 or Z3 protects the H_u of the top, only the Standard Model is left, and one more pair stays massless (LH: a second doublet pair);
  SU2: a Z2 protects one H_u and lets every pair have a mass, but a hidden SU(2) stays;
  none: no exact protection, only the Standard Model left; the H_u is light only up to order KMAX.
Each trial takes a random part of the allowed singlets (one weight for each multiplet), solves for a D-flat point, makes it exact with fractions and
counts the unbroken algebra. Records: orders, light H_u, singular values of the light cubic up matrix for two coefficient models.
Run: python FILE FIELDS.json PARITY.json OUT.json [TRIES] [KMAX] [KIND,KIND]
"""

import json
import sys
import time

import numpy as np
import z6ii_forces_masses as zm
import z6ii_forces_search as zs

EXPECT = {"Q": ("Q",), "d": ("d",), "e": ("e",), "LH": (), "SU2": (), "none": ()}


def kinds(par):
    out = {k: [] for k in EXPECT}
    for s in par["sets"]:
        if s["pattern"] is None:
            out["SU2"].append(s)
        elif s["H_u protected"] == 2:
            out["LH"].append(s)
        else:
            out[s["others massless"][0]].append(s)
    out["none"] = [{"pattern": i, "largest set": None, "order": 1} for i in range(4)]
    return out


def missing(orders):
    return {t: sum(k is None for k in v) for t, v in orders.items() if None in v}


def main(path, parity, out, tries=60, kmax=5, only=""):
    f, pat = zs.Fields(path), None
    pat = f.su4()
    sup = {i for on, off in pat for i in on + off}
    with open(parity, encoding="utf8") as fo:
        ks = kinds(json.load(fo))
    res = []
    for kind, src in ks.items():
        if only and kind not in only.split(","):
            continue
        t0, stat = time.time(), {}
        for n in range(int(tries)):
            rng = np.random.default_rng(1000 * list(EXPECT).index(kind) + n)
            s = src[n % len(src)]
            allowed = set(s["largest set"] or f.one)
            must = pat[s["pattern"]][0] if s["pattern"] is not None else []
            keep = rng.uniform(*((.15, .6) if kind == "none" else (.4, 1)))
            never = [i for i in f.one if i not in must and (i not in allowed or (rng.random() > keep) or (s["pattern"] is not None and i in sup))]
            r = zs.search(f, f.H[0], need=(), protect=False, must=must, never=never, seconds=10, seed=n, few=bool(rng.random() < .3))
            v = r.get("vevs")
            left = f.unbroken(v) if v else None
            ok = v and (left[0] == 0 if kind != "SU2" else left == (1, 2))
            x = zm.exact(f, v, n) if ok else None
            if x is None:
                stat["no exact set"] = stat.get("no exact set", 0) + 1
                continue
            m = zm.Masses(f, v, int(kmax))
            a = m.run(n, .2, False)
            b = m.run(n, .2, True)
            miss = missing(a["orders"])
            key = str((a["light Q, u, H_u"][2], miss))
            stat[key] = stat.get(key, 0) + 1
            res.append({"kind": kind, "seed": n, "order": s["order"], "vevs": v, "|v|^2": [str(t) for t in x], "algebra left (Cartan, roots)": left, "free": a, "tied": b, "no mass": miss})
        good = [r for r in res if r["kind"] == kind and sum(r["no mass"].values()) == {"Q": 1, "d": 1, "e": 1, "LH": 1}.get(kind, 0) and r["free"]["light Q, u, H_u"][2] == {"LH": 2}.get(kind, 1)]
        top = [r for r in good if max(u[0] for u in r["free"]["up"]) >= .1 and max(u[0] for u in r["tied"]["up"]) >= .1]
        one = [r for r in top if all(u[1] < .1 * u[0] for u in r["free"]["up"] + r["tied"]["up"] if u[0] > 1e-9)]
        print(kind, "tries", tries, "best mass pattern", len(good), "with top >= 0.1", len(top), "and second < top/10", len(one), round(time.time() - t0), "s",
              dict(sorted(stat.items(), key=lambda t: -t[1])[:6]), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
