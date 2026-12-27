# ruff: noqa: E501
"""Discrete symmetries of order 2 or 3 of the neutral fields that keep the proton, and inside each the sets with an R symmetry of order 3 (W = 0 at every degree) (task generic-count).

1. Every ordinary character of order 2 and 3: massless pairs by classes, and with one L class (or a part of the classes) as down Higgs, the couplings QdL, LLe, LH, udd (degree 4) and QQQL, uude (5).
2. For each different protected set: `level1` inside it, D = 0, leftover U(1), count of conditions (generic_count_sets.Count).
Run: python FILE LABELS.pkl OUT.pkl WORST [ORDERS 23, or - to reuse step 1] [SECONDS]
"""

import itertools
import pickle
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count, level1


def safe(m, b, light):
    """(couplings of dimension 4 that break B, that break L, dimension 5) for the best choice of the down Higgs class, or None without a light L class to spare."""
    zero, memo = reduce(b, [0] * len(m.t)), {}

    def ok(*v):
        k = tuple(sorted(v))
        if k not in memo:
            memo[k] = reduce(b, m.t - sum(np.array(z) for z in v)) == zero
        return memo[k]

    li = {k: list(v) for k, v in light.items()}
    udd = sum(ok(u, d, e) for u in li["u"] for d, e in itertools.combinations_with_replacement(li["d"], 2))
    uude = sum(ok(u, v, d, e) for u, v in itertools.combinations_with_replacement(li["u"], 2) for d in li["d"] for e in li["e"])
    best = None
    for hd in li["L"]:
        # the other classes, and this one too when it has more than one copy (a lepton then looks like the Higgs)
        lep = [w for w in li["L"] if w != hd or light["L"][w] > 1]
        lv = sum(ok(q, d, w) for q in li["Q"] for d in li["d"] for w in lep) + sum(ok(w, x, e) for w, x in itertools.combinations_with_replacement(lep, 2) for e in li["e"]) + sum(ok(w, h) for w in lep for h in li["H"])
        q3 = sum(ok(*q, w) for q in itertools.combinations_with_replacement(li["Q"], 3) for w in lep)
        z = (udd, lv, q3 + uude)
        best = z if best is None or (min(z[:2]), z[2], sum(z)) < (min(best[:2]), best[2], sum(best)) else best
    return best


def main(path, out, worst=1, orders="23", most=0):  # noqa: C901
    t0, worst = time.time(), int(worst)
    ct = Count(Model(path))
    m, prot, seen = ct.m, [], set()
    if orders == "-":  # step 1 read from an earlier run
        with open(out + ".protected", "rb") as h:
            prot = pickle.load(h)
        orders = ""
    for p in map(int, orders):
        n = Counter()
        for on, _, _ in level1(ct, worst, False, None, p, True):
            n["mass"] += 1
            key = ct.canon(on)
            if key in seen or len(on) == len(ct.neu):
                continue
            seen.add(key)
            n["different"] += 1
            if ct.leftover(on)[0] or ct.cone(on) is None:
                continue
            n["D = 0, no U(1)"] += 1
            b = m.lattice(ct.neu[on])
            lost, light = ct.massless(b)
            # one pair of doublets must stay light: with none left by classes the Higgs is tuned; the classes of L and H come from one pair given back
            for hc, light1 in higgs(light, m, ct, b):
                z = safe(m, b, light1)
                if z is None or min(z[:2]) > 0:
                    continue
                top = ct.top(b, light1)
                n["dimension 4 safe" + (", 5 too" if not z[2] else "") + (", top" if top else "")] += 1
                prot.append({"order": p, "on": [int(i) for i in on], "massless": lost, "safe": z, "top": top, "higgs given back": hc})
        print("order", p, dict(n), f"{time.time() - t0:.0f} s", flush=True)
    sets = {}
    for r in prot:
        sets.setdefault(tuple(r["on"]), []).append(r)
    print("protected sets", len(sets), "sizes", dict(sorted(Counter(map(len, sets)).items())), flush=True)
    with open(out + ".protected", "wb") as h:
        pickle.dump(prot, h)
    res, done = [], set()
    for i, (on, rs) in enumerate(sorted(sets.items(), key=lambda z: (min(r["safe"][2] for r in z[1]), -len(z[0])))):
        if int(most) and time.time() - t0 > int(most):
            print("stopped by the clock at", i)
            break
        n = Counter()
        for s0, _, _ in level1(ct, worst, False, on):
            n["characters"] += 1
            key = ct.canon(s0)
            if key in done:
                continue
            done.add(key)
            if ct.leftover(s0)[0]:
                continue
            s = ct.cone(s0)
            if s is None or ct.leftover(s)[0]:
                continue
            n["D = 0"] += 1
            b = m.lattice(ct.neu[s])
            lost, light = ct.massless(b)
            k = ct.count(s, b)
            res.append({"on": [int(z) for z in s], "massless": lost, **k, "excess": k["D-flat"] - k["F"] + k["relations"], "top": ct.top(b, light), "U1": ct.leftover(s), "safe": safe(m, b, light), "protector": rs[0]["order"]})
            n["excess >= 0"] += res[-1]["excess"] >= 0
        print("  ", i, "order", rs[0]["order"], len(on), "fields", rs[0]["massless"], rs[0]["safe"], "| inside:", dict(n), "best excess", max((x["excess"] for x in res), default=None), f"{time.time() - t0:.0f} s", flush=True)
        with open(out, "wb") as h:
            pickle.dump(res, h)
    tab = Counter((x["excess"] >= 0, sum(v for k, v in x["massless"].items() if k != "L"), x["massless"]["L"], bool(x["top"]), x["safe"] is not None and min(x["safe"][:2]) == 0, x["safe"] is not None and x["safe"][2] == 0) for x in res)
    print("(excess >= 0, massless extra pairs, massless doublet pairs, top with a light H_u, dimension 4 safe, dimension 5 safe): sets")
    for k, v in sorted(tab.items(), key=lambda t: (not t[0][0], t[0][1] + abs(t[0][2] - 1))):
        print("  ", k, v)


def higgs(light, m, ct, b):
    """The light classes, or (with no light H) the light classes plus one H, L pair of each class that could be tuned light."""
    if light["H"]:
        yield None, light
        return
    a, c = ct.blocks["L"]
    red = lambda v: reduce(b, v)  # noqa: E731
    lc = {red(m.x[j]) for j in c} if m.type[c[0]] == "L" else {red(m.x[j]) for j in a}
    hc = {red(m.x[j]) for j in a} if m.type[a[0]] == "H" else {red(m.x[j]) for j in c}
    for h in hc:
        w = red(m.t - np.array(h))
        if w in lc:
            z = dict(light)
            z["H"], z["L"] = Counter({h: 1}), light["L"] + Counter({w: 1})
            yield 1, z


if __name__ == "__main__":
    main(*sys.argv[1:])
