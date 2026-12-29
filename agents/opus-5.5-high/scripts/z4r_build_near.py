# ruff: noqa: E501, E741
r"""Every order 4 element g x torus with W -> -W and three alike families of Q, u, e: which d pairs and doublets it leaves without mass in W  (task z4r-build, step 2)

For a kind of field, net[c] = number with class c minus number of partners with class 2 - c (mass term in W).  A pair left over with classes c, -c gets its mass from K (size of the superpartners).
near(fl, act) -> Counter {(d, doublets, other charged kinds left): elements}
Run: python FILE CLASSES.json INDEX.json [numbers of rows ...]
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
import z4r_build_phases as zp
from z4r_build_classes import Rows

ONE = (0, 3, 0, 0)
FAM = [("Q", 1.), ("3b", -4.), ("1", 6.)]


def tables(h):
    lift = h.torus()
    return len(lift), (h.X @ lift.T) % 4


def near(fl, act, cap=22):
    h = Rows(fl, act)
    if h.note:
        return h.note
    if any(k not in h.S for k in FAM):
        return "no three families"
    n, Y = tables(h)
    if n > cap:
        return f"{n} generators"
    kinds = list(h.S)
    zs = ((np.arange(2**n)[:, None] >> np.arange(n)) & 1).astype(np.int16)
    # parity step: the number of odd singles of Q, u, e must be 3 up to exchanged pairs
    ok = np.ones(len(zs), bool)
    for k in FAM:
        d, sl = np.zeros(len(zs), int), 0
        for sg, U in zip((1, -1), h.S[k], strict=True):
            for i in U:
                if h.par[i]:
                    sl += 2
                else:
                    d += sg * ((zs @ Y[i] + h.b4[i]) % 2)
        ok &= np.abs(d - 3) <= sl
    out, bits = Counter(), zs * 2
    for z in zs[ok]:
        alive = np.ones(len(bits), bool)
        nets = {}
        for k in FAM + [x for x in kinds if x not in FAM]:
            net, odd = np.zeros((len(bits), 4), np.int16), np.zeros(len(bits), np.int16)
            for sg, U in zip((1, -1), h.S[k], strict=True):
                for i in U:
                    v = (bits @ Y[i] + int(z @ Y[i]) + h.b4[i]) % 4
                    if h.par[i]:
                        od = v % 2 == 1
                        odd += sg * od
                        cl = [v // 2, v // 2 + 2]
                        w = (~od).astype(np.int16)
                    else:
                        cl, w = [v], np.ones(len(v), np.int16)
                    for c in cl:
                        c = c if sg > 0 else (2 - c) % 4
                        net[np.arange(len(v)), c] += sg * w
            if k in FAM:
                alive &= (net == ONE).all(1) & (odd == 0)
            nets[k] = net, odd
        for t in np.flatnonzero(alive):
            rest = tuple((k, tuple(map(int, nets[k][0][t])), int(nets[k][1][t])) for k in kinds if k not in (*FAM, ("3b", 2.), ("2", 3.)) and (nets[k][0][t].any() or nets[k][1][t]) and k != ("2", 0.))
            out[tuple(map(int, nets["3b", 2.][0][t])), tuple(map(int, nets["2", 3.][0][t])), rest] += 1
    return out


def light(d, l):
    """Pairs of d and of doublets left without mass in W beyond three families: least number of (c, -c) pairs; None if the leftovers are not such pairs."""
    best = None
    for x in itertools.product(range(-6, 7), repeat=2):                      # n[0] of classes 0/2 and n[1] of classes 1/3: a pair (c, -c) adds +1 at c, -1 at c + 2
        a = np.array(ONE) + np.array((x[0], x[1], -x[0], -x[1]))
        if tuple(a) == tuple(d):
            for y in itertools.product(range(-6, 7), repeat=2):
                b = np.array(ONE) + np.array((y[0], y[1], -y[0], -y[1]))
                if tuple(b) == tuple(l):
                    best = (abs(x[0]) + abs(x[1]), abs(y[0]) + abs(y[1]))
    return best


def soft(d, l):
    """(pairs of d, pairs of doublets) of class (0, 0) or (2, 2), when the three families of d and L are alike; None otherwise."""
    if (d[1], d[3], l[1], l[3]) == (3, 0, 3, 0) and d[0] == -d[2] and l[0] == -l[2]:
        return d[0], l[0]


def summary(c):
    """Of the elements with alike Q, u, e: how many have alike d and L, and the pairs of class (0, 0) or (2, 2) that then wait for K."""
    t = Counter()
    for (d, l, rest), n in c.items():
        t["d alike" if (d[1], d[3]) == (3, 0) else "d not", "L alike" if (l[1], l[3]) == (3, 0) else "L not"] += n
        if soft(d, l) is not None:
            t["pairs (d, doublets) from K, other charged kinds", soft(d, l), rest] += n
    return t


def main(src, idx, *which):
    rows = json.load(open(idx))["rows"]
    zp.lats()
    for r in json.load(open(src)):
        if not r["tests"] or (which and str(r["row"]) not in which):
            continue
        fl = zp.load(rows[r["row"]], r["c"], r["w"], r["Y"])
        a, _ = zp.actions(fl, r["case"], np.array(r["h"]) / 144, want=("1++-",))
        for k in ((0, 1, -1, 1), (0, -1, 0, -4), (0, 0, 0, 6), (0, -1, 0, 2), (0, 1, 0, -2), (0, 0, -1, 3), (0, 0, -1, -3)):
            print("   ", k, "sector and H momentum (sixths):", dict(Counter((f.n[0], tuple(int(t) for t in f.r)) for f in fl.f if f.lab == k)))
        print(r["row"], r["algebra"], r["kY"], flush=True)
        for x in a:
            c = near(fl, x)
            if isinstance(c, str):
                print("  ", x["kind"], c)
                continue
            s = Counter()
            for (d, l, rest), n in c.items():
                s[light(d, l), d, l, rest] += n
            print("  ", x["kind"], "elements with alike Q, u, e:", sum(c.values()), "distinct", len(s))
            t = summary(c)
            for k, n in sorted(t.items(), key=lambda t: (len(str(t[0])), str(t[0])))[:12]:
                print("      ", k, n)
            for k, n in sorted(s.items(), key=lambda t: (t[0][0] is None, len(t[0][3]), sum(t[0][0] or (0,))))[:6]:
                print("      light (d pairs, doublet pairs)", k[0], "| d", k[1], "doublets", k[2], "| others", k[3], ":", n, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
