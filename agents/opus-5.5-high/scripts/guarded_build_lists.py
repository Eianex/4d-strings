# ruff: noqa: E501, E741
r"""Strings with an extra Q pair and coloured partners that can balance a U(1) guarding QQQL: content and forces filter  (task guarded-build, step 2)

Content: at least one pair Q and one of the short chiral sets of b-plus-l:  (u and d)  or  (two d and one e)  or  any other pairs with colour or weak charge (written, not kept, unless `any`).
Written with a mark: fractional charges that no hidden group confines (loose).  Then: forces that meet at m_S = 1e9 GeV with free masses (forces_filter_lists.test, fractional pairs included).
Input: outputs of sixth_lattices_scan.cpp (also with free directions: the hypercharge taken is the shortest one).
Run: python FILE OUT.json [any] TAG:SCAN.out ...
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from forces_filter_lists import extra, short, sum_y, test
from sixth_lattices_tests import NAMES, hidden, model
from sixth_susy_scan import numbers


def read(path):
    for l in open(path):
        f = [x.split() for x in l.split("|")]
        if len(f) < 10:
            continue
        r = {"V": tuple(map(int, f[0])), "c": tuple(map(int, f[1])), "w": tuple(map(int, f[2])), "kY": float(f[4][0]), "free": int(f[4][1]) // 10, "cut": int(f[4][1]) % 10, "y": np.array(f[9], float)}
        yield r | dict(zip(NAMES, map(int, f[5] + f[6] + f[7] + f[8]), strict=True))


def wanted(r):
    return r["Qb"] >= 1 and (r["xu"] >= 1 and r["xd"] >= 1 or r["xd"] >= 2 and r["xe"] >= 1)


if __name__ == "__main__":
    args, any_ = [a for a in sys.argv[2:] if a != "any"], "any" in sys.argv
    t0, out, count = time.time(), [], Counter()
    for a in args:
        tag, path = a.split(":")
        c, seen, last, geo = path.split("/")[-1].split(".")[0] + " ", set(), None, None
        for r in read(path):
            count[c + "hypercharges with a cubic up mass"] += 1
            count[c + "with free directions"] += r["free"] > 0
            if not r["Qb"]:
                continue
            count[c + "an extra Q pair"] += 1
            if not any_ and not wanted(r):
                continue
            count[c + "and u, d or d, d, e"] += 1
            if r["loose"]:
                count[c + "charges not confinable"] += 1
            v = (r["V"], r["c"], r["w"])
            if v != last:
                last, geo = v, model(tag, r)
            else:
                geo.set(sum_y(geo.L, r["y"]))
            N = numbers(geo.P, geo.c, geo.w, geo.Y)
            s = json.dumps([round(r["kY"], 4), hidden(geo), r["chirals"], sorted((str(k), v) for k, v in N.items()), [r[k] for k in ("up", "up1", "down", "down1", "lep", "lep1")]])
            if s in seen:
                continue
            seen.add(s)
            count[c + "different strings"] += 1
            E = extra(N)
            f = test(E, r["kY"])
            count[c + "forces at 1e9"] += bool(f["1e+09"])
            if f["1e+09"]:
                x, y = short(E)
                out.append({"list": tag, "V": r["V"], "c": r["c"], "w": r["w"], "y": r["y"].tolist(), "kY": r["kY"], "free": r["free"], "loose": r["loose"], "hidden": hidden(geo), "ranks": {k: [r[q], r[q + "1"]] for k, q in (("up", "up"), ("down", "down"), ("lepton", "lep"))}, "chirals": r["chirals"], "extra [Q, u, d, H, e]": x, "fractional pairs": y, "forces": f})
        print({k: v for k, v in count.items() if k.startswith(c)}, round(time.time() - t0), "s", flush=True)
        json.dump({"count": dict(count), "rows": out}, open(sys.argv[1], "w"), default=int)
