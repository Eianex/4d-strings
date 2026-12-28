# ruff: noqa: E501, E741
r"""Bounded try, NOT a complete list (task planes-fraction): hypercharges with k_Y <= KMAX for the three-line models with the fewest elements of order 2, one element per signature, STOP steps each.
Signature: copies per (colour and weak labels, plane or point, class of g).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE EVEN.json OUT.json CLASS,CLASS.. [KMAX STOP SECONDS]
"""

import json
import sys
import time
from collections import Counter

import numpy as np
import planes_fraction_even as PE
import planes_fraction_pair as PP
import wminus_hyper as H
import wminus_hyper_all as HA
from origin16_hyper import SM, Bounded, eq


class Low(PP.Pair):
    least_k = Bounded.least_k

    def run(self, tot=None, eqs=()):
        if self.least_k(eqs) > self.kmax + 1e-9:
            return None
        return super().run(tot, eqs)


def signature(S, i):
    c = S.z @ S.a[i] % 2
    hw = (S.lab >= 0).all(1)
    return tuple(sorted(Counter(zip(map(tuple, S.lab[hw].tolist()), S.tw[hw].tolist(), c[hw].tolist(), S.m[hw].tolist(), strict=True)).items()))


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    E = [e for e in json.load(open(sys.argv[1])) if e["elements"][2]]
    kmax, stop, sec = float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
    basis = H.null_int(SM)
    out, tab, t0 = [], Counter(), time.time()
    for cl in map(int, sys.argv[3].split(",")):
        e = min((x for x in E if x["class"] == cl), key=lambda x: x["elements"][2])
        S = PE.Colour(np.array(e["w"]) / 2)
        rep = {}
        for i in S.passing()[2].nonzero()[0]:
            rep.setdefault(signature(S, i), i)
        res = Counter()
        for i in rep.values():
            if time.time() - t0 > sec:
                res["not tried"] += 1
                continue
            r = PP.net(S, i, basis)
            if r is None:
                res["Q"] += 1
                continue
            s = Low(r[0], len(basis), PP.A, stop)
            s.kmax, s.g = kmax, basis @ basis.T
            s.gi = np.linalg.inv(s.g)
            k = s.key((tuple(v % H.PR for v in eq(r[1], 1)),))[0]
            cap = s.run(s.sub(s.reduce(s.start), k), (k,)) == "cap"
            res["found" if s.found else "cut" if cap else "none"] += 1
            for f in s.found:
                y, ky = HA.least(basis, f)
                out.append({"class": cl, "w": e["w"], "element": S.a[i].tolist(), "Y": [str(v) for v in y], "k_Y": str(ky)})
                print("FOUND", cl, ky, flush=True)
        print(cl, "elements", e["elements"][2], "signatures", len(rep), dict(res), f"{time.time() - t0:.0f}s", flush=True)
        json.dump(out, open(sys.argv[2], "w"))
