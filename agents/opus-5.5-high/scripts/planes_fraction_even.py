# ruff: noqa: E501, E741
r"""Ordinary symmetries of even order that could protect one Higgs pair, WITHOUT choosing the hypercharge (task planes-fraction).

If g protects one pair and its order is a power of 2, then either the charge of mu is odd and a power of g is an element of order 2, or it is even.  An element of order 2 acts on the light fields (up to the centres and a hypercharge rotation) as  u, H_u odd  or  d, e, H_d odd.
Necessary, whatever Y is, because heavy pairs are neutral: with colour and the weak force only,
    Q: three net copies in one class;   net antitriplets: three in each class;   doublets without colour: an odd number in one class and an even number in the other.
Elements: y/2, y in M* modulo 2, all of them (2^13 that commute with colour and the weak force).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json WHICH       WHICH as in planes_fraction_hyper
"""

import json
import sys
from collections import Counter

import numpy as np
import planes_charm_third as T3
import planes_charm_z2 as Z
import planes_fraction_hyper as PH


class Colour(Z.Study):
    """Study without hypercharge."""

    def __init__(self, w):
        super().__init__({"w": (2 * w).tolist(), "Y": ["0"] * 16})

    def counts(self):
        """(net Q, net antitriplets, doublets) x (class 0, class 1) for every element."""
        out = np.zeros((3, 2, len(self.a)), int)
        for t, k, s in (((1, 0, 1), 0, 1), ((0, 1, 1), 0, -1), ((0, 1, 0), 1, 1), ((1, 0, 0), 1, -1), ((0, 0, 1), 2, 1)):
            i = np.array(self.types.get((*t, 0.0), []), int)
            if len(i):
                one = self.m[i] @ (self.z[i] @ self.a.T % 2)
                out[k] += s * np.array([self.m[i].sum() - one, one])
        return out

    def passing(self):
        q, u, d = self.counts()
        ok = (np.sort(q, 0) == np.array([[0], [3]])).all(0)
        s1 = ok & (u == 3).all(0)
        return ok, s1, s1 & ((d % 2).sum(0) == 1)


if __name__ == "__main__":
    out, seen, tab = [], set(), Counter()
    for n, (cl, w) in enumerate(PH.models(sys.argv[2])):
        key = cl, min(T3.lab16(s * w[3] + i * w[1] + j * w[2]) for s in (1, -1) for i in range(3) for j in range(3))
        if key in seen:                                                # same model, listed for another hypercharge
            continue
        seen.add(key)
        S = Colour(w)
        q, u, d = S.counts()[:, :, 0]
        fam = q.sum() == 3 and u.sum() == 6
        tab["models"] += 1
        if not fam:
            tab["colour does not leave three families"] += 1
            continue
        g = S.passing()
        r = [int(x.sum()) for x in g]
        tab["passes Q", r[0] > 0] += 1
        tab["passes antitriplets", r[1] > 0] += 1
        tab["passes doublets", r[2] > 0] += 1
        out.append({"class": cl, "w": np.rint(2 * w).astype(int).tolist(), "elements": r, "good": S.a[g[2]].tolist()[:50]})
        if len(seen) % 100 == 0:
            print(n, cl, dict(tab), flush=True)
            json.dump(out, open(sys.argv[1], "w"))
    print(dict(tab))
    print(Counter(tuple(o["elements"]) for o in out).most_common(12))
    json.dump(out, open(sys.argv[1], "w"))
