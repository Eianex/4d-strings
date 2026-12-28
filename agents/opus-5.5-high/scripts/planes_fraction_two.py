# ruff: noqa: E501, E741
r"""Ordinary symmetries of order 3 with TWO light Higgs pairs (task planes-fraction): stored two-line and three-line models.

Same elements as planes_charm_z3, with the character f3 of the third plane added (needed: with a plane without a line and f3 absent, everything comes in threes).
Pattern A: H_u of two classes, H_d (two) and L (three) in the third class.   Pattern B: H_u (two) in one class, one H_d in each of the others, L in one of them (no mass from L L H_u H_u: needs light Dirac neutrinos).
Q u H_u, Q d H_d, L e H_d allowed; no mu term, no L H_u.  Everything else with colour, weak force or Y pairs off.  Then D = 0 with the neutral fields of charge 0.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
import planes_charm_third as T3
import planes_charm_z2 as Z
from planes_charm_z3 import Three, conj

NAME = {v: k for k, v in Z.FAM.items()}


class Two(Three):
    def __init__(self, s):
        if "w" in s:                                                   # three lines: the parent class rebuilds w from two lines
            w, model = np.array(s["w"]) / 2, T3.R.model
            T3.R.model = lambda _: w[:3]
            try:
                s = dict(s)
                self._w3 = w
                Z.Study.__init__(self, s)
                self.fill()
            finally:
                T3.R.model = model
        else:
            super().__init__(s)

    def fill(self):
        self.zi = np.rint(self.p @ self.B.T).astype(int)
        rt = np.rint(self.B @ self.sm[:3].T).astype(int) % 3
        a = np.array(np.meshgrid(*[[0, 1, 2]] * 8, indexing="ij"), np.int8).reshape(8, -1).T
        u, v = (a @ rt[:8]) % 3, (a @ rt[8:]) % 3
        cu, cv = u @ [1, 3, 9], (-v % 3) @ [1, 3, 9]
        self.add = np.zeros(len(self.p), int)
        self.ys = np.concatenate([np.c_[np.repeat(a[cu == k], (cv == k).sum(), 0), np.tile(a[cv == k], ((cu == k).sum(), 1))] for k in range(27)])

    def good2(self):
        y, ch = self.ys, {}
        x = [("x", t) for t in self.types if t > conj(t) and t not in Z.FAM and conj(t) not in Z.FAM]
        for k, t in [(k, NAME[k]) for k in "Qud"] + [("L", NAME["L"]), ("e", NAME["e"])] + x:
            if not len(y):
                break
            e = self.excess3(t, y)
            if k == "x":
                ok = (e == 0).all(1)
            elif k == "L":
                s = np.sort(e, 1)
                a = (s == [-1, -1, 5]).all(1)
                b = (s == [-2, 1, 4]).all(1)
                up, dn = (ch["Q"] + ch["u"]) % 3, (ch["Q"] + ch["d"]) % 3      # classes of -h_u and -h_d that give the masses; field classes: L-type = charge of the doublet
                r = np.arange(len(y))
                ok = (a & (e[r, up] == -1) & (e[r, -dn % 3] == 5)) | (b & (e[r, up] == -2) & (e[r, -dn % 3] > 0))
                ch["L"], ch["kind"] = e.argmax(1), a.astype(int)
            else:
                ok = (np.sort(e, 1) == [0, 0, 3]).all(1)
                ch[k] = e.argmax(1)
                if k == "e":
                    le = (ch["L"] + ch["e"]) % 3
                    ok &= np.where(ch["kind"] == 1, (le + ch["L"]) % 3 == 0, True)
            y, ch = y[ok], {n: v[ok] for n, v in ch.items()}
        return y, ch


if __name__ == "__main__":
    out = []
    L = json.load(open(T3.DATA / "origin16.json"))["models"] + json.load(open(T3.DATA / "planes_charm.json"))["three lines"]
    for n, s in enumerate(L):
        t0, three = time.time(), "w" in s
        S = Two(s)
        tot, seen, fi, kinds = 0, {}, Counter(), Counter()
        for ch0 in itertools.product(range(3), range(3), range(3), (0, 1) if three else (1,)):
            S.add = np.where(S.tw > 0, ch0[0] + S.f @ np.array(ch0[1:]), 0)
            y, ch = S.good2()
            tot += len(y)
            for j in range(len(y)):
                key = tuple(((S.zi[S.neutral] @ y[j] + S.add[S.neutral]) % 3 == 0).tolist())
                kinds["AB"[1 - int(ch["kind"][j])]] += 1
                if key not in seen:
                    seen[key] = S.vevs(y[j])
                    on, rk, fl = seen[key]
                    fi[bool(fl and fl[0])] += 1
                    if fl and fl[0]:
                        out.append({"model": n, "class": s["class"], "k_Y": s["k_Y"], "three lines": three, "y": y[j].tolist(), "characters t f1 f2 f3": ch0, "charges": {k: int(v[j]) for k, v in ch.items()}, "on": len(on), "rank": rk, "left": fl[1]})
        print(n, s["class"], s["k_Y"], "three lines" if three else "", "elements", tot, dict(kinds), "sets of vevs", len(seen), "with D = 0", fi[True], f"{time.time() - t0:.0f}s", flush=True)
        json.dump(out, open(sys.argv[1], "w"))
