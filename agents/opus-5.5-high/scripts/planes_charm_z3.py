# ruff: noqa: E501, E741
r"""Ordinary symmetries of order 3 with THREE light Higgs pairs in the stored two-line models (task planes-charm).

Element y/3, y in M* modulo 3 M*, times the characters (number of twisted fields, f1, f2) modulo 3: complete list of the ones that treat the points of the plane without a line alike.  W neutral.  Light: Q, u, d, L, e three copies in one class each, H_u and H_d three copies, h_u + h_d not 0; Q u H_u, Q d H_d, L e H_d allowed.
Everything else that carries colour, weak force or Y must be able to pair.
Vevs: neutral fields of charge 0 with D = 0.  Then the least order of the mass terms with those fields only.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
import planes_charm_third as T3
import planes_charm_z2 as Z


def conj(t):
    return (t[1], t[0], t[2], -t[3] + 0.0)


class Three(Z.Study):
    def __init__(self, s):
        s["w"] = (2 * np.r_[T3.R.model(s), np.zeros((1, 16))]).tolist()
        super().__init__(s)
        self.zi = np.rint(self.p @ self.B.T).astype(int)
        rt = np.rint(self.B @ self.sm[:3].T).astype(int) % 3
        a = np.array(np.meshgrid(*[[0, 1, 2]] * 8, indexing="ij"), np.int8).reshape(8, -1).T
        u, v = (a @ rt[:8]) % 3, (a @ rt[8:]) % 3
        cu, cv = u @ [1, 3, 9], (-v % 3) @ [1, 3, 9]
        self.add = np.zeros(len(self.p), int)
        self.ys = np.concatenate([np.c_[np.repeat(a[cu == k], (cv == k).sum(), 0), np.tile(a[cv == k], ((cu == k).sum(), 1))] for k in range(27)])

    def excess3(self, t, y):
        e = np.zeros((len(y), 3), np.int16)
        r = np.arange(len(y))
        for tt, sg in ((t, 1), (conj(t), -1)):
            for i in self.types.get(tt, []):
                e[r, sg * (y @ self.zi[i].astype(np.int32) + self.add[i]) % 3] += sg * self.m[i]
        return e

    def good3(self, pairs=3):
        y, ch = self.ys, {}
        name = {v: k for k, v in Z.FAM.items()}
        steps = [(k, name[k]) for k in "Qude"] + [("L", name["L"])] + [("x", t) for t in self.types if t > conj(t) and t not in Z.FAM and conj(t) not in Z.FAM]
        for k, t in steps:
            e = self.excess3(t, y)
            if k == "x":
                ok = (e == 0).all(1)
            elif k == "L":                                            # classes: -h_u has -pairs, h_d + pairs, l + 3
                lo = e.argmin(1)
                r = np.arange(len(y))
                h, hd = -lo % 3, (-ch["Q"] - ch["d"]) % 3
                e[r, lo] += pairs
                e[r, hd] -= pairs
                ok = (np.sort(e, 1) == [0, 0, 3]).all(1) & ((ch["Q"] + ch["u"] + h) % 3 == 0) & ((h + hd) % 3 != 0) & ((e.argmax(1) + ch["e"] + hd) % 3 == 0)
                ch["Hu"], ch["Hd"], ch["L"] = h, hd, e.argmax(1)
            else:
                ok = (np.sort(e, 1) == [0, 0, 3]).all(1)
                ch[k] = e.argmax(1)
            y, ch = y[ok], {n: v[ok] for n, v in ch.items()}
        return y, ch

    def vevs(self, y):
        keep, self.z, self.a = (self.z, self.a), ((self.zi @ y + self.add) % 3 != 0).astype(int)[:, None], np.ones((1, 1), int)
        out = self.flat(0)
        self.z, self.a = keep
        return out


if __name__ == "__main__":
    out = []
    for n, s in enumerate(json.load(open(T3.DATA / "origin16.json"))["models"]):
        S = Three(s)
        tot, seen, fi = 0, {}, Counter()
        for ch0 in itertools.product(range(3), repeat=3):
            S.add = np.where(S.tw > 0, ch0[0] + S.f[:, 0] * ch0[1] + S.f[:, 1] * ch0[2], 0)
            y, ch = S.good3()
            tot += len(y)
            for j in range(len(y)):
                key = tuple(((S.zi[S.neutral] @ y[j] + S.add[S.neutral]) % 3 == 0).tolist())
                if key not in seen:
                    seen[key] = S.vevs(y[j])
                    on, rk, fl = seen[key]
                    fi[bool(fl and fl[0])] += 1
                    if fl and fl[0]:
                        k = " ".join(f"{c}{int(ch[c][j])}" for c in ("Q", "u", "d", "L", "e", "Hu", "Hd"))
                        out.append({"model": n, "class": s["class"], "k_Y": s["k_Y"], "y": y[j].tolist(), "characters t f1 f2": ch0, "charges": k, "on": len(on), "rank": rk, "left": fl[1]})
        print(n, s["class"], s["k_Y"], "elements", tot, "of", 27 * len(S.ys), "sets of vevs", len(seen), "with the Fayet-Iliopoulos term cancelled", fi[True], flush=True)
        json.dump(out, open(sys.argv[1], "w"))
