# ruff: noqa: E501, E741
r"""Least order at which each entry of the quark mass matrices is allowed (task origin-16).

Charges only: weights add to zero, points add to zero in the planes with a line, 3, 6, ... twisted fields (or three plane fields alone), and for every plane i
    sum over the t twisted fields of (3 r_i + oscillators in i) = number of plane fields with index i + t/3 - 1,  mod 3   (origin16_rules is the case t = 3; t = 0 is the epsilon tensor).
Vevs: any Standard Model singlet, planes and points.  The order found is a lower bound: other rules or a zero can delay a term, never bring it forward.
table(e, y): {(field, partner, Higgs): order for i = 1, 2, 3}, orders up to 7, 8 = later.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.json MASSES.json CLASS k_Y
"""

import json
import sys
from fractions import Fraction

import numpy as np
import origin16_masses as M
import origin16_rules as R


class Book:
    def __init__(self, e, y):
        self.p, self.tw, self.f, self.r = R.states(R.model(e))
        self.g = M.picks(self.p, y)
        self.one = {}
        for i in self.g["s"]:
            for a in self.item(i):
                self.one[a] = 1
        self.two = {}
        items = list(self.one)
        for j, a in enumerate(items):
            for b in items[: j + 1]:
                self.two[self.add(a, b)] = 1

    def item(self, i, plane=None):
        """(weight * 6, f1, f2, twisted number, z1, z2, z3); all oscillator planes and all plane indices."""
        w = tuple(np.rint(6 * self.p[i]).astype(int).tolist())
        out = []
        if self.tw[i] == 0:
            for k in range(3) if plane is None else [plane]:
                out.append((*w, 0, 0, 0, *(-int(k == l) % 3 for l in range(3))))
        else:
            for k in range(3) if self.tw[i] == 2 else [None]:
                out.append((*w, *self.f[i].tolist(), 1, *(int(self.r[i][l] + (k == l)) % 3 for l in range(3))))
        return out

    @staticmethod
    def add(a, b):
        c = [x + y for x, y in zip(a, b, strict=True)]
        return (*c[:16], c[16] % 3, c[17] % 3, c[18], *(x % 3 for x in c[19:]))

    @staticmethod
    def need(a, top=6):
        """Items that complete a to an allowed term with t = 3, 6 twisted fields."""
        base = [-x for x in a[:16]] + [-a[16] % 3, -a[17] % 3]
        for t in range(3, top + 1, 3):
            if t >= a[18]:
                yield (*base, t - a[18], *((t // 3 - 1 - x) % 3 for x in a[19:]))

    def order(self, *fields, top=7):
        """Least order of the product of the fields (items) with singlets."""
        a = fields[0]
        for b in fields[1:]:
            a = self.add(a, b)
        n = len(fields)
        if n == 3 and (a[18] == 3 and not any((*a[:18], *a[19:])) or a[18] == 0 and not any(a[:18]) and all(x == 2 for x in a[19:])):
            return 3
        if n == 2 and a[18] == 0:                                      # one plane vev
            t = tuple(-x for x in a[:16])
            for s in self.one:
                if s[18] == 0 and s[:16] == t and all((x + y) % 3 == 2 for x, y in zip(a[19:], s[19:], strict=True)):
                    return 3
        need = list(self.need(a))
        if any(x in self.one for x in need):
            return n + 1
        if any(x in self.two for x in need):
            return n + 2
        for k, lst in ((3, self.one), (4, self.two)):
            if n + k > top:
                break
            for s in lst:
                if any(x in self.two for x in self.need(self.add(a, s))):
                    return n + k
        return top + 1


def kinds(B, name):
    """Distinct fields of a kind: (label, item)."""
    out = []
    for i in B.g[name]:
        if B.tw[i] == 0:
            out += [(f"{name}{i} plane {k + 1}", x) for k in range(3) for x in B.item(i, k)]
        else:
            out += [(f"{name}{i} point {B.f[i].tolist()}{' osc' if B.tw[i] == 2 else ''}", x) for x in B.item(i)[:1]]
    return out


def table(e, y):
    B = Book(e, y)
    Q = [B.item(B.g["Q"][B.tw[B.g["Q"]] == 0][0], k)[0] for k in range(3)]
    out = {}
    for a, h in (("u", "Hu"), ("d", "Hd")):
        for n, x in kinds(B, a):
            for m, z in kinds(B, h):
                o = [B.order(q, x, z) for q in Q]
                if min(o) <= 7:
                    out[n, m] = o
    pairs = {}
    for a, h in (("u", "ub"),):
        for n, x in kinds(B, a):
            for m, z in kinds(B, h):
                pairs[n, m] = B.order(x, z)
    mu = {}
    for n, x in kinds(B, "Hu"):
        for m, z in kinds(B, "Hd_"):
            mu[n, m] = B.order(x, z)
    return out, pairs, mu


def least(out, sel):
    """Least order for Q_1, Q_2, Q_3 over the entries chosen by sel(label u, label H)."""
    v = [o for (a, b), o in out.items() if sel(a, b)]
    return [min(x[i] for x in v) for i in range(3)] if v else None


if __name__ == "__main__":
    L, S = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
    s = next(s for s in S if s["class"] == int(sys.argv[3]) and s["k_Y"] == sys.argv[4] and s["D"] == "fine" and s["up3"])
    y = np.array([float(Fraction(v)) for v in s["Y"]])
    out, pr, mu = table(L[s["class"]], y)
    for q in ("u", "d"):
        for a in ("plane", "point"):
            for h in (*(("plane 1", "plane 2", "plane 3") if q == "u" else ("plane",)), "point"):
                print(f"Q_1 Q_2 Q_3 with {q} at {a}, Higgs {h}:", least(out, lambda x, z, q=q, a=a, h=h: x.startswith(q) and a in x and h in z))
    for k in ("plane 1", "plane 2", "plane 3"):
        print("ubar", k, "with u of the planes 1, 2, 3 / points:", [min((o for (a, b), o in pr.items() if k in b and c in a), default=None) for c in ("plane 1", "plane 2", "plane 3", "point")])
        print("H_u", k, "with H_d:", min((o for (a, b), o in mu.items() if k in a), default=None))
    print("H_u at points with H_d:", min((o for (a, b), o in mu.items() if "point" in a), default=None))
