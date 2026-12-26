# ruff: noqa: E501
"""Anomaly sums of published spectra on the lattice of integral fluxes (mu-nogo-check).

Independent of mu_nogo_identity.py: reads only *_fields.json (charges, sectors, H-momentum, right momentum of every
chiral multiplet, and the gauge roots) and never divides by 6. For the simple coroots c_i of the SU(5) lattice
(three colour, two weak entries; these are the fluxes allowed by integral charges) it sums, over all massless
fermions, weight(c_i) weight(c_j) label. One axion at levels (2, 2, 10/3) asks for the A4 Cartan matrix times one label T,
modulo the relations no selection rule sees (sectors 6 and 3, picture changes). Gauginos carry W / 2.
Run: python FILE OUT.json FIELDS.json...
"""

import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

U = 432
W = (0,) * 22 + (0, 0) + (6, 6, 6) + (0,) * 6  # labels: charge, sector, r = -6 r_B, P_R (even part)
A4 = [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]]  # e1-e2, e2-e3, e3-e4, e4-e5


def ip(gram, x, y):
    return sum(a * g * b for a, r in zip(x, gram, strict=True) if a for g, b in zip(r, y, strict=True) if b)


def hermite(rows):
    rows, out = [list(r) for r in rows if any(r)], []
    for c in range(len(rows[0])):
        while len(nz := [r for r in rows if r[c]]) > 1:
            p = min(nz, key=lambda r: abs(r[c]))
            for r in nz:
                if r is not p:
                    k = r[c] // p[c]
                    r[:] = [a - k * b for a, b in zip(r, p, strict=True)]
        if nz:
            out.append(nz[0])
            rows = [r for r in rows if r is not nz[0] and any(r)]
        if not rows:
            break
    return out


def inside(base, v):
    v = list(v)
    for b in base:
        c = next(i for i, x in enumerate(b) if x)
        k, rem = divmod(v[c], b[c])
        if rem:
            return False
        v = [x - k * y for x, y in zip(v, b, strict=True)]
    return not any(v)


def relations(d, sign):
    out = [[0] * 22 + [6, 0] + [0] * 9, [0] * 22 + [0, 3] + [0] * 9]
    for i, (even, _) in enumerate(d["right roots of dbar X (even; odd), twelfths"]):
        for x in even:
            r = [0] * 33
            r[24 + i] = 6
            r[27:33] = [sign * t for t in x]
            out.append(r)
    return out


class Content:
    def __init__(self, d):
        self.d, self.gram = d, d["gram"]
        self.simple = d["sm roots a, b, w"]
        self.norm = [ip(self.gram, x, x) for x in self.simple]
        self.y6 = [Fr(t).limit_denominator(36) for t in d["6Y functional (6 q gram y / 432)"]]
        self.fields = [(f, self.sm(f["charge"])) for f in d["fields"]]
        self.net = sum(x[3] * abs(x[2]) for _, x in self.fields if x[2] and (x[0] or x[1]))  # sign: orientation of Q
        self.colour = next(s for s in (1, -1) if all(self.integral(x, s) for _, x in self.fields))

    def sm(self, q):
        lab = [Fr(2 * ip(self.gram, q, x), n) for x, n in zip(self.simple, self.norm, strict=True)]
        assert all(t.denominator == 1 for t in lab)
        y = Fr(6 * ip(self.gram, q, self.y6), U)
        assert y.denominator == 1, y
        return (*map(int, lab), int(y))

    @staticmethod
    def pairing(x, s):
        """The weight on e1-e2, e2-e3, e3-e4, e4-e5; s = -1 reads colour through the outer automorphism."""
        m1, m2, t, y = x
        if s < 0:
            m1, m2 = m2, m1
        return m1, m2, Fr(-m1 - 2 * m2, 3) - Fr(t, 2) - Fr(y, 6), t

    def integral(self, x, s):
        return self.pairing(x, s)[2].denominator == 1

    def fermions(self):
        """(weight on the coroots, label) of every massless fermion (one entry a component), labels times 2."""
        for f, x in self.fields:
            lab = [*f["charge"], *f["n"], *f["r"], *f["pr"]]
            yield self.pairing(x, self.colour), [2 * u - v for u, v in zip(lab, W, strict=True)]
        for q in self.d["roots"]:
            yield self.pairing(self.sm(q), self.colour), [2 * u + v for u, v in zip([*q, *[0] * 11], W, strict=True)]

    def table(self):
        z = [[[0] * 33 for _ in range(4)] for _ in range(4)]
        for m, lab in self.fermions():
            assert m[2].denominator == 1
            for i, j in itertools.product(range(4), repeat=2):
                if k := int(m[i] * m[j]):
                    z[i][j] = [u + k * v for u, v in zip(z[i][j], lab, strict=True)]
        return z


def test(c, sign):
    z = c.table()
    t = [-v for v in z[0][1]]
    diff = [[v - A4[i][j] * u for u, v in zip(t, z[i][j], strict=True)] for i, j in itertools.product(range(4), repeat=2)]
    assert all(v % 2 == 0 for d in diff for v in d)
    diff = [[v // 2 for v in d] for d in diff]
    rel = hermite(relations(c.d, sign))
    three_w = [3 * x for x in W]
    return {"fields": len(c.fields), "U(1) parts zero as integers": not any(v for d in diff for v in d[:22]),
            "ten conditions hold modulo the relations": all(inside(rel, d) for d in diff),
            "W is a relation": inside(rel, W), "3 W is a relation": inside(rel, three_w),
            "SU(3)^2 U(1) sum is not zero (anomalous U(1))": any(t[:22])}  # fmt: skip


def contents(paths):
    for p in paths:
        d = json.load(open(p, encoding="utf8"))
        if "gram" in d:
            yield Path(p).name.replace("a2cubed_", "").replace("_check", "").replace("_fields.json", ""), d


def main(out, *paths):
    res = {}
    for name, d in contents(paths):
        c = Content(d)
        res[name] = {f"sign {s}": test(c, s) for s in (1, -1)}
        print(name, res[name], flush=True)
    Path(out).write_text(json.dumps(res, indent=1), encoding="utf8")


if __name__ == "__main__":
    main(*sys.argv[1:])
