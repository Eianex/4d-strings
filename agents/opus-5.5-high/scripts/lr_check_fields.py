# ruff: noqa: E501
"""lr-check: multiplets, gauge group, levels and anomalies from lr_check_engine.py. Own code.

Charges are integers over D in the 22 simple-root coordinates. `Model.comp` lists one entry per hidden component (the Standard Model
part stays a representation): type (l1, l2, 2T, 6Y), full highest charge `q`, charge perpendicular to colour and weak `p` (integers over
6 D), 2 T3R, 6X, factor labels, sector, right momenta. Simple factors: colour, weak, R (the one whose root has Y = 1), hidden ones.
"""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import lr_check_engine as le
import numpy as np

D = le.D
CHOICE = {"847A0ABC2637": (0, 1), "0:2:1": (0, 1)}
NAMES = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e", (0, 0, 0, 0): "1"}
NAMES |= {(1, 0, 1, -1): "Qb", (0, 1, 0, 4): "ub", (0, 1, 0, -2): "db", (0, 0, 1, 3): "Lb", (0, 0, 0, -6): "eb"}


class Model:
    def __init__(self, name):
        self.name = name
        case, m = le.definition(name)
        e = self.e = le.Engine(case, m["432 h"], m["432 s"], *CHOICE[name]).spectrum()
        self.gl = e.gl.astype(np.int64)
        a, b, w, f = (np.array(x) * (D // 432) for x in m["432 frame a, b, w, F"])
        self.a, self.b, self.w = a, b, w
        self.y3 = 3 * f - 4 * a - 2 * b - 3 * w  # 3 Y as a vector: F = Y + 4/3 a + 2/3 b + w
        self.vectors = Counter(q for q, s in e.vec if s == 1)
        self.rank = self.vectors[(0,) * 22]
        self.roots = [np.array(q) for q in self.vectors if any(q)]
        self.factors()
        gau = Counter(self.vectors)
        self.states = []
        for c in e.chiral:
            if c["g"] == (0, 0, 0) and c["r"] == (-D // 2,) * 4:
                gau[c["q"]] -= 1
            else:
                self.states.append(c)
        assert not any(gau.values()), "gauginos"
        self.decompose()

    def dot(self, x, y):
        return int(np.asarray(x, dtype=np.int64) @ self.gl @ np.asarray(y, dtype=np.int64))

    def lab(self, q, r):
        z = Fr(2 * self.dot(q, r), self.dot(r, r))
        assert z.denominator == 1
        return int(z)

    def y6(self, q):
        z = Fr(2 * self.dot(q, self.y3), D * D)
        assert z.denominator == 1, "fractional 6Y"
        return int(z)

    def factors(self):
        rng = np.random.default_rng(5)
        v = rng.integers(-50, 50, 22)
        for x in (self.a, self.b, self.w):  # keep the given simple roots positive
            v = v + 400 * x // D * 2
        pos = [r for r in self.roots if self.dot(r, v) > 0]
        keys = {tuple(r) for r in pos}
        simple = [r for r in pos if not any(tuple(r - s) in keys for s in pos)]
        left, self.fac = list(simple), []
        while left:
            g = [left.pop()]
            for r in g:
                near = [k for k, s in enumerate(left) if self.dot(r, s)]
                g += [left[k] for k in near]
                left = [s for k, s in enumerate(left) if k not in near]
            lev = Fr(2 * D * D, self.dot(g[0], g[0]))
            kind = "R" if self.y6(g[0]) else "h"
            if len(g) == 2 and any((g[0] == s * x).all() for s in (1, -1) for x in (self.a, self.b, self.a + self.b)):
                kind = "colour"
                g = [self.a, self.b]
            elif len(g) == 1 and any((g[0] == s * self.w).all() for s in (1, -1)):
                kind, g = "weak", [self.w]
            elif kind == "R" and self.y6(g[0]) < 0:
                g = [-g[0]]
            self.fac.append({"kind": kind, "simple": g, "level": lev})
        self.fac.sort(key=lambda f: ["colour", "weak", "R", "h"].index(f["kind"]))
        self.R = next(f["simple"][0] for f in self.fac if f["kind"] == "R")
        self.kR = next(f["level"] for f in self.fac if f["kind"] == "R")
        self.hid = [f for f in self.fac if f["kind"] == "h"]
        y2 = Fr(self.dot(self.y3, self.y3), 9 * D * D)
        self.kY = 2 * y2
        self.kX = self.kY - self.kR  # Y = T3R + X, orthogonal; k = 2 |vector|^2 for a charge normalised as Q = p.y
        assert self.y6(self.R) == 6

    def decompose(self):
        """Highest weights of the whole group from states grouped by everything that commutes with it."""
        simple = [s for f in self.fac for s in f["simple"]]
        grp = defaultdict(Counter)
        for c in self.states:
            odd = None if c["odd"] is None else tuple(abs(x) for x in c["odd"][22:28])
            grp[c["g"], c["r"], c["pr"], odd][c["q"]] += 1
        full = defaultdict(list)
        for c in self.states:
            full[c["g"], c["r"], c["pr"], c["q"]].append(c["odd"])
        high = np.array([sum(self.lab(x, s) for s in simple) for x in simple])
        assert (high > 0).all()
        self.mult, self.comp = [], []
        rho = sum((np.array(r) for r in self.roots if all(True for _ in [0]) and self.positive(r, simple)), np.zeros(22, np.int64))
        for (g, r, pr, _), cnt in sorted(grp.items(), key=str):
            cnt = Counter(cnt)
            while cnt:
                q = max(cnt, key=lambda q: (self.dot(q, rho), q))
                n, q0 = cnt[q], np.array(q)
                wt = self.weights(q0, simple)
                for x, k in wt.items():
                    cnt[x] -= n * k
                    assert cnt[x] >= 0, "not a representation"
                    if not cnt[x]:
                        del cnt[x]
                dyn = [[self.lab(q0, s) for s in f["simple"]] for f in self.fac]
                for _ in range(n):
                    self.mult.append({"id": len(self.mult), "g": g, "r": r, "pr": pr, "q": q, "dyn": dyn, "dim": sum(wt.values())})
                    self.components(self.mult[-1], wt, full)

    def positive(self, r, simple):
        g = np.array([[self.dot(x, y) for y in simple] for x in simple], float)
        c = np.linalg.solve(g, [float(self.dot(r, y)) for y in simple])
        return c.min() > -1e-6

    def weights(self, q0, simple):
        """All weights with multiplicity (Freudenthal is not needed: SU(2) strings, and SU(3) irreps by peeling)."""
        out = Counter({tuple(q0.tolist()): 1})
        for f in self.fac:
            new = Counter()
            s = f["simple"]
            for q, k in out.items():
                lab = [self.lab(np.array(q0), x) for x in s]
                for d, m in lowering(lab).items():
                    new[tuple((np.array(q) - sum(c * x for c, x in zip(d, s, strict=True))).tolist())] += k * m
            out = new
        return out

    def components(self, m, wt, full):
        l1, l2 = m["dyn"][0]
        t = m["dyn"][1][0]
        for q in wt:
            x = np.array(q)
            if self.lab(x, self.a) != l1 or self.lab(x, self.b) != l2 or self.lab(x, self.w) != t:
                continue
            assert wt[q] == 1
            y = self.y6(x)
            tr = self.lab(x, self.R)
            p = 6 * x - 2 * (2 * l1 + l2) * self.a - 2 * (l1 + 2 * l2) * self.b - 3 * t * self.w
            typ = (l1, l2, t, y)
            low = tuple((x - (l1 + l2) * (self.a + self.b) - t * self.w).tolist())  # the opposite colour and weak weight
            self.comp.append({"id": len(self.comp), "m": m["id"], "g": m["g"], "type": typ, "name": NAMES.get(typ, str(typ)), "T3R2": tr, "X6": y - 3 * tr,
                              "hid": tuple(self.lab(x, s) for f in self.hid for s in f["simple"]), "p": tuple(p.tolist()), "q": q,
                              "rB": tuple(int(2 * (z - D // 2) * 3 // D) for z in m["r"][1:]), "r": m["r"], "pr": m["pr"], "odd": full[m["g"], m["r"], m["pr"], q], "oddlow": full[m["g"], m["r"], m["pr"], low]})  # fmt: skip

    # ---------------------------------------------------------------- checks
    def anomaly(self):
        """Green-Schwarz: sum_n (x.q)(y.q)(z.q) = c sym(t.x (y.z)) with one constant c, t = sum q, for a basis of the Cartan."""
        q = np.array([c["q"] for c in self.states], dtype=object)
        b = [v for v in le.hnf([np.array(x) for x in {c["q"] for c in self.states}])]
        assert len(b) == self.rank
        x = q @ self.gl.astype(object) @ np.array(b, dtype=object).T
        g = np.array(b, dtype=object) @ self.gl.astype(object) @ np.array(b, dtype=object).T
        t = x.sum(0)
        ratios, r = set(), len(b)
        for i in range(r):
            for j in range(i, r):
                xx = x[:, i] * x[:, j]
                for k in range(j, r):
                    lhs, rhs = int((xx * x[:, k]).sum()), int(t[i] * g[j, k] + t[j] * g[i, k] + t[k] * g[i, j])
                    if rhs == 0:
                        assert lhs == 0, "anomaly"
                    else:
                        ratios.add(Fr(lhs, rhs))
        return ratios

    def table(self):
        c = Counter()
        for m in self.mult:
            y = self.y6(m["q"])
            c[tuple(m["dyn"][0]), m["dyn"][1][0], m["dyn"][2][0], y - 3 * m["dyn"][2][0], tuple(z for d in m["dyn"][3:] for z in d)] += 1
        return c


def lowering(lab):
    """{(k_1, ..): multiplicity}: simple roots subtracted from the highest weight, SU(2) or SU(3)."""
    if len(lab) == 1:
        return {(k,): 1 for k in range(lab[0] + 1)}
    p, q = lab
    out = Counter()
    for a in range(q, p + q + 1):
        for b in range(q + 1):
            for c in range(b, a + 1):
                w = (c, a + b - c, p + 2 * q - a - b)
                m1, m2 = w[0] - w[1], w[1] - w[2]
                d1, d2 = p - m1, q - m2
                out[(2 * d1 + d2) // 3, (d1 + 2 * d2) // 3] += 1
    return out


if __name__ == "__main__":
    for name in sys.argv[1:] or CHOICE:
        m = Model(name)
        print("==", name, "rank", m.rank, "roots", len(m.roots), "multiplets", len(m.mult), "components", len(m.comp))
        print("factors (kind, rank, level, 6Y of simple roots)", [(f["kind"], len(f["simple"]), str(f["level"]), [m.y6(s) for s in f["simple"]]) for f in m.fac])
        print("levels: colour", Fr(2 * D * D, m.dot(m.a, m.a)), "weak", Fr(2 * D * D, m.dot(m.w, m.w)), "Y", m.kY, "R", m.kR, "X", m.kX)
        t = np.array([s["q"] for s in m.states]).sum(0)
        print("anomaly ratios", {str(x) for x in m.anomaly()}, "over D^2; Tr Y", m.y6(t), "Tr R", m.dot(t, m.R), "|T|^2", Fr(m.dot(t, t), D * D))
        print("components by type", dict(Counter(c["name"] for c in m.comp)))
        for k, n in sorted(m.table().items()):
            if k[0] != (0, 0) or k[1] or k[2] or k[3]:
                print("  colour", k[0], "2T", k[1], "2T_R", k[2], "6X", k[3], "hidden", k[4], "x", n)
        print("  pure singlets of all four", sum(n for k, n in m.table().items() if not (k[0] != (0, 0) or k[1] or k[2] or k[3])))
