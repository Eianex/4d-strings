# ruff: noqa: E501
"""Reading of the order-N models of a2_11_shifts.py (task a2-11-build).

Gauge algebra from the massless vectors (roots = their charges, level 2 / norm), all left-handed
fermions (sectors a > N/2 by CPT), decomposition by highest weights, chiral part, anomalies.
Representations are written by Dynkin labels per simple factor, U(1) charges apart.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE STORE.pkl [...]
"""

import itertools
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2_11_build as ab
import numpy as np
import sympy as sp

HALF = Fr(1, 2)


class Reader:
    """Charges are the pairings with a basis of I (dual coordinates); inner product Ginv."""

    def __init__(self, res):
        self.res = res
        ib = sp.Matrix(res["I"])
        gl = sp.diag(*([ab.A2] * 11), sp.zeros(6, 6))
        gi = (ib * gl * ib.T).inv()
        self.gi = [[Fr(int(x.p), int(x.q)) for x in row] for row in gi.tolist()]
        # Dynkin labels under the three diagonal SU(3) (for naming the factors)
        self.n = res.get("N", 6)
        self.left = {}  # sector -> {(charge, r): number} of helicity +1/2 fermions
        self.vec = Counter()
        for a, st in res["spec"].items():
            for (ch, r, _), k in st.items():
                if r[0] == 1:
                    self.vec[ch] += k
                    if self.n > 6 and 0 < a < self.n // 2:
                        self.vec[tuple(-x for x in ch)] += k
                if r[0] == HALF:
                    d = self.left.setdefault(a, Counter())
                    d[ch, r] += k
                if r[0] == -HALF and self.n > 6 and 0 < a < self.n // 2:
                    d = self.left.setdefault(self.n - a, Counter())
                    d[tuple(-x for x in ch), tuple(-x for x in r)] += k
        self.roots = [q for q in self.vec if any(q)]
        self.rank = self.vec[(0,) * 6] if (0,) * 6 in self.vec else sum(k for q, k in self.vec.items() if not any(q))
        self.simple()

    def ip(self, p, q):
        return sum(p[i] * self.gi[i][j] * q[j] for i in range(6) for j in range(6) if p[i] and q[j])

    def simple(self):
        gen = [Fr(x) for x in (100003, 10007, 1009, 101, 11, 1)]
        pos = [r for r in self.roots if sum(a * b for a, b in zip(gen, r, strict=True)) > 0]
        ps = set(pos)
        sim = [r for r in pos if not any(tuple(a - b for a, b in zip(r, s, strict=True)) in ps for s in pos)]
        comps, todo = [], list(sim)
        while todo:
            c = [todo.pop()]
            grow = True
            while grow:
                grow = False
                for s in list(todo):
                    if any(self.ip(s, x) for x in c):
                        c.append(s)
                        todo.remove(s)
                        grow = True
            comps.append(sorted(c))
        self.factors = []
        for c in sorted(comps, key=lambda c: (-len(c), 2 / self.ip(c[0], c[0]))):
            n_roots = sum(1 for r in self.roots if any(self.ip(r, s) for s in c))
            lev = 2 / max(self.ip(s, s) for s in c)
            assert n_roots == len(c) * (len(c) + 1), "a factor that is not SU(n)"
            if len(c) > 2:
                c = self.chain(c)
            self.factors.append((c, lev))
        self.sim = [s for c, _ in self.factors for s in c]
        # U(1) directions: orthogonal to the roots
        m = sp.Matrix([[sum(s[i] * self.gi[i][j] for i in range(6)) for j in range(6)] for s in self.sim]) if self.sim else sp.zeros(1, 6)
        self.u1 = [[Fr(int(x.p), int(x.q)) for x in v / max(abs(y) for y in v)] for v in m.nullspace()]

    def chain(self, c):
        ends = [s for s in c if sum(1 for t in c if t != s and self.ip(s, t)) == 1]
        out = [ends[0]]
        while len(out) < len(c):
            out.append(next(t for t in c if t not in out and self.ip(out[-1], t)))
        return out

    def name(self):
        g = [f"SU({len(c) + 1})_{lev}" for c, lev in self.factors]
        return " x ".join(g) + f" x U(1)^{self.rank - len(self.sim)} (rank {self.rank}, {sum(self.vec.values())} vectors)"

    def weight(self, q):
        """(Dynkin labels, U(1) charges)."""
        lab = tuple(2 * self.ip(q, s) / self.ip(s, s) for s in self.sim)
        assert all(x.denominator == 1 for x in lab), lab
        return tuple(int(x) for x in lab), tuple(self.ip(q, u) for u in self.u1)

    def decompose(self, cont):
        """Counter charge -> number  ->  Counter (highest weight labels, U(1)) -> number."""
        left, out = Counter({q: k for q, k in cont.items() if k}), Counter()
        height = {q: sum(self.weight(q)[0]) for q in left}
        # rho-height: pairing with the sum of the positive coroots
        rho = self.rho()
        height = {q: self.ip(q, rho) for q in left}
        while left:
            top = max(left, key=lambda q: (height[q], q))
            k = left[top]
            lab, u = self.weight(top)
            assert k > 0 and all(x >= 0 for x in lab), (lab, k)
            out[lab, u] += k
            for q, m in self.freudenthal(top, lab).items():
                left[q] -= k * m
                assert left[q] >= 0, (lab, u)
                if not left[q]:
                    del left[q]
        return out

    def rho(self):
        if not self.sim:
            return (Fr(0),) * 6
        out = [Fr(0)] * 6
        ps = self.positive()
        for r in ps:
            out = [a + Fr(b) / 2 * (2 / self.ip(r, r)) for a, b in zip(out, r, strict=True)]
        return tuple(out)

    def positive(self):
        """Positive roots generated by the simple ones (type A: connected sums of a chain)."""
        out = []
        for c, _ in self.factors:
            for i in range(len(c)):
                for j in range(i, len(c)):
                    out.append(tuple(sum(s[k] for s in c[i : j + 1]) for k in range(6)))
        return out

    def freudenthal(self, top, lab):
        """Weights of the irreducible representation: product of SU(n) characters by Gelfand-Tsetlin."""
        parts, at = [], 0
        for c, _ in self.factors:
            parts.append(self.gt(lab[at : at + len(c)]))
            at += len(c)
        out = Counter()
        for combo in itertools.product(*[p.items() for p in parts]):
            q, m, at = list(top), 1, 0
            for (low, k), (c, _) in zip(combo, self.factors, strict=True):
                m *= k
                for n_s, s in zip(low, c, strict=True):
                    q = [a - n_s * b for a, b in zip(q, s, strict=True)]
            out[tuple(q)] += m
        return out

    @staticmethod
    def gt(lab):
        """{(n_1, ..): multiplicity}: weights top - sum n_i alpha_i of SU(n)."""
        n = len(lab) + 1
        row = tuple(sum(lab[i:]) for i in range(n))
        out = Counter()

        def go(row, sums):
            if len(row) == 1:
                sums = [*sums, row[0]]
                s = sums[::-1]  # partial sums of the content
                tops = [sum(lam[:i]) for i in range(1, n)]
                out[tuple(t - x for t, x in zip(tops, s[: n - 1], strict=True))] += 1
                return
            for nx in itertools.product(*[range(row[i + 1], row[i] + 1) for i in range(len(row) - 1)]):
                go(nx, [*sums, sum(row)])

        lam = row
        go(row, [])
        return out


def show(lab, factors):
    at, d = 0, []
    for c, _ in factors:
        x = lab[at : at + len(c)]
        at += len(c)
        dim = Fr(1)
        for i in range(len(x)):
            for j in range(i, len(x)):
                dim *= Fr(sum(x[i : j + 1]) + j - i + 1, j - i + 1)
        bar = tuple(x) < tuple(reversed(x))
        d.append(f"{dim}{'b' if bar else ''}")
    return "(" + ",".join(d) + ")"


def report(f):
    res = pickle.loads(open(f, "rb").read())
    rd = Reader(res)
    print("=====", res["right"], "N", rd.n, "v", res.get("v"), "|", rd.name())
    print("closure", res["closure"], "below zero", {a: dict(x) for a, x in res["below"].items() if x} if isinstance(res["below"], dict) else res["below"])
    tot, allf, susy = Counter(), Counter(), 0
    vtw = ab.RIGHTS[res["right"]][2]
    for a in sorted(rd.left):
        by = defaultdict(Counter)
        for (ch, r), k in rd.left[a].items():
            by[r][ch] += k
            allf[ch] += k
        for r, c in by.items():
            gaug = a == 0 and sum(Fr(x) * Fr(y) for x, y in zip(r, vtw, strict=True)).denominator == 1
            dec = rd.decompose(c)
            susy += gaug
            print(f"  sector {a} {'gaugino ' if gaug else ''}", " + ".join(f"{k} {show(w, rd.factors)}{'' if not u else '[' + ' '.join(str(x) for x in u) + ']'}" for (w, u), k in sorted(dec.items(), reverse=True)))
            tot += dec
    # chiral part
    conj = {}
    for w, u in tot:
        at, x = 0, []
        for c, _ in rd.factors:
            x += list(reversed(w[at : at + len(c)]))
            at += len(c)
        conj[w, u] = (tuple(x), tuple(-y for y in u))
    net = {k: n - tot.get(conj[k], 0) for k, n in tot.items()}
    net = {k: n for k, n in net.items() if n > 0}
    print("  supersymmetries N =", susy, "| left-handed fermions", sum(allf.values()), "| net chiral part:",
          " + ".join(f"{n} {show(w, rd.factors)}{'' if not u else '[' + ' '.join(str(x) for x in u) + ']'}" for (w, u), n in sorted(net.items(), reverse=True)) or "none")
    anomalies(rd, allf)
    return rd, tot, net


def anomalies(rd, allf):
    """Cubic tensor and trace in the Cartan basis; zero, or one anomalous U(1) with the Green-Schwarz form
    A(x, x, x) = c (d.x) (x.x) for the inner product of the left lattice (all levels included)."""
    qs = [np.array([float(x) for x in q]) for q in allf]
    ns = list(allf.values())
    cub = sum(n * np.einsum("i,j,k->ijk", q, q, q) for q, n in zip(qs, ns, strict=True))
    lin = sum(n * q for q, n in zip(qs, ns, strict=True))
    if np.abs(cub).max() < 1e-9 and np.abs(lin).max() < 1e-9:
        print("  anomalies: cubic tensor and gravitational trace vanish")
        return
    # cub_ijk = c (l_i G_jk + l_j G_ik + l_k G_ij) with G the Gram matrix of I (dual of gi)
    g = np.linalg.inv(np.array([[float(x) for x in row] for row in rd.gi]))
    gs = np.einsum("i,jk->ijk", lin, g)
    gs = gs + gs.transpose(1, 0, 2) + gs.transpose(1, 2, 0)
    c = float((cub * gs).sum() / (gs * gs).sum()) if np.abs(lin).max() > 1e-9 else 0.0
    dev = np.abs(cub - c * gs).max()
    print(f"  anomalies: trace {lin.round(6).tolist()}, cubic = c x Green-Schwarz form with c = {c:.6f}, deviation {dev:.1e}, largest entry {np.abs(cub).max():.3g}")


if __name__ == "__main__":
    for f in sys.argv[1:]:
        report(f)
