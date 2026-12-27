# ruff: noqa: E501
"""Reading of the order-N models of a2_11_shifts.py (task a2-11-build).

Gauge algebra from the massless vectors (roots = their charges, level 2 / norm), all left-handed
fermions (sectors a > N/2 by CPT), decomposition by highest weights, chiral part, anomalies.
Representations are written by Dynkin labels per simple factor, U(1) charges apart.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE STORE.pkl [...]
"""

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
        gl = res.get("gl") or sp.diag(*([ab.A2] * 11), sp.zeros(6, 6))
        self.r = ib.rows
        gi = (ib * gl * ib.T).inv()
        self.gi = [[Fr(int(x.p), int(x.q)) for x in row] for row in gi.tolist()]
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
        self.rank = self.vec[(0,) * self.r] if (0,) * self.r in self.vec else sum(k for q, k in self.vec.items() if not any(q))
        try:
            self.simple()
        except AssertionError:
            self.factors = None  # the vectors seen on I are the roots of a larger group, folded

    def ip(self, p, q):
        return sum(p[i] * self.gi[i][j] * q[j] for i in range(self.r) for j in range(self.r) if p[i] and q[j])

    def simple(self):
        gen = [Fr(7) ** (12 - i) + i * i + 1 for i in range(self.r)]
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
        self.factors, self.names, self._dims = [], [], {}
        self.pos = pos
        for c in sorted(comps, key=lambda c: (-len(c), 2 / self.ip(c[0], c[0]))):
            sub = [r for r in self.roots if any(self.ip(r, s) for s in c)]
            assert all(self.vec[r] == 1 for r in sub) and not any(tuple(2 * x for x in r) in self.vec for r in sub)
            lev, name = 2 / max(self.ip(s, s) for s in c), kind(len(c), Counter(self.ip(r, r) for r in sub))
            if name.startswith("SU") and len(c) > 2:
                c = self.chain(c)
            elif len(c) == 2 or not name.startswith("SU"):
                c = sorted(c, key=lambda s: (self.ip(s, s), s))
            self.factors.append((c, lev))
            self.names.append(name)
        self.sim = [s for c, _ in self.factors for s in c]
        # U(1) directions: orthogonal to the roots
        m = sp.Matrix([[sum(s[i] * self.gi[i][j] for i in range(self.r)) for j in range(self.r)] for s in self.sim]) if self.sim else sp.zeros(1, self.r)
        self.u1 = [[Fr(int(x.p), int(x.q)) for x in v / max(abs(y) for y in v)] for v in m.nullspace()]

    def chain(self, c):
        ends = [s for s in c if sum(1 for t in c if t != s and self.ip(s, t)) == 1]
        out = [ends[0]]
        while len(out) < len(c):
            out.append(next(t for t in c if t not in out and self.ip(out[-1], t)))
        return out

    def name(self):
        g = [f"{nm}_{lev}" for nm, (_, lev) in zip(self.names, self.factors, strict=True)]
        return " x ".join(g) + f" x U(1)^{self.rank - len(self.sim)} (rank {self.rank}, {sum(self.vec.values())} vectors)"

    def weight(self, q):
        """(Dynkin labels, U(1) charges)."""
        lab = tuple(2 * self.ip(q, s) / self.ip(s, s) for s in self.sim)
        assert all(x.denominator == 1 for x in lab), lab
        return tuple(int(x) for x in lab), tuple(self.ip(q, u) for u in self.u1)

    def decompose(self, cont):
        """Counter charge -> number  ->  Counter (highest weight labels, U(1)) -> number."""
        left, out = Counter({q: k for q, k in cont.items() if k}), Counter()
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
        return tuple(sum((r[i] for r in self.pos), Fr(0)) / 2 for i in range(self.r))

    def freudenthal(self, top, lab):
        """Weights of the irreducible representation with highest weight top: Freudenthal's recursion."""
        key = tuple(lab)
        if key not in self._dims:
            rho, z = self.rho(), (0,) * len(self.sim)
            sims = self.sim

            def vecof(n):
                return tuple(t - sum(k * s[i] for k, s in zip(n, sims, strict=True)) for i, t in enumerate(top))

            def norm(q):
                x = tuple(a + b for a, b in zip(q, rho, strict=True))
                return self.ip(x, x)

            posn = [self.expand(r) for r in self.pos]
            mult, layer, n0 = {z: 1}, {z}, norm(top)
            while layer:
                nxt = set()
                for n in {tuple(a + (i == j) for j, a in enumerate(m)) for m in layer for i in range(len(sims))}:
                    q = vecof(n)
                    den = n0 - norm(q)
                    if den <= 0:
                        continue
                    tot = Fr(0)
                    for r, e in zip(self.pos, posn, strict=True):
                        k = 1
                        while True:
                            up = tuple(a - k * b for a, b in zip(n, e, strict=True))
                            if min(up) < 0:
                                break
                            if up in mult:
                                w = tuple(a + k * b for a, b in zip(q, r, strict=True))
                                tot += self.ip(w, r) * mult[up]
                            k += 1
                    m = 2 * tot / den
                    assert m.denominator == 1
                    if m:
                        mult[n] = int(m)
                        nxt.add(n)
                layer = nxt
            self._dims[key] = mult
        out = Counter()
        for n, m in self._dims[key].items():
            out[tuple(t - sum(k * s[i] for k, s in zip(n, self.sim, strict=True)) for i, t in enumerate(top))] = m
        return out

    def expand(self, r):
        """Coefficients of a positive root on the simple roots."""
        if not hasattr(self, "_solve"):
            m = sp.Matrix([list(s) for s in self.sim])
            self._solve = (m.T * 1), (m * m.T).inv() * m
        x = self._solve[1] * sp.Matrix(list(r))
        assert self._solve[0] * x == sp.Matrix(list(r)) and all(y.is_integer and y >= 0 for y in x)
        return tuple(int(y) for y in x)


def kind(rank, norms):
    """Name of a simple root system from its rank and the numbers of roots by norm."""
    n = sum(norms.values())
    if len(norms) == 1:
        if n == rank * (rank + 1):
            return f"SU({rank + 1})"
        return {(4, 24): "SO(8)", (5, 40): "SO(10)", (6, 60): "SO(12)", (6, 72): "E6"}.get((rank, n), f"?{rank},{n}")
    short, long = norms[min(norms)], norms[max(norms)]
    ratio = max(norms) / min(norms)
    if ratio == 3:
        return "G2"
    if rank == 4 and short == long == 24:
        return "F4"
    if long == 2 * rank and short == 2 * rank * (rank - 1):
        return f"Sp({2 * rank})"
    if short == 2 * rank and long == 2 * rank * (rank - 1):
        return f"SO({2 * rank + 1})"
    return f"?{rank},{dict(norms)}"


def show(lab, rd):
    """Dimensions by factor (b: the conjugate for SU(n) and E6) with the labels of non-SU(n) factors."""
    at, d = 0, []
    for (c, _), nm in zip(rd.factors, rd.names, strict=True):
        x = lab[at : at + len(c)]
        ps = [e for r in rd.pos for e in [rd.expand(r)] if any(e[at : at + len(c)])]
        num, den = Fr(1), Fr(1)
        for e in ps:
            e = e[at : at + len(c)]
            num *= sum((l1 + 1) * k * rd.ip(s, s) for l1, k, s in zip(x, e, c, strict=True))
            den *= sum(k * rd.ip(s, s) for k, s in zip(e, c, strict=True))
        bar = nm.startswith("SU") and tuple(x) < tuple(reversed(x))
        d.append(f"{num / den}{'b' if bar else ''}")
        at += len(c)
    return "(" + ",".join(d) + ")"


def report(f):
    res = pickle.loads(open(f, "rb").read())
    rd = Reader(res)
    print("=====", res["right"], "N", rd.n, "v", res.get("v"), "|", rd.name() if rd.factors is not None else "folded roots")
    print("closure", res["closure"], "below zero", {a: dict(x) for a, x in res["below"].items() if x} if isinstance(res["below"], dict) else res["below"])
    if rd.factors is None:
        return folded(rd, res)
    tot, allf, susy = Counter(), Counter(), 0
    vtw = ab.RIGHTS[res["right"]][2]
    # g^6 is a purely left shift when N > 6: the sectors a, a + 6, .. form representations together
    for a in range(6):
        by = defaultdict(Counter)
        for b in range(a, rd.n, 6):
            for (ch, r), k in rd.left.get(b, {}).items():
                by[r][ch] += k
                allf[ch] += k
        for r, c in by.items():
            gaug = a == 0 and sum(Fr(x) * Fr(y) for x, y in zip(r, vtw, strict=True)).denominator == 1
            dec = rd.decompose(c)
            susy += gaug
            print(f"  sector {a}{'' if rd.n == 6 else ' mod 6'} {'gaugino ' if gaug else ''}", " + ".join(f"{k} {show(w, rd)}{'' if not u else '[' + ' '.join(str(x) for x in u) + ']'}" for (w, u), k in sorted(dec.items(), reverse=True)))
            tot += dec
    # chiral part
    conj = {}
    for w, u in tot:
        at, x = 0, []
        for (c, _), nm in zip(rd.factors, rd.names, strict=True):
            y = w[at : at + len(c)]
            x += list(reversed(y)) if nm.startswith("SU") else list(y)
            assert not nm.startswith(("E6", "SO(10)", "?")), "conjugation not implemented"
            at += len(c)
        conj[w, u] = (tuple(x), tuple(-y for y in u))
    net = {k: n - tot.get(conj[k], 0) for k, n in tot.items()}
    net = {k: n for k, n in net.items() if n > 0}
    print("  supersymmetries N =", susy, "| left-handed fermions", sum(allf.values()), "| net chiral part:",
          " + ".join(f"{n} {show(w, rd)}{'' if not u else '[' + ' '.join(str(x) for x in u) + ']'}" for (w, u), n in sorted(net.items(), reverse=True)) or "none")
    anomalies(rd, allf)
    return rd, tot, net


def folded(rd, res):
    """Charges on I only: vectors by orthogonal component and norm, chiral part, anomalies."""
    comps, todo = [], set(rd.roots)
    while todo:
        c, new = set(), {todo.pop()}
        while new:
            x = new.pop()
            c.add(x)
            near = {y for y in todo if rd.ip(x, y)}
            todo -= near
            new |= near
        comps.append(c)
    print("  vectors", sum(rd.vec.values()), "of which neutral", rd.rank)
    for c in comps:
        q = Counter()
        for x in c:
            q[str(rd.ip(x, x)), rd.vec[x]] += 1
        print("   component of rank", np.linalg.matrix_rank(np.array([[float(y) for y in x] for x in c])),
              "{(norm, multiplicity): number of charges} =", dict(q), "vectors", sum(rd.vec[x] for x in c))
    vtw = ab.RIGHTS[res["right"]][2]
    allf, susy = Counter(), 0
    for a, st in sorted(rd.left.items()):
        c = Counter()
        for (ch, r), k in st.items():
            c[ch] += k
            if a == 0 and not any(ch) and sum(Fr(x) * Fr(y) for x, y in zip(r, vtw, strict=True)).denominator == 1:
                susy = 1
        allf += c
        print("  sector", a, "left-handed", sum(c.values()), "net", sum(max(0, k - c.get(tuple(-x for x in q), 0)) for q, k in c.items()))
    chi = sum(max(0, k - allf.get(tuple(-x for x in q), 0)) for q, k in allf.items())
    print("  gauginos in the untwisted sector:", bool(susy), "| left-handed fermions", sum(allf.values()), "| net chiral (charges on I)", chi)
    anomalies(rd, allf)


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
