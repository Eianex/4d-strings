"""Exact massless spectrum, multiplets and allowed cubic couplings of the Z3 x Z3 cycle strings.

Used by four_planes_cycle_scan.py (the whole list) and four_planes_best.py (the chosen string).
Fermions of helicity +1 are listed; their antiparticles have helicity -1.  Turns add up to zero, so
there is one supersymmetry in this class and each multiplet has a scalar partner.
"""

from collections import Counter

import four_planes_cycle as cy
import numpy as np
from four_planes_engine import A2, E6, e

D = 108  # charges are integers in units of 1/108 of a root
METRIC = np.zeros((10, 10))
METRIC[:6, :6], METRIC[6:8, 6:8], METRIC[8:, 8:] = E6 / 3, A2, A2
GENERIC = np.array(
    [1, 0.6180339, 0.4142135, 0.7320508, 0.2360679, 0.3166247, 0.8541, 0.1231, 0.6457, 0.0988]
)
ZERO = (0.0,) * 10
NAMES = {(6, 72): "E6", (7, 126): "E7", (8, 240): "E8"}


def torsion(model, tab, tor):
    eps, orbit, bad = cy.phases(model, tab)
    assert bad < 1e-6
    return {k: v * (1 if orbit[k] == 0 else e(tor[orbit[k] - 1] / 72)) for k, v in eps.items()}


def fermions(model, eps):
    return {(g, hand): cy.full(g, eps, model, hand) for g in cy.G for hand in (1, -1)}


def gauge(model):
    """Gauge bosons: the invariant left states of the sector without twist."""
    out = {}
    for h in cy.G:
        k, c = cy.massless((0, 0), h, model, 1, cartan=True)
        c = c / (1 + sum(e(cy.turn(h, p)) for p in range(3))) / 9
        for key, v in zip(map(tuple, np.round(k, 5) + 0.0), c, strict=True):
            out[key] = out.get(key, 0) + v
    out = {k: v for k, v in out.items() if abs(v) > 1e-6}
    assert all(abs(v - round(v.real)) < 1e-6 and v.real > 0 for v in out.values())
    return {k: round(v.real) for k, v in out.items()}


def whole(k):
    x = np.array(k) * D
    r = np.round(x).astype(int)
    assert abs(x - r).max() < 0.01, k
    return tuple(int(v) for v in r)


class Algebra:
    def __init__(self, bosons):
        roots = np.array([whole(k) for k in bosons if any(k)])
        self.neutral = bosons[ZERO]
        self.positive = pos = roots[roots @ METRIC @ GENERIC > 0]
        sums = {tuple(a + b) for a in pos for b in pos}
        s = np.array([p for p in pos if tuple(p) not in sums])
        gram = s @ METRIC @ s.T
        self.cartan = np.round(2 * gram / np.diag(gram)).astype(int)
        left, self.blocks = set(range(len(s))), []
        while left:
            stack, block = [left.pop()], []
            while stack:
                x = stack.pop()
                block.append(x)
                for y in [y for y in left if self.cartan[x, y]]:
                    left.discard(y)
                    stack.append(y)
            self.blocks.append(sorted(block))
        self.simple = s
        self.rho = pos.sum(0) / 2
        self.parts, self.names = [], []
        for b in self.blocks:
            r = len(b)
            part = np.array([p for p in pos if np.linalg.matrix_rank(np.vstack([s[b], p])) == r])
            n = 2 * len(part)
            level = round(2 * D * D / (s[b[0]] @ METRIC @ s[b[0]]))
            name = (
                NAMES.get((r, n))
                or ({r * (r + 1): f"SU({r + 1})", 2 * r * (r - 1): f"SO({2 * r})"}[n])
            )
            self.parts.append(part)
            self.names.append(f"{name}_{level}")
        # charges orthogonal to every root
        self.free = np.eye(10) - s.T @ np.linalg.solve(gram, s @ METRIC)

    def dims(self, lam):
        out = []
        for part in self.parts:
            rho = part.sum(0) / 2
            out.append(
                round(
                    np.prod([(np.array(lam) + rho) @ METRIC @ a / (rho @ METRIC @ a) for a in part])
                )
            )
        return tuple(out)

    def multiplets(self, charges):
        """[(labels, dimensions, free charges, number)] with the denominator formula of Weyl."""
        g = METRIC @ self.rho
        d = {whole(k): v for k, v in charges.items()}
        d = {k: v for k, v in d.items() if np.dot(k, g) > -1e-6}
        for a in self.positive:
            n = dict(d)
            for k, v in d.items():
                t = tuple(int(x) for x in np.array(k) - a)
                if np.dot(t, g) > -1e-6:
                    n[t] = n.get(t, 0) - v
            d = {k: v for k, v in n.items() if v}
        out = []
        norms = np.diag(self.simple @ METRIC @ self.simple.T)
        for k, v in d.items():
            lab = np.round(2 * (np.array(k) @ METRIC @ self.simple.T) / norms).astype(int)
            if (lab >= 0).all():
                assert v > 0, (k, v)
                labels = tuple(tuple(int(lab[x]) for x in b) for b in self.blocks)
                free = tuple(float(x) for x in np.round(self.free @ np.array(k) / D, 4) + 0.0)
                out.append((labels, self.dims(k), free, v))
        return sorted(out, key=lambda x: (-np.prod(x[1]), x[0], x[2]))


def spectrum(model, tab, tor):
    """(algebra, {sector: multiplets of helicity +1})."""
    r = fermions(model, torsion(model, tab, tor))
    bosons = gauge(model)
    alg = Algebra(bosons)
    out = {}
    for g in cy.G:
        m = Counter(r[g, 1])
        back = Counter(
            {tuple(np.round(-np.array(k), 5) + 0.0): v for k, v in r[cy.inv(g), -1].items()}
        )
        assert m == back  # antiparticles
        if g == (0, 0):
            m.subtract(bosons)
        out[g] = alg.multiplets({k: v for k, v in m.items() if v})
    return alg, out


def untwisted(model, alg):
    """Multiplets of the sector without twist, one list for each internal plane."""
    out = []
    for p in range(3):
        d = {}
        for h in cy.G:
            k, c = cy.massless((0, 0), h, model, 1, cartan=True)
            zero = 1 + sum(e(cy.turn(h, q)) for q in range(3))
            for key, v in zip(
                map(tuple, np.round(k, 5) + 0.0), c / zero * e(cy.turn(h, p)) / 9, strict=True
            ):
                d[key] = d.get(key, 0) + v
        d = {k: round(v.real) for k, v in d.items() if abs(v) > 1e-6}
        out.append(alg.multiplets(d))
    return out


def fields(model, alg, sectors):
    """Chiral multiplets: (sector, H in thirds, labels, dimensions, free charges, number)."""
    out = []
    for p, m in enumerate(untwisted(model, alg)):
        turn = tuple(3 * (q == p) for q in range(3))
        out += [((0, 0), turn, *x) for x in m]
    assert sum(x[-1] for x in out) == sum(x[-1] for x in sectors[0, 0])
    for g, m in sectors.items():
        if g != (0, 0):
            turn = tuple(round(3 * (-cy.turn(g, p) % 1)) for p in range(3))
            out += [(g, turn, *x) for x in m]
    return out


def cubic(fs, singlet):
    """Triples allowed by the group, by the turns of the right planes (sum of H = (1, 1, 1)) and
    by the free charges; singlet(labels1, labels2, labels3) decides the non-abelian part."""
    out = []
    for a in range(len(fs)):
        for b in range(a, len(fs)):
            for c in range(b, len(fs)):
                x = fs[a], fs[b], fs[c]
                if cy.mul(cy.mul(x[0][0], x[1][0]), x[2][0]) != (0, 0):
                    continue
                if any(sum(f[1][p] for f in x) != 3 for p in range(3)):
                    continue
                if np.abs(sum(np.array(f[4]) for f in x)).max() > 1e-3:
                    continue
                if singlet(*(f[2] for f in x)):
                    out.append((a, b, c))
    return out


class Invariants:
    """Number of singlets in a product of three multiplets given by their labels."""

    def __init__(self, alg):
        self.c = [alg.cartan[np.ix_(b, b)] for b in alg.blocks]
        self.roots = []
        for b, part in zip(alg.blocks, alg.parts, strict=True):
            s = alg.simple[b]
            lab = 2 * (part @ METRIC @ s.T) / np.diag(s @ METRIC @ s.T)
            self.roots.append([tuple(int(x) for x in r) for r in np.round(lab)])
        self.known = {}

    def weights(self, i, lam):
        """Weights with multiplicity, by the recursion of Freudenthal."""
        if (i, lam) in self.known:
            return self.known[i, lam]
        c = self.c[i]
        g = np.linalg.inv(c)
        rho = np.ones(len(c))
        top = (np.array(lam) + rho) @ g @ (np.array(lam) + rho)
        out, level = {lam: 1}, [lam]
        while level:
            below, level = {tuple(int(x) for x in np.array(w) - r) for w in level for r in c}, []
            for w in sorted(below):
                total = 0
                for r in self.roots[i]:
                    u = tuple(a + b for a, b in zip(w, r, strict=True))
                    while u in out:
                        total += 2 * out[u] * (np.array(u) @ g @ np.array(r))
                        u = tuple(a + b for a, b in zip(u, r, strict=True))
                gap = top - (np.array(w) + rho) @ g @ (np.array(w) + rho)
                n = round(total / gap) if gap > 1e-9 else 0
                if n:
                    out[w] = n
                    level.append(w)
        self.known[i, lam] = out
        return out

    def count(self, i, a, b, c):
        cartan = self.c[i]
        height = np.linalg.inv(cartan) @ np.ones(len(cartan))
        low = min(self.weights(i, c), key=lambda w: float(np.array(w) @ height))
        target, n = tuple(-x for x in low), 0
        for w, m in self.weights(i, a).items():
            v, sign = np.array(b) + np.array(w) + 1, 1
            while v.min() < 0:
                j = int(np.argmin(v))
                v, sign = v - v[j] * cartan[j], -sign
            if v.min() > 0 and tuple(int(x) - 1 for x in v) == target:
                n += sign * m
        return n

    def __call__(self, a, b, c):
        return all(self.count(i, a[i], b[i], c[i]) > 0 for i in range(len(self.c)))
