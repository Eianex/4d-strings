"""Model P has no minimum of V with n <= 0 at leading order: weighted trace bound (as R6083).

n = n0 + sum_q m(q) C(alpha.q) and H = sum_q m(q) S(alpha.q) q x q over the massless 5D charges.
Where H >= 0, Tr(W H) >= 0 with W = lambda gives, for every lambda >= 0,
    n >= n0 - sum_q |m(q)| max_a |C(a) - lambda q^2 S(a)|,
and the Standard Model roots are kept at alpha.q = 0 or 1. The numbers m(q) depend on the chamber of
the reflection group of K = U + E6; all the chambers and all the places of the Standard Model roots
are listed. Then every face (set of simple roots with a positive definite span) is a kind of point.
Run (10 min, 4 GB, 2 GB on disk): PYTHONPATH=src:agents/opus-5.5-high/scripts python
    .../e6_model_p_bound.py DIR     with DIR as in e6_model_p_energy.py
"""

import itertools
import math
import sys
import time
from pathlib import Path

import e6_susy_boundary as sb
import numpy as np
from e6_model_p_energy import build
from e6_no_scale_points import series

A = np.linspace(0, 1, 1001)
S, C = series(A, 3), series(A, 5)
GRID = np.linspace(0, 8, 1601)
LOW = np.array([(C - x * S).min() for x in GRID])
PHI = np.array([np.abs(C - x * S).max() for x in GRID])
SM = 4 * 6 + 6 * 2                                      # sum of |m| over the Standard Model roots


def phi(x):
    """Loss per |m| when the sign of m is not known."""
    return np.interp(x, GRID, PHI)


def loss(x):
    """The same for m > 0."""
    return -np.interp(x, GRID, LOW)


def chambers(b, folder):
    """Signs of the numbers m over the 768 classes in every chamber; walls between chambers."""
    m = (b.m + b.m4).astype(np.int8)
    ids, sign, table, i = {np.abs(m).tobytes(): 0}, [m], [], 0
    while i < len(sign):
        row = []
        for p in b.perm:
            s = sign[i][p]
            k = np.abs(s).tobytes()
            if k not in ids:
                ids[k] = len(sign)
                sign.append(s)
            row.append(ids[k])
        table.append(row)
        i += 1
    np.save(folder / "model_p_sign.npy", np.array(sign))
    return np.array(table, np.int64)


def places(b, table):
    """All (chamber, colour, colour, weak) reached from the actual one: integer codes."""
    back = [np.argsort(p) for p in b.perm]
    x, y, w = b.label(b.sm)
    now = np.array([(min(x, y) * 768 + max(x, y)) * 768 + w], np.int64)
    seen = now.copy()
    while len(now):
        new = []
        c, x, y, w = now // 768**3, now // 768**2 % 768, now // 768 % 768, now % 768
        for i in range(8):
            u, v = back[i][x], back[i][y]
            new.append(((table[c, i] * 768 + np.minimum(u, v)) * 768 + np.maximum(u, v)) * 768
                       + back[i][w])
        e = np.unique(np.concatenate(new))
        del new
        k = np.searchsorted(seen, e)
        k[k == len(seen)] = 0
        now = e[seen[k] != e]
        seen = np.sort(np.concatenate([seen, now]), kind="stable")
    return seen


class Faces:
    def __init__(self, folder):
        b = self.b = build(folder)
        f = Path(folder) / "model_p_places.npy"
        if not f.exists():
            np.save(f, places(b, chambers(b, Path(folder))))
        self.sign = np.load(Path(folder) / "model_p_sign.npy", mmap_mode="r")
        code = np.load(f)
        self.cid = code // 768**3
        self.at = [code // 768**2 % 768, code // 768 % 768, code % 768]
        print("chambers", len(self.sign), "with a place of the Standard Model", len(code),
              flush=True)

    def patterns(self, face):
        """(chambers whose Standard Model roots lie in the face, half of the roots and weights)"""
        q, norm, _ = sb.roots_of(self.b, face)
        half = np.array([tuple(v) > tuple(-v) for v in q])
        q, norm = q[half], norm[half]
        lab, inside = self.b.label(q), np.zeros(768, bool)
        inside[lab[norm > 1.9]] = True
        return np.unique(self.cid[inside[self.at[0]] & inside[self.at[1]] & inside[self.at[2]]]), \
            lab, norm

    def sums(self, cs, lab, norm):
        """sum |m| over the vectors with q^2 = 2 (without the Standard Model) and q^2 = 4/3."""
        two, third = [], []
        for i in range(0, len(cs), 100000):
            m = np.abs(np.asarray(self.sign[cs[i:i + 100000]])[:, lab]).astype(np.int32)
            two.append(2 * m[:, norm > 1.9].sum(1) - SM)
            third.append(2 * m[:, norm < 1.9].sum(1))
        return np.concatenate(two), np.concatenate(third)

    def base(self, lam, two, third):
        return (self.b.neutral + SM * (1 - 2 * lam) - phi(2 * lam) * two
                - phi(4 * lam / 3) * third)

    def all(self):
        out = {}
        for size in range(3, 8):
            for face in itertools.combinations(range(8), size):
                if np.linalg.eigvalsh(self.b.cartan[np.ix_(face, face)])[0] < 1e-9:
                    continue
                cs, lab, norm = self.patterns(face)
                if not len(cs):
                    continue
                two, third = self.sums(cs, lab, norm)
                b = np.max([self.base(x, two, third) for x in np.linspace(.4, .8, 41)], 0)
                out[face] = float(b.min()), bool(third.any())
        return out

    def four_in_span(self, face):
        """Labels of the vectors with q^2 = 4 in the span of the face, up to sign."""
        c = self.b.cartan
        ci = np.linalg.inv(c[np.ix_(face, face)])
        v = sb.vm.short(ci, 4 + 1e-6) @ ci @ c[list(face)]
        v = np.round(v[abs(v - np.round(v)).max(1) < 1e-6]).astype(int)
        v = v[abs(np.einsum("ni,ij,nj->n", v, self.b.ci, v) - 4) < 1e-6]
        return self.b.label(np.array([x for x in v if tuple(x) > tuple(-x)], int).reshape(-1, 8))

    def outside(self, face):
        """Bound if up to size - (pairs in the span) more pairs with q^2 = 4 are massless."""
        cs, lab, norm = self.patterns(face)
        two, third = self.sums(cs, lab, norm)
        l4, r, best = self.four_in_span(face), len(face), np.full(len(cs), -np.inf)
        s4 = (np.concatenate([(np.asarray(self.sign[cs[i:i + 100000]])[:, l4] != 0).sum(1)
                              for i in range(0, len(cs), 100000)]) if len(l4) else 0 * two)
        for x in np.linspace(.3, .9, 121):
            w = self.base(x, two, third) - 4 * loss(4 * x) * s4
            best = np.maximum(best, w if r == 7 else w - (7 - s4) * 4 * phi(1.)
                              - 4 * max(0, x - .25) * 4 * (r - s4))
        return float(best.min()), int(s4.max())

    def edge(self, face):
        """A face of dimension 6 moves along an edge: every vector with q^2 = 4 that crosses it."""
        b, ci, rest = self.b, self.b.ci, [i for i in range(8) if i not in face]
        ends, cand = np.zeros((2, 8)), set()
        ends[0, rest[0]] = ends[1, rest[1]] = 1
        for s in np.r_[np.geomspace(1e-4, .05, 40), np.linspace(.01, .999, 100)]:
            t = (1 - s) * ends[0] + s * ends[1]
            n = t @ ci @ t
            if n > -1e-9:
                continue
            t = t / math.sqrt(-n)
            v = np.round(sb.vm.short(ci + 2 * np.outer(ci @ t, ci @ t), 6.)).astype(int)
            v = v[abs(np.einsum("ni,ij,nj->n", v, ci, v) - 4) < 1e-6]
            y = v @ ci @ ends.T
            cand |= {tuple(x) for x in v[y[:, 0] * y[:, 1] < -1e-9].tolist()}
        cs, lab, norm = self.patterns(face)
        two, third = self.sums(cs, lab, norm)
        v = np.array(sorted(cand))
        hit = np.asarray(self.sign[cs])[:, b.label(v)] != 0 if len(v) else np.zeros((1, 1), bool)
        assert np.abs(np.asarray(self.sign[cs])[:, b.label(v)]).max(initial=0) <= 6
        best = np.max([self.base(x, two, third) for x in np.linspace(.3, .9, 121)], 0)
        return len(cand), hit, float(best.min())


def main():
    start, s = time.time(), Faces(sys.argv[1])
    out = s.all()
    print("faces", len(out), "lowest bound on n", min(out.values()), "with q^2 = 2 only",
          min(v for v, third in out.values() if not third), round(time.time() - start), "s")
    for face, (_, third) in out.items():
        if third:
            print(face, "with q^2 = 4: bound, pairs in the span", s.outside(face), flush=True)
    n, hit, low = s.edge((0, 1, 3, 4, 5, 6))
    print("edge (0, 1, 3, 4, 5, 6): vectors with q^2 = 4 that cross it", n,
          "bound without them", low)
    m4 = s.b.m4 != 0
    print("   of a class with m(q) != 0 at q^2 = 4:", bool(hit.any()), "| classes", int(m4.sum()))


if __name__ == "__main__":
    main()
