"""6A classes with exchanged E6 blocks written as shifts of the plain Z6-I class (sixa-exchange).

Reduction. K = A2 fixed by w lies in block 2 (case A) or 3 (case B). On the roots of N ∩ K^perp, w
is the diagram automorphism nu of the plain class (exchange; flip of block 3) times an element of
the Weyl group, so any lift of w is conjugate, by left currents that commute with K and with the
right side, to nu exp(2 pi i H.p). Every w of the list is nu times Coxeter elements of A2's:
    lift of a Coxeter element  ~  shift rho/3;    in an exchanged pair  ~  (rho/6, rho/6).
So H = H0 + h with h in the w-invariant space V_w. `members`: all H with 6H in I (I = N^nu ∩
K^perp, rank 14), modulo I. `main`: their orbits, modulo I* and the lattice symmetries that commute
with nu, among those of the whole plain class with one shift.

Needs e6_z6i_scan.py, e6_z6i_index.py, e6_next_class.py of the branch opus-5.5-high/z6i-class
(ec10fb81) on PYTHONPATH. Run: python FILE OUT.json      (about 2 minutes, 400 MB)
"""

import itertools
import json
import sys
import time
from collections import Counter

import e6_sixa_classes as sc
import e6_z6i_index as zi
import e6_z6i_scan as s
import numpy as np
import sympy as sy
from sympy.matrices.normalforms import smith_normal_decomp

C, G24, EPS = zi.C, s.G24, 1e-6
# name: (case, number of A2 Coxeters in the monodromy of the exchange, those of block 2, of block 3)
CLASSES = {"E1": ("A", 2, "l", "K"), "E2": ("A", 1, "l", "Kp"), "E3A": ("A", 2, "lr", ""),
           "E3B": ("B", 2, "LR", ""), "E4A": ("A", 1, "lr", "p"), "E4B": ("B", 1, "LR", "p")}
R = np.eye(6)
A2 = {"L": (R[0], R[2]), "R": (R[4], R[5]), "K": (R[1], R[3])}


def _perp_pair():
    """The two A2's orthogonal to K, exchanged by the flip."""
    roots = np.array(s.nc.ROOTS, float)
    p = roots[np.abs(roots @ C @ zi.K.T).max(1) < EPS]
    a = p[0]
    comp = p[np.abs(p @ C @ a) > EPS]
    b = next(x for x in comp if abs(a @ C @ x + 1) < EPS)
    assert len(p) == 12 and np.abs(comp @ C @ (a @ zi.FLIP)).max() < EPS
    return a, b


_a, _b = _perp_pair()
A2["l"], A2["r"] = (_a, _b), (_a @ zi.FLIP, _b @ zi.FLIP)


def rho(n):
    return A2[n][0] + A2[n][1]


def setup(name):
    """(case, H0, vectors orthogonal to V_w)."""
    case, m, two, three = CLASSES[name]
    h, kill, z = np.zeros((4, 6)), [], np.zeros(6)
    for n in "LR"[:m]:
        h[0] += rho(n) / 6
        h[1] += rho(n) / 6
        kill += [np.r_[x, x, z, z] for x in A2[n]]
    for n in two:
        h[2] += rho(n) / 3
        kill += [np.r_[z, z, x, z] for x in A2[n]]
    for n in three:
        if n == "K":
            h[3] += rho("K") / 3
            kill += [np.r_[z, z, z, x] for x in A2["K"]]
        else:
            h[3] += (rho("l") + rho("r")) / 6
            kill += [np.r_[z, z, z, x + x @ zi.FLIP] for x in A2["l"]]
    return case, h.ravel(), np.array(kill)


def particular(name, sp):
    """(c0, nb): integer c0 with c0.b/6 in H0 + V_w, and the basis nb of I ∩ V_w (coefficients)."""
    _, h0, kill = setup(name)
    k = np.round(sp.b @ G24 @ kill.T * 3).astype(int)
    nb = sc.null_basis(k)
    assert len(nb) == 6
    _, _, v = smith_normal_decomp(sy.Matrix(nb.tolist()), domain=sy.ZZ)
    v = np.array(v.tolist(), int)
    c = 6 * h0 @ sp.co @ v
    assert np.abs(c[6:] - np.round(c[6:])).max() < EPS, "no lift of order 6"
    c[:6] = 0
    c = np.round(np.round(c) @ np.round(np.linalg.inv(v))).astype(int)
    assert np.abs(c @ sp.b @ G24 @ kill.T - 6 * h0 @ G24 @ kill.T).max() < EPS
    return c, nb


def members(name, sp):
    c, nb = particular(name, sp)
    return (c + np.array(list(itertools.product(range(6), repeat=6))) @ nb) % 6, nb


class Orbits:
    """Orbits of c mod 6 (H = c.b/6): the 3-part along a tree, then the 2-part under stabilisers."""

    def __init__(self, sp):
        self.sp, inv = sp, np.linalg.inv(sp.g)
        rad = next(np.round(3 * x).astype(int) % 3 for x in inv * 256
                   if np.abs(3 * x - np.round(3 * x)).max() < 1e-4 and (np.round(3 * x) % 3).any())
        self.piv = int(np.flatnonzero(rad)[0])
        self.rad = rad * rad[self.piv] % 3
        self.keep = [i for i in range(14) if i != self.piv]
        self.w = np.zeros(14, int)
        self.w[self.keep] = 3 ** np.arange(13)
        self.gens = [g.astype(np.int32) for g in sp.gens]
        self.inv = [np.round(np.linalg.inv(g)).astype(int) for g in sp.gens]
        self.tree()
        rows = []                                              # I* mod I, 2-part, reduced
        for r in np.round(6 * inv).astype(int) % 2:
            for t in rows:
                if r[np.flatnonzero(t)[0]]:
                    r = (r + t) % 2
            if r.any():
                q = np.flatnonzero(r)[0]
                rows = [(t + r) % 2 if t[q] else t for t in rows] + [r]
        self.rows, self.rp = np.array(rows), [int(np.flatnonzero(t)[0]) for t in rows]
        bits = np.array(list(itertools.product((0, 1), repeat=14)))
        self.codes = np.unique(self.two(bits), axis=0)
        self.p2 = 2 ** np.arange(14)
        self.labels = [self.two_orbits(x) for x in self.reps]

    def three(self, x):
        return (x - x[..., self.piv:self.piv + 1] * self.rad) % 3

    def two(self, c):
        return (c + c[..., self.rp] @ self.rows) % 2

    def tree(self):
        n = 3**13
        self.lab, self.par, self.reps = np.full(n, -1, np.int16), np.full(n, -1, np.int8), []

        def vec(i):
            e = np.zeros((len(i), 14), np.int32)
            e[:, self.keep] = (i[:, None] // 3 ** np.arange(13)) % 3
            return e
        p = 0
        while len(nx := np.flatnonzero(self.lab[p:] < 0)):
            p += int(nx[0])
            self.lab[p] = len(self.reps)
            self.reps.append(vec(np.array([p]))[0])
            front = np.array([p])
            while len(front):
                new, e = [], vec(front)
                for k, g in enumerate(self.gens):
                    j = np.unique(self.three(e @ g) @ self.w)
                    j = j[self.lab[j] < 0]
                    self.lab[j], self.par[j] = len(self.reps) - 1, k
                    new.append(j)
                front = np.concatenate(new)

    def two_orbits(self, p, n=300):
        """2-part -> smallest 2-part of its orbit, under random Schreier elements fixing p."""
        rng, st = np.random.default_rng(5), {}
        for _ in range(n):
            g = np.eye(14, dtype=int)
            for j in rng.integers(0, len(self.gens), 25):
                g = g @ self.gens[j]
            x = self.three((p @ g) % 3)
            while (q := self.par[x @ self.w]) >= 0:
                x, g = self.three((x @ self.inv[q]) % 3), g @ self.inv[q]
            assert (self.three((p @ g) % 3) == self.three(p)).all()
            st[(g % 2).tobytes()] = g
        idx = (self.codes @ self.p2).tolist()
        lab, change = {i: i for i in idx}, True
        maps = [(self.two((self.codes @ g) % 2) @ self.p2).tolist() for g in st.values()]
        while change:
            change = False
            for m in maps:
                for a, b in zip(idx, m, strict=True):
                    q = min(lab[a], lab[b])
                    change |= lab[a] != q or lab[b] != q
                    lab[a] = lab[b] = q
        return lab

    def key(self, c):
        c = c.copy()
        i = self.three((-c) % 3) @ self.w
        lab = self.lab[i]
        while len(act := np.flatnonzero((p := self.par[i]) >= 0)):
            for k in np.unique(p[act]):
                m = act[p[act] == k]
                c[m] = (c[m] @ self.inv[k]) % 6
            i = self.three((-c) % 3) @ self.w
        two = self.two(c % 2) @ self.p2
        return [(a, self.labels[a][b]) for a, b in zip(lab.tolist(), two.tolist(), strict=True)]

    def all(self):
        """{key: c} of the whole class with 3 H^2 integer."""
        g, out = np.round(self.sp.g).astype(int), {}
        for a, x in enumerate(self.reps):
            for z in sorted(set(self.labels[a].values())):
                c = (3 * ((z >> np.arange(14)) & 1) + 2 * x) % 6
                if c @ g @ c % 12 == 0:
                    out[a, z] = c.tolist()
        return out


def main(path):
    out, t0 = {}, time.time()
    for case in "AB":
        sp = s.space(case)
        orb, g = Orbits(sp), np.round(sp.g).astype(int)
        reps = orb.all()
        print(case, "classes of one level-matched shift, whole plain class:", len(reps), flush=True)
        out[case] = {"plain": [{"key": k, "c": v} for k, v in reps.items()], "w": {}}
        for name, spec in CLASSES.items():
            if spec[0] != case:
                continue
            c, nb = members(name, sp)
            ok = np.einsum("ni,ij,nj->n", c, g, c) % 12 == 0
            keys = Counter(orb.key(c[ok]))
            assert set(keys) <= set(reps)
            out[case]["w"][name] = [[*k, n] for k, n in sorted(keys.items())]
            print(name, "det I_w", round(np.linalg.det(nb @ g @ nb.T)), "| shifts", len(c),
                  "| matched", int(ok.sum()), "| classes", dict(keys), round(time.time() - t0), "s",
                  flush=True)
    with open(path, "w") as f:
        json.dump(out, f, default=int)


if __name__ == "__main__":
    main(sys.argv[1])
