"""Cubic scalar couplings and hidden moduli of the frozen models (h = sigma (-1)^F e(p.delta)).

Before the projection by theta the sector h is a unitary representation of the algebra g^h of the
h-even left currents J_b (`Currents`), b = charges in the 14 h-even Cartan directions. The untwisted
charged scalars are phi^(b, i) = J_b x (right direction i) with the theta phase of b cancelled by
the plane i (phase 1/6, 1/3, 1/2 for i = 1, 2, 3). The scalars chi of h have p_L^2 = p_R^2 = 1 and
the ground state of the 8 directions inverted by sigma. The zero mode of J_b gives
    V_3 = (4/alpha') sum phi^(b, i) p_R^i chi(p_L + b)^* T_b chi(p_L) + c.c.,   |T_b|^2 = b^2/2,
because theta-invariant states add their images with equal phases. Nothing cancels: (b, p_L,
orbit of p_R) fixes the term. This is the formula of e6_tree_stability.py with a root in place of
a Cartan current.

`moduli`   J_1 = (J_b + J_-b)/sqrt 2 with theta phase 1/2, times a direction of the plane 3, is an
           exactly marginal operator, even under theta and h. r = number of strongly orthogonal b
           with this phase = rank of the symmetric space; the model has 2 r such moduli. The torus
           moduli are the same operators with J in the Cartan algebra.
           For each root b of level 2, J_b(theta = 1) and J_b(theta = -1) have opposite h, so b is
           either a gauge boson or a scalar of the plane 3: r = 0 needs all these roots unbroken.
`Region`   min (alpha' m^2/2) of the candidates of h and theta^2 h after a boost of those moduli.
           g^h conjugates J_1 into the Cartan current of b: the boost acts on the same lattice.

`rule_count` all the other cubics: necessary rules only. If the three sectors generate a group that
           keeps a supersymmetry (`keeps_susy`), the cubic is zero: the tree amplitude is that of
           the orbifold by this group, and massless scalars have no cubic potential there.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts \\
python .../e6_frozen_cubic.py ORB.pkl [--region] [--orbit0 ORB0.pkl]
--orbit0: the same for the models of ../data/e6_frozen_design.json.
"""

import argparse
import itertools
import json
import pickle
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
from scipy.linalg import expm
from verify_610_hamiltonian import e, short
from verify_frozen_hamiltonian import DATA, FrozenModel

from strings4d.front_a3 import _lll

PLANE = {1: 1, 5: 1, 2: 2, 4: 2, 3: 3}


def charge(m, p):
    return np.round(6 * p @ m.g @ m.ib.T).astype(int)


class Currents:
    """h-even roots b: {6 charges: (theta phase in sixths, h-even part of a momentum)}."""

    def __init__(self, m, gi):
        self.m, self.gi = m, gi
        p, l2, _ = m.momenta_of((0, 0), np.zeros(28), 2., 0.)
        p = p[abs(l2 - 2) < 1e-6]
        flat = abs(p @ m.nproj).max(1) < 1e-6
        p = p[~flat | (np.real(e(p @ m.g @ m.delta)) > 0)]
        ph = np.round(6 * (p @ m.g @ m.h)).astype(int) % 6                 # u = theta on them
        self.roots = {tuple(map(int, q)): (int(t), x - x @ m.nproj)
                      for q, t, x in zip(charge(m, p), ph, p, strict=True)}
        p, l2, r2 = m.momenta_of((1, 0), m.delta, 1., 1.)
        p = p[(abs(l2 - 1) < 1e-6) & (abs(r2 - 1) < 1e-6)]
        rot = [np.linalg.matrix_power(m.act, k) for k in range(6)]
        self.norm = np.zeros((len(p), 4))
        for i, f in ((1, 1), (2, 2), (3, 3)):
            x = p @ sum(a * np.cos(np.pi * f * k / 3) for k, a in enumerate(rot))
            x = x / (3 if i < 3 else 6)
            self.norm[:, i] = np.einsum("ni,ij,nj->n", x, m.gr, x)
        # chi in plane 3 only: fixed by u^2, which must act as +1
        keep = self.norm[:, 1] + self.norm[:, 2] > 1e-6
        t = m.dual(2, 0, p[~keep], np.zeros(4))
        keep[np.flatnonzero(~keep)] = abs(t - 1) < 1e-5
        self.chi = defaultdict(dict)                       # {charge: {orbit of p_R: norms}}
        for x, n, q in zip(p[keep], self.norm[keep], charge(m, p[keep]), strict=True):
            orbit = min(tuple(np.round(x @ a @ m.gr, 5) + 0.) for a in rot)
            self.chi[tuple(map(int, q))][orbit] = n

    def ip(self, a, b):
        return float(np.array(a) @ self.gi @ np.array(b)) / 36

    def cubics(self):
        """[(b, plane, charge of chi, charge of chi', largest alpha' |m^2| for a canonical
        real field of size 1)]. A complex phi (planes 1, 2) is (J_1 y_1 + J_2 y_2)/sqrt 2."""
        out = []
        for b, (t, _) in self.roots.items():
            if t == 0:
                continue
            for x, orbits in self.chi.items():
                y = tuple(i + j for i, j in zip(x, b, strict=True))
                for o, n in orbits.items():
                    if o in self.chi.get(y, {}) and n[PLANE[t]] > 1e-6:
                        amp = 4 * np.sqrt(n[PLANE[t]] * self.ip(b, b) / 2)
                        amp /= 2 if t != 3 else 2**.5
                        out.append((b, PLANE[t], x, y, float(amp)))
        return out

    def moduli(self):
        """All the largest sets of strongly orthogonal roots with theta phase 1/2."""
        half = [b for b, (t, _) in self.roots.items() if t == 3 and b > tuple(-i for i in b)]
        for n in range(len(half), 0, -1):
            sets = [c for c in itertools.combinations(half, n)
                    if all(abs(self.ip(a, b)) < 1e-6 for a, b in itertools.combinations(c, 2))]
            if sets:
                return sets
        return [()]


class Region:
    def __init__(self, cur, roots):
        self.m = m = cur.m
        x = [cur.roots[b][1] for b in roots]
        minus = sum((-1) ** k * np.linalg.matrix_power(m.act, k) for k in range(6)) / 6
        val, vec = np.linalg.eigh(minus @ m.gr @ minus.T)
        y = list(vec[:, val > 1e-9].T @ minus)
        self.frame = np.array([a / np.sqrt(a @ m.gl @ a) for a in x]
                              + [a / np.sqrt(a @ m.gr @ a) for a in y])
        self.n = len(x)
        self.sectors = []
        for key, shift, level, top in (((1, 0), m.delta, 0., 1.),
                                       ((1, 2), 2 * m.h + m.delta, 2 / 3, 1 / 3)):
            b = m.fixed_basis[key]
            self.sectors.append((np.linalg.inv(b @ m.g @ b.T) @ b, b, shift, level, top))

    def value(self, eps, margin=.15):
        """min (p_R^2 - top); negative: tachyon. Vectors with p_R = 0 and neutral under the moduli
        are the three candidates of theta^2 h that theta projects out."""
        m, n = self.m, self.n
        k = np.zeros((n + 2, n + 2))
        k[:n, n:] = np.reshape(eps, (n, 2))
        met = np.diag([1.] * n + [-1.] * 2)
        b = np.eye(28) + m.g @ self.frame.T @ met @ (expm(k + k.T) - np.eye(n + 2)) @ self.frame
        gl, gr, best = b @ m.gl @ b.T, b @ m.gr @ b.T, margin
        for dual, basis, shift, level, top in self.sectors:
            u = np.array(_lll(dual @ (gl + gr) @ dual.T).tolist(), float)
            red = u @ dual
            off = shift @ m.g @ basis.T @ np.linalg.inv(u)
            p = short(red @ (gl + gr) @ red.T, off - np.round(off),
                      level + 2 * (top + margin)) @ red
            left, right = (np.einsum("ni,ij,nj->n", p, x, p) for x in (gl, gr))
            ok = abs(left - right - level) < 1e-5
            if top < .5:
                ok &= (right > 1e-6) | (abs(p @ m.g @ self.frame[:n].T).max(1) > 1e-6)
            best = min([best, *(right[ok] - top)])
        return float(best)


def keeps_susy(sectors):
    """Does the group generated by these theta^a h^al keep a supersymmetry? Tree amplitudes only
    know the group generated by the twists of the external states."""
    gens = [(Fr(a, 6) + al, Fr(a, 3), Fr(-a, 2)) for a, al in sectors]
    return any(all(sum(x * y for x, y in zip(sign, g, strict=True)) % 2 == 0 for g in gens)
               for sign in itertools.product((1, -1), repeat=3))


def rule_count(states, keep=None):
    """{sectors theta^a h^al of three massless scalars: number of label triples allowed by the sum
    of the 14 charges, the sectors and the H-momentum with one picture change}: upper bounds."""
    at = defaultdict(set)
    for (a, al), st in states.items():
        for q, r in st:
            if r[0] == 0 and (keep is None or keep(q)):
                for s in (1, -1) if a in (1, 2) else (1,):
                    at[s * a % 6, al].add((tuple(int(s * x) for x in q),
                                           tuple(int(s * x) for x in r)))
    steps = [tuple(6 * s * (i == j) for i in range(4)) for j in (1, 2, 3) for s in (1, -1)]
    keys, out = sorted(at), Counter()
    for a, b in itertools.combinations_with_replacement(keys, 2):
        c = (-a[0] - b[0]) % 6, (a[1] + b[1]) % 2
        if c not in at or c < b:
            continue
        for (qa, ra), (qb, rb) in itertools.product(at[a], at[b]):
            q = tuple(-x - y for x, y in zip(qa, qb, strict=True))
            out[a, b, c] += sum((q, tuple(-x - y - z for x, y, z in zip(ra, rb, t, strict=True)))
                                in at[c] for t in steps)
    return {k: n for k, n in out.items() if n}


def standard(model, gi):
    """charge -> (Dynkin labels of colour, weak, 6 Y)."""
    rows = [np.array(x, float) for x in (*model["colour"], model["weak"])]

    def f(q):
        q = np.array(q) / 6
        return tuple(round(2 * float(q @ gi @ r) / float(r @ gi @ r)) for r in rows) \
            + (round(float(q @ np.array(model["6Y"]))),)
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--region", action="store_true")
    ap.add_argument("--orbit0")
    args = ap.parse_args()
    with open(args.orbit, "rb") as f:
        orb = pickle.load(f)["orb"]
    raw = json.loads(DATA.read_text())
    gi, neutral = np.array(raw["ginv"]), (0, 0, 0, 0)
    if args.orbit0:
        with open(args.orbit0, "rb") as f:
            zero = pickle.load(f)["orb"]
        data = json.loads(DATA.with_name("e6_frozen_design.json").read_text())
        for model in data["models"]:
            m = FrozenModel(zero, [int(x) for x in model["d"]], model["s"])
            cur = Currents(m, np.array(data["ginv"]))
            print("orbit 0", model["d"], "| cubics of h with untwisted scalars", len(cur.cubics()),
                  "| moduli 2 r =", 2 * len(cur.moduli()[0]))
            for k, n in rule_count(m.run()[0]).items():
                print("  rules", k, n, "zero: supersymmetric subgroup" if keeps_susy(k) else "")
    rng = np.random.default_rng(1)
    for name, model in zip("AB", raw["models"], strict=True):
        m = FrozenModel(orb, [int(x) for x in model["d"]])
        cur, sm = Currents(m, gi), standard(model, gi)
        cub = cur.cubics()
        phi = {(b, i) for b, i, *_ in cub}
        print(name, "| h-even roots", len(cur.roots), "| charged untwisted scalar labels",
              sum(t != 0 for t, _ in cur.roots.values()), "| chi", sum(map(len, cur.chi.values())),
              "| labels with a cubic", len(phi), Counter(i for _, i in phi), "| terms", len(cub))
        safe = [x for x in cub if all(sm(q) == neutral for q in (x[0], x[2], x[3]))]
        q = np.array([q for x in safe for q in (x[0], x[2])])
        print("  terms with the three fields neutral under the Standard Model", len(safe),
              "| alpha' |m^2| / phi", Counter((i, round(a, 4)) for _, i, _, _, a in safe),
              "| Cartan directions broken by them", np.linalg.matrix_rank(q))
        print("  phi", sorted({x[0] for x in safe}), "| moduli 2 r =", 2 * len(cur.moduli()[0]))
        half = {b: sm(b) for b, (t, _) in cur.roots.items() if t == 3}
        print("  scalars with theta phase 1/2 (charge: colour, weak, 6Y)", half)
        for k, n in rule_count(m.run()[0]).items():
            print("  rules", k, n, "zero: supersymmetric subgroup" if keeps_susy(k) else "")
        if args.region:
            for b in [b for b in half if half[b] == neutral and b > tuple(-i for i in b)][:1]:
                reg = Region(cur, [b])
                z = rng.normal(size=(200, 2))
                z /= np.linalg.norm(z, axis=1)[:, None]
                near = [reg.value(.02 * x) for x in z[:24]]
                ang = np.linspace(0, 2 * np.pi, 24, endpoint=False)
                ray = np.array([np.cos(ang), np.sin(ang)]).T
                scan = {round(s, 2): round(max(reg.value(s * x) for x in ray), 4)
                        for s in np.arange(.2, 1.7, .2)}
                print("  neutral modulus", b, ": value at 0", reg.value(np.zeros(2)),
                      "| largest of 24 directions at 0.02", max(near), "| best of 24 angles", scan)


if __name__ == "__main__":
    main()
