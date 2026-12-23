"""Model S5 and its two companions (orbit 5 with a gauge shift, R6089): fields with all labels.

`fields`  left-handed chiral fields of the quotient of orbit 5 by e(p.delta), as the orbifold of the
          neighbour lattice Gamma_delta by theta alone, with the twist written as a shift on the
          right as well (e6_orbit5_labels). Every state gets its 14 charges, sector theta^a e(delta)^b,
          H-momentum r and right-moving momentum p (A2 + D4). The charges must equal those of the
          Hamiltonian enumeration of e6_susy_shifts.
"""

import itertools
import json
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_charge_rule as cr
import e6_orbit5_labels as lab
import e6_orbit_spectra as es
import e6_orbit_toral as et
import e6_susy_shifts as ss
import numpy as np
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, milp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25

CASES = {"S5": (ss.THREE, -1), "S5b": ((0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1), -1),
         "S5c": ((2, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1), 1)}


def frac(x):
    x = sp.Rational(x)
    return Fr(int(x.p), int(x.q))


def hamiltonian(st, rep, s):
    """Counter of (a, b, 6 q, 6 r) of the left-handed fermions, r without the spacetime part."""
    if st.model is None:
        st.model = ss.Susy(st.orb, rep, s)
    m, out = st.model, Counter()
    m.s, m.delta, m.seen = s, np.array(rep, float) / 2 @ m.ib, Counter()
    for a, b in itertools.product(range(4), (0, 1)):
        for (q, r), n in m.states(a, b).items():
            if abs(r[0]) == 3 and (a in (1, 2) or r[0] > 0):
                e = 1 if r[0] > 0 else -1
                out[a, b, tuple(e * int(x) for x in q), tuple(e * int(x) for x in r[1:])] += n
    return out


def fields(path):
    """{case: [dict(a, b, q, r, p, h2, h4, n)]}: q = 6 x charge, r bosonic H-momentum."""
    st = ss.Start(path)
    m = es.model(json.loads(es.DATA.read_text())[5])
    rest, shift, ang = et.toralise(m)
    old = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
    new, h = lab.toralise_right(m, rest, shift)
    assert rest == st.orb.A and [frac(x) for x in sp.Matrix([old.h]) + shift] == list(st.orb.h)
    tot = sp.Matrix([old.h]) + h
    frames = []
    for kind, at, _ in lab.BLOCKS:
        sim = lab.coxeter(m, kind, at)[0]
        frames.append((at, sim, m.gn[at, at], lab.rho_vector(kind, sim)))
    out = {}
    for name, (rep, s) in CASES.items():
        ham = hamiltonian(st, rep, s)
        weights = Counter()
        for (a, b, q, _), n in ham.items():
            weights[a, b, q] += n
        gauge = Counter({k: n for k, n in ham.items() if len({x > 0 for x in k[3]}) == 1
                         and k[0] == 0})
        p, _, _, odd = ss.neighbour(st.orb, rep)
        act = p * new * p.inv()
        c = odd * sum((new**k for k in range(6)), sp.zeros(28)) / 6
        form = m.form
        for w, sh in enumerate((tot, tot + c)):
            orb = fa.Orbifold(6, p * old.gram_l * p.T, p * old.gram_r * p.T, act, [0] * 28, ang, [],
                              old.v)
            orb.h = [frac(t) for t in sh * p.inv()]
            up = sp.Matrix(orb.I.G.tolist()).inv() * orb.I.basis * p * m.coords
            down = up * form * (st.orb.I.basis * m.coords).T
            rows, seen = [], Counter()
            for k in range(6):
                for (q, r, _), n in orb.sector(k).items():
                    if r[0] != -lab.HALF:
                        continue
                    q = sp.Matrix([[sp.Rational(t.numerator, t.denominator) for t in q]])
                    left = tuple(int(6 * x) for x in q * down)
                    seen[k, left] += n
                    if r[1:] == (-lab.HALF,) * 3:
                        continue
                    pr = (q * up)[:, 24:]
                    rows.append({"a": k, "q": left, "r": tuple(t - lab.HALF for t in r[1:]), "n": n,
                                 "p": tuple(frac((pr[:, at] * g * x.T)[0]) for at, sim, g, _ in frames
                                            for x in sim),
                                 "h": tuple(frac((pr[:, at] * g * rho.T)[0])
                                            for at, _, g, rho in frames)})
            for conj in (1, -1):
                # sectors k and 6 - k may be exchanged between the two conventions
                mine = Counter()
                for (k, q), n in seen.items():
                    mine[tuple(conj * x for x in q)] += n
                ref = Counter()
                for (_, _, q), n in weights.items():
                    ref[q] += n
                print(name, "shift h" + " + c" * w, "sign", conj, sum(seen.values()),
                      sum((mine - ref).values()), sum((ref - mine).values()),
                      Counter({k: sum(n for (j, _), n in seen.items() if j == k) for k in range(6)}),
                      flush=True)
                if mine == ref:
                    out[name] = {"rows": rows, "sign": conj, "ham": ham, "gauginos": gauge}
    return out



# ------------------------------------------------------------------ one point of the moduli space

class Field:
    def __init__(self, model, y, n):
        self.a, self.q, self.n, self.b = y["a"], y["q"], n, y["b"]
        x = lab.labels({"p": y["p"], "r": y["r"], "height": y["h"], "k": y["a"]})
        self.p, self.r = y["p"], y["r"]
        # discrete labels: A2 class (3), D4 classes (2, 2), R3 (3), R6 (6)
        self.d = tuple(int(x[k] * m) % m for k, m in (("A2 class", 3), ("D4 class, v", 2),
                                                      ("D4 class, s", 2), ("R3", 3), ("R6", 6)))
        self.key = (self.a, self.q, self.r, self.d)
        self.colour, self.t3, self.y = model.kind(self.q)
        self.zero = not any(self.q)

    neutral = property(lambda self: self.colour == (0, 0) and not self.t3 and not self.y)


class Point:
    """Fields of one case, at the rational point or at a generic one that keeps colour and weak."""

    def __init__(self, st, name, data, generic=None):
        from collections import defaultdict as dd
        rep, self.s = CASES[name]
        self.st, self.name, d = st, name, np.array(rep) % 2
        ham = data["ham"]
        ferm = Counter()
        for (_, _, q, _), n in ham.items():
            ferm[q] += n
        self.rules = [r for r in st.rules(d) if ss.broken(st, r[2], d) and good(st, ferm, r)]
        self.rule = f, c, _, root = self.rules[0]
        gi = st.gi
        self.t3 = gi @ root
        self.y6 = 6 * (f - st.colour_part(f, c) - self.t3)
        self.simple = [2 * gi @ s for s in st.simple[c]]
        sect = {(a, q): b for (a, b, q, _) in ham}
        use = ham if generic is None else generic
        left, gaug, self.trace = Counter(), Counter(), Counter()
        for (a, _, q, r), n in use.items():
            self.trace[q] += n
            if a == 0 and len({x > 0 for x in r}) == 1:
                gaug[q] += n
            else:
                left[a, q, tuple(-Fr(x, 6) - Fr(1, 2) for x in r)] += n
        self.gauginos, rows = gaug, dd(list)
        for y in data["rows"]:
            a = 2 if y["a"] == 4 else y["a"]
            y["b"] = sect[a, y["q"]]
            rows[a, y["q"], y["r"]].append(y)
        self.fields = []
        for k, ys in rows.items():
            n = left.pop(k, 0)
            full = sum(y["n"] for y in ys)
            assert n in (0, full) or k[0] == 0 or len(ys) == 1
            for y in ys:
                m = min(n, y["n"]) if n != full else y["n"]
                n, full = n - m, full - y["n"]
                if m:
                    self.fields.append(Field(self, y, m))
        assert not +left, +left
        self.T = [sum(q[i] * n for q, n in self.trace.items()) for i in range(14)]    # 6 Tr q

    def kind(self, q):
        q = np.array(q, float) / 6
        c = tuple(int(round(q @ s)) for s in self.simple)
        return c, int(round(2 * q @ self.t3)), int(round(q @ self.y6))

    def content(self):
        ferm = Counter()
        for x in self.fields:
            ferm[x.q] += x.n
        return self.st.content(ferm, self.rule)[0]


def good(st, ferm, rule):
    """Three families with the orientation in which Q = (3, 2)_{1/6} is net."""
    x, tr = st.content(ferm, rule)
    return tr == 0 and cr.families(x) == 3 and (1, 0, 1, 1) in cr.net(x)


# ------------------------------------------------------------------ selection rules

class Rules:
    """Fewest vevs that complete a product of fields to an allowed term of W.

    Rows: 14 charges; a mod 6; b mod 2; sum r1, sum r2 = -1 - steps (steps >= 0); A2 class, the two
    D4 classes, R3 and R6. The neutral plane-3 moduli carry only R6 = 3 and r3 = -1 and are on
    (moduli = True): they are not counted. Terms that live in an N = 2 or N = 4 subsector (no theta
    field, and not both theta^2 and theta^3 fields) exist only at degree 3 (cubic = exact sum of the
    right momenta). Necessary conditions, not coefficients."""

    MOD = (6, 2, 3, 2, 2, 3, 6)

    def __init__(self, on, cap=12, moduli=True, cost=None):
        """cost: {field key: order of its vev}, 1 by default."""
        self.on = list({x.key: x for x in on}.values())
        self.cost = np.array([(cost or {}).get(x.key, 1) for x in self.on], float)
        self.cap, self.moduli, self.memo = cap, moduli, {}
        self.n = n = len(self.on)
        k = len(self.MOD)
        a = np.zeros((14 + 2 + k, n + 2 + k + 1))
        for j, x in enumerate(self.on):
            a[:, j] = self.vector(x)
        a[14, n] = a[15, n + 1] = 6
        for i, m in enumerate(self.MOD):
            a[16 + i, n + 2 + i] = -m
        a[16 + k - 1, -1] = 3
        self.a = a
        self.kinds = np.array([[x.a == 1, x.a in (2, 4), x.a == 3] for x in self.on],
                              float).reshape(n, 3)
        self.by = defaultdict(list)
        for x in self.on:
            self.by[x.q].append(x)

    @staticmethod
    def vector(x):
        return [*x.q, int(6 * x.r[0]), int(6 * x.r[1]), x.a, x.b, *x.d]

    def cubic(self, off):
        """Smallest cost of the vevs that complete ``off`` to an exact cubic term, or None."""
        if len(off) == 3:
            return 0 if any_cubic(off) else None
        if len(off) == 2:
            q = tuple(-a - b for a, b in zip(off[0].q, off[1].q, strict=True))
            got = [self.price(x) for x in self.by.get(q, ()) if any_cubic([*off, x])]
        else:
            got = [self.price(x) + c for x in self.on if (c := self.cubic([*off, x])) is not None]
        return min(got, default=None)

    def price(self, x):
        return self.cost[next(i for i, y in enumerate(self.on) if y is x)]

    def order(self, *off):
        key = tuple(sorted(str(x.key) for x in off))
        if key in self.memo:
            return self.memo[key]
        self.last = None
        out = self.cubic(list(off)) if len(off) <= 3 else None
        out = None if out is None else round(out)
        base = np.zeros(self.a.shape[0])
        for x in off:
            base += self.vector(x)
        target = np.zeros_like(base)
        target[14] = target[15] = -6
        target[-2], target[-1] = 1, 4
        k, n = len(self.MOD), self.n
        have = [any(x.a == 1 for x in off), any(x.a in (2, 4) for x in off),
                any(x.a == 3 for x in off)]
        cases = [[]] if have[0] or have[1] and have[2] else [[0], [i for i in (1, 2) if not have[i]]]
        for need in cases:
            cons = [LinearConstraint(self.a, target - base, target - base)]
            size = max(0, 3 - len(off))
            cons.append(LinearConstraint(np.r_[np.ones(n), np.zeros(k + 2), float(self.moduli)][
                None], size, np.inf))
            for i in need:
                cons.append(LinearConstraint(np.r_[self.kinds[:, i], np.zeros(k + 3)][None], 1,
                                             np.inf))
            s = milp(np.r_[self.cost, np.zeros(k + 3)], constraints=cons,
                     integrality=np.ones(n + k + 3), bounds=Bounds(
                         np.r_[np.zeros(n + 2), np.full(k, -99), 0],
                         np.r_[np.full(n, self.cap), 99, 99, np.full(k, 99), int(self.moduli)]))
            if s.x is not None and (out is None or round(s.fun) < out):
                out = round(s.fun)
                self.last = [(self.on[i], round(s.x[i])) for i in range(n) if s.x[i] > .5]
        self.memo[key] = out
        return out


def any_cubic(off):
    """Exact cubic rule: every sum is conserved without picture changes."""
    return (all(sum(c) == 0 for c in zip(*(x.q for x in off), strict=True))
            and all(sum(c) == 0 for c in zip(*(x.p for x in off), strict=True))
            and all(sum(c) == -1 for c in zip(*(x.r for x in off), strict=True))
            and sum(x.a for x in off) % 6 == 0 and sum(x.b for x in off) % 2 == 0)


if __name__ == "__main__":
    if sys.argv[1] == "--fields":
        Path(sys.argv[3]).write_bytes(pickle.dumps(fields(sys.argv[2])))
