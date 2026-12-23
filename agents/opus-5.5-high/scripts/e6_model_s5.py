"""Model S5 and its two companions S5b, S5c (orbit 5 with a gauge shift, R6089).

`fields`      left-handed fields of the quotient of orbit 5 by e(p.delta), as the orbifold of the
              neighbour lattice Gamma_delta by theta alone, with the twist written as a shift on
              the right as well (e6_orbit5_labels): 14 charges, sector theta^a e(delta)^b,
              H-momentum r, right-moving momentum p (A2 + D4). The charges must equal those of the
              Hamiltonian enumeration of e6_susy_shifts.
`spectrum_at` the same at generic plane-3 moduli that keep colour and weak, or also a doublet pair
              of theta^2 e(delta), theta^4 e(delta), which has no coloured partner.
`certificate` exact D-flat solution, anomalous U(1) included, with every neutral field on.
`Rules`       selection rules (necessary conditions) as a mixed-integer program.
`Vacuum`      F-terms, masses and proton operators of a vacuum. The one stored in the data file
              (vacuum V of S5c) was found by e6_model_s5_search.py.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE ...
     --fields ORB5.pkl FIELDS.pkl    (8 min; ORB5: setup(5) of e6_no_susy_orbits)
     ORB5.pkl FIELDS.pkl [--save]    (8 min)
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
from e6_model_s import ranks
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp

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
                                 "p": tuple(frac((pr[:, at] * g * x.T)[0]) for at, sim, g, _
                                            in frames for x in sim),
                                 "h": tuple(frac((pr[:, at] * g * rho.T)[0])
                                            for at, _, g, rho in frames)})
            for conj in (1, -1):
                # sectors k and 6 - k may be exchanged between the two conventions
                mine = Counter()
                for (_, q), n in seen.items():
                    mine[tuple(conj * x for x in q)] += n
                ref = Counter()
                for (_, _, q), n in weights.items():
                    ref[q] += n
                print(name, "shift h" + " + c" * w, "sign", conj, sum(seen.values()),
                      sum((mine - ref).values()), sum((ref - mine).values()),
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
        self.gauginos, rows = gaug, defaultdict(list)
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
        even = [i for i in (1, 2) if not have[i]]
        cases = [[]] if have[0] or not even else [[0], even]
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


# ------------------------------------------------------------------ points of the moduli space

def spectrum_at(path, point, case, extra=(), tries=6, seed=1):
    """Hamiltonian spectrum at a generic point of plane 3 that keeps colour, the weak SU(2) and the
    theta^2 e(delta) states with the charges ``extra`` massless (smallest spectrum of a few)."""
    rep, s = CASES[case]
    w = ss.Wilson(path, point.rule)
    m = w.m
    m.s, m.delta, m.seen = s, np.array(rep, float) / 2 @ m.ib, Counter()
    for q in extra:
        p, _, _ = m.momenta(2, 1, -2 * m.el[2], 0.)
        hit = p[(np.round(6 * p @ m.g @ m.ib.T) == np.array(q)).all(1)]
        w.x = sp.Matrix.vstack(w.x, ss.rational(hit[:1]) * w.neg)
        n = ss.independent(w.neg)
        c = n * w.form * sp.Matrix.vstack(ss.independent(w.x), w.w0).T
        d = sp.Matrix.hstack(*c.T.nullspace()).T * n
        w.free = sp.Matrix.vstack(*[d.row(i) * sp.ilcm(*[z.q for z in d.row(i)])
                                    for i in range(d.rows)])
    rng, best = np.random.default_rng(seed), None
    for _ in range(tries):
        co = rng.integers(-2, 3, (2, w.free.rows)).tolist()
        try:
            gr = w.right(w.plane(co, 40))
        except AssertionError:                              # the plane is not negative definite
            continue
        m.gr = np.array(gr.tolist(), float)
        m.gl = np.array((w.form + gr).tolist(), float)
        ham = hamiltonian(w.st, rep, s)
        if best is None or ham.total() < best.total():
            best = ham
    return best


def higgs(point):
    """Charges of a doublet of theta^2 e(delta) (it has no colour partner)."""
    return next(x.q for x in point.fields if x.a == 2 and abs(x.y) == 3 and x.t3 == 1
                and x.colour == (0, 0))


# ------------------------------------------------------------------ point 2: which U(1) survive

def certificate(point):
    """D-flatness with the anomalous U(1): sum n_i q_i = -c Tr q, c > 0 (xi has the sign of Tr q).

    Returns exact integers n_i >= 1 on EVERY charged field neutral under the Standard Model, with
    c >= 1, and the same with c = 0. Then no U(1) is protected by positivity: the unbroken ones are
    those orthogonal to all the charges (rank 10 = 14 - 4 means only Y)."""
    x = list({y.q: y for y in point.fields if y.neutral and not y.zero}.values())
    a, n = np.array([y.q for y in x], float).T, len(x)
    out = {"charged neutral fields": n, "rank": int(np.linalg.matrix_rank(a)),
           "6 Tr q": list(point.T), "6 q": [list(y.q) for y in x]}
    for name, c0 in (("with FI term", 1), ("without FI term", 0)):
        g = int(np.gcd.reduce([t for t in point.T if t] or [1]))
        t = np.array(point.T) // g
        s = milp(np.ones(n + 1), constraints=LinearConstraint(np.c_[a, t], 0, 0),
                 integrality=np.ones(n + 1), bounds=Bounds(np.r_[np.ones(n), c0],
                                                           np.r_[np.full(n, 400), 400 * c0]),
                 options={"time_limit": 60, "mip_rel_gap": .5})
        k = [int(round(v)) for v in s.x]
        assert all(sum(k[i] * x[i].q[j] for i in range(n)) + k[n] * int(t[j]) == 0
                   for j in range(14)) and min(k[:n]) >= 1 and k[n] >= c0
        out[name] = {"largest n": max(k[:n]), "c": Fr(k[n], g), "all on": True, "n": k[:n]}
    return out


def factors(point):
    """[(group, level, role, T of the chiral matter, b = 3 N - T)] of the nonabelian factors."""
    gi, st = point.st.gi, point.st
    un, out = [np.array(q, float) / 6 for q in point.gauginos if any(q)], []
    vis = {"colour": [np.array(x) for x in st.roots[point.rule[1]]],
           "weak": [point.rule[3], -point.rule[3]]}
    while un:
        comp = [un.pop()]
        for r in comp:
            comp += [z for z in un if abs(z @ gi @ r) > 1e-6]
            un = [z for z in un if abs(z @ gi @ r) < 1e-6]
        r = comp[0]
        n2 = r @ gi @ r
        t = sum(x.n * (2 * np.array(x.q) / 6 @ gi @ r / n2) ** 2 for x in point.fields) / 4
        role = next((k for k, v in vis.items() if min(abs(z - r).max() for z in v) < 1e-6),
                    "hidden")
        c2 = {2: 2, 6: 3}[len(comp)]
        out.append((f"SU({c2})", round(2 / n2), role, round(float(t), 6), round(3 * c2 - t, 6)))
    return sorted(out)


def hidden_roots(point):
    vis = [np.array(x) for x in point.st.roots[point.rule[1]]] + [point.rule[3], -point.rule[3]]
    return [r for q in point.gauginos if any(q) for r in [np.array(q, float) / 6]
            if min(abs(r - v).max() for v in vis) > 1e-6]


# ------------------------------------------------------------------ vacua

NO = (0, 0)


def matter(point):
    """({operator: lists of the fields, one weight each}, antitriplet colour weight)."""
    f, st = point.fields, point.st
    one = next(x.colour for x in f if x.y == 1 and x.t3 == 1)
    bar = tuple(-a for a in one)
    w3 = sorted({x.colour for x in f if x.y == -4})
    up3 = [tuple(-a for a in c) for c in w3]
    ab = {}

    def pick(y, t3, colour):
        return [x for x in f if (x.y, x.t3, x.colour) == (y, t3, colour) for _ in range(x.n)]

    def twin(x, c):
        """The same multiplet with another colour weight."""
        def nc(z):
            gi = st.gi
            s = np.array(st.simple[point.rule[1]])
            q = np.array(z.q) / 6
            return tuple(np.round(q - (q @ gi @ s.T) @ np.linalg.inv(s @ gi @ s.T) @ s, 4) + 0.)
        if not ab:
            ab.update({(z.a, z.r, z.d, z.y, z.t3, z.colour, nc(z)): z for z in f})
        return ab[x.a, x.r, x.d, x.y, x.t3, c, nc(x)]
    q, u, d = pick(1, 1, one), pick(-4, 0, bar), pick(2, 0, bar)
    dd, lep, lp = pick(-2, 0, one), pick(-3, -1, NO), pick(-3, 1, NO)
    hu, hm, e = pick(3, 1, NO), pick(3, -1, NO), pick(6, 0, NO)
    groups = {"D d": (dd, d), "Hu L": (hu, lep), "Q u Hu": (q, u, hm), "Q d L": (q, d, lep),
              "L e L": (lp, e, lep), "u d d": ([twin(x, w3[0]) for x in u], *(
                  [twin(x, c) for x in d] for c in w3[1:])),
              "Q Q D": ([twin(x, up3[0]) for x in q], pick(1, -1, up3[1]),
                        [twin(x, up3[2]) for x in dd]),
              "u e D": ([twin(x, w3[0]) for x in u], e, [twin(x, up3[0]) for x in dd]),
              "Q Q Q L": ([twin(x, up3[0]) for x in q], pick(1, -1, up3[1]),
                          [twin(x, up3[2]) for x in q], lep),
              "u u d e": ([twin(x, w3[0]) for x in u], [twin(x, w3[1]) for x in u],
                          [twin(x, w3[2]) for x in d], e)}
    return groups, bar


class Vacuum:
    """Independent charges: the D-terms fix every |v|, and no product of vevs is neutral.

    Counting: every vev is of order 1. A source F_j of order f is absorbed by the shift f - m of a
    field that is off and has a mass term with j of order m < f, one field per source; ``modulus``
    lists the sources absorbed by a plane-3 modulus instead (their lowest term needs an odd number
    of moduli and vanishes on a hyperplane of the moduli space)."""

    def __init__(self, point, on, modulus=()):
        self.p, self.on = point, on
        roots, gi = hidden_roots(point), point.st.gi
        self.neutral = [x for x in {x.key: x for x in point.fields}.values() if x.neutral
                        and not (x.zero and x.a == 0)
                        and all(abs(np.array(x.q) @ gi @ r) < 1e-6 for r in roots)]
        a = sp.Matrix([x.q for x in on])
        assert a.rank() == len(on)
        n = a.T.gauss_jordan_solve(-sp.Matrix(point.T))[0]
        self.norms = [frac(x) for x in n]                         # sum n q = -Tr q
        assert min(self.norms) > 0
        cost, skip, vevs = {x.key: 1 for x in on}, {x.key for x in modulus}, list(on)
        base = set(cost)
        for _ in range(8):
            self.rules = r = Rules(vevs, 30, cost=cost)
            src = [(x, o) for x in self.neutral if x.key not in skip and x.key not in base
                   and (o := r.order(x)) is not None]
            free = [x for x in self.neutral if x.key not in base]
            m = np.array([[z if (z := r.order(x, y)) is not None and z < o else 10**4
                           for y in free] for x, o in src]).reshape(len(src), len(free))
            i, j = linear_sum_assignment(m)
            self.repaired = bool((m[i, j] < 10**4).all())
            self.sources = [(src[a][1], int(m[a, b]), int(src[a][1] - m[a, b]))
                            for a, b in zip(i, j, strict=True)]
            if not self.repaired:
                break
            new = {free[b].key: (src[a][1] - m[a, b], free[b]) for a, b in zip(i, j, strict=True)
                   if cost.get(free[b].key, 99) > src[a][1] - m[a, b]}
            if not new:
                break
            for k, (c, x) in new.items():
                vevs += [] if k in cost else [x]
                cost[k] = int(c)
        self.vevs = vevs

    # ---------------------------------------------- residual symmetry, exact
    def symmetric(self, *off, times=1):
        """True if the product transforms like W^times under the group left by all the rules."""
        target = np.array([0] * 14 + [-6, -6] + [0] * 5 + [1, 4]) * times
        if off:
            target = target - np.sum([Rules.vector(x) for x in off], 0)
        if not hasattr(self, "_h"):
            rows = [list(map(int, Rules.vector(x))) for x in self.vevs]
            rows += [[6 * (i == j) for i in range(23)] for j in (14, 15)]
            rows += [[m * (i == 16 + j) for i in range(23)] for j, m in enumerate(Rules.MOD)]
            rows += [[3 * (i == 22) for i in range(23)]]
            h, _, r = fa._int_row_reduce(rows)
            self._h = h[:r]
        t = [int(x) for x in target]
        for row in self._h:
            i = next(i for i, x in enumerate(row) if x)
            if t[i] % row[i]:
                return False
            k = t[i] // row[i]
            t = [a - k * b for a, b in zip(t, row, strict=True)]
        return not any(t)

    def analyse(self, eps=(.4, .3, .2)):
        r = self.rules
        groups, _ = matter(self.p)
        hu, lep = groups["Hu L"]
        o = {k: np.array([-1 if (z := r.order(*x)) is None else z for x in itertools.product(*g)])
             .reshape([len(x) for x in g]) for k, g in groups.items()}
        out = {"|v|^2, sum n q = -Tr q": self.norms, "W": r.order(),
               "W invariant, W^3 invariant": [self.symmetric(), self.symmetric(times=3)],
               "sources absorbed (order, mass, shift)": self.sources, "repaired": self.repaired,
               "neutral adjoint pairs": r.order(),
               "lowest order": {k: int(x[x >= 0].min()) if (x >= 0).any() else None
                                for k, x in o.items()},
               "ranks": {k: ranks([[None if z < 0 else int(z) for z in y] for y in o[k]])
                         for k in ("D d", "Hu L")},
               "theta^2, theta^4 pair": [[self.symmetric(x, y), r.order(x, y)] for x in hu
                                         if x.a == 2 for y in lep if y.a == 4]}
        rng = np.random.default_rng(7)
        c = {k: rng.uniform(.5, 1.5, x.shape) * rng.choice([-1, 1], x.shape) for k, x in o.items()}
        for t in eps:
            m = {k: np.where(o[k] >= 0, c[k] * t ** np.maximum(o[k], 0.), 0) for k in o}
            x, y = np.linalg.svd(m["D d"]), np.linalg.svd(m["Hu L"])
            i, j = (x[1] > 1e-13).sum(), (y[1] > 1e-13).sum()
            ld, ll, lh = x[2][i:], y[2][j:], y[0][:, j:].T
            udd = np.einsum("uab,ia,jb->uij", m["u d d"], ld, ld)
            down = np.einsum("qdl,id,al->aqi", m["Q d L"], ld, ll)
            char = np.einsum("lem,al,bm->abe", m["L e L"], ll, ll)
            char = char - char.transpose(1, 0, 2)
            k = int(np.argmax([np.linalg.svd(z)[1][0] for z in down]))      # heaviest choice of Hd
            inv = np.linalg.pinv(m["D d"])
            row = {"light d, L, Hu": [len(ld), len(ll), len(lh)],
                   "smallest D d mass": x[1][i - 1], "smallest Hu L mass": y[1][j - 1],
                   "theta^2 part of Hu": sum(lh[0][n] ** 2 for n, z in enumerate(hu) if z.a == 2),
                   "theta^4 part of Hd": sum(ll[k][n] ** 2 for n, z in enumerate(lep) if z.a == 4),
                   "up": np.linalg.svd(np.einsum("quh,h->qu", m["Q u Hu"], lh[0]))[1],
                   "down": np.linalg.svd(down[k])[1], "lepton": np.linalg.svd(char[k])[1],
                   "u d d": abs(udd - udd.transpose(0, 2, 1)).max(), "Q L d": abs(down).max(),
                   "Q Q Q L": abs(np.einsum("abcl,il->abci", m["Q Q Q L"], ll)).max(),
                   "u u d e": abs(np.einsum("uvde,id->uvie", m["u u d e"], ld)).max(),
                   "Q Q Q L by D exchange": abs(np.einsum(
                       "abh,dh,qdl,il->abqi", m["Q Q D"], inv, m["Q d L"], ll)).max()}
            out[f"generic coefficients, v = {t}"] = {
                a: [short(z) for z in b] if isinstance(b, (list, np.ndarray)) else short(b)
                for a, b in row.items()}
        return out


def short(x):
    return float(f"{x:.2g}") if x > 1e-12 else 0.


def plain(x):
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(a) for a in x]
    return x if isinstance(x, (bool, int, float, str, type(None))) else str(x)


DATA = Path(__file__).resolve().parents[1] / "data" / "e6_model_s5.json"
# vacuum V: {"a", "q", "d"} of the vevs, and the source absorbed by a modulus
VEVS = json.loads(DATA.read_text())["vevs"] if DATA.exists() else None


def main(orb, fld, save=False):
    st, data, out = ss.Start(orb), pickle.loads(Path(fld).read_bytes()), {"vevs": VEVS}
    for i in (0, 5):                                  # controls: Tr q of the two old orbits
        other = Path(orb).with_name(f"orb{i}.pkl")
        if other.exists():
            s0 = ss.Start(other)
            s0.model = ss.Susy(s0.orb, [0] * 14, 1)
            t = Counter()
            for (_, b, q, _), n in hamiltonian(s0, [0] * 14, 1).items():
                if b == 0:
                    t[q] += n
            v = np.array([sum(q[j] * n for q, n in t.items()) for j in range(14)]) / 6
            out[f"orbit {i}, |Tr q|^2"] = round(float(v @ s0.gi @ v), 6)
    for name in CASES:
        base = Point(st, name, data[name])
        res = out[name] = {}
        for tag, ham in (("rational", None), ("generic", spectrum_at(orb, base, name)),
                         ("higgs", spectrum_at(orb, base, name, [higgs(base)]))):
            p = Point(st, name, data[name], ham)
            v = np.array(p.T) / 6
            res[tag] = {"Weyl": sum(x.n for x in p.fields) + p.gauginos.total(),
                        "vectors": p.gauginos.total(), "|Tr q|^2": round(float(v @ st.gi @ v), 6),
                        "left-handed (3, 3b, weak, 6Y)": p.content(), "factors": factors(p),
                        "certificate": certificate(p)}
            print(name, tag, json.dumps(plain(res[tag])), flush=True)
            if (name, tag) == ("S5c", "higgs") and VEVS:
                find = {(x.a, tuple(x.q), x.d): x for x in p.fields}
                on, mod = ([find[a, tuple(q), tuple(d)] for a, q, d in VEVS[k]]
                           for k in ("on", "modulus"))
                res["vacuum V"] = Vacuum(p, on, mod).analyse()
                print(json.dumps(plain(res["vacuum V"]), indent=1), flush=True)
    if save:
        DATA.write_text(json.dumps(plain(out), indent=1) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "--fields":
        Path(sys.argv[3]).write_bytes(pickle.dumps(fields(sys.argv[2])))
    else:
        main(sys.argv[1], sys.argv[2], "--save" in sys.argv)
