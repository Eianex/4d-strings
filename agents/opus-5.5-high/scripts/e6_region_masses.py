"""Masses, Yukawas, vevs and proton decay of a non-supersymmetric model at any moduli point.

Input: (transposition orbit, delta, eps) and a point. Two examples are stored: model 610 (orbit 5)
at the two points of e6_region_610.py, and model 2532 (orbit 0) at the point of
e6_charge_rule_model.py and at a more general one next to it.

`states`   every massless state at the rational point with sector (a, al), 14 charges, H-momentum r
           and right-moving momentum p of A2 + D4 (method of e6_no_susy_yukawa_states.py).
`survivors` {(a, al, helicity * 2, 6 q): number} at the point, with the enumeration of
           verify_610_hamiltonian.py. The moduli only remove states: a charge keeps all its states
           or loses them all (asserted), so the labels of the rest are known. A special point can
           have a few more scalars (`Model.new`), all of (2, 0): labels in NEW.
`Model`    selection rules. The 16 moduli are r_3 = +-1 vertex operators; in picture 0 they carry p
           in the lattice P3 of the picture changes of plane 3. At another point p is conserved
           modulo P3 only. That is the rule here ("strict" keeps the rule of the rational point).
           `cubic` f f s, `quartic` f f s t with one picture change on any leg, `trilinears`.
`branes`   odd sectors: do the scalars of (a, al) pair with the fermions of (a, al + 1) through one
           label g? Then they are chiral multiplets of the supercharge g.
`Vacuum`   integer program: one set of vevs, D-flat for the 14 Cartan charges in each brane, with
           no pair of fields that sources an F-term or an off-diagonal D-term, and the largest
           number of masses of extra pairs. `sources`: superpotential terms up to a degree.
Everything is a NECESSARY condition; no amplitude is computed. Ranks use random coefficients.
Run (8 min): PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_region_masses.py CACHE
[--vacua SECONDS]. CACHE holds orb0.pkl, orb5.pkl (e6_no_susy_orbits.setup).
New model: --states ORBIT "[d]" EPS OUT.pkl (5 to 10 min).
"""

import argparse
import itertools
import json
import pickle
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy_yukawa as ym
import numpy as np
import scipy.sparse as ss
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data"
OUT = DATA / "e6_region_masses.json"
D = ym.DEN
WEIGHTS = {"Q": ((1, 0), 1, 1), "Qd": ((1, 0), -1, 1), "Qb": ((-1, 0), -1, -1),
           "Qdb": ((-1, 0), 1, -1), "u": ((-1, 0), 0, -4), "ub": ((1, 0), 0, 4),
           "d": ((-1, 0), 0, 2), "db": ((1, 0), 0, -2), "L": ((0, 0), -1, -3),
           "Lb": ((0, 0), 1, 3), "e": ((0, 0), 0, 6), "eb": ((0, 0), 0, -6),
           "X": ((1, 0), 1, -5), "Xb": ((-1, 0), -1, 5), "T": ((0, 0), 2, 0),
           "Tb": ((0, 0), -2, 0), "O": ((2, -1), 0, 0), "Ob": ((-2, 1), 0, 0),
           "S": ((2, 0), 0, 4), "Sb": ((-2, 0), 0, -4), "S'": ((2, 0), 0, -4),
           "S'b": ((-2, 0), 0, 4), "E": ((0, 0), 2, 6), "Eb": ((0, 0), -2, -6)}
# The three scalar charges (times 6) of sector (2, 0) that are massless at the point "plane" of 2532
# and not at the rational point, with their momentum p modulo P3. Each has one state for each r of
# GROUND. Derivation: e6_fi_2532.new_labels.
GROUND = ("0 2/3 1/3 0", "0 -1/3 -2/3 0")
NEW = {(4, 0, 2, 2, -2, -4, 2, -2, 0, 4, 4, 4, 0, -8): "-1/3 2/3 -2/3 1/3 1/3 1/3",
       (4, 0, 2, 2, -2, -4, 2, -2, 6, -2, 4, 4, 0, 4): "2/3 -1/3 -2/3 1/3 1/3 1/3",
       (4, 0, 2, 2, -2, -4, 2, -2, 0, -2, -2, -2, -6, -2): "-1/3 -1/3 -2/3 1/3 1/3 1/3"}
PAIRS = ("Q", "u", "d", "L", "e", "X", "S", "S'", "E", "T", "O")
P3 = [[int(x) for x in t[:6]] for t in ym.STEPS if t[8]]
_H, _, _r = fa._int_row_reduce(P3)
_H = [(next(i for i, t in enumerate(x) if t), np.array([int(t) for t in x])) for x in _H[:_r]]


# ------------------------------------------------------------------ states

def states(orbit, rep, eps):
    import e6_no_susy as ns
    import e6_no_susy_yukawa_states as old
    import e6_orbit5_labels as lab
    import e6_orbit_spectra as es
    import e6_orbit_toral as et
    import sympy as sp

    from strings4d import front_b25 as f25
    m = es.model(json.loads(es.DATA.read_text())[orbit])
    rest, shift, ang = et.toralise(m)
    base = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
    new, h = lab.toralise_right(m, rest, shift)
    orb = fa.Orbifold(6, base.gram_l, base.gram_r, new, [0] * 28, ang, [], base.v)
    orb.h = [lab.frac(t) for t in sp.Matrix([base.h]) + h]
    ref = fa.Orbifold(6, base.gram_l, base.gram_r, rest, [0] * 28, ang, base.phiR, base.v)
    ref.h = [lab.frac(t) for t in sp.Matrix([base.h]) + shift]
    move = sp.Matrix([orb.I.coords(list(ref.I.basis.row(j))) for j in range(14)])
    split = ns.Split(orb, [int(x) for x in sp.Matrix([list(map(int, rep))]) * move], eps)
    rows = []
    for a, al in itertools.product(range(4), (0, 1)):
        got = {(k[0], k[2], k[1]): n for k, n in ns.sector(split, a, al).items()}
        split.vecs.clear()
        for x in old.read(orb, ref, m, {(a, al): got}):
            rows.append([x[0], x[1], *(" ".join(map(str, t)) for t in x[2:5]), x[5]])
        print((a, al), len(rows), flush=True)
    return rows, np.linalg.inv(np.array(ref.I.G.tolist(), float))


def survivors(orb, rep, eps, *moves):
    """Massless states and number of tachyons after boosts (8 x 2) of the torus moduli."""
    import e6_charge_rule as cr
    import verify_610_hamiltonian as vh
    m = vh.Model(orb, rep, eps)
    m.seen = Counter()
    for move in moves:
        m.gl, m.gr = cr.boosted(m, np.array(move, float).reshape(8, 2))
    out, low = Counter(), 0
    for a, al in itertools.product(range(4), (0, 1)):
        low += sum(m.states(a, al, below=True).values())
        for (q, r), n in m.states(a, al).items():
            out[(a, al, -int(r[0]) // 3, *map(int, q))] += n
    return out, low


# ------------------------------------------------------------------ selection rules

def red(v):
    """Label vector (14 charges, p, r; units 1/36) with p modulo P3."""
    v = np.array(v)
    for k, row in _H:
        v[14:20] -= v[14 + k] // (D * row[k]) * D * row
    return tuple(v.tolist())


def dynkin(q, gi, x):
    return round(2 * float(q @ gi @ x) / float(x @ gi @ x))


class Model:
    def __init__(self, name, rows, gi, colour, weak, y6, alive=None, strict=False):
        self.name, self.gi, self.F, self.S = name, gi, [], []
        self.red = (lambda v: tuple(np.asarray(v).tolist())) if strict else red
        self.steps = {self.red(v) for v in ym.SHIFT}
        lost, self.new = Counter(), 0
        if alive is not None:       # scalars that are massless here and not at the rational point
            known = {(a, al, int(2 * Fr(r.split()[0])), *(int(6 * Fr(x)) for x in q.split()))
                     for a, al, q, r, p, _ in rows}
            rows = list(rows)
            for k in set(alive) - known:
                if k[2] == 0:
                    assert k[:2] == (2, 0) and alive[k] == 2
                    self.new += 1
                    rows += [[*k[:2], " ".join(str(Fr(x, 6)) for x in k[3:]), r, NEW[k[3:]], 1]
                             for r in GROUND]
        for a, al, q, r, p, n in rows:
            q, r, p = ([Fr(x) for x in t.split()] for t in (q, r, p))
            if alive is not None:
                k = (a, al, int(2 * r[0]), *(int(6 * x) for x in q))
                if k not in alive:
                    continue
                lost[k] += n
            for s in (1,) if a in (0, 3) else (1, -1):
                if s * r[0] not in (0, Fr(1, 2)):
                    continue
                qf = np.array([float(s * x) for x in q])
                f = {"k": (s * a % 6, al), "a": s * a % 6, "al": al, "n": n, "q": qf,
                     "L": np.array([int(D * s * x) for x in (*q, *p, *r[1:])]),
                     "step": set(), "col": tuple(dynkin(qf, gi, c) for c in colour),
                     "t3": dynkin(qf, gi, weak), "Y": round(float(qf @ y6))}
                assert abs(f["Y"] - qf @ y6) < 1e-6
                pole = -1 if r[0] == 0 else -Fr(1, 2)
                for t, dual, vec in zip(ym.STEPS, ym.DUAL, ym.SHIFT, strict=True):
                    if sum(s * u * v for u, v in zip((*p, *r[1:]), (*dual, *t[6:]),
                                                     strict=True)) == pole:
                        f["step"].add(self.red(vec))
                (self.S if r[0] == 0 else self.F).append(f)
        if alive is not None:
            assert all(abs(k[2]) == 2 or alive[k] == n for k, n in lost.items())
            assert all(k in lost or abs(k[2]) == 2 for k in alive)
        for f in (*self.F, *self.S):
            f["key"] = (*self.red(f["L"]), f["a"], f["al"])
        self.at = defaultdict(list)
        for i, f in enumerate(self.S):
            self.at[f["key"]].append(i)
        full = {(*f["L"].tolist(), f["a"], f["al"]): i for i, f in enumerate(self.S)}
        self.bar = [full[(*(-f["L"]).tolist(), -f["a"] % 6, f["al"])] for f in self.S]
        assert len(full) == len(self.S)
        self.f = {k: [i for i, f in enumerate(self.F) if (f["col"], f["t3"], f["Y"]) == w]
                  for k, w in WEIGHTS.items()}
        # The neutral scalars of (0, 0) without charge are the torus moduli. They couple to a state
        # in proportion to its momentum along them, zero for all the states of a generic point; the
        # labels do not see this, so they are left out. Moving them is choosing another point.
        self.neutral = {i for i, f in enumerate(self.S)
                        if (f["col"], f["t3"], f["Y"]) == ((0, 0), 0, 0)
                        and (f["a"] or np.abs(f["q"]).max() > 1e-9)}
        self.hu = [i for i, f in enumerate(self.S) if (f["col"], f["t3"], f["Y"])
                   == ((0, 0), -1, 3)]
        self.hd = [self.bar[i] for i in self.hu]
        self.higgs = {"up": ("Q", "u", self.hu), "down": ("Qd", "d", self.hd),
                      "lepton": ("L", "e", self.hd)}
        self.roots = {k[3:] for k in alive or () if abs(k[2]) == 2 and any(k[3:])}
        self.trace = sum(f["n"] * f["q"] for f in self.F)

    def need(self, *fs):
        return (*self.red(-sum(f["L"] for f in fs)), -sum(f["a"] for f in fs) % 6,
                sum(f["al"] for f in fs) % 2)

    def cubic(self, rows, cols, on):
        out = {}
        for i, j in itertools.product(rows, cols):
            c = [s for s in self.at.get(self.need(self.F[i], self.F[j]), ()) if s in on]
            if c:
                out[i, j] = c
        return out

    def quartic(self, rows, cols, first, second):
        """{(i, j): pairs (s in first, t in second)}, one picture change possible on every leg."""
        out, second = {}, set(second)
        for i, j in itertools.product(rows, cols):
            f, g, hit = self.F[i], self.F[j], set()
            for z in f["step"] & g["step"]:
                for s in first:
                    x = self.S[s]
                    if z in x["step"]:
                        k = (*self.red(-f["L"] - g["L"] - x["L"] - np.array(z)),
                             -(f["a"] + g["a"] + x["a"]) % 6, (f["al"] + g["al"] + x["al"]) % 2)
                        hit |= {(s, t) for t in self.at.get(k, ())
                                if t in second and z in self.S[t]["step"]}
            if hit:
                out[i, j] = sorted(hit)
        return out

    def quintic(self, rows, cols, first, second=None):
        """{(i, j): sets (s, t in first, u in second)}, two picture changes on every choice of two
        legs. The terms k.psi k'.psi, which need no picture change, are not included."""
        def plus(a, b):
            return {self.red(np.array(x) + np.array(y)) for x in a for y in b}
        first, memo = sorted(first), {}
        second = set(first if second is None else second)
        by = defaultdict(list)
        for u in second:
            by[tuple(self.S[u]["L"][:14]), self.S[u]["a"], self.S[u]["al"]].append(u)

        def two(x, y):
            k = (id(x), id(y)) if id(x) < id(y) else (id(y), id(x))
            if k not in memo:
                memo[k] = plus(x["step"], y["step"])
            return memo[k]
        out = {}
        for i, j in itertools.product(rows, cols):
            f, g, hit = self.F[i], self.F[j], set()
            for s, t in itertools.combinations_with_replacement(first, 2):
                x, y = self.S[s], self.S[t]
                base = f["L"] + g["L"] + x["L"] + y["L"]
                k = (tuple((-base[:14]).tolist()), -(f["a"] + g["a"] + x["a"] + y["a"]) % 6,
                     (f["al"] + g["al"] + x["al"] + y["al"]) % 2)
                for u in by.get(k, ()):
                    tot = self.red(-base - self.S[u]["L"])
                    if all(tot in two(a, b) for a, b in itertools.combinations(
                            (f, g, x, y, self.S[u]), 2)):
                        hit.add((s, t, u))
            if hit:
                out[i, j] = sorted(hit)
        return out

    def span(self, on):
        """Test: is a label vector (23 labels, a, al, number of scalars) in the integer span of the
        fields `on`, the picture changes and P3?"""
        gen = [[*self.S[s]["L"], self.S[s]["a"], self.S[s]["al"], 1] for s in on]
        gen += [[*s, 0, 0, 1] for s in ym.SHIFT] + [[0] * 14 + [D * x for x in v] + [0] * 6
                                                    for v in P3]
        gen += [[0] * 23 + x for x in ([6, 0, 0], [0, 2, 0], [0, 0, 2])]
        h, _, r = fa._int_row_reduce([[int(x) for x in row] for row in gen])
        h = [(next(i for i, t in enumerate(x) if t), [int(t) for t in x]) for x in h[:r]]

        def has(v):
            for k, row in h:
                if v[k] % row[k]:
                    return False
                c = v[k] // row[k]
                v = [a - c * b for a, b in zip(v, row, strict=True)]
            return not any(v)
        return has

    def some_order(self, rows, cols, on, higgs=(None,)):
        """Entries whose labels fit at some order with vevs of the fields `on`."""
        has, out = self.span(on), {}
        for i, j in itertools.product(rows, cols):
            for s in higgs:
                x = [self.F[i], self.F[j], *([] if s is None else [self.S[s]])]
                v = [-int(t) for t in sum(y["L"] for y in x)]
                if has([*v, -sum(y["a"] for y in x), -sum(y["al"] for y in x), 3 - len(x)]):
                    out[i, j] = [()]
                    break
        return out

    def trilinears(self):
        """Number of allowed cubic scalar couplings by sectors."""
        out = set()
        for (i, s), z in itertools.product(enumerate(self.S), self.steps):
            for j in range(i, len(self.S)) if z in s["step"] else ():
                t = self.S[j]
                if (s["a"] + t["a"]) % 6 in self.sect and z in t["step"]:
                    k = (*self.red(-s["L"] - t["L"] - np.array(z)), -(s["a"] + t["a"]) % 6,
                         (s["al"] + t["al"]) % 2)
                    out |= {(i, j, u) for u in self.at.get(k, ())
                            if u >= j and z in self.S[u]["step"]}
        return Counter(tuple(sorted(self.S[i]["k"] for i in t)) for t in out)

    @property
    def sect(self):
        return {-s["a"] % 6 for s in self.S}


def rank(E, rows, cols, on=None, seed=0):
    """Rank with random coefficients of the entries that have a term made of the fields `on`."""
    rng, M = np.random.default_rng(seed), np.zeros((len(rows), len(cols)))
    for (i, j), v in E.items():
        if on is None or any((set(x) if isinstance(x, tuple) else {x}) <= on for x in v):
            M[rows.index(i), cols.index(j)] = rng.normal()
    return int(np.linalg.matrix_rank(M, 1e-9)) if M.size else 0


def tables(m, odd=False):
    """Allowed ranks: masses with one and two vevs, Yukawas with none and one."""
    out, neu = {"masses": {}, "yukawas": {}}, sorted(m.neutral)
    for k in PAIRS:
        a, b = m.f[k], m.f[k + "b"]
        if a or b:
            E3, E4 = m.cubic(a, b, m.neutral), m.quartic(a, b, neu, neu)
            out["masses"][k] = (len(a), len(b), rank(E3, a, b), rank(E4, a, b),
                                rank({**E3, **E4}, a, b))
    for k, (a, b, h) in m.higgs.items():
        a, b = m.f[a], m.f[b]
        E3, E4 = m.cubic(a, b, set(h)), m.quartic(a, b, neu, h)
        out["yukawas"][k] = (len(a), len(b), rank(E3, a, b), rank(E4, a, b),
                             rank({**E3, **E4}, a, b))
    return out


# ------------------------------------------------------------------ chiral multiplets of the branes

def flat_fields(m, fields, anomalous=0):
    """Fields that can be on in some solution of sum w q = -anomalous Tr q / 24, w >= 0."""
    q = np.array([m.S[i]["q"] for i in fields])
    out = []
    for k in range(len(fields)):
        c = np.zeros(len(fields))
        c[k] = -1
        r = linprog(c, A_eq=q.T, b_eq=-anomalous * m.trace / 24, bounds=(0, 9), method="highs")
        if r.status == 0 and r.fun < -1e-7:
            out.append(fields[k])
    return out


def branes(m):
    """{al: (label g, chiral multiplets, scalars left without partner)} of the odd sectors.

    A left-handed fermion f of (a, al + 1) and a scalar s of (a, al) with L_s = L_f + g."""
    out = {}
    for al in (0, 1):
        ferm = [f for f in m.F if f["a"] % 2 and f["al"] != al]
        scal = [i for i, s in enumerate(m.S) if s["a"] % 2 and s["al"] == al]
        by, votes = defaultdict(list), Counter()
        for i in scal:
            by[m.S[i]["a"], tuple(m.S[i]["L"][:14])].append(i)
        for f in ferm:
            for g in {m.red(m.S[i]["L"] - f["L"]) for i in by[f["a"], tuple(f["L"][:14])]}:
                votes[g] += f["n"]
        g = max(votes, key=votes.get) if votes else None
        chi = set() if g is None else {
            i for f in ferm for i in by[f["a"], tuple(f["L"][:14])]
            if m.red(m.S[i]["L"] - f["L"]) == g}
        rest = [i for i in scal if i not in chi and m.bar[i] not in chi]
        out[al] = {"g": g, "chiral": sorted(chi), "fermions": sum(f["n"] for f in ferm),
                   "paired": votes[g] if votes else 0, "alone": len(rest),
                   "scalars": sum(m.S[i]["n"] for i in scal)}
    return out


# ------------------------------------------------------------------ scalar potential

G = {0: np.array([0] * 20 + [-D // 2] * 3), 1: np.array([0] * 20 + [D // 2, D // 2, -D // 2])}


def chirals(m, al):
    """Scalars that are chiral superfields of the supercharge G[al] (their complex conjugates are
    the antichiral ones): sectors (odd, al) and (0, 0). The scalars of (a, 0) are the h-even ones
    of the orbifold by theta, those of (odd, 1) and (0, 0) of the orbifold by theta h; both are
    supersymmetric, and tree amplitudes of h-even states are inherited."""
    out = {"brane": [], "bulk": []}
    for i, x in enumerate(m.S):
        r = x["L"][20:]
        if x["a"] == 0 and x["al"] == 0:
            if tuple(r / D) in ({(-1, 0, 0), (0, -1, 0), (0, 0, -1)} if al == 0 else
                                {(1, 0, 0), (0, 1, 0), (0, 0, -1)}):
                out["bulk"].append(i)
        elif x["al"] == al and (x["a"] == (1, 5)[al] or x["a"] == 3 and (r[0] < 0) == (al == 0)):
            out["brane"].append(i)
    return out


class Vacuum:
    """Common sets of vevs. Fields are chiral superfields of brane 0 or 1, and optionally charged
    bulk fields (sector (0, 0)); each group must be D-flat by itself."""

    def __init__(self, m, need, bulk=False, top=4):
        self.m, self.need, self.top, self.cuts = m, need, top, []
        self.ch = {al: chirals(m, al) for al in (0, 1)}
        self.group = {al: [i for i in c["brane"] if i in m.neutral] for al, c in self.ch.items()}
        self.group["bulk"] = [i for i in self.ch[0]["bulk"] if bulk and i in m.neutral
                              and np.abs(m.S[i]["q"]).max() > 1e-9]
        self.fields = sum(self.group.values(), [])
        self.rep = {j: i for i in self.fields for j in (i, m.bar[i])}
        on = sorted(self.rep)
        self.E = {}
        for k in need:
            a, b = m.f[k], m.f[k + "b"]
            e = defaultdict(set)
            for ij, v in m.cubic(a, b, set(on)).items():
                e[ij] |= {frozenset([self.rep[x]]) for x in v}
            for ij, v in m.quartic(a, b, on, on).items():
                e[ij] |= {frozenset(self.rep[x] for x in c) for c in v}
            self.E[k] = {ij: sorted(v, key=sorted) for ij, v in e.items()}
        self.ext, self.reach = {}, [{(0,) * 23}]
        for _ in range(top - 3):
            self.reach.append({m.red(np.array(a) + b) for a in self.reach[-1] for b in m.steps})
        for al, c in self.ch.items():
            e = defaultdict(set)
            for i in (*c["brane"], *c["bulk"]):
                e[tuple(m.S[i]["L"][:14].tolist()), m.S[i]["a"]].add(m.red(m.S[i]["L"]))
            self.ext[al] = e
        for i, j in itertools.combinations(self.fields, 2):      # off-diagonal D-terms
            x, y = m.S[i], m.S[j]
            if x["k"] == y["k"] and tuple(np.round(6 * (x["q"] - y["q"])).astype(int)) in m.roots:
                self.cuts.append(frozenset((i, j)))

    def sources(self, sel):
        """{set of fields: degree} of the superpotential terms made of vevs, or of vevs and one
        massless chiral field, up to degree `top`. Labels only, no condition on the poles."""
        m, out = self.m, {}
        for al in (0, 1):
            g = 2 * G[al]
            side = {i: 1 for i in sel if i in self.group[al]}
            for i in sel:                      # a bulk field, written as chiral for this brane
                if i in self.group["bulk"]:
                    side[i if i in self.ch[al]["bulk"] else m.bar[i]] = 1
            for n in range(2, self.top + 1):
                for c in itertools.combinations_with_replacement(sorted(side), n):
                    tot = g - sum(m.S[i]["L"] for i in c)
                    a = -sum(m.S[i]["a"] for i in c) % 6
                    hit = n > 2 and a == 0 and not tot[:14].any() \
                        and m.red(tot) in self.reach[n - 3]
                    if not hit and n < self.top:
                        hit = any(m.red(tot - np.array(x)) in self.reach[n - 2]
                                  for x in self.ext[al].get((tuple(tot[:14].tolist()), a), ()))
                    if hit:
                        out.setdefault(frozenset(self.rep[i] for i in c), n)
        return out

    def mixed(self, sel):
        """Allowed quartic scalar terms: three vevs, not all of one brane, times any massless
        neutral scalar, with a vev or not (the supersymmetry of a single brane does not control
        them). Terms |x|^2 |y|^2 are always allowed and are left out."""
        m, out = self.m, set()
        on = sorted({j for i in sel for j in (i, m.bar[i])})
        rest = defaultdict(list)
        for i in m.neutral:
            rest[tuple(m.S[i]["L"][:14].tolist()), m.S[i]["a"], m.S[i]["al"]].append(i)
        memo = {}

        def two(i, j):
            if (i, j) not in memo:
                memo[i, j] = {m.red(np.array(a) + b) for a in m.S[i]["step"]
                              for b in m.S[j]["step"]}
            return memo[i, j]
        for c in itertools.combinations_with_replacement(on, 3):
            fs = [m.S[i] for i in c]
            if len({f["al"] for f in fs if f["a"]}) < 2:
                continue
            base = -sum(f["L"] for f in fs)
            k = (tuple(base[:14].tolist()), -sum(f["a"] for f in fs) % 6,
                 sum(f["al"] for f in fs) % 2)
            for x in rest.get(k, ()):
                if m.bar[x] in c and Counter(c) - Counter([m.bar[x]]) in (
                        Counter((i, m.bar[i])) for i in c):
                    continue
                tot = m.red(base - m.S[x]["L"])
                if all(tot in two(i, j) for i, j in itertools.combinations((*c, x), 2)):
                    out.add(tuple(sorted((*c, x))))
        return out

    def solve(self, cost, limit=30):
        """One feasible set with the wanted number of masses (as matchings), or None."""
        m, F, n = self.m, self.fields, len(self.fields)
        at = {i: k for k, i in enumerate(F)}
        ent = [(k, ij) for k in self.E for ij in self.E[k]]
        multi = sorted({c for k, ij in ent for c in self.E[k][ij] if len(c) > 1}, key=sorted)
        zi = {c: 2 * n + k for k, c in enumerate(multi)}
        e0 = 2 * n + len(multi)
        rows, lo, hi = [], [], []

        def add(r, a, b):
            rows.append(r)
            lo.append(a)
            hi.append(b)
        for k in range(n):                                     # .01 x <= weight <= x
            add({n + k: 1, k: -1}, -9, 0)
            add({n + k: 1, k: -.01}, 0, 9)
        for X in self.group.values():
            for c in range(14):
                r = {n + at[i]: float(m.S[i]["q"][c]) for i in X if abs(m.S[i]["q"][c]) > 1e-9}
                if r:
                    add(r, 0, 0)
        for c in self.cuts:
            add({at[i]: 1 for i in c}, 0, len(c) - 1)
        for c, z in zi.items():
            for i in c:
                add({z: 1, at[i]: -1}, -1, 0)
        once = defaultdict(dict)
        for t, (k, ij) in enumerate(ent):
            r = {e0 + t: 1}
            for c in self.E[k][ij]:
                r[zi[c] if len(c) > 1 else at[next(iter(c))]] = -1
            add(r, -999, 0)
            once[k, 0, ij[0]][e0 + t] = once[k, 1, ij[1]][e0 + t] = 1
        for r in once.values():
            add(r, 0, 1)
        for k, v in self.need.items():
            add({e0 + t: 1 for t, (x, _) in enumerate(ent) if x == k}, v, 99)
        A = ss.lil_matrix((len(rows), e0 + len(ent)))
        for i, r in enumerate(rows):
            for c, v in r.items():
                A[i, c] = v
        kind = np.ones(A.shape[1])
        kind[n:2 * n] = 0
        r = milp(np.r_[cost, np.zeros(A.shape[1] - n)], integrality=kind, bounds=Bounds(0, 1),
                 constraints=LinearConstraint(A.tocsr(), lo, hi), options={"time_limit": limit})
        self.status = r.status                                 # 2: proved infeasible
        return None if r.x is None else sorted(F[k] for k in range(n) if r.x[k] > .5)

    def report(self, sel, seed=0):
        """Mass ranks, unbroken Cartan generators and hidden roots, and Yukawa ranks on the light
        fermions (projected with random mass matrices) with at most one vev."""
        m, on, rng = self.m, {*sel, *(m_ for i in sel for m_ in (self.m.bar[i],))}, \
            np.random.default_rng(seed)

        def matrix(E, a, b, ok):
            M = np.zeros((len(a), len(b)))
            for (i, j), v in E.items():
                if any(ok(x) for x in v):
                    M[a.index(i), b.index(j)] = rng.normal()
            return M

        def kernel(M):
            _, x, v = np.linalg.svd(M)
            return v[(x > 1e-9).sum():].T
        mass = {k: matrix(E, m.f[k], m.f[k + "b"], lambda c: c <= set(sel))
                for k, E in self.E.items()}
        q = np.array([m.S[i]["q"] for i in sel])
        out = {"ranks": {k: int(np.linalg.matrix_rank(x, 1e-9)) for k, x in mass.items()},
               "Cartan bosons left without / with the axion": [
                   14 - int(np.linalg.matrix_rank(x, 1e-6)) for x in (q, np.vstack([q, m.trace]))],
               "roots left": int(sum(np.abs(q @ m.gi @ np.array(r)).max() < 1e-6 for r in m.roots))}
        light = {k: kernel(mass[k].T) if k in mass else np.eye(len(m.f[k])) for k in "QudLe"}
        if not hasattr(self, "Y"):
            self.Y = {k: (m.cubic(m.f[a], m.f[b], set(h)),
                          m.quartic(m.f[a], m.f[b], sorted(m.neutral), h))
                      for k, (a, b, h) in m.higgs.items()}
        for k, (a, b, h) in m.higgs.items():
            a, b, one, tot = m.f[a], m.f[b], [], 0
            for x in h:
                M = matrix(self.Y[k][0], a, b, lambda s, x=x: s == x) + matrix(
                    self.Y[k][1], a, b, lambda c, x=x: c[1] == x and c[0] in on)
                M = light["Q" if m.higgs[k][0] == "Qd" else m.higgs[k][0]].T @ M \
                    @ light[m.higgs[k][1]]
                one.append(int(np.linalg.matrix_rank(M, 1e-7)))
                tot = tot + rng.normal() * M
            out[k] = {"light": list(tot.shape), "rank, best single doublet": max(one),
                      "rank, general combination": int(np.linalg.matrix_rank(tot, 1e-7))}
        return out

    def decide(self, need, seconds):
        """Is there a set with the masses `need` and no F-source nor mixed source? (answer, set).
        The cuts stay valid for any other `need`."""
        self.need, t = need, time.time()
        while time.time() - t < seconds:
            sel = self.solve(np.full(len(self.fields), .01), 60)
            if sel is None:
                return ("impossible" if self.status == 2 else "undecided"), None
            bad = set(self.sources(sel)) or {
                frozenset(self.rep[i] for i in c if i in self.rep and self.rep[i] in sel)
                for c in self.mixed(sel)}
            if not bad:
                return "exists", sel
            self.cuts += [c for c in bad if not any(d < c for d in bad)]
        return "undecided", None

    def search(self, seconds, seed=1):
        """Random objectives with cutting planes: (rounds, sets without sources)."""
        rng, t, found, rounds = np.random.default_rng(seed), time.time(), [], 0
        while time.time() - t < seconds:
            rounds += 1
            sel = self.solve(rng.uniform(-.6, .3, len(self.fields)))
            if sel is None:
                break
            bad = self.sources(sel)
            low = [c for c in bad if not any(d < c for d in bad)]
            self.cuts += low
            if not low:
                self.cuts.append(frozenset(sel))
                found.append(sel)
        return rounds, found


# ------------------------------------------------------------------ proton decay

OPERATORS = {"QQQL": ("Q", "Q", "Q", "L", -1), "uude": ("u", "u", "d", "e", -1),
             "QQu*e*": ("Q", "Q", "u", "e", 1), "QLu*d*": ("Q", "L", "u", "d", 1)}


def matter(m):
    """Weights of the light-type fields, all colours and both weak components."""
    kinds = {"Q": (1, 1), "u": (-1, -4), "d": (-1, 2), "L": (0, -3), "e": (0, 6)}
    out = {}
    for k, (c, y) in kinds.items():
        w = [(0, 0)] if c == 0 else [(c, 0), (-c, c), (0, -c)]
        out[k] = [i for i, f in enumerate(m.F) if f["col"] in w and f["Y"] == y
                  and abs(f["t3"]) == (k in "QL")]
    return out


def proton_some_order(m, on, family=None):
    """{operator: is some product of four weights allowed at some order with vevs of `on`}.
    family: {field: sector (a, al)} keeps only these fermions."""
    has, leg, out = m.span(on), matter(m), {}
    for k, z in (family or {}).items():
        leg[k] = [i for i in leg[k] if m.F[i]["k"] == z]
    for op, (*names, s) in OPERATORS.items():
        sign = (1, 1, 1, 1) if s < 0 else (1, 1, -1, -1)
        types = [{(*(z * m.F[i]["L"]).tolist(), z * m.F[i]["a"], m.F[i]["al"]) for i in leg[k]}
                 for k, z in zip(names, sign, strict=True)]
        seen = set()
        for c in itertools.product(*types):
            v = tuple(-sum(x) for x in zip(*c, strict=True))
            seen.add(v)
        out[op] = any(has([*v, n]) for v in seen for n in (0, 1))
    return out


def proton(m):
    """{operator: number of allowed weight products without vevs, the al of the four fields}, and
    the couplings f f T and f f T s of the coloured scalars T to pairs of light-type fermions."""
    leg = matter(m)

    def pairs(a, b, s):
        out = defaultdict(list)
        for i, j in itertools.product(leg[a], leg[b]):
            x, y = m.F[i], m.F[j]
            if (a != b or i <= j) and (x["col"] != y["col"] or x["col"] == (0, 0)):
                out[(*m.red(s * (x["L"] + y["L"])), s * (x["a"] + y["a"]) % 6,
                     (x["al"] + y["al"]) % 2)].append((i, j))
        return out
    out = {}
    for op, (a, b, c, d, s) in OPERATORS.items():
        A, B = pairs(a, b, 1), pairs(c, d, s)
        n = Counter()
        for k, v in A.items():
            for p, q in itertools.product(v, B.get(k, ())):
                n["".join(str(m.F[i]["al"]) for i in (*p, *q))] += 1
        out[op] = sum(n.values()), dict(n.most_common(4))
    trip = [i for i, x in enumerate(m.S) if x["col"] in ((1, 0), (-1, 0)) and x["t3"] == 0
            and abs(x["Y"]) in (2, 4)]
    neu, direct, one = sorted(m.neutral), defaultdict(set), defaultdict(set)
    for a, b in (("Q", "Q"), ("Q", "L"), ("u", "d"), ("u", "e")):
        for v in m.cubic(leg[a], leg[b], set(trip)).values():
            for t in v:
                direct[t].add(a + b)
        for v in m.quartic(leg[a], leg[b], neu, trip).values():
            for _, t in v:
                one[t].add(a + b)
    both = {}
    for name, co in (("no vev", direct), ("one vev", one)):
        n = 0
        for t in trip:
            if m.S[t]["col"] == (1, 0):
                x, y = co[t], co[m.bar[t]]          # quark pair on one side, lepton on the other
                have = (bool(x & {"QQ"} or y & {"ud"}), bool(x & {"ue", "QL"} or y & {"QL", "ue"}))
                n += all(have)
        both[name] = n
    out["colour triplet scalars"] = len(trip) // 2
    out["of them with a quark-quark and a quark-lepton coupling"] = both
    return out


def coloured(m, on):
    """Massless coloured scalars. {(|colour|, t3 of the top weight, 6Y): [complex multiplets
    (octets: real), {pairs of light-type fields they couple to without vevs}, multiplets that couple
    to pairs of different baryon number without vevs, with one vev of any neutral field, with one
    of `on`]}."""
    leg, bary = matter(m), {"Q": 1, "u": -1, "d": -1, "L": 0, "e": 0}
    top = [i for i, x in enumerate(m.S) if x["col"][0] > 0 and x["col"][1] >= 0
           and x["t3"] >= 0]
    side, neu = {i: -1 for i in top} | {m.bar[i]: 1 for i in top}, sorted(m.neutral)
    seen = [defaultdict(set) for _ in range(3)]
    kinds = defaultdict(set)
    for a, b in itertools.combinations_with_replacement(leg, 2):
        val = bary[a] + bary[b]
        for v in m.cubic(leg[a], leg[b], set(side)).values():
            for t in v:
                kinds[min(t, m.bar[t])].add(a + b)
                for x in seen:
                    x[min(t, m.bar[t])].add(side[t] * val)
        for v in m.quartic(leg[a], leg[b], neu, side).values():
            for z, t in v:
                seen[1][min(t, m.bar[t])].add(side[t] * val)
                if z in on:
                    seen[2][min(t, m.bar[t])].add(side[t] * val)
    out = {}
    for t in {min(i, m.bar[i]) for i in top}:
        i = t if t in top else m.bar[t]
        x = m.S[i]
        col, y = x["col"], x["Y"]
        k = ("octet" if col == (1, 1) else "sextet" if 2 in col else "triplet", x["t3"] + 1, y)
        o = out.setdefault(k, [0, Counter(), 0, 0, 0])
        o[0] += x["n"]
        o[1].update(kinds[t])
        for j in range(3):
            o[2 + j] += x["n"] * (len(seen[j][t]) > 1)
    return {k: (n, dict(c), *z) for k, (n, c, *z) in sorted(out.items())}


# ------------------------------------------------------------------ the stored examples

def example(name, cache, point=None, strict=False):
    """Model 610 (points None, "gauge", "sm") or 2532 (None, "plane", "inner", "generic").

    "plane": rational point of e6_vacuum_2532.py, checked by two methods. "generic": a further
    move of size 0.05 that keeps SU(3) x SU(2)."""
    if name == 610:
        raw = json.loads(ym.DATA.read_text())
        rows, gi = raw["rows"], np.array(json.loads(ym.no.DATA.read_text())["ginv"])
        colour, weak, y6 = raw["colour"], raw["weak"], ym.Y6
        alive = None
        if point:
            reg = json.loads((DATA / "e6_region_610.json").read_text())["points"][point]
            assert reg["tachyons"] == 0
            alive = {tuple(k): n for *k, n in reg["states6"]}
    else:
        import e6_charge_rule as cr
        x = json.loads((DATA / "e6_charge_rule.json").read_text())[0]
        assert x["index"] == name
        raw = json.loads(OUT.read_text())["states"][str(name)]
        rows, gi, y6 = raw["rows"], np.array(raw["ginv"]), np.array(x["6Y"], float)
        st = cr.Start(Path(cache) / f"orb{x['orbit']}.pkl")
        assert np.abs(st.gi - gi).max() < 1e-9
        f, r, weak = np.array(x["F"], float), st.roots[x["colour_factor"]], x["weak_root"]
        colour = next((a, b) for a in r for b in r if abs(a @ gi @ b + .5) < 1e-6
                      and abs(a @ f) < 1e-6 and b @ f > 0)
        orb = st.orb
        if point == "plane":
            import e6_region_610 as rg
            import e6_vacuum_2532 as vc
            _, u, k = fa._int_row_reduce((orb.A + vc.vm.sp.eye(28)).tolist())
            b = vc.vm.sp.Matrix(u[k:])
            b = vc.vm.sp.Matrix(fa._lll(vc.vm.num(b * (orb.gram_l + orb.gram_r) * b.T)).tolist()
                                ) * b
            assert (b * (orb.gram_l - orb.gram_r) * b.T).tolist() == vc.load()["gram"]
            orb = rg.moved(orb, b, vc.PLANE)
        moves = {None: [], "plane": [], "inner": [x["inner_eps"]],
                 "generic": [x["inner_eps"], raw["move"]]}
        alive, low = survivors(orb, x["representative"], x["eps"], *moves[point])
        assert low == 0
    return Model(f"{name} {point or 'rational'}", rows, gi, [np.array(c, float) for c in colour],
                 np.array(weak, float), y6, alive, strict)


NEED = {"Q": 1, "u": 1, "d": 10, "L": 10, "e": 1}                            # extra pairs of 610


def content(m):
    n = Counter()
    for f in m.F:
        n[f["k"]] += f["n"]
    return {"Weyl": sum(n.values()), "real scalars": sum(f["n"] for f in m.S),
            "scalar charges absent at the rational point": m.new,
            "Higgs-type doublets": len(m.hu), "fermions by sector": dict(sorted(n.items()))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cache", nargs="?")
    ap.add_argument("--states", nargs=4, metavar=("ORBIT", "D", "EPS", "OUT"))
    ap.add_argument("--vacua", type=float, metavar="SECONDS")
    args = ap.parse_args()
    if args.states:
        rows, gi = states(int(args.states[0]), json.loads(args.states[1]), int(args.states[2]))
        Path(args.states[3]).write_bytes(pickle.dumps({"rows": rows, "ginv": gi.tolist()}))
        return
    raw = json.loads(OUT.read_text())
    for name, point in ((610, None), (610, "gauge"), (610, "sm"), (2532, None), (2532, "plane"),
                        (2532, "inner"), (2532, "generic")):
        m = example(name, args.cache, point)
        print("==", m.name, content(m), flush=True)
        q, n = np.array([f["q"] for f in m.F]), np.array([f["n"] for f in m.F])
        assert ym.no.anomaly(q, n, m.gi)[1] < 1e-6
        print("  (field, conjugate, rank with one vev, with two, with both):", tables(m))
        if point is None:
            continue
        print("  scalar trilinears", dict(m.trilinears()))
        print("  branes", {al: {k: v for k, v in b.items() if k not in ("g", "chiral")}
                           for al, b in branes(m).items()})
        v = Vacuum(m, NEED if name == 610 else {"u": 1}, bulk=True)
        for an in (0, 1, -1):
            s = flat_fields(m, v.fields, an)
            on = {j for i in s for j in (i, m.bar[i])}
            print("  D-flat with anomalous term", an, "fields", len(s), "of", len(v.fields),
                  "rank", np.linalg.matrix_rank([m.S[i]["q"] for i in s], 1e-6) if s else 0)
            if an == 0:
                flat = on
            if s:
                print("    ranks (one or two vevs, some order):", {k: (rank(
                    {**m.cubic(a, b, on), **m.quartic(a, b, sorted(on), on)}, a, b),
                    rank(m.some_order(a, b, on), a, b)) for k in PAIRS
                    for a, b in ((m.f[k], m.f[k + "b"]),) if a})
        fam = (1, 1) if name == 2532 else (3, 1)
        print("  proton", proton(m), "| allowed at some order without vevs",
              proton_some_order(m, []), "| Q, u of the family sector", fam,
              proton_some_order(m, [], {"Q": fam, "u": fam}))
        s = flat_fields(m, [i for i in v.fields if m.S[i]["k"] == (3, 1)])
        print("  only vevs of (3, 1):", len(s), "D-flat; proton, family sector", proton_some_order(
            m, {j for i in s for j in (i, m.bar[i])}, {"Q": fam, "u": fam}))
        print("  coloured scalars", coloured(m, flat), flush=True)
        for x in raw["vacua"] if (name, point) == (610, "gauge") else ():
            v = Vacuum(m, NEED, top=6)
            print("  stored vacuum", [m.S[i]["k"] for i in x], "F sources to degree 6:",
                  len(v.sources(x)), "mixed quartic sources:", len(v.mixed(x)), v.report(x))
        if args.vacua and (name, point) == (610, "gauge"):
            r, f = Vacuum(m, NEED).search(args.vacua)
            print("  search: rounds", r, "sets without sources", len(f))
            v = Vacuum(m, NEED, top=5)                         # the cuts of one help the next
            for need in ({"Q": 1, "u": 1, "e": 1, "d": 2, "L": 2}, {"Q": 1}, {"u": 1}, {"e": 1},
                         {"d": 3, "L": 3}, {"d": 4, "L": 4}):
                print("  no mixed source, masses", need, v.decide(need, args.vacua), flush=True)


if __name__ == "__main__":
    main()
