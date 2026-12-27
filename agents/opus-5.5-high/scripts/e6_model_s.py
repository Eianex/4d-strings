"""Model S (orbit 0 with Wilson lines, r6045-audit): identity, extras, masses, vacuum, proton.

`States`   Hamiltonian enumeration of verify_610_hamiltonian.py at the rational point of orbit 0
           and at the stored S. Left-handed fields with exact charges q (6 q integer, basis dual to
           I), sector, H-momentum and class of the right-moving A2 momentum of plane 2, from the
           Narain lattice itself (`a2_norm`), not from the older table.
`identify` isometry between these fields and the table of R6000 for each of its 18 hypercharge
           witnesses (abelian charges, sector, colour / weak / family role, Y, equality of A2
           classes). If it exists, S is the model of R6001-R6043 on its plane-3 moduli space.
`Rules`    exact selection rules at S. The plane-3 moduli (M, Cartan of the three A0) are neutral,
           and on, so any number of them may be inserted; a term keeps
             the 14 charges; the twist mod 6; H-momentum in planes 1 and 2 (every field has
             r1 + r2 + r3 = -1 and all steps go up: sum r_i <= -1 integer); the A2 height mod 3;
             at least one theta field or degree 3 (terms without theta fields are inherited from the
             N = 4 parent, cubic).
           These are necessary conditions. `order` = fewest fields switched on, moduli not counted.
`u1`       the neutral fields that no D-flat set contains, with an exact certificate.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python
     .../e6_model_s.py ORB0.pkl [--save]        (ORB0: setup(0) of e6_no_susy_orbits)
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cached_property
from math import gcd
from pathlib import Path

import e6_susy_shifts as ss
import exotics as ex
import networkx as nx
import numpy as np
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from sympy.matrices.normalforms import smith_normal_decomp

from strings4d import e6_three_three_one as m

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_model_s.json"
R = {"t1": (Fr(-1, 6), Fr(-1, 3), Fr(-1, 2)), "t3": (Fr(-1, 2), Fr(0), Fr(-1, 2)),
     "P1": (Fr(-1), Fr(0), Fr(0)), "P2": (Fr(0), Fr(-1), Fr(0)), "P3": (Fr(0), Fr(0), Fr(-1))}
TWIST = {"t1": 1, "t3": 3, "P1": 0, "P2": 0, "P3": 0}
LONG = {"theta1": "t1", "theta3": "t3", "plane1": "P1", "plane2": "P2", "plane3": "P3"}


def frac(x):
    return Fr(int(sp.Rational(x).p), int(sp.Rational(x).q))


class Field:
    def __init__(self, st, sec, q):
        self.sec, self.q, self.r, self.twist = sec, q, R[sec], TWIST[sec]
        d = st.dynkin(q)
        self.colour, self.weak, self.family = d[st.c], d[st.w], d[st.f]
        self.ab = st.abelian(q)
        self.t3 = int(2 * st.ip([Fr(x, 6) for x in q], st.weak_root))          # 2 T3
        y = sum(a * b for a, b in zip(q, st.y6, strict=True))
        assert y % 6 == 0
        self.y = y // 6                                                          # 6 Y
        self.height = [Fr(2, 3), Fr(-1, 3), Fr(-1, 3)][st.a2_class(q)] if sec == "t1" else Fr(0)
        self.name = None

    @property
    def neutral(self):
        return self.colour == (0, 0) and self.t3 == 0 and self.y == 0


class States:
    def __init__(self, path):
        raw = json.loads(ss.DATA.read_text())["Wilson line"]
        self.st = st = ss.Start(path)
        self.y6 = [int(x) for x in json.loads(raw["exact"]["6Y"])]
        self.fvec = [int(x) for x in json.loads(raw["exact"]["F"])]
        self.rule = next(r for r in st.rules(None) if np.allclose(r[0], self.fvec) and np.allclose(
            6 * (r[0] - st.colour_part(r[0], r[1]) - st.gi @ r[3]), self.y6))
        self.c, self.w = self.rule[1:3]
        self.f = 3 - self.c - self.w
        gi = ss.rational(st.gi)
        self.gi = [[frac(x) for x in gi.row(i)] for i in range(14)]
        self.simple = [[[int(round(x)) for x in s] for s in t] for t in st.simple]
        self.weak_root = [int(round(x)) for x in self.rule[3]]
        self.wilson = ss.Wilson(path, self.rule)
        self.plane = sp.Matrix([[sp.Rational(x) for x in r] for r in raw["plane"]])
        self._classes = []

    def ip(self, a, b):
        return sum(a[i] * self.gi[i][j] * b[j] for i in range(14) for j in range(14)
                   if a[i] and b[j])

    def dynkin(self, q):
        q = [Fr(x, 6) for x in q]
        return [tuple(int(2 * self.ip(q, s) / self.ip(s, s)) for s in t) for t in self.simple]

    def abelian(self, q):
        """Projection of the charge orthogonal to the roots of the three su(3)."""
        q = [Fr(x, 6) for x in q]
        for a, b in self.simple:                                  # a^2 = b^2 = 1, a.b = -1/2
            x, y = self.ip(q, a), self.ip(q, b)
            q = [t - Fr(2, 3) * ((2 * x + y) * s + (x + 2 * y) * u)
                 for t, s, u in zip(q, a, b, strict=True)]
        assert all(self.ip(q, s) == 0 for t in self.simple for s in t)
        return tuple(q)

    # ------------------------------------------------ class of the right-moving A2 momentum
    @cached_property
    def _lift(self):
        """(integer L with q L in Gamma and projection q on I, form on the A2 of plane 2)."""
        o = self.st.orb
        g, a = o.gram_l - o.gram_r, o.A
        d, u, v = smith_normal_decomp(g * o.I.basis.T, domain=sp.ZZ)
        assert all(abs(d[i, i]) == 1 for i in range(14))
        lift = v * sp.diag(*[d[i, i] for i in range(14)]).row_join(sp.zeros(14, 14)) * u
        w = sp.Symbol("w")
        rest = sp.Poly((w - 1) * (w + 1) * (w * w - w + 1), w)
        s, _, h = sp.gcdex(rest, sp.Poly(w * w + w + 1, w))
        pol = s * rest
        p = sum((co / h.as_expr() * a**k for (k,), co in pol.terms()), sp.zeros(28))
        assert p * p == p and p.rank() == 2
        return lift, -p * g * p.T

    def a2_norm(self, d):
        """Norm mod 2 of the A2 part of a Narain vector with charge d: 0 iff trivial class."""
        lift, form = self._lift
        n = sp.Matrix([d]) * lift
        return frac((n * form * n.T)[0]) % 2

    def a2_class(self, q):
        """Class 0, 1, 2 of a theta^1 state, up to a common shift and a sign."""
        if not self._classes:
            self._classes = [q]
        for k, r in enumerate(self._classes):
            d = [a - b for a, b in zip(q, r, strict=True)]
            assert not any(x % 6 for x in d)
            if self.a2_norm([x // 6 for x in d]) == 0:
                return k
        self._classes.append(q)
        assert len(self._classes) <= 3
        return len(self._classes) - 1

    # ------------------------------------------------ spectra
    def left(self, plane=None):
        """({sector: Counter of 6 x charge}) of left-handed fermions, 'gaugino' included."""
        w = self.wilson
        gr = w.orb.gram_r if plane is None else w.right(plane)
        w.m.gr = np.array(gr.tolist(), float)
        w.m.gl = np.array((w.form + gr).tolist(), float)
        out = defaultdict(Counter)
        for a in range(4):
            for (q, r), n in w.m.states(a, 0).items():
                if abs(r[0]) != 3 or (a in (0, 3) and r[0] < 0):
                    continue
                s = 1 if r[0] > 0 else -1
                up = [j for j in range(3) if s * r[j + 1] > 0]
                sec = f"t{a}" if a else "gaugino" if len(up) == 3 else f"P{up[0] + 1}"
                out[sec][tuple(s * int(x) for x in q)] += n
        return out

    def fields(self, plane=None):
        return [Field(self, sec, q) for sec, c in self.left(plane).items() if sec != "gaugino"
                for q, n in sorted(c.items()) for _ in range(n)]


# ------------------------------------------------------------------ the table of R6000

def compare(nodes, ip, same):
    g = nx.Graph()
    for i, x in enumerate(nodes):
        g.add_node(i, l=x["label"])
    for i, j in itertools.combinations(range(len(nodes)), 2):
        g.add_edge(i, j, l=(ip(nodes[i]["u"], nodes[j]["u"]), same(nodes[i], nodes[j])))
    return g


def table_nodes(key, witness):
    t, sym = m.load()[key], m.load_symmetry()
    c, w, y = t["witnesses"][witness]
    cls = m.right_classes(sym, t, sym["shifts"][key]["h"])
    inv = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in t["gram"]]).inv()
    inv = [[frac(x) for x in inv.row(i)] for i in range(12)]

    def ip(a, b):
        return sum(a[i] * inv[i][j] * b[j] for i in range(12) if a[i] for j in range(12) if b[j])
    out = []
    for x in ex.build_fields(t):
        if any(x.q):
            role = (c, w, 3 - c - w).index(int(x.name[1])) if x.sector == "theta1" else None
            a2, d4 = cls[int(x.name[1])][int(x.name.split("_")[1])] if role is not None else (0, 0)
            out.append({"label": (LONG[x.sector], role, m.dot(x.q, y)), "u": x.q, "name": x.name,
                        "a2": a2, "d4": d4})
    return out, ip


def d4_partition(nodes, order):
    k = [nodes[i]["d4"] for i in order]
    return [[a == b for b in k] for a in k]


def identify(st, fields):
    """Names of the fields in the table of R6000 (first witness), after testing all witnesses."""
    seen, nodes = set(), []
    for x in fields:
        if not any(x.ab) or (x.sec, x.ab) in seen:
            continue
        seen.add((x.sec, x.ab))
        reps = [x.colour, x.weak, x.family]
        role = next((i for i, r in enumerate(reps) if r != (0, 0)), None)
        y = sum(a * Fr(b, 6) for a, b in zip(x.ab, st.y6, strict=True))
        nodes.append({"label": (x.sec, role, y), "u": x.ab, "a2": st.a2_class(x.q) if
                      x.sec == "t1" else 0})

    def same(a, b):
        return a["label"][0] != "t1" or b["label"][0] != "t1" or a["a2"] == b["a2"]

    def match(a, b):
        return a["l"] == b["l"]
    mine, ok, names, part = compare(nodes, st.ip, same), 0, None, None
    witnesses = m.load()[ex.CANON]["witnesses"]
    for i in range(len(witnesses)):
        tab, ip = table_nodes(ex.CANON, i)
        gm = nx.isomorphism.GraphMatcher(mine, compare(tab, ip, same), node_match=match,
                                         edge_match=match)
        if not gm.is_isomorphic():
            continue
        ok += 1
        t1 = [k for k in range(len(nodes)) if nodes[k]["label"][0] == "t1"]
        p = d4_partition(tab, [gm.mapping[k] for k in t1])
        if names is None:
            names, part = {(nodes[k]["label"][0], nodes[k]["u"]): tab[j]["name"]
                           for k, j in gm.mapping.items()}, p
            auto = nx.isomorphism.GraphMatcher(mine, mine, node_match=match, edge_match=match)
            autos = [a for a in auto.isomorphisms_iter()]
            d4 = {k: tab[gm.mapping[k]]["d4"] for k in t1}
            keep = all((d4[a] == d4[b]) == (d4[u[a]] == d4[u[b]]) for u in autos
                       for a, b in itertools.combinations(t1, 2))
        assert p == part                                     # the D4 classes agree as well
    for x in fields:
        x.name = names.get((x.sec, x.ab))
        if x.name is None:
            kk = [i for i, r in enumerate((x.colour, x.weak, x.family)) if r != (0, 0)]
            x.name = {"t3": "T3", "P1": "T1", "P2": "Tb"}[x.sec] if len(kk) == 3 else (
                {"t3": "N3", "P3": "N0"}[x.sec] + ("cwf"[kk[0]] if kk else ""))
    return {"nodes": len(nodes), "witnesses matched": ok, "of": len(witnesses),
            "automorphisms": len(autos), "all keep the D4 classes": keep}


# ------------------------------------------------------------------ selection rules

def primitive(v):
    den = int(np.lcm.reduce([Fr(x).denominator for x in v]))
    v = [int(x * den) for x in v]
    g = gcd(*v)
    return [x // g for x in v]


class Rules:
    def __init__(self, on, cap=12):
        """on: list of fields with a vev."""
        self.on, self.cap = list({(x.sec, x.q): x for x in on}.values()), cap
        on = self.on
        n = len(on)
        rows = [[x.q[i] for x in on] + [0] * 4 for i in range(14)]
        rows.append([x.twist for x in on] + [-6, 0, 0, 0])
        rows.append([int(6 * x.r[0]) for x in on] + [0, 6, 0, 0])             # sum r1 + s1 = -1
        rows.append([int(6 * x.r[1]) for x in on] + [0, 0, 6, 0])
        rows.append([int(3 * x.height) for x in on] + [0, 0, 3, -9])          # heights + s2 = 0 (3)
        self.a = np.array(rows, float).reshape(18, n + 4)
        self.memo = {}

    def order(self, *off):
        """Fewest vevs that complete the fields ``off`` to a term allowed at S, or None."""
        key = tuple(sorted((x.sec, x.q) for x in off))
        if key in self.memo:
            return self.memo[key]
        n = len(self.on)
        rhs = [-sum(x.q[i] for x in off) for i in range(14)]
        rhs += [-sum(x.twist for x in off), -6 - sum(int(6 * x.r[0]) for x in off),
                -6 - sum(int(6 * x.r[1]) for x in off), -sum(int(3 * x.height) for x in off)]
        cons = [LinearConstraint(self.a, rhs, rhs)]
        th = sum(x.sec == "t1" for x in off)
        cost = np.r_[np.ones(n), np.zeros(4)]
        if not th:                             # without theta fields only cubic terms survive
            cons.append(LinearConstraint(np.r_[[x.sec == "t1" for x in self.on], np.zeros(4)][
                None].astype(float), 1, np.inf))
        s = milp(cost, constraints=cons, integrality=np.ones(n + 4), bounds=Bounds(
            np.r_[np.zeros(n + 3), -60], np.r_[np.full(n, self.cap), 60, 60, 60, 60]))
        out = None if s.x is None else round(s.fun)
        self.last = None if s.x is None else [(self.on[i], round(s.x[i])) for i in range(n)
                                              if s.x[i] > .5]
        self.memo[key] = out
        return out


def flat(on):
    """Positive integers n_i with sum n_i q_i = 0 on the charged fields, or None."""
    ch = [x for x in on if any(x.q)]
    a = np.array([x.q for x in ch], float).T
    s = milp(np.ones(len(ch)), constraints=LinearConstraint(a, 0, 0),
             integrality=np.ones(len(ch)), bounds=Bounds(1, 60))
    return None if s.x is None else [round(x) for x in s.x]


def certificate(st, fields):
    """(functional u on the charges, exact; fields never on) for D-flatness at S."""
    ch = list({(x.sec, x.q): x for x in fields if x.neutral and any(x.q)}.values())
    a, n = np.array([x.q for x in ch], float).T, len(ch)
    s = linprog(np.r_[np.zeros(n), -np.ones(n)], A_eq=np.c_[a, np.zeros((14, n))],
                b_eq=np.zeros(14), A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n),
                bounds=[(0, None)] * n + [(0, 1)] * n)
    on = [x for i, x in enumerate(ch) if s.x[n + i] > .5]
    off = [x for x in ch if x not in on]
    null = sp.Matrix.hstack(*sp.Matrix([x.q for x in on]).nullspace()).T
    gi = ss.rational(st.st.gi)
    fixed = [sp.Matrix([s]) * gi for s in st.simple[st.c]] + [sp.Matrix([st.weak_root]) * gi,
                                                             sp.Matrix([st.y6])]
    co = (sp.Matrix.vstack(*fixed) * gi.inv() * null.T).nullspace()
    assert (null.rows, len(co)) == (5, 1)
    u = primitive([frac(x) for x in co[0].T * null])

    def val(x):
        return Fr(sum(a * b for a, b in zip(x.q, u, strict=True)), 6)
    if val(off[0]) < 0:
        u = [-x for x in u]
    assert all(val(x) == 0 for x in on) and all(val(x) > 0 for x in off)
    return u, val, on, off


# ------------------------------------------------------------------ vacua

W3 = ((-1, 0), (0, 1), (1, -1))                  # weights of the family antitriplet, directions 0-2
X2ALL = [(f"X2_{i}", g) for i in (2, 4, 6, 7, 8) for g in range(3)]
VACUA = {
    # R6017 with M, A0_w, A0_F at the values of S (these are not listed: they are moduli of S)
    "I (R6017)": [("U2_1", 0), ("U2_6", 0), ("X2_0", 0), ("X2_1", 2), ("X2_2", 1), ("X2_3", 1),
                  ("X2_4", 2), ("X2_5", 0), ("X2_6", 1), ("X2_7", 2), ("X2_8", 0), ("N3", 0)],
    # R6019
    "II (R6019)": [("S3_1", 0), ("S3_2", 0), ("S3_7", 0), ("U2_1", 0), ("U2_6", 0), ("X2_0", 2),
                   ("X2_1", 1), ("X2_2", 0), ("X2_3", 0), ("X2_4", 1), ("X2_5", 2), ("X2_6", 2),
                   ("X2_7", 0), ("X2_8", 1)],
    # smallest set with quark and lepton masses and no F-term (mixed-integer search)
    "III": [("S3_1", 0), ("S3_2", 0), ("S3_7", 0), ("X2_2", 2), ("X2_4", 0), ("X2_6", 1)],
    # largest set found with no source below order 9 (not proved to be the largest)
    "IV": [("U2_1", 0), ("U2_6", 0), ("S3_5", 0), ("S3_7", 0), ("N3", 0), *X2ALL,
           *(("N3f", w) for w in ((-1, -1), (1, -2), (-2, 1), (2, -1), (-1, 2), (1, 1)))]}


class Vacua:
    def __init__(self, st, fields):
        self.fields = fields
        self.u, self.uval, self.on, self.off = certificate(st, fields)
        one = next(x.colour for x in fields if x.y == 1)
        bar = tuple(-a for a in one)

        def sel(y, t3, colour):
            return [x for x in fields if (x.y, x.t3, x.colour) == (y, t3, colour)]
        no = (0, 0)
        self.k = {"Q": sel(1, 1, one), "u": sel(-4, 0, bar), "d": sel(2, 0, bar),
                  "D": sel(-2, 0, one), "L": sel(-3, -1, no), "L+": sel(-3, 1, no),
                  "Hu": sel(3, 1, no), "Hu-": sel(3, -1, no), "e": sel(6, 0, no),
                  "ebar": sel(-6, 0, no)}
        o = next(x for x in fields if x.name == "N3c" and any(x.q))
        self.octets = [[x for x in fields if x.name in ("N3c", "N0c") and x.q == tuple(
            s * a for a in o.q)] for s in (1, -1)]
        self.triplets = [sel(0, s, no) for s in (2, -2)]
        self.weights = sorted({x.colour for x in fields if x.y == 1})
        self.neutral = list({(x.sec, x.q): x for x in fields if x.neutral and x.sec[0] != "P" or
                             x.neutral and any(x.q)}.values())
        self.n3 = next(x for x in fields if x.sec == "t3" and not any(x.q))

    def pick(self, spec):
        def ok(x, n, g):
            return x.name == n and (n[:2] != "X2" or x.family == W3[g]) and (
                n != "N3f" or x.family == g)
        return [self.n3 if n == "N3" else next(x for x in self.fields if ok(x, n, g))
                for n, g in spec]

    def coloured(self, name, i, t3=None):
        y, s = {"Q": (1, 1), "u": (-4, -1), "d": (2, -1), "D": (-2, 1)}[name]
        c = tuple(s * a for a in self.weights[i])
        return [x for x in self.fields if x.y == y and x.colour == c and t3 in (None, x.t3)]

    def analyse(self, on, cap=20):
        """Orders (number of vevs) of everything that matters on the direction ``on``."""
        rules, k = Rules(on, cap), self.k

        def orders(*groups):
            return Counter(rules.order(*t) for t in itertools.product(*groups))

        def grid(a, b, *c):
            return [[rules.order(x, y, *c) for y in b] for x in a]
        out = {"|vev|^2": flat(on), "rank": int(np.linalg.matrix_rank(
            np.array([x.q for x in on], float))), "W": rules.order(),
            "F": Counter((x.name, o) for x in self.neutral if (o := rules.order(x)) is not None)}
        src = [x for x in self.neutral if rules.order(x) is not None]
        out["masses of the fields with F"] = ranks(grid(src, self.neutral)) if src else {}
        for n, a, b in (("D d", k["D"], k["d"]), ("Hu L", k["Hu"], k["L"]),
                        ("e ebar", k["e"], k["ebar"]), ("octets", *self.octets),
                        ("triplets", *self.triplets)):
            out["mass " + n] = ranks(grid(a, b))
        for n, a, b, h in (("up", "Q", "u", "Hu-"), ("down", "Q", "d", "L"),
                           ("lepton", "L+", "e", "L")):
            m = {x.name: grid(k[a], k[b], x) for x in k[h]}
            out[n] = {x: ranks(y) for x, y in m.items()}
            best = [[min((y[i][j] for y in m.values() if y[i][j] is not None), default=None)
                     for j in range(len(k[b]))] for i in range(len(k[a]))]
            out[n]["any"] = ranks(best)
        c = self.coloured
        for n, a, b in (("D d N", k["D"], k["d"]), ("Hu L N", k["Hu"], k["L"])):
            ms = [grid(a, b, x) for x in self.off]
            out[n] = ranks([[min((y[i][j] for y in ms if y[i][j] is not None), default=None)
                             for j in range(len(b))] for i in range(len(a))])
        out["u d d"] = orders(c("u", 0), c("d", 1), c("d", 2))
        out["Q L d"] = orders(c("Q", 0, 1), k["L"], c("d", 0))
        out["L L e"] = orders(k["L+"], k["L"], k["e"])
        out["Q Q D"] = orders(c("Q", 0, 1), c("Q", 1, -1), c("D", 2))
        out["u e D"] = orders(c("u", 0), k["e"], c("D", 0))
        out["Q Q Q L"] = orders(c("Q", 0, 1), c("Q", 1, -1), c("Q", 2, 1), k["L"])
        out["u u d e"] = orders(c("u", 0), c("u", 1), c("d", 2), k["e"])
        return out


def ranks(m):
    """{order: generic rank of the entries up to that order}, only where the rank grows."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    out, last = {}, 0
    for k in sorted({x for r in m for x in r if x is not None}):
        a = csr_matrix([[int(x is not None and x <= k) for x in r] for r in m])
        n = int((maximum_bipartite_matching(a) >= 0).sum())
        if n > last:
            out[k] = last = n
    return out


# ------------------------------------------------------------------ quotients (-1)^F e(p.delta)

def quotients(path, st):
    """Net families of every quotient of S by (-1)^F and a shift that keeps F, colour and weak.

    Twisted-odd sectors theta, theta^3 (the only ones with chiral matter, `sample` tests it on the
    others), for both signs s of the discrete torsion. Returns {(shift, s): (net, border)}."""
    import e6_charge_rule as cr
    import e6_no_susy as ns
    import verify_610_hamiltonian as vh
    b, d, rep = st.st, st.st.d, st.st.rep
    fvec, wk = np.array(st.fvec, float), np.array(st.weak_root)
    ok = np.round(d @ b.g @ fvec).astype(int) % 2 == 0
    for x in [*st.simple[st.c], wk]:
        ok &= d @ np.array(x) % 2 == 0
    roots = [np.array(x, float) for x in [*st.simple[st.c], wk, *st.simple[st.f]]]
    lab = ns.weyl_classes(d, roots, b.gi)
    first = {}
    for i in np.flatnonzero(ok):
        first.setdefault(lab[i], int(i))
    mo = vh.Model(cr.Start(path).orb, rep[0], 1)
    gr = st.wilson.right(st.plane)
    mo.gr = np.array(gr.tolist(), float)
    mo.gl = np.array((st.wilson.form + gr).tolist(), float)

    def net(i, s, sectors):
        mo.s, mo.delta, mo.seen = s, np.array(rep[i], float) / 2 @ mo.ib, Counter()
        f = Counter()
        for k in sectors:
            for (q, r), n in mo.states(*k).items():
                if abs(r[0]) == 3 and (k[0] in (1, 2) or r[0] > 0):
                    f[tuple(int(x) * (1 if r[0] > 0 else -1) for x in q)] += n
        c = b.content(f, st.rule)[0] if f else {}
        smo = ((1, 0, 1, 1), (0, 1, 0, -4), (0, 1, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6))
        return tuple(c.get(k, 0) - c.get((k[1], k[0], k[2], -k[3]), 0) for k in smo)
    border = {i: not (np.round(b.g @ d[i]).astype(int) % 2).any() for i in first.values()}
    odd, even = ((1, 0), (1, 1), (3, 0), (3, 1)), ((0, 0), (0, 1), (2, 0), (2, 1))
    out = {(i, s): (net(i, s, odd), border[i]) for i in first.values() for s in (1, -1)}
    sample = [net(*k, even) for k in list(out)[::61]]
    full = {k: tuple(a + b for a, b in zip(v[0], net(*k, even), strict=True))
            for k, v in out.items() if v[0][0] == v[0][1] and abs(v[0][0]) == 3}
    return {"shifts": int(ok.sum()), "classes": len(first), "classes on the border": sum(
        border.values()), "net (Q, u, d, L, e), border": Counter(out.values()),
        "even sectors, sample": Counter(sample),
        "Q and u net 3: all sectors, border, 2 delta": [
            [v, out[k][1], k[1], str(d[k[0]].tolist())] for k, v in full.items()]}


# ------------------------------------------------------------------ output

def twins(v):
    """(u d d, L H e, L H e with the total class of a u d d), one weight per field name."""
    def by(kind, pre):
        return {x.name: x for x in v.k[kind] if x.name.startswith(pre)}
    d, u = by("d", "X0"), by("u", "X0")
    ld, e = {n: x for n, x in by("L", "X1").items()}, by("e", "X1")

    def proj(xs):                      # abelian charges, twist and A2 height + H-momentum
        return (*(sum(c) for c in zip(*(x.ab for x in xs), strict=True)), sum(
            int(3 * x.height) - int(3 * x.r[1]) for x in xs) % 3, sum(x.twist for x in xs) % 6)
    a = [proj((*p, x)) for p in itertools.combinations(d.values(), 2) for x in u.values()]
    b = [proj((*p, x)) for p in itertools.combinations(ld.values(), 2) for x in e.values()]
    return len(a), len(b), sum(x in set(a) for x in b)


def gravitini():
    """Untwisted right-moving spinor weights left invariant by theta, up to sign."""
    v = (Fr(1, 6), Fr(1, 3), Fr(-1, 2))
    return sum((sum(s * x for s, x in zip(e, v, strict=True)) / 2).denominator == 1
               for e in itertools.product((1, -1), repeat=3)) // 2


def plain(x):
    if isinstance(x, dict):
        return {" ".join(map(str, k)) if isinstance(k, tuple) else str(k): plain(v)
                for k, v in sorted(x.items(), key=lambda t: str(t[0]))}
    if isinstance(x, (list, tuple)):
        return [plain(a) for a in x]
    return x if isinstance(x, (int, str, bool, type(None))) else str(x)


def main(path, save=False, quot=True):
    st = States(path)
    rational, at_s = st.left(), st.left(st.plane)
    old = st.fields()
    out = {"Weyl by sector": {n: {k: sum(c.values()) for k, c in x.items()}
                              for n, x in (("rational", rational), ("S", at_s))},
           "gravitini": gravitini(), "identity": identify(st, old)}
    name = {(x.sec, x.q): x.name for x in old}
    new = st.fields(st.plane)
    for x in new:
        x.name = name[x.sec, x.q]
    lost = Counter((x.sec, x.q) for x in old) - Counter((x.sec, x.q) for x in new)
    out["lost chirals"] = Counter(k[0] for k in lost.elements())
    p1, p2 = [Counter({q: n for (s, q), n in lost.items() if s == p}) for p in ("P1", "P2")]
    out["lost plane 1 = - lost plane 2"] = p1 == Counter({tuple(-a for a in q): n
                                                          for q, n in p2.items()})
    v = Vacua(st, new)
    out["u"] = v.u
    out["3 U' by 6Y and name"] = Counter((x.y, x.name[:2], str(3 * v.uval(x) / v.uval(v.off[0]) *
                                          Fr(5, 3))) for x in new)
    out["fields"] = {k: Counter(x.name for x in f) for k, f in v.k.items()}
    out["charges"] = {"on": [str(list(x.q)) for x in v.on],
                      "never": [str(list(x.q)) for x in v.off],
                      **{k: [str(list(x.q)) for x in v.k[k]] for k in ("D", "d", "Hu", "L")}}
    out["neutral charged weights on / never"] = [len(v.on), Counter(x.name for x in v.off)]
    out["u d d, L H e, twins"] = twins(v)
    out["vacua"] = {n: v.analyse(v.pick(p)) for n, p in VACUA.items()}
    out["vacua"]["all D-flat fields"] = v.analyse([*v.on, v.n3])
    # not D-flat: N can only be on once supersymmetry is broken
    for x in v.off:
        out["vacua"][f"I + N ({x.name}), broken supersymmetry"] = v.analyse(
            [*v.pick(VACUA["I (R6017)"]), x])
    if quot:
        out["quotients"] = quotients(path, st)
    elif DATA.exists():                                       # keep the stored census
        out["quotients"] = json.loads(DATA.read_text()).get("quotients")
    out = plain(out)
    print(json.dumps(out, indent=1))
    if save:
        DATA.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], "--save" in sys.argv, "--no-quotients" not in sys.argv)
