"""Can continuous charges keep the H_u of the cubic top light at all orders in content 28, with heavy
extra pairs and rank-3 Yukawa matrices? (task a2cubed-28-cone)

A = neutral fields with a vev, y = vector of charges with y . q >= 0 on A. A term X (vevs) needs
y . q(X) <= 0, and is absent at all orders if y . q(X) > 0. Charges are exact integers; `Cone` is the
mixed-integer program over (A, y, matchings), with D = 0 and the Fayet-Iliopoulos term.
Run: PYTHONPATH=.:../../../src python FILE MODE FIELDS ...
  FIELDS is written by a2cubed_flat_fields.py for row 28
"""

import functools
import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import a2cubed_flat_lib as fl
import a2cubed_flat_masses as fm
import a2cubed_flat_search as fs
import numpy as np
import scipy.sparse as ss
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp

DATA = Path(__file__).resolve().parents[1] / "data"
UNIT = 2592 * 6


class Content:
    """Highest-weight copies by type, charges without colour and weak part, and the matter parity."""

    def __init__(self, path, parity=True):
        self.f = f = fl.Fields(path)
        self.q = np.array([fl.project(f, i) for i in range(f.n)], dtype=np.int64)
        self.of = f.of
        self.top = sorted({h for _, _, h, bad in fl.top(f) if not bad})
        self.odd = np.zeros(f.n, int)
        self.name = {}
        if parity:
            self.read_parity()
        s, t = {}, {}
        for k, v in f.of.items():
            s[k] = [i for i in v if not self.odd[i]]
            t[k] = [i for i in v if self.odd[i]]
        self.s = s["1"]
        if parity and self.odd[self.top[0]]:
            # stored up to a hypercharge phase: "even" is the class of the Higgs doublets here
            for k in "HL":
                s[k], t[k] = t[k], s[k]
        self.even, self.odds = s, t
        self.clash = [p for u in f.up[3:] for p in u.items() if p[0] in self.s and p[1] in self.s]

    def read_parity(self):
        """Phases of data/a2cubed_28_sets.json, by the identifiers of a2cubed_check_fields.json."""
        d = json.loads((DATA / "a2cubed_28_sets.json").read_text(encoding="utf8"))
        ph = next(v for k, v in d.items() if k.startswith("parity of every field"))
        old = json.loads((DATA / "a2cubed_check_fields.json").read_text(encoding="utf8"))
        ids = {}
        for m in old["content 28"]["fields"]:
            for c, q in enumerate(m["components"]):
                key = tuple(m["sector"]), tuple(-t for t in m["6 r_B"][1:]), tuple(q)
                ids.setdefault(key, []).append(f"{m['id']}.{c}")
        for i, a in enumerate(self.f.d["fields"]):
            x = ids[tuple(a["g"]), tuple(a["R"]), tuple(a["q432"])]
            assert len({ph[n] for n in x}) == 1, "twins with different parity"
            self.name[i] = x[0] if len(x) == 1 else "/".join(x)
            self.odd[i] = ph[x[0]]


@functools.cache
def content(path, parity=True):
    return Content(path, parity)


class Cone:
    def __init__(self, c, flat=True, eps=0.02, big_v=300.0, sup=None):
        self.terms = []  # (binary, fields) of every entry of a matching
        self.sup, self.op = sup, {}  # sup: {(kind, fields): minimal supports}, else charges only
        self.c, self.rows, self.lb, self.ub, self.int = c, [], [], [], []
        self.q = c.q / UNIT
        self.big = 1.01 * 3 * np.abs(self.q).sum(1).max()  # |y| <= 1, at most three fields
        n = len(c.s)
        self.on = dict(zip(c.s, self.new(n, 0, 1, 1), strict=True))
        self.y = self.new(self.q.shape[1], -1, 1, 0)
        for i in c.s:
            self.add(self.dot([i]) | {self.on[i]: -self.big}, -self.big, np.inf)
        if flat:
            v = dict(zip(c.s, self.new(n, 0, np.inf, 0), strict=True))
            x, t = c.f.x / 2592, c.f.t / 2592
            for k in range(x.shape[1]):
                self.add({v[i]: x[i, k] for i in c.s if x[i, k]}, -t[k], -t[k])
            for i in c.s:
                self.add({v[i]: 1, self.on[i]: -big_v}, -np.inf, 0)
                self.add({v[i]: 1, self.on[i]: -eps}, 0, np.inf)
            for a, b in c.clash:
                self.add({self.on[a]: 1, self.on[b]: 1}, 0, 1)
        else:  # y . t <= 0 is what D = 0 leaves of it
            t = c.f.t / 2592
            self.add({self.y[k]: v for k, v in enumerate(t) if v}, -np.inf, 0)

    def new(self, n, lo, hi, integer):
        k = len(self.lb)
        self.lb += [lo] * n
        self.ub += [hi] * n
        self.int += [integer] * n
        return range(k, k + n)

    def add(self, row, lo, hi):
        self.rows.append((row, lo, hi))

    def dot(self, fields):
        v = self.q[list(fields)].sum(0)
        return {self.y[k]: a for k, a in enumerate(v) if a}

    def forbid(self, fields, margin=1e-2):
        self.add(self.dot(fields), margin, np.inf)

    def match(self, terms, rows, cols, need, gate=None):
        """Matching of size `need` (or need * gate variable) by terms (row, column, fields, gate)."""
        by, z = {}, {}
        for r, k, x, g in terms:
            v = self.new(1, 0, 1, 1)[0]
            self.terms.append((v, x))
            self.add(self.dot(x) | {v: self.big}, -np.inf, self.big)
            if self.sup is not None:
                self.add({v: 1} | {self.support(m): -1 for m in self.sup.get(x, ())}, -np.inf, 0)
            if g is not None:
                self.add({v: 1, g: -1}, -np.inf, 0)
            by.setdefault(("r", r), {})[v] = 1
            by.setdefault(("c", k), {})[v] = 1
            z[v] = 1
        assert {k[1] for k in by} <= set(rows) | set(cols)
        for r in by.values():
            self.add(r, 0, 1)
        self.add(
            z | ({} if gate is None else {gate: -need}), 0 if gate is not None else need, np.inf
        )

    def support(self, m):
        """Variable that is 1 only if all the fields of m have a vev."""
        if m not in self.op:
            self.op[m] = self.new(1, 0, 1, 0)[0]
            for i in m:
                self.add({self.op[m]: 1, self.on[i]: -1}, -np.inf, 0)
        return self.op[m]

    def solve(self, limit=120, gap=0.5, goal=-1):
        a = ss.lil_matrix((len(self.rows), len(self.lb)))
        for r, (row, _, _) in enumerate(self.rows):
            for k, v in row.items():
                a[r, k] = v
        c = np.zeros(len(self.lb))
        c[list(self.on.values())] = goal
        lo, hi = (np.array([r[k] for r in self.rows], float) for k in (1, 2))
        r = milp(
            c,
            constraints=LinearConstraint(a.tocsr(), lo, hi),
            integrality=self.int,
            bounds=Bounds(self.lb, self.ub),
            options={"time_limit": float(limit), "mip_rel_gap": gap},
        )
        self.status, self.x = r.status, r.x
        return None if r.x is None else [i for i, k in self.on.items() if r.x[k] > 0.5]


PARTS = ("d", "e", "up", "down", "lepton")


def program(
    c, h, parts=PARTS, protect=True, block=None, extra=(), flat=True, sup=None, maker=None, loose=False
):
    """The conditions of the report. h: H_u of the cubic top. block = (H rows, L columns) of zeros."""
    p = maker(c) if maker else Cone(c, flat, 0 if loose else 0.02, sup=sup)
    if loose:
        p.rows = [r for r in p.rows if r[0] not in [{p.on[a]: 1, p.on[b]: 1} for a, b in c.clash]]
    ev, od = c.even, c.odds
    hs, ls = ev["H"], ev["L"]
    u, w = block or ([h], ls)
    if protect:
        for i, j in itertools.product(u, w):
            p.forbid([i, j])
    # light H_d: L_j is part of it only if the other pairs are massive without it
    gate = dict(zip(ls, p.new(len(ls), 0, 1, 1), strict=True))
    p.gates = gate
    p.add(dict.fromkeys(gate.values(), 1), 1, np.inf)
    lone = dict(zip(u, p.new(len(u), 0, 1, 1), strict=True))  # the same for H_u, h included
    p.add({lone[h]: 1}, 1, 1)
    for j, i in [(j, None) for j in ls] + [(None, i) for i in u if block]:
        a = [k for k in hs if (k != i if i is not None else k not in u or block)]
        b = [k for k in ls if k != j]
        n = len(hs) - 1
        t = [(r, k, (r, k), None) for r in a for k in b]
        p.match(t, a, b, n, gate[j] if j is not None else lone[i])
    if od["H"]:
        t = [(i, j, (i, j), None) for i in od["H"] for j in od["L"]]
        p.match(t, od["H"], od["L"], len(od["H"]))
    for k, a, b in (("d", "dc", "d"), ("e", "ec", "e")):
        for s in (ev, od):
            if k in parts and s[a]:
                t = [(i, j, (i, j), None) for i in s[a] for j in s[b]]
                p.match(t, s[a], s[b], len(s[a]))
    if "up" in parts:
        t = [(i, j, (i, j, k), g) for k, g in lone.items() for i in ev["Q"] + od["Q"]
             for j in ev["u"] + od["u"]]  # fmt: skip
        p.match(t, c.of["Q"], c.of["u"], 3)
    if "down" in parts:
        r = c.of["Q"] + od["dc"]
        t = [(i, j, (i, j, k), g) for k, g in gate.items() for i in c.of["Q"] for j in od["d"]]
        t += [(i, j, (i, j), None) for i in od["dc"] for j in od["d"]]
        p.match(t, r, od["d"], len(r))
    if "lepton" in parts:
        r, k = od["L"] + od["ec"], od["H"] + od["e"]
        t = [(i, j, (i, j, m), g) for m, g in gate.items() for i in od["L"] for j in od["e"]]
        t += [(i, j, (i, j), None) for i in od["L"] for j in od["H"]]
        t += [(i, j, (i, j), None) for i in od["ec"] for j in od["e"]]
        t += [(i, j, (i, j, m), g) for m, g in lone.items() for i in od["ec"] for j in od["H"]]
        assert len(r) == len(k)
        p.match(t, r, k, len(r))
    for x in extra:
        p.match([(x[0], x[1], x, None)], [x[0]], [x[1]], 1)
    return p


def vector(c, on, h, ls):
    """Exact integer y with y . q >= 0 on the vevs and y . (H_u + L) > 0 for ls, or None."""
    low = fm.Masses(c.f, on, 0, ()).low
    return fs.covector(c.f, sorted(on), h, [low[j] for j in ls])


class Inside:
    """All mass and Yukawa entries inside a set A: possible at any order by charges (`cone`), and lowest
    order with every selection rule up to kmax vevs (99: none)."""

    def __init__(self, c, on, kmax):
        self.c, self.on, self.kmax = c, sorted(on), kmax
        self.mono = fl.Monomials(c.f, self.on, kmax) if kmax else None
        self.a = c.q[self.on].T / UNIT
        f = c.f
        down = [{b: a for a, b in u.items()} for u in f.up[:3]]
        # components of each copy by colour and weak weight: a term needs weights that add up to zero
        self.by = {}
        for i in range(f.n):
            todo, seen = [i], {i}
            while todo:
                j = todo.pop()
                self.by.setdefault((i, tuple(f.lab[j, :3])), j)
                for d in down:
                    if j in d and d[j] not in seen:
                        seen.add(d[j])
                        todo.append(d[j])

    WEIGHT = {
        "dd": ((0, 1, 0), (0, -1, 0)),
        "HL": ((0, 0, 1), (0, 0, -1)),
        "ee": ((0, 0, 0), (0, 0, 0)),
        "QuH": ((0, 1, 1), (0, -1, 0), (0, 0, -1)),
        "QdL": ((0, 1, 1), (0, -1, 0), (0, 0, -1)),
        "LeL": ((0, 0, 1), (0, 0, 0), (0, 0, -1)),
        "eHH": ((0, 0, 0), (0, 0, 1), (0, 0, -1)),
        "SS": ((0, 2, 0), (0, -2, 0)),
        "TT": ((0, 0, 2), (0, 0, -2)),
    }

    def possible(self, x):
        r = linprog(np.zeros(len(self.on)), A_eq=self.a, b_eq=-self.c.q[list(x)].sum(0) / UNIT,
                    bounds=(0, None), method="highs")  # fmt: skip
        return r.status == 0

    def order(self, kind, x, kmax=None):
        if not self.possible(x):
            return -1
        idx = [self.by[i, w] for i, w in zip(x, self.WEIGHT[kind], strict=True)]
        for k in range(max(0, 3 - len(x)), (kmax or self.kmax) + 1):
            if self.mono and self.mono.allowed(idx, k):
                return k
        return 99

    def table(self, kind, *lists):
        a = np.zeros([len(t) for t in lists], int)
        for i in itertools.product(*map(range, a.shape)):
            a[i] = self.order(kind, tuple(t[k] for t, k in zip(lists, i, strict=True)))
        return a


def supports(c, kmax, on=None):
    """{fields: minimal sets of vevs} of every term the program can use, with <= kmax vevs."""
    s, ev, od = Inside(c, on or c.s, kmax), c.even, c.odds
    lists = [
        ("HL", (ev["H"], ev["L"])),
        ("HL", (od["H"], od["L"])),
        ("ee", (c.of["ec"], c.of["e"])),
    ]
    lists += [("dd", (z["dc"], z["d"])) for z in (ev, od)]
    lists += [("SS", (c.of["S"], c.of["Sc"])), ("TT", (c.of["T"], c.of["T"]))]
    lists += [("QuH", (c.of["Q"], c.of["u"], ev["H"])), ("QdL", (c.of["Q"], od["d"], ev["L"]))]
    lists += [("LeL", (od["L"], c.of["e"], ev["L"])), ("eHH", (c.of["ec"], od["H"], ev["H"]))]
    out = {}
    for kind, t in lists:
        for x in itertools.product(*t):
            idx, got = [s.by[i, w] for i, w in zip(x, s.WEIGHT[kind], strict=True)], []
            for k in range(max(0, 3 - len(x)), kmax + 1):
                for m in map(frozenset, s.mono.allowed(idx, k)):
                    if not any(a <= m for a in got):
                        got.append(m)
            out[x] = [a for a in got if not any(b < a for b in got)]
    return out


def rank(a):
    r, k = linear_sum_assignment(-a.astype(int))
    return int(a[r, k].sum())


def study(c, on, kmax):
    """Orders of every matrix and the rank of each, with the light Higgs pair found by matching."""
    s, ev, od = Inside(c, on, kmax), c.even, c.odds
    h, out = c.top[0], {}
    mu = s.table("HL", ev["H"], ev["L"])
    out["mu"] = mu
    out["d even"] = s.table("dd", ev["dc"], ev["d"])
    out["d odd"] = s.table("dd", od["dc"], od["d"])
    out["L odd"] = s.table("HL", od["H"], od["L"])
    out["e"] = s.table("ee", c.of["ec"], c.of["e"])
    out["S"] = s.table("SS", c.of["S"], c.of["Sc"])
    out["T"] = s.table("TT", c.of["T"], c.of["T"])
    out["up"] = s.table("QuH", c.of["Q"], c.of["u"], ev["H"])
    out["down"] = s.table("QdL", c.of["Q"], od["d"], ev["L"])
    out["lepton"] = s.table("LeL", od["L"], c.of["e"], ev["L"])
    out["ec H_odd H_u"] = s.table("eHH", c.of["ec"], od["H"], ev["H"])
    row = ev["H"].index(h)

    def ranks(ok):
        r = {k: rank(ok(out[k])) for k in ("d even", "d odd", "L odd", "e", "S", "T")}
        m = ok(mu)
        r["mu entries of the top H_u"] = int(m[row].sum())
        rest = np.delete(m, row, 0)
        r["Higgs pairs without the top H_u"] = rank(rest)
        hd = [j for j in range(m.shape[1]) if rank(np.delete(rest, j, 1)) == len(rest)]
        r["light H_d made of"] = [ev["L"][j] for j in hd]
        r["up"] = rank(ok(out["up"][:, :, row]))
        dn = np.vstack([ok(out["down"][:, :, hd]).any(2), ok(out["d odd"])]) if hd else None
        r["down"] = rank(dn) - len(od["dc"]) if hd else 0
        if hd:
            n = len(od["H"])
            le = np.zeros((len(od["L"]) + len(c.of["ec"]), n + len(c.of["e"])), bool)
            k = len(od["L"])
            le[:k, :n], le[:k, n:] = ok(out["L odd"]).T, ok(out["lepton"][:, :, hd]).any(2)
            le[k:, :n], le[k:, n:] = ok(out["ec H_odd H_u"][:, :, row]), ok(out["e"])
            r["lepton"] = rank(le) - n - len(c.of["ec"])
        return r

    res = {"by charges, any order": ranks(lambda a: a >= 0)}
    for k in range(1, kmax + 1):
        res[k] = ranks(lambda a, k=k: (a >= 0) & (a <= k))
    return res, out


def stored(path, name="parity_light_higgs_31", kmax=6):
    c, t0 = content(path), time.time()
    d = json.loads((DATA / "a2cubed_flat_sets.json").read_text(encoding="utf8"))["sets"][name]
    on, y = d["index"], next(v for k, v in d.items() if k.startswith("covector"))
    low = fm.Masses(c.f, on, 0, ()).low
    print(name, len(on), "odd vevs", [i for i in on if c.odd[i]], "unbroken", fl.unbroken(c.f, on))
    print("y . q on A >= 0:", (c.f.x[on] @ y >= 0).all(), "| y . (H_u + L):",
          [int((c.f.x[c.top[0]] + c.f.x[low[j]]) @ y) for j in c.of["L"]])  # fmt: skip
    res, out = study(c, on, int(kmax))
    for k, v in res.items():
        print(k, v)
    for k in ("up", "down", "lepton"):
        print(k, out[k].tolist())
    print(round(time.time() - t0), "s")


def explicit(path, kmax=6, limit=500, parts=",".join(PARTS), both="", block=None, loose=0):
    """`program` with the terms of <= kmax vevs that pass all the selection rules. A set found here is
    explicit. both: S and T as well. loose: a field may be on with vev 0, and both components of a
    hidden doublet may be on, so that "impossible" (status 2) is as strong as it can be."""
    c, t0 = content(path), time.time()
    sup = supports(c, int(kmax))
    loose = bool(int(loose))
    if c.clash and not loose:  # one component of each hidden doublet
        bad = [frozenset(p) for p in c.clash]
        sup = {x: [m for m in v if not any(b <= m for b in bad)] for x, v in sup.items()}
    extra = [tuple(c.of["S"] + c.of["Sc"]), tuple(c.of["T"] * 2)] if both else ()
    p = program(c, c.top[0], parts.split(","), extra=extra, sup=sup, block=block, loose=loose)
    print("supports", sum(map(len, sup.values())), "variables", len(p.lb), "rows", len(p.rows),
          round(time.time() - t0), "s", flush=True)  # fmt: skip
    on = p.solve(float(limit), 0.5, 0)
    print("vevs <=", kmax, parts, both, block, "| status", p.status, on and len(on), on,
          round(time.time() - t0), "s", flush=True)  # fmt: skip
    return c, p, on


def tighten(p, free, margin):
    """Smallest big-M of every row `y . X against a binary`, over the y of |y| <= 1 with y . low >=
    margin and y . v >= 0 for v in free. Terms that no such y allows are switched off."""
    ys, r = list(p.y), len(p.y)
    a = [[-row.get(k, 0) for k in ys] for row, lo, hi in p.rows
         if lo == margin and hi == np.inf and set(row) <= set(ys)]  # fmt: skip
    n = len(a)
    a = np.array(a + [[-x for x in v] for v in free])
    b = np.r_[-margin * np.ones(n), np.zeros(len(free))]
    seen = {}

    def lowest(v):
        if v not in seen:
            z = linprog(np.array(v), A_ub=a, b_ub=b, bounds=(-1, 1), method="highs")
            seen[v] = z.fun if z.status == 0 else None
        return seen[v]

    off, out = 0, []
    if lowest((0.0,) * r) is None:
        return None
    for row, lo, hi in p.rows:
        k = [v for v in row if abs(row[v]) == p.big]
        if len(k) != 1 or not any(v in p.y for v in row):
            out.append((row, lo, hi))
            continue
        k = k[0]
        sign = 1 if row[k] < 0 else -1  # sign * y . X >= -big (1 - k)
        x = tuple(sign * float(row.get(v, 0)) for v in ys)
        low = lowest(x)
        if low >= -1e-9:  # always true
            continue
        if -lowest(tuple(-v for v in x)) < -1e-7:  # never
            p.ub[k] = 0
            off += 1
            continue
        m = -low * (1 + 1e-6) + 1e-6
        out.append(({v: c for v, c in zip(ys, x, strict=True) if c} | {k: -m}, -m, np.inf))
    p.rows = out
    return off


def finite(path, kmax=6, parts="d,up", limit=300, margin=1e-3, first=0, last=99, goal=0):
    """`explicit` with loose=1 and rank-3 up, one program for each matching of the up matrix and each
    L_j whose removal leaves the Higgs matrix regular. Terms of <= kmax vevs; mu of the H_u of the
    top forbidden at all orders. All cases impossible: a proof, up to the tolerance of HiGHS."""
    c, t0, margin = content(path), time.time(), float(margin)
    h, ev, od, q = c.top[0], c.even, c.odds, c.q / UNIT
    sup, parts = supports(c, int(kmax)), parts.split(",")
    others = q[[i for i in ev["H"] if i != h]].sum(0)
    out, sets = Counter(), []
    free = [-6 * c.f.t / UNIT]
    if "d" in parts:
        free.append(-q[ev["d"] + ev["dc"]].sum(0))
    if "e" in parts:
        free.append(-q[od["H"] + od["L"]].sum(0)) if len(od["H"]) == len(od["L"]) else None
    cases = [[(i, j, h) for i, j in zip(c.of["Q"], x, strict=True)]
             for x in itertools.permutations(c.of["u"])]  # fmt: skip
    cases = [(x, j) for x in cases for j in ev["L"] if all(sup[v] for v in x)]
    print("supports", sum(map(len, sup.values())), "cases", len(cases), round(time.time() - t0), "s",
          flush=True)  # fmt: skip
    for n, (x, j) in list(enumerate(cases))[int(first) : int(last)]:
        p = program(c, h, [k for k in parts if k != "up"], sup=sup, loose=True)
        p.rows = [(r, margin if lo == 1e-2 else lo, hi) for r, lo, hi in p.rows]
        for v in x:  # the three up entries
            if frozenset() not in sup[v]:
                p.add({p.support(m): 1 for m in sup[v]}, 1, np.inf)
        p.lb[p.gates[j]] = 1
        more = [-q[list(v)].sum(0) for v in x] + [-others - q[[k for k in ev["L"] if k != j]].sum(0)]
        for v in free + more:
            p.add({p.y[k]: a for k, a in enumerate(v) if a}, 0, np.inf)
        off = tighten(p, free + more, margin)
        on = None if off is None else p.solve(float(limit), 1.0, float(goal))
        word = "impossible" if off is None or p.status == 2 else "open" if on is None else "possible"
        out[word] += 1
        print("case", n, x, "L", j, "| off", off, "|", word, on and len(on), on,
              round(time.time() - t0), "s", flush=True)  # fmt: skip
        if on:
            sets.append(on)
    print("finite", parts, "vevs <=", kmax, "|", dict(out), flush=True)
    return dict(out), sets


def late(path, kmax=6, kmu=7, limit=500, parts=",".join(PARTS), goal=0, both=1, block=None, kf=0):
    """No vector y: the products of the light H_u with <= kmu vevs are absent, one by one. All other
    terms with <= kmax vevs. One component of each hidden doublet. block: `program`. kf: in every F
    equation a product of <= kf vevs needs another one of <= kf vevs to cancel it (necessary)."""
    c, t0 = content(path), time.time()
    h, ls, bad = c.top[0], c.even["L"], [frozenset(p) for p in c.clash]
    sup = supports(c, int(kmax))
    sup = {x: [m for m in v if not any(b <= m for b in bad)] for x, v in sup.items()}
    extra = [tuple(c.of["S"] + c.of["Sc"]), tuple(c.of["T"] * 2)] if int(both) else ()
    u, w = block or ([h], ls)
    p = program(c, h, parts.split(","), protect=False, extra=extra, sup=sup, block=block)
    p.rows = [r for r in p.rows if not any(k in p.y for k in r[0])]
    s, n = Inside(c, c.s, int(kmu)), 0
    for i, j in itertools.product(u, w):
        idx, got = [s.by[a, b] for a, b in zip((i, j), s.WEIGHT["HL"], strict=True)], []
        for k in range(1, int(kmu) + 1):
            for m in map(frozenset, s.mono.allowed(idx, k)):
                if not any(a <= m for a in got + bad):
                    got.append(m)
                    p.add({p.on[a]: 1 for a in m}, -np.inf, len(m) - 1)
        n += len(got)
    nf = 0
    for x in c.s if int(kf) else ():
        got = []
        for k in range(2, int(kf) + 1):
            got += [m for m in map(frozenset, s.mono.allowed((x,), k)) if not any(b <= m for b in bad)]
        nf += len(got)
        for a, m in enumerate(got):
            others = Counter(p.support(v) for b, v in enumerate(got) if b != a)
            p.add({p.on[i]: 1 for i in m} | {v: -1 for v in others}, -np.inf, len(m) - 1)
    print("F products", nf, "mu products", n, "variables", len(p.lb), "rows", len(p.rows), round(time.time() - t0), "s",
          flush=True)  # fmt: skip
    on = p.solve(float(limit), 1.0, float(goal))
    print("late: terms <=", kmax, "mu absent <=", kmu, "F <=", kf, parts, block, "| status", p.status, on and len(on),
          on, round(time.time() - t0), "s", flush=True)  # fmt: skip
    return c, on


class Anneal:
    """Search over sets A that are always D-flat (every vev >= 0.02 on) and always protect the H_u of
    the top by one vector y. Cost: missing ranks, with the terms of <= kmax vevs."""

    def __init__(self, c, kmax, block=None):
        self.c, self.h = c, c.top[0]
        self.block = block or ([self.h], c.even["L"])
        self.pos = {i: k for k, i in enumerate(c.s)}
        sup = supports(c, kmax)
        self.keys = [x for x, v in sup.items() if v]
        rows = [(n, m) for n, x in enumerate(self.keys) for m in sup[x]]
        self.start = np.searchsorted([r[0] for r in rows], np.arange(len(self.keys)))
        self.m = np.zeros((len(rows), len(c.s)), np.float32)
        for r, (_, m) in enumerate(rows):
            self.m[r, [self.pos[i] for i in m]] = 1
        self.clash = {}
        for a, b in c.clash:
            self.clash.setdefault(self.pos[a], []).append(self.pos[b])
            self.clash.setdefault(self.pos[b], []).append(self.pos[a])
        self.x, self.t = c.f.x[c.s] / 2592, c.f.t / 2592
        # shape of every matrix as arrays of key numbers (-1: no term)
        at = {x: n for n, x in enumerate(self.keys)}
        ev, od, of = c.even, c.odds, c.of

        def grid(*t):
            a = [at.get(x, -1) for x in itertools.product(*t)]
            return np.array(a).reshape([len(z) for z in t])

        self.g = {
            "mu": grid(ev["H"], ev["L"]),
            "d even": grid(ev["dc"], ev["d"]),
            "d odd": grid(od["dc"], od["d"]),
            "L odd": grid(od["H"], od["L"]),
            "e": grid(of["ec"], of["e"]),
            "S": grid(of["S"], of["Sc"]),
            "T": grid(of["T"], of["T"]),
            "up": grid(of["Q"], of["u"], ev["H"]),
            "down": grid(of["Q"], od["d"], ev["L"]),
            "lepton": grid(od["L"], of["e"], ev["L"]),
            "eHH": grid(of["ec"], od["H"], ev["H"]),
        }
        self.weight = {"S": 0.5, "T": 0.5}

    def present(self, a):
        return np.append(np.logical_or.reduceat((self.m @ (~a)) < 0.5, self.start), False)

    def lack(self, a, got=None):
        """{name: missing rank}."""
        got = self.present(a) if got is None else got
        t = {k: got[v] for k, v in self.g.items()}
        c, ev, od = self.c, self.c.even, self.c.odds
        out = {k: min(t[k].shape) - rank(t[k]) for k in ("d even", "d odd", "L odd", "e", "S", "T")}
        mu, n = t["mu"], len(ev["H"]) - 1
        hd = [j for j in range(n + 1) if rank(np.delete(mu, j, 1)) == n]
        hu = [i for i in range(n + 1) if rank(np.delete(mu, i, 0)) == n]
        out["Higgs pairs"] = n - rank(mu) if not hd else 0
        top = ev["H"].index(self.h)
        out["top"] = int(bool(hu) and top not in hu)
        hu, hd = hu or [top], hd or range(n + 1)
        out["up"] = 3 - rank(t["up"][:, :, hu].any(2))
        dn = np.vstack([t["down"][:, :, hd].any(2), t["d odd"]])
        out["down"] = max(0, 3 + len(od["dc"]) - rank(dn) - out["d odd"])
        k, q = len(od["L"]), len(od["H"])
        le = np.zeros((k + len(c.of["ec"]), q + len(c.of["e"])), bool)
        le[:k, :q], le[:k, q:] = t["L odd"].T, t["lepton"][:, :, hd].any(2)
        le[k:, :q], le[k:, q:] = t["eHH"][:, :, hu].any(2), t["e"]
        out["lepton"] = max(0, len(le) - rank(le) - out["e"] - out["L odd"])
        return out

    def cost(self, a):
        return sum(self.weight.get(k, 1) * v for k, v in self.lack(a).items())

    def flat(self, a):
        x = self.x[a]
        r = linprog(np.zeros(len(x)), A_eq=x.T, b_eq=-self.t, bounds=(0.02, None), method="highs")
        return r.status == 0

    def protected(self, a):
        q, u = self.c.q / UNIT, self.block
        low = np.array([q[i] + q[j] for i in u[0] for j in u[1]])
        s = q[self.c.s][a]
        r = linprog(np.zeros(q.shape[1]), A_ub=-np.vstack([s, low]),
                    b_ub=np.r_[np.zeros(len(s)), -np.ones(len(low))], bounds=(None, None),
                    method="highs")  # fmt: skip
        return r.status == 0

    def run(self, start, seconds, seed=0, hot=0.6, cold=0.12):
        rng, a = np.random.default_rng(seed), np.zeros(len(self.c.s), bool)
        a[[self.pos[i] for i in start]] = True
        assert self.flat(a) and self.protected(a)
        now, best, keep, t0, n = self.cost(a), 99.0, a.copy(), time.time(), 0
        while (t := (time.time() - t0) / seconds) < 1:
            n += 1
            temp = hot * (cold / hot) ** t
            b = a.copy()
            for i in rng.choice(len(a), rng.integers(1, 4), replace=False):
                b[i] = not b[i]
                if b[i]:
                    b[self.clash.get(i, [])] = False
            new = self.cost(b)
            if rng.random() >= np.exp(min(0, (now - new) / temp)):
                continue
            if not self.flat(b) or not self.protected(b):
                continue
            a, now = b, new
            if now < best:
                best, keep = now, a.copy()
                print("  ", round(best, 1), {k: v for k, v in self.lack(a).items() if v}, "|A|",
                      int(a.sum()), n, round(time.time() - t0), "s", flush=True)  # fmt: skip
                if best == 0:
                    break
        return best, [self.c.s[i] for i in np.flatnonzero(keep)], n


class Jump(Anneal):
    """The same cost; a move forces the vevs of one missing term on and takes the y that loses least of
    the present set. A is then every field with y . q >= 0, one component of each hidden doublet."""

    def pool(self, force, a, rng):
        q, n = self.c.q[self.c.s] / UNIT, len(self.c.s)
        r = q.shape[1]
        low = [(self.c.q[i] + self.c.q[j]) / UNIT for i in self.block[0] for j in self.block[1]]
        w = rng.random(n) ** 2 * np.where(a, 1, 0.15)
        up = np.full(n, np.inf)
        up[force] = 0
        m = np.zeros((n + len(low) + 1, r + n))
        m[:n, :r], m[:n, r:] = -q, -np.eye(n)
        m[n:-1, :r], m[-1, :r] = -np.array(low), self.t
        res = linprog(
            np.r_[np.zeros(r), w],
            A_ub=m,
            b_ub=np.r_[np.zeros(n), -np.ones(len(low)), 0],
            bounds=[(-1000, 1000)] * r + [(0, u) for u in up],
            method="highs",
        )
        if res.status:
            return None
        b = q @ res.x[:r] > -1e-7
        for i in np.flatnonzero(b):
            for j in self.clash.get(i, []):
                if b[i] and b[j]:
                    other = (j in force, a[j], rng.random()) > (i in force, a[i], rng.random())
                    b[i if other else j] = False
        return b

    def run(self, start, seconds, seed=0, hot=0.7, cold=0.15):
        rng, a = np.random.default_rng(seed), np.zeros(len(self.c.s), bool)
        a[[self.pos[i] for i in start]] = True
        now, best, keep, t0, n = self.cost(a), 99.0, a.copy(), time.time(), 0
        while (t := (time.time() - t0) / seconds) < 1:
            n += 1
            temp = hot * (cold / hot) ** t
            off = self.m @ (~a)
            miss = np.flatnonzero(off > 0.5)
            w = np.exp(-1.0 * off[miss])
            row = rng.choice(miss, p=w / w.sum())
            b = self.pool(np.flatnonzero(self.m[row] > 0.5), a, rng)
            if b is None:
                continue
            new = self.cost(b)
            if rng.random() >= np.exp(min(0, (now - new) / temp)) or not self.flat(b):
                continue
            a, now = b, new
            if now < best:
                best, keep = now, a.copy()
                print("  ", round(best, 1), {k: v for k, v in self.lack(a).items() if v}, "|A|",
                      int(a.sum()), n, round(time.time() - t0), "s", flush=True)  # fmt: skip
                if best == 0:
                    break
        return best, [self.c.s[i] for i in np.flatnonzero(keep)], n


class AnyOrder(Jump):
    """Jump with the charge condition at any order in place of the terms up to kmax vevs. What is
    learnt about each charge is kept: minimal supports `yes` and closed sets `no` without it."""

    def __init__(self, c, block=None, seeds=6, clash=True):
        self.c, self.h = c, c.top[0]
        self.block = block or ([self.h], c.even["L"])
        self.pos = {i: k for k, i in enumerate(c.s)}
        self.clash = {}
        for a, b in c.clash if clash else ():
            self.clash.setdefault(self.pos[a], []).append(self.pos[b])
            self.clash.setdefault(self.pos[b], []).append(self.pos[a])
        self.x, self.t, self.q = c.f.x[c.s] / 2592, c.f.t / 2592, c.q[c.s] / UNIT
        ev, od, of, key = c.even, c.odds, c.of, {}

        def grid(*t):
            a = np.zeros([len(z) for z in t], int)
            for i in itertools.product(*map(range, a.shape)):
                x = tuple(c.q[[z[k] for z, k in zip(t, i, strict=True)]].sum(0).tolist())
                a[i] = key.setdefault(x, len(key))
            return a

        self.g = {
            "mu": grid(ev["H"], ev["L"]),
            "d even": grid(ev["dc"], ev["d"]),
            "d odd": grid(od["dc"], od["d"]),
            "L odd": grid(od["H"], od["L"]),
            "e": grid(of["ec"], of["e"]),
            "S": grid(of["S"], of["Sc"]),
            "T": grid(of["T"], of["T"]),
            "up": grid(of["Q"], of["u"], ev["H"]),
            "down": grid(of["Q"], od["d"], ev["L"]),
            "lepton": grid(od["L"], of["e"], ev["L"]),
            "eHH": grid(of["ec"], od["H"], ev["H"]),
        }
        self.weight, self.key, n = {"S": 0, "T": 0}, list(key), len(c.s)
        self.flat_in, self.flat_out = [], []
        self.yes = [np.zeros((0, n), bool) for _ in self.key]
        self.no = [np.zeros((0, n), bool) for _ in self.key]
        self.rng = rng = np.random.default_rng(1)
        full = np.ones(n, bool)
        for k in range(len(self.key)):
            for _ in range(seeds):
                self.support_of(k, full, rng.random(n))

    def support_of(self, k, a, w):
        r = linprog(w[a], A_eq=self.q[a].T, b_eq=-np.array(self.key[k]) / UNIT, method="highs")
        if r.status:
            return False
        z = np.zeros(len(a), bool)
        z[np.flatnonzero(a)[r.x > 1e-9]] = True
        if not (self.yes[k] == z).all(1).any():
            self.yes[k] = np.vstack([self.yes[k], z])
        return True

    def one(self, k, a):
        if not any(self.key[k]):
            return True
        if (~(self.yes[k] & ~a).any(1)).any():
            return True
        if (~(a & ~self.no[k]).any(1)).any():
            return False
        if self.support_of(k, a, np.ones(len(a))):
            return True
        q = self.q[a]
        y = linprog(-np.array(self.key[k]) / UNIT, A_ub=-q, b_ub=np.zeros(len(q)), bounds=(-1, 1),
                    method="highs").x  # fmt: skip
        self.no[k] = np.vstack([self.no[k], self.q @ y > -1e-9])
        return False

    def reach(self, a):
        """Can D = 0 hold inside a (any of its fields may stay off)? With the sets already seen."""
        if any((z <= a).all() for z in self.flat_in):
            return True
        if any((a <= z).all() for z in self.flat_out):
            return False
        x = self.x[a]
        r = linprog(np.zeros(len(x)), A_eq=x.T, b_eq=-self.t, method="highs")
        if r.status == 0:
            z = np.zeros(len(a), bool)
            z[np.flatnonzero(a)[r.x > 1e-9]] = True
            self.flat_in.append(z)
        else:
            self.flat_out.append(a.copy())
        return r.status == 0

    def stack(self):
        """yes and no as two float arrays with the number of the charge of each row."""
        n = sum(map(len, self.yes)) + sum(map(len, self.no))
        if getattr(self, "stacked", (-1,))[0] < n - 60:
            ky = np.repeat(np.arange(len(self.key)), [len(v) for v in self.yes])
            kn = np.repeat(np.arange(len(self.key)), [len(v) for v in self.no])
            y = np.vstack(self.yes).astype(np.float32)
            self.stacked = n, ky, kn, y, (~np.vstack(self.no)).astype(np.float32)
        return self.stacked[1:]

    def known(self, a):
        """1 possible, 0 impossible, -1 not known yet, for every charge."""
        ky, kn, y, no = self.stack()
        out = np.full(len(self.key), -1)
        out[kn[(no @ a.astype(np.float32)) < 0.5]] = 0
        out[ky[(y @ (~a).astype(np.float32)) < 0.5]] = 1
        return out

    def present(self, a):
        out = self.known(a)
        for k in np.flatnonzero(out < 0):
            out[k] = self.one(k, a)
        return out > 0

    def rows(self, a):
        """Supports of the charges that are missing in a."""
        got = self.present(a)
        m = [self.yes[k] for k in np.flatnonzero(~got) if len(self.yes[k])]
        return np.vstack(m) if m else np.zeros((0, len(a)), bool)

    def run(self, start, seconds, seed=0, hot=0.7, cold=0.15):
        rng, a = np.random.default_rng(seed), np.zeros(len(self.c.s), bool)
        a[[self.pos[i] for i in start]] = True
        now, best, keep, t0, n = self.cost(a), 99.0, a.copy(), time.time(), 0
        while (t := (time.time() - t0) / seconds) < 1:
            n += 1
            temp = hot * (cold / hot) ** t
            m = self.rows(a)
            w = np.exp(-0.7 * (m & ~a).sum(1))
            row = m[rng.choice(len(m), p=w / w.sum())]
            b = self.pool(np.flatnonzero(row), a, rng)
            if b is None or not self.flat(b):
                continue
            new = self.cost(b)
            if rng.random() >= np.exp(min(0, (now - new) / temp)):
                continue
            a, now = b, new
            if now < best:
                best, keep = now, a.copy()
                print("  ", round(best, 1), {k: v for k, v in self.lack(a).items() if v}, "|A|",
                      int(a.sum()), n, round(time.time() - t0), "s", flush=True)  # fmt: skip
                if best == 0:
                    break
        return best, [self.c.s[i] for i in np.flatnonzero(keep)], n


def anneal(path, kmax=6, seconds=120, seeds=4, start="parity_light_higgs_31"):
    c = content(path)
    s = Jump(c, int(kmax))
    on = json.loads(start) if start[0] == "[" else None
    if on is None:
        d = json.loads((DATA / "a2cubed_flat_sets.json").read_text(encoding="utf8"))["sets"]
        on = d[start]["index"]
    for k in range(int(seeds)):
        best, a, n = s.run(on, float(seconds), k)
        print("seed", k, "best", best, "steps", n, "A", a, flush=True)
        if best == 0:
            break


def always(path, parts="d,up", limit=600, first=0, last=99, margin=1e-3, seed=0, need_up=3, fix=()):
    """`finite` at all orders. A term X used by a solution but impossible at any order in the closed set
    b = {y . q >= 0} needs a field outside every closed set where X is impossible: an exact cut, added
    when it is needed. A program without solution proves that no set exists (tolerance of HiGHS)."""
    c, t0, margin = content(path), time.time(), float(margin)
    h, ev, od, q, parts = c.top[0], c.even, c.odds, c.q / UNIT, parts.split(",")
    s, rng, out, sets = AnyOrder(c, seeds=1, clash=False), np.random.default_rng(int(seed)), Counter(), []
    names = {"d": ["d even", "d odd"], "e": ["e", "L odd"]}
    names = [n for k in parts for n in names.get(k, [k])]
    key = {k: n for n, k in enumerate(s.key)}

    def number(charge):
        k = tuple(np.rint(np.array(charge) * UNIT).astype(int).tolist())
        if k not in key:
            key[k] = len(s.key)
            s.key.append(k)
            s.yes.append(np.zeros((0, len(c.s)), bool))
            s.no.append(np.zeros((0, len(c.s)), bool))
        return key[k]

    def closed(k, b):
        """A large closed set that contains b and where term k is impossible, or None."""
        x = np.array(s.key[k]) / UNIT
        w = rng.random(len(b)) * ~b  # push y towards the fields that are out
        m = s.q[b]
        r = linprog(-x, A_ub=-m, b_ub=np.zeros(len(m)), bounds=(-1, 1), method="highs")
        if -r.fun < 1e-7:
            return None
        y = r.x
        for i in np.argsort(-w)[: int((~b).sum())]:
            if s.q[i] @ y > -1e-9:
                continue
            m = np.vstack([s.q[s.q @ y > -1e-9], s.q[i]])
            r = linprog(-x, A_ub=-m, b_ub=np.zeros(len(m)), bounds=(-1, 1), method="highs")
            if -r.fun > 1e-7:
                y = r.x
        return s.q @ y > -1e-9

    others = q[[i for i in ev["H"] if i != h]].sum(0)
    free = [-6 * c.f.t / UNIT]
    if "d" in parts:
        free.append(-q[ev["d"] + ev["dc"]].sum(0))
    if "e" in parts and len(od["H"]) == len(od["L"]):
        free.append(-q[od["H"] + od["L"]].sum(0))
    need_up = int(need_up)
    ups = [[(i, j, h) for i, j in zip(a, x, strict=True)] for a in itertools.combinations(
           c.of["Q"], need_up) for x in itertools.permutations(c.of["u"], need_up)]  # fmt: skip
    cuts = {}  # term: closed sets, kept from case to case
    for n, (x, j) in list(enumerate((x, j) for x in ups for j in ev["L"]))[int(first) : int(last)]:
        t1, step = time.time(), 0
        p = program(c, h, [k for k in parts if k != "up"], loose=True)
        p.rows = [(r, margin if lo == 1e-2 else lo, hi) for r, lo, hi in p.rows]
        p.lb[p.gates[j]] = 1
        more = [-q[list(v)].sum(0) for v in x] + [-others - q[[k for k in ev["L"] if k != j]].sum(0)]
        for v in free + more:
            p.add({p.y[k]: a for k, a in enumerate(v) if a}, 0, np.inf)
        var = {number(-v): [None] for v in free + more if np.abs(v).max() > 1e-9}
        for v, fields in p.terms:
            k = number(q[list(fields)].sum(0))
            if any(s.key[k]):
                var.setdefault(k, []).append(v)

        def cut(k, z, p=p, var=var):
            row = {p.on[c.s[i]]: 1 for i in np.flatnonzero(~z)}
            for v in var[k]:
                p.add(row if v is None else row | {v: -1}, 1 if v is None else 0, np.inf)

        for i in c.s if fix else ():  # control: a given set
            p.lb[p.on[i]] = p.ub[p.on[i]] = int(i in fix)
        word = "impossible" if tighten(p, free + more, margin) is None else "open"
        for k in var if word == "open" else ():
            for z in cuts.get(k, ()):
                cut(k, z)
        while word == "open" and (left := float(limit) - time.time() + t1) > 1:
            step += 1
            on = p.solve(left, 1.0, float(rng.choice([-1, 0])))
            if on is None:
                word = "impossible" if p.status == 2 else "open"
                break
            b = np.isin(c.s, on)
            if not fix:
                b |= s.q @ np.array(p.x)[list(p.y)] > -1e-7
            got = s.present(b)
            lack = s.lack(b, got)
            lack["up"] = max(0, lack["up"] - 3 + need_up)
            if not any(lack[k] for k in ["Higgs pairs", *names]) and s.reach(b):
                word = "possible"
                sets.append([c.s[i] for i in np.flatnonzero(b)])
                print("   set", sets[-1])
                break
            new = 0
            for k, vs in var.items():
                if got[k]:
                    continue
                used = vs == [None] or any(p.x[v] > 0.5 for v in vs)
                for _ in range(3 if used else 1):
                    z = closed(k, b)
                    if z is not None and not any((z == w).all() for w in cuts.get(k, ())):
                        cuts.setdefault(k, []).append(z)
                        cut(k, z)
                        new += 1
            if step % 10 == 0:
                print("   step", step, "cuts", sum(map(len, cuts.values())), "lack",
                      {k: v for k, v in lack.items() if v}, round(time.time() - t1), "s",
                      flush=True)  # fmt: skip
            assert new, "no cut"
        out[word] += 1
        print("case", n, x, "L", j, "|", word, "| steps", step, "cuts", sum(map(len, cuts.values())),
              round(time.time() - t0), "s", flush=True)  # fmt: skip
    print("always", parts, "up", need_up, "|", dict(out), flush=True)
    return dict(out), sets, s, cuts


def mixed(path, seconds=15, first=0, last=999, seeds=1):
    """A light H_u that is a mixture, protected at all orders by a block of zeros: r H rows (the top's
    among them) by 6 - r L columns of the 5 x 5 matrix. Annealing by charges for each block; S and T
    not asked for. Prints the least number of missing masses and ranks."""
    c, t0 = content(path), time.time()
    s, h, ev = AnyOrder(c, seeds=3, clash=True), c.top[0], c.even
    d = json.loads((DATA / "a2cubed_flat_sets.json").read_text(encoding="utf8"))["sets"]
    start, out = d["parity_light_higgs_31"]["index"], []
    rest = [i for i in ev["H"] if i != h]
    blocks = [([h, *a], list(b)) for r in range(1, 6) for a in itertools.combinations(rest, r - 1)
              for b in itertools.combinations(ev["L"], 6 - r)]  # fmt: skip
    for n, b in list(enumerate(blocks))[int(first) : int(last)]:
        s.block = b
        best, a, _ = min((s.run(start, float(seconds), k) for k in range(int(seeds))), key=lambda r: r[0])
        lack = {k: v for k, v in s.lack(np.isin(c.s, a)).items() if v}
        out.append((best, n, b, a))
        print("block", n, b, "| missing", best, lack, a, round(time.time() - t0), "s", flush=True)
    print("mixed", sorted(Counter(r[0] for r in out).items()), flush=True)
    return out


class Clauses(Cone):
    """The same conditions, exactly and at all orders, by clauses made when they are needed.

    Monotone facts about cones: `X possible in A` (minus the charge of X is a sum of charges of A with
    coefficients >= 0) needs a field of every set K for which X is impossible in the complement of K;
    `A protects` fails for every set S whose cone contains minus a positive combination of the
    H_u + L_j. The master program has only binaries: vevs, entries of the matchings, gates."""

    def __init__(self, c, single=False):
        self.c, self.rows, self.lb, self.ub, self.int = c, [], [], [], []
        self.qs, self.t = c.q[c.s] / UNIT, c.q[: c.f.n].sum(0) / UNIT
        self.t = 6 * c.f.t / UNIT
        self.on = dict(zip(c.s, self.new(len(c.s), 0, 1, 1), strict=True))
        self.entry, self.light, self.known, self.nclause = {}, [], {}, 0
        self.charge = {}
        self.wants(tuple((6 * c.f.t).tolist()), None)
        if single:
            for a, b in c.clash:
                self.add({self.on[a]: 1, self.on[b]: 1}, 0, 1)

    def wants(self, key, var):
        self.entry.setdefault(key, []).append(var)

    def forbid(self, fields, margin=None):
        self.light.append(self.c.q[list(fields)].sum(0) / UNIT)

    def dot(self, fields):
        self.last = tuple(self.c.q[list(fields)].sum(0).tolist())
        return {}

    def match(self, terms, rows, cols, need, gate=None):
        by, z = {}, []
        for r, k, x, g in terms:
            v = self.new(1, 0, 1, 1)[0]
            self.dot(x)
            if any(self.last):
                self.wants(self.last, v)
            if g is not None:
                self.add({v: 1, g: -1}, -np.inf, 0)
            by.setdefault(("r", r), {})[v] = 1
            by.setdefault(("c", k), {})[v] = 1
            z.append(v)
        for r in by.values():
            self.add(r, 0, 1)
        row = dict.fromkeys(z, 1) | ({} if gate is None else {gate: -need})
        self.add(row, 0 if gate is not None else need, np.inf)

    # ---- facts about cones; a: boolean array over c.s
    def wall(self, key, a):
        """None if key is possible in a, else y with y . q >= 0 on a and y . key > 0."""
        x = np.array(key) / UNIT
        m = self.qs[a]
        r = linprog(-x, A_ub=-m, b_ub=np.zeros(len(m)), bounds=(-1, 1), method="highs")
        return r.x if -r.fun > 1e-7 else None

    def grow(self, key, a, rng):
        """Largest set with key still impossible that contains a (greedy, random order)."""
        y, a = self.wall(key, a), a.copy()
        a |= self.qs @ y > -1e-9
        for i in rng.permutation(np.flatnonzero(~a)):
            if a[i]:
                continue
            b = a.copy()
            b[i] = True
            y = self.wall(key, b)
            if y is not None:
                a = b | (self.qs @ y > -1e-9)
        return a

    def guard(self, a):
        """(True, y) if a protects, else (False, minimal set that does not)."""
        q, n = self.qs[a], np.array(self.light)
        x = np.vstack([q, n]).T
        r = linprog(np.ones(x.shape[1]), A_eq=np.vstack([x, np.r_[np.zeros(len(q)), np.ones(len(n))]]),
                    b_eq=np.r_[np.zeros(len(x)), 1], method="highs")  # fmt: skip
        if r.status == 0:
            return False, np.flatnonzero(a)[r.x[: len(q)] > 1e-9]
        return True, None

    def widen(self, a, rng):
        a = a.copy()
        for i in rng.permutation(np.flatnonzero(~a)):
            a[i] = True
            if not self.guard(a)[0]:
                a[i] = False
        return a

    def loop(self, seconds, seed=0, ok=None, grows=2):
        """('impossible', None), ('possible', set) or ('open', None)."""
        rng, t0, step, s = np.random.default_rng(seed), time.time(), 0, self.c.s
        while time.time() - t0 < seconds:
            step += 1
            w = rng.choice([-1, 0, 1], len(s))
            on = self.solve_master(max(5, seconds - time.time() + t0), w)
            if self.status == 2:
                return "impossible", step
            if on is None:
                return "open", step
            new = 0
            a = np.isin(s, on)
            good, bad = self.guard(a)
            while not good:
                self.add({self.on[s[i]]: 1 for i in bad}, 0, len(bad) - 1)
                new += 1
                a[rng.choice(bad)] = False
                good, bad = self.guard(a)
            b = self.widen(a, rng)
            miss = 0
            for key, var in self.entry.items():
                if any(k <= frozenset(np.flatnonzero(b).tolist()) for k in self.known.get(key, ())):
                    continue
                if self.wall(key, b) is None:
                    continue
                need = var == [None] or any(self.x[v] > 0.5 for v in var)
                miss += need
                for _ in range(grows if need else 1):
                    k = np.flatnonzero(~self.grow(key, b, rng))
                    row = {self.on[s[i]]: 1 for i in k}
                    for v in var:
                        self.add(
                            row if v is None else row | {v: -1}, 0 if v is not None else 1, np.inf
                        )
                        new += 1
            self.nclause += new
            if step % 10 == 1:
                print("   step", step, "clauses", self.nclause, "missing", miss, "|b|", int(b.sum()),
                      round(time.time() - t0), "s", flush=True)  # fmt: skip
            if not miss and (ok is None or ok(b)):
                return "possible", [s[i] for i in np.flatnonzero(b)]
        return "open", step

    def solve_master(self, limit, w):
        n = sum(len(r[0]) for r in self.rows)
        d, ri, ci = np.empty(n), np.empty(n, int), np.empty(n, int)
        k = 0
        for r, (row, _, _) in enumerate(self.rows):
            for c, v in row.items():
                d[k], ri[k], ci[k] = v, r, c
                k += 1
        a = ss.csr_matrix((d, (ri, ci)), (len(self.rows), len(self.lb)))
        cost = np.zeros(len(self.lb))
        cost[list(self.on.values())] = -w * 0.01
        lo, hi = (np.array([r[k] for r in self.rows], float) for k in (1, 2))
        r = milp(cost, constraints=LinearConstraint(a, lo, hi), integrality=self.int,
                 bounds=Bounds(self.lb, self.ub),
                 options={"time_limit": float(limit), "mip_rel_gap": 1.0})  # fmt: skip
        self.status, self.x = r.status, r.x
        return None if r.x is None else [i for i, k in self.on.items() if r.x[k] > 0.5]


def clauses(path, parts=",".join(PARTS), seconds=300, single=0, block=None, seed=0):
    c, t0 = content(path), time.time()
    p = program(c, c.top[0], [x for x in parts.split(",") if x], block=block,
                maker=lambda c: Clauses(c, bool(int(single))))  # fmt: skip
    r = p.loop(float(seconds), int(seed))
    print(
        "clauses", parts, "single", single, block, "|", *r, round(time.time() - t0), "s", flush=True
    )
    return p, r


DETS = ("Higgs", "up", "down", "lepton", "d even", "S", "T")


def determinants(
    path, parts=",".join(DETS), limit=300, flat=1, single=0, big=300.0, goal=0, terms=()
):
    """Necessary and small: the determinant of each matrix has one charge, whatever the matching, so
    minus that charge must be a sum of charges of A with coefficients >= 0. Unknowns: A, y, those
    coefficients, and how many times each L_j enters as light H_d (up to three times per matrix).
    single: one component of each hidden doublet. terms: more products of fields that must get vevs."""
    c, t0 = content(path), time.time()
    big, h, ev, od, of = float(big), c.top[0], c.even, c.odds, c.of
    p = Cone(c, bool(int(flat)), big_v=big)
    if not int(single):
        for a, b in c.clash:  # drop the condition added by Cone
            p.rows = [r for r in p.rows if r[0] != {p.on[a]: 1, p.on[b]: 1}]
    for j in ev["L"]:
        p.forbid([h, j])
    q = c.q / UNIT

    def cone(charge, light, n):
        """-(charge + sum of n light H_d) in the cone of A."""
        x = p.new(len(c.s), 0, np.inf, 0)
        for v, i in zip(x, c.s, strict=True):
            p.add({v: 1, p.on[i]: -big}, -np.inf, 0)
        nj = p.new(len(light), 0, abs(n), 1)
        if light:
            p.add(dict.fromkeys(nj, 1), abs(n), abs(n))
        for k in range(q.shape[1]):
            row = {v: q[i, k] for v, i in zip(x, c.s, strict=True) if q[i, k]}
            row |= {v: np.sign(n) * q[j, k] for v, j in zip(nj, light, strict=True) if q[j, k]}
            p.add(row, -charge[k], -charge[k])

    s = {k: q[v].sum(0) for k, v in of.items()}
    e, o = ({k: q[v].sum(0) for k, v in z.items()} for z in (ev, od))
    for t in parts.split(","):
        if t == "Higgs":
            cone(e["H"] - q[h] + e["L"], ev["L"], -1)
        elif t == "up":
            cone(s["Q"] + s["u"] + 3 * q[h], [], 0)
        elif t == "down":
            cone(s["Q"] + o["d"] + o["dc"], ev["L"], 3)
        elif t == "lepton":
            cone(o["L"] + o["H"] + s["e"] + s["ec"], ev["L"], 3)
        elif t == "d even":
            cone(e["d"] + e["dc"], [], 0)
        elif t in "ST" and t:
            cone(s["S"] + s["Sc"] if t == "S" else 2 * s["T"], [], 0)
    for x in terms:
        cone(q[list(x)].sum(0), [], 0)
    on = p.solve(float(limit), 0.5, float(goal))
    print("determinants", parts, terms, "| status", p.status, on and len(on), on and fl.unbroken(c.f, on), on,
          round(time.time() - t0, 1), "s", flush=True)  # fmt: skip
    return c, p, on


def zero_block(m):
    """(rows, columns) of a block of zeros that keeps the rank of the boolean matrix m from full."""
    r, k = linear_sum_assignment(-m.astype(int))
    mate = {int(j): int(i) for i, j in zip(r, k, strict=True) if m[i, j]}
    free = set(range(m.shape[0])) - set(mate.values())
    rows, cols, todo = set(free), set(), list(free)
    while todo:
        i = todo.pop()
        for j in np.flatnonzero(m[i]):
            if int(j) not in cols:
                cols.add(int(j))
                rows.add(mate[int(j)])
                todo.append(mate[int(j)])
    return sorted(rows), sorted(set(range(m.shape[1])) - cols)


def halls(path, parts="d even,up", seconds=500, single=0, need_up=3, big=300.0, relax=0, seed=0):
    """Exact at all orders. Program over A (binary), y and the coefficients of the cones. It starts
    with the determinants; when a matrix is singular in the set found, some entry of its block of
    zeros has to be possible: one binary for each charge, with its own cone. 'impossible' if the
    program has no solution. Matrices that must be regular: `parts`; up: rank need_up."""
    c, t0 = content(path), time.time()
    s, h, big = AnyOrder(c, seeds=1, clash=bool(int(single))), c.top[0], float(big)
    p = Cone(c, True, big_v=big)
    if not int(single):
        for a, b in c.clash:
            p.rows = [r for r in p.rows if r[0] != {p.on[a]: 1, p.on[b]: 1}]
    for j in c.even["L"]:
        p.forbid([h, j])
    row, gate = c.even["H"].index(h), {}

    def cone(charge, g=None):
        x = p.new(len(c.s), 0, np.inf, 0)
        for v, i in zip(x, c.s, strict=True):
            p.add({v: 1, p.on[i]: -big}, -np.inf, 0)
        for k in range(len(charge)):
            r = {v: a for v, a in zip(x, s.q[:, k], strict=True) if a}
            if g is None:
                p.add(r, -charge[k], -charge[k])
            elif r or charge[k]:
                p.add(r | {g: charge[k]}, 0, 0)

    def var(k):
        if k not in gate:
            gate[k] = p.new(1, 0, 1, 1)[0]
            z = np.array(s.key[k]) / UNIT
            p.add({p.y[i]: a for i, a in enumerate(z) if a} | {gate[k]: p.big}, -np.inf, p.big)
            cone(z, gate[k])
        return gate[k]

    parts, size = parts.split(","), {}
    for t in parts:
        g = s.g[t][:, :, row] if t == "up" else np.delete(s.g[t], row, 0) if t == "mu" else s.g[t]
        size[t] = g
        if g.shape[0] == g.shape[1] and (t != "up" or int(need_up) == 3):
            cone(sum(np.array(s.key[g[i, i]]) for i in range(len(g))) / UNIT)
    step = 0
    while (left := float(seconds) - time.time() + t0) > 1:
        step += 1
        on = p.solve(left, 1.0, 0)
        if on is None:
            word = "impossible" if p.status == 2 else "open"
            print("halls", parts, "up", need_up, "single", single, "|", word, "steps", step, "charges",
                  len(gate), round(time.time() - t0), "s", flush=True)  # fmt: skip
            return word, None
        a = np.isin(c.s, on)
        y = np.array(p.x)[list(p.y)]
        got = s.present(a | (s.q @ y > -1e-7) if not int(single) else a)
        bad = 0
        for t, g in size.items():
            m = got[g]
            want = int(need_up) if t == "up" else min(g.shape)
            m = m if m.shape[0] <= m.shape[1] else m.T
            g = g if g.shape[0] <= g.shape[1] else g.T
            if rank(m) >= want:
                continue
            bad += 1
            i, j = zero_block(m)
            # rank >= want needs want - rank entries at least in the block; one is asked for
            keys = {int(k) for k in g[np.ix_(i, j)].ravel()}
            p.add({var(k): 1 for k in keys}, 1, np.inf)
        print("   step", step, "singular", bad, "charges", len(gate), "|A|", len(on),
              round(time.time() - t0), "s", flush=True)  # fmt: skip
        if not bad:
            print("halls", parts, "up", need_up, "single", single, "| possible", on, flush=True)
            return "possible", on
    return "open", None


class Tree:
    """Exact search over y. All conditions only get easier with more fields, so A = {i : y . q_i >= 0}
    without loss. A term X is possible if -X is in cone(A), so y . X <= 0; if it is impossible, some y2
    >= 0 on A has y2 . X > 0, and y + small y2 has the same A and y . X > 0 for all such X at once. So
    fields q_i and terms -X are items with a sign: in (y . item >= 0) or out (< 0). Every y of a node
    has its items inside U = {item : some y of the node has it in}; if the matrices are singular with
    the terms of U that are in cone(fields of U), the node is empty. Items without which they are
    singular are in. `free`: charges that must be in cone(A) (D = 0, determinants)."""

    def __init__(self, s, names, need_up, free=(), extra=None):
        self.s, self.names, self.need_up, self.n = s, names, need_up, len(s.c.s)
        q = s.c.q / UNIT
        used = {int(k) for m in {"mu", *names, *(["eHH"] if "lepton" in names else [])}
                for k in s.g[m].ravel() if any(s.key[k])}  # fmt: skip
        self.keys = np.array(sorted(used))
        self.item = np.vstack([s.q, -np.array([s.key[k] for k in self.keys]) / UNIT])
        self.free = np.array(free, float).reshape(-1, s.q.shape[1])
        self.low = np.array([q[i] + q[j] for i in s.block[0] for j in s.block[1]])
        self.m = m = len(self.item)
        self.good, self.bad = np.zeros((0, m), bool), np.zeros((0, 2 * m), bool)
        self.nodes = self.lps = 0
        self.extra = extra

    def some(self, a, out):
        """Is there y >= 0 on a and free, > 0 on H_u + L_j, < 0 on out?"""
        g = self.good.astype(np.float32)
        if len(g) and (((1 - g) @ a.astype(np.float32) + g @ out.astype(np.float32)) < 0.5).any():
            return True
        if len(self.bad) and ((self.bad @ (~np.r_[a, out]).astype(np.float32)) < 0.5).any():
            return False
        self.lps += 1
        n, q = int(a.sum()), np.vstack([self.item[a], self.free])
        low = np.vstack([self.low, -self.item[out]])
        k, m = len(q), len(low)
        r = linprog(np.zeros(q.shape[1]), A_ub=-np.vstack([q, low]),
                    b_ub=np.r_[np.zeros(k), -np.ones(m)], bounds=(None, None),
                    method="highs")  # fmt: skip
        if r.status == 0:
            self.good = np.vstack([self.good, self.item @ r.x > -1e-7])
            return True
        r = linprog(np.r_[np.ones(k), np.zeros(m)],
                    A_eq=np.vstack([np.vstack([q, low]).T, np.r_[np.zeros(k), np.ones(m)]]),
                    b_eq=np.r_[np.zeros(q.shape[1]), 1], method="highs")  # fmt: skip
        assert r.status == 0, r.status
        z = np.zeros(2 * self.m, bool)
        z[np.flatnonzero(a)[r.x[:n] > 1e-9]] = True
        z[self.m + np.flatnonzero(out)[r.x[k + len(self.low) :] > 1e-9]] = True
        self.bad = np.vstack([self.bad, z])
        return False

    def plus(self, a, i):
        b = a.copy()
        b[i] = True
        return b

    def singular(self, got):
        x = self.s.lack(None, got)
        if x["Higgs pairs"] or any(x[k] for k in self.names if k != "up"):
            return True
        return "up" in self.names and x["up"] > 3 - self.need_up

    def settle(self, inn, out):
        """(in, out) with everything the node forces, or None if nothing below can work."""
        n, s = self.n, self.s
        if not self.some(inn, out):
            return None
        while True:
            size = inn.sum(), out.sum()
            for i in np.flatnonzero(~out & ~inn):
                if not self.some(self.plus(inn, i), out):
                    out = self.plus(out, i)
                elif not self.some(inn, self.plus(out, i)):
                    inn = self.plus(inn, i)
            u = ~out
            if not s.reach(u[:n]):
                return None
            know = s.known(u[:n])
            for i in np.flatnonzero(u[n:]):  # terms that some y allows but that cone(U) does not
                k = self.keys[i]
                if know[k] == 0 or (know[k] < 0 and not s.one(k, u[:n])):
                    out = self.plus(out, n + i)
            if (inn & out).any():
                return None
            got = np.array([not any(k) for k in s.key])
            got[self.keys] = ~out[n:]
            if self.singular(got):
                return None
            for i in np.flatnonzero(~out[n:] & ~inn[n:]):
                got[self.keys[i]] = False
                if self.singular(got):
                    inn = self.plus(inn, n + i)
                got[self.keys[i]] = True
            u = ~out
            need = self.keys[inn[n:]]
            for i in np.flatnonzero(u[:n] & ~inn[:n]):  # without this field a needed term is impossible
                b = u[:n].copy()
                b[i] = False
                if not s.reach(b) or (s.known(b)[need] == 0).any():
                    inn = self.plus(inn, i)
            if size == (inn.sum(), out.sum()):
                return inn, out
            if not self.some(inn, out):
                return None

    def pick(self, inn, out):
        """Branch on the item in most known conflicts that are nearly complete."""
        b = self.bad & ~np.r_[inn, out]
        w = 4.0 ** -b.sum(1) @ b if len(b) else np.zeros(2 * self.m)
        a, b = w[: self.m], w[self.m :]
        return int(np.argmax(np.where(~inn & ~out, 1e-12 + a * b + 1e-3 * (a + b), 0)))

    def run(self, seconds, every=200):
        zero = np.zeros(self.m, bool)
        todo, t0, last, done = [(zero, zero, 1.0)], time.time(), time.time(), 0.0
        while todo:
            if time.time() - t0 > seconds:
                return "open", len(todo), round(done, 5)
            inn, out, part = todo.pop()
            self.nodes += 1
            if time.time() - last > 60:
                last = time.time()
                print("   nodes", self.nodes, "waiting", len(todo), "LPs", self.lps, "conflicts",
                      len(self.bad), "done", round(done, 5), round(time.time() - t0), "s",
                      flush=True)  # fmt: skip
            r = self.settle(inn, out)
            if r is None:
                done += part
                continue
            inn, out = r
            if (inn | out).all():
                return "possible", [self.s.c.s[i] for i in np.flatnonzero(inn[: self.n])]
            i = self.pick(inn, out)
            todo.append((inn, self.plus(out, i), part / 2))
            todo.append((self.plus(inn, i), out, part / 2))
        return "impossible", self.nodes


def solve_exact(cols, rhs):
    """Rational solution of sum v_k cols[k] = rhs for independent integer columns, or None."""
    m = [[Fraction(int(v[r])) for v in cols] + [Fraction(int(rhs[r]))] for r in range(len(rhs))]
    piv, r = [], 0
    for k in range(len(cols)):
        p = next((i for i in range(r, len(m)) if m[i][k]), None)
        if p is None:
            return None
        m[r], m[p] = m[p], m[r]
        m[r] = [v / m[r][k] for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][k]:
                z = m[i][k]
                m[i] = [u - z * v for u, v in zip(m[i], m[r], strict=True)]
        piv.append(k)
        r += 1
    if any(row[-1] for row in m[r:]):
        return None
    return [m[i][-1] for i in range(len(cols))]


def integer_vector(q, a, x, zero=()):
    """Integers y with y . q >= 0 on the rows a of q, y . x > 0, from the tight rows of an LP vertex."""
    f = q[a].astype(float)
    r = linprog(-x.astype(float), A_ub=-f, b_ub=np.zeros(len(f)), bounds=(-1, 1), method="highs-ds")
    for den in itertools.chain(range(1, 2000), (5040, 27720, 720720)):
        y = np.round(r.x * den).astype(np.int64)
        if (q[a] @ y >= 0).all() and x @ y > 0:
            return y
    for den in (60, 1000, 20000):
        fr = [Fraction(float(v)).limit_denominator(den) for v in r.x]
        n = np.lcm.reduce([v.denominator for v in fr]).item()
        y = np.array([int(v * n) for v in fr], dtype=object)
        if min(q[a].astype(object) @ y) >= 0 and x.astype(object) @ y > 0:
            return y
    return None


def certify(t):
    """Exact check of every fact the tree used: sets of signs that no y has, terms that are impossible
    in a closed set, sets without D = 0. Returns the numbers of facts and of failures."""
    s, c = t.s, t.s.c
    q = c.q[c.s]
    item = np.vstack([q, -np.array([s.key[k] for k in t.keys])])
    low = np.array([c.q[i] + c.q[j] for i in s.block[0] for j in s.block[1]])
    wrong = Counter()
    for z in t.bad:
        z, o = z[: t.m], z[t.m :]
        up = np.vstack([low, -item[o]])
        cols = np.vstack([item[z], np.rint(t.free * UNIT).astype(np.int64), up])
        n = len(cols) - len(up)
        r = linprog(np.r_[np.ones(n), np.zeros(len(up))],
                    A_eq=np.vstack([cols.T / UNIT, np.r_[np.zeros(n), np.ones(len(up))]]),
                    b_eq=np.r_[np.zeros(q.shape[1]), 1], method="highs-ds")  # fmt: skip
        k = np.flatnonzero(r.x > 1e-9) if r.status == 0 else []
        one = [[*cols[i].tolist(), int(i >= n)] for i in k]
        v = solve_exact(one, [0] * q.shape[1] + [1]) if len(k) else None
        wrong["signs"] += v is None or min(v) < 0
    for k, m in enumerate(s.no):
        x = np.array(s.key[k], dtype=np.int64)
        for z in m:
            wrong["terms"] += integer_vector(q, z, x) is None
    for z in s.flat_out:
        wrong["D-flat"] += integer_vector(q, z, 6 * c.f.t) is None
    n = {"signs": len(t.bad), "terms": sum(map(len, s.no)), "D-flat": len(s.flat_out)}
    print("exact check, facts", n, "failures", dict(wrong), flush=True)
    return n, dict(wrong)


NAMES = ("d even", "d odd", "L odd", "e", "down", "lepton", "up")


def tree(path, want="all", seconds=500, need_up=3):
    """`want`: names of the matrices that must be complete, or all; the extra Higgs pairs always."""
    c, t0 = content(path), time.time()
    s = AnyOrder(c, seeds=2, clash=False)
    names = NAMES if want == "all" else [x for x in want.split(",") if x]
    q, ev, od = c.q / UNIT, c.even, c.odds
    free = [-6 * c.f.t / UNIT]
    for k, x in (("d even", ev["d"] + ev["dc"]), ("L odd", od["H"] + od["L"])):
        if k in names and q[x].sum(0).any() and s.g[k].shape[0] == s.g[k].shape[1]:
            free.append(-q[x].sum(0))
    t = Tree(s, names, int(need_up), free)
    r = t.run(float(seconds))
    print("tree", *names, "| up", need_up, "|", *r, "| nodes", t.nodes, "LPs", t.lps,
          round(time.time() - t0), "s", flush=True)  # fmt: skip
    if r[0] == "impossible":
        certify(t)
    return r, t


def counts(path):
    c = content(path)
    for k in c.of:
        x = (c.even[k], c.odds[k]) if k != "1" else ()
        print(k, "even", len(c.even[k]), "odd", len(c.odds[k]), *x)
    print("top H_u", [(h, c.name[h], c.odd[h]) for h in c.top], "clash", len(c.clash))


def one(path, limit=100):
    c, t0 = content(path), time.time()
    h = c.top[0]
    st = [c.of["S"] + c.of["Sc"]], [c.of["T"] * 2]
    for lab, parts, extra in (
        ("Higgs pairs only", (), ()),
        ("d", ("d",), ()),
        ("(a) d, L, e", ("d", "e"), ()),
        ("(a) and sextet, triplet", ("d", "e"), st[0] + st[1]),
        ("(b) alone", ("up", "down", "lepton"), ()),
        ("(a) up", ("d", "e", "up"), ()),
        ("(a) down", ("d", "e", "down"), ()),
        ("(a) lepton", ("d", "e", "lepton"), ()),
        ("(a) up, down", ("d", "e", "up", "down"), ()),
        ("(a) up, lepton", ("d", "e", "up", "lepton"), ()),
        ("(a) down, lepton", ("d", "e", "down", "lepton"), ()),
        ("(a) (b)", PARTS, ()),
        ("(a) (b) and sextet, triplet", PARTS, st[0] + st[1]),
    ):
        p = program(c, h, parts, extra=extra)
        on = p.solve(limit)
        print(lab, "| status", p.status, "| A", on and len(on), on and fl.unbroken(c.f, on),
              on, round(time.time() - t0), "s", flush=True)  # fmt: skip


if __name__ == "__main__":
    {
        "counts": counts,
        "one": one,
        "stored": stored,
        "explicit": explicit,
        "finite": finite,
        "always": always,
        "late": late,
        "mixed": mixed,
        "anneal": anneal,
        "clauses": clauses,
        "halls": halls,
        "tree": tree,
        "determinants": determinants,
    }[sys.argv[1]](*sys.argv[2:])
