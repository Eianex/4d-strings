# ruff: noqa: E501
"""Can continuous charges keep the H_u of the cubic top light at all orders in content 28, with heavy
extra pairs and rank-3 Yukawa matrices? (task a2cubed-28-cone)

A = neutral fields with a vev, y = vector of charges with y . q >= 0 on A. A term X (vevs) needs
y . q(X) <= 0, and is absent at all orders if y . q(X) > 0. Charges are exact integers; `Cone` is the
mixed-integer program over (A, y, matchings), with D = 0 and the Fayet-Iliopoulos term.
Run: PYTHONPATH=.:../../../src python FILE MODE FIELDS ...
  FIELDS is written by a2cubed_flat_fields.py for row 28. Modes of the report:
  always FIELDS d,up,down 600 : protection at all orders + rank 3 + d pairs is impossible (4 minutes)
  finite FIELDS 6 d,up 240    : the same with terms of <= 6 vevs (also up,down)
  late FIELDS 5 7 500         : an explicit set with mu absent up to 7 vevs
  mixed FIELDS 14             : mixtures as light H_u (30 minutes)
  report FIELDS OUT           : orders and ranks of the sets, data/a2cubed_28_cone.json
"""

import functools
import itertools
import json
import sys
import time
from collections import Counter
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
    c,
    h,
    parts=PARTS,
    protect=True,
    block=None,
    extra=(),
    flat=True,
    sup=None,
    maker=None,
    loose=False,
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


def explicit(path, kmax=6, limit=500, parts="d,e,up,down,lepton", both="", block=None, loose=0):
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
        more = [-q[list(v)].sum(0) for v in x] + [
            -others - q[[k for k in ev["L"] if k != j]].sum(0)
        ]
        for v in free + more:
            p.add({p.y[k]: a for k, a in enumerate(v) if a}, 0, np.inf)
        off = tighten(p, free + more, margin)
        on = None if off is None else p.solve(float(limit), 1.0, float(goal))
        word = (
            "impossible" if off is None or p.status == 2 else "open" if on is None else "possible"
        )
        out[word] += 1
        print("case", n, x, "L", j, "| off", off, "|", word, on and len(on), on,
              round(time.time() - t0), "s", flush=True)  # fmt: skip
        if on:
            sets.append(on)
    print("finite", parts, "vevs <=", kmax, "|", dict(out), flush=True)
    return dict(out), sets


def late(
    path, kmax=6, kmu=7, limit=500, parts="d,e,up,down,lepton", goal=0, both=1, block=None, kf=0
):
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
            got += [
                m for m in map(frozenset, s.mono.allowed((x,), k)) if not any(b <= m for b in bad)
            ]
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
        now, best, keep, t0, n = 50.0, 99.0, a.copy(), time.time(), 0  # the start may not protect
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


def always(path, parts="d,up", limit=600, first=0, last=99, margin=1e-3, seed=0, need_up=3, fix=()):
    """`finite` at all orders. A term X used by a solution but impossible at any order in the closed set
    b = {y . q >= 0} needs a field outside every closed set where X is impossible: an exact cut, added
    when it is needed. A program without solution proves that no set exists (tolerance of HiGHS)."""
    c, t0, margin = content(path), time.time(), float(margin)
    h, ev, od, q, parts = c.top[0], c.even, c.odds, c.q / UNIT, parts.split(",")
    s, rng, out, sets = (
        AnyOrder(c, seeds=1, clash=False),
        np.random.default_rng(int(seed)),
        Counter(),
        [],
    )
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
        more = [-q[list(v)].sum(0) for v in x] + [
            -others - q[[k for k in ev["L"] if k != j]].sum(0)
        ]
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
        best, a, _ = min(
            (s.run(start, float(seconds), k) for k in range(int(seeds))), key=lambda r: r[0]
        )
        lack = {k: v for k, v in s.lack(np.isin(c.s, a)).items() if v}
        out.append((best, n, b, a))
        print("block", n, b, "| missing", best, lack, a, round(time.time() - t0), "s", flush=True)
    print("mixed", sorted(Counter(r[0] for r in out).items()), flush=True)
    return out


def counts(path):
    c = content(path)
    for k in c.of:
        x = (c.even[k], c.odds[k]) if k != "1" else ()
        print(k, "even", len(c.even[k]), "odd", len(c.odds[k]), *x)
    print("top H_u", [(h, c.name[h], c.odd[h]) for h in c.top], "clash", len(c.clash))


SETS = {
    "all by 5 vevs, mu first at 8": [
        15, 24, 31, 53, 66, 86, 88, 98, 106, 108, 110, 135, 147, 153, 159, 179, 193, 212, 213, 214,
        216, 220, 223, 226, 227, 242, 252, 253, 254, 255,
    ],
    "all by 6 vevs, mu first at 8": [
        13, 15, 17, 25, 26, 49, 57, 74, 86, 88, 98, 106, 109, 112, 117, 119, 135, 147, 177, 178, 179,
        212, 214, 219, 223, 225, 226, 233, 237, 239, 242, 253, 254,
    ],
    "protected, up of rank 1, all the rest": [
        13, 14, 15, 17, 25, 26, 53, 66, 74, 88, 98, 106, 108, 109, 110, 119, 131, 147, 152, 159, 178,
        179, 193, 212, 214, 220, 223, 224, 226, 227, 229, 230, 233, 239, 242, 243, 252, 253, 254,
    ],
}  # fmt: skip


def report(path, out, kmax=8):
    """Orders, ranks, F products and, for a protected set, the depth rule of mu-nogo."""
    c, res = content(path), {}
    old = json.loads((DATA / "a2cubed_flat_sets.json").read_text(encoding="utf8"))["sets"]
    s, all_sets = AnyOrder(c, seeds=1), dict(SETS)
    all_sets["parity_light_higgs_31"] = old["parity_light_higgs_31"]["index"]
    for name, on in all_sets.items():
        a, r = np.isin(c.s, on), study(c, on, int(kmax))[0]
        m, single = Inside(c, on, 7), 0
        for x in c.s:
            n = [len(m.mono.allowed((x,), k)) for k in range(2, 6)]
            single += sum(n) == 1
        y = vector(c, on, c.top[0], c.even["L"])
        res[name] = {
            "vevs (index)": on,
            "vevs (id.component)": [c.name.get(i, str(i)) for i in on],
            "D = 0 with all vevs on": s.flat(a),
            "y that protects": None if y is None else [int(v) for v in y],
            "F equations with a single product of <= 5 vevs": single,
            "W products of vevs only, by order": {
                k: len(m.mono.allowed((), k)) for k in range(3, 8)
            },
            "ranks by order": {str(k): v for k, v in r.items()},
        }
        if y is not None:
            res[name]["depth rule"] = depth(c, on, np.array(y, dtype=np.int64))
        print(name, json.dumps(res[name])[-700:], flush=True)
    Path(out).write_text(json.dumps(res, indent=1, default=int) + "\n", encoding="utf8")


def depth(c, on, y):
    """m = delta_e + p_L + p_e + p_3 - delta_d - p_d - p_Q - 6 p_S (sextet coefficient -6), with the L_j of least charge as light H_d. All in units of the integer charges times y."""
    q, o, h = c.q @ y, c.of, c.top[0]
    j = min(c.even["L"], key=lambda i: q[i])
    t = {k: int(q[v].sum()) for k, v in o.items()}
    down = -(t["Q"] + t["d"] + t["dc"] + 3 * q[j])  # delta_d + p_d (+ p_Q: no extra Q here)
    lep = -(t["L"] - q[j] + t["H"] - q[h] + t["e"] + t["ec"] + 3 * q[j])  # delta_e + p_L + p_e
    p3, p6, m = -2 * t["T"], -(t["S"] + t["Sc"]), int(q[h] + q[j])
    return {"m": m, "lepton side": int(lep), "down side": int(down), "p_3": p3, "p_S": p6,
            "right hand side": int(lep + p3 - down - 6 * p6)}  # fmt: skip


if __name__ == "__main__":
    {
        "counts": counts,
        "stored": stored,
        "explicit": explicit,
        "finite": finite,
        "always": always,
        "late": late,
        "mixed": mixed,
        "report": report,
    }[sys.argv[1]](*sys.argv[2:])
