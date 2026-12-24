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


def program(c, h, parts=PARTS, protect=True, block=None, extra=(), flat=True, sup=None, maker=None):
    """The conditions of the report. h: H_u of the cubic top. block = (H rows, L columns) of zeros."""
    p = maker(c) if maker else Cone(c, flat, sup=sup)
    ev, od = c.even, c.odds
    hs, ls = ev["H"], ev["L"]
    u, w = block or ([h], ls)
    if protect:
        for i, j in itertools.product(u, w):
            p.forbid([i, j])
    # light H_d: L_j is part of it only if the other pairs are massive without it
    gate = dict(zip(ls, p.new(len(ls), 0, 1, 1), strict=True))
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


def explicit(path, kmax=6, limit=500, parts=",".join(PARTS), both="", block=None):
    """`program` with the terms of <= kmax vevs that pass all the selection rules. A set found here is
    explicit. both: S and T as well."""
    c, t0 = content(path), time.time()
    sup = supports(c, int(kmax))
    if c.clash:  # one component of each hidden doublet
        bad = [frozenset(p) for p in c.clash]
        sup = {x: [m for m in v if not any(b <= m for b in bad)] for x, v in sup.items()}
    extra = [tuple(c.of["S"] + c.of["Sc"]), tuple(c.of["T"] * 2)] if both else ()
    p = program(c, c.top[0], parts.split(","), extra=extra, sup=sup, block=block)
    print("supports", sum(map(len, sup.values())), "variables", len(p.lb), "rows", len(p.rows),
          round(time.time() - t0), "s", flush=True)  # fmt: skip
    on = p.solve(float(limit), 0.5, 0)
    print("vevs <=", kmax, parts, both, block, "| status", p.status, on and len(on), on,
          round(time.time() - t0), "s", flush=True)  # fmt: skip
    return c, p, on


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

    def lack(self, a):
        """{name: missing rank}."""
        got = self.present(a)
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
        self.yes = [np.zeros((0, n), bool) for _ in self.key]
        self.no = [np.zeros((0, n), bool) for _ in self.key]
        rng, full = np.random.default_rng(1), np.ones(n, bool)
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
        """Can D = 0 hold inside a (any of its fields may stay off)?"""
        x = self.x[a]
        r = linprog(np.zeros(len(x)), A_eq=x.T, b_eq=-self.t, method="highs")
        return r.status == 0

    def present(self, a):
        return np.array([self.one(k, a) for k in range(len(self.key))])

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
    """Exact search over all sets A that protect. Node = (fields in, fields out). Every protecting A that
    contains `in` lies inside U = {i : in + i protects}, and all conditions only get easier with more
    fields: if U fails, nothing below can work. A field whose loss makes U fail has to be in."""

    def __init__(self, s, fails):
        self.s, self.fails, self.n = s, fails, len(s.c.s)
        q = s.c.q / UNIT
        self.low = np.array([q[i] + q[j] for i in s.block[0] for j in s.block[1]])
        self.good, self.bad = np.zeros((0, self.n), bool), np.zeros((0, self.n), bool)
        self.nodes = self.lps = 0

    def protects(self, a):
        if (~(a & ~self.good).any(1)).any():
            return True
        if (~(self.bad & ~a).any(1)).any():
            return False
        self.lps += 1
        q = self.s.q[a]
        x = np.vstack([q, self.low]).T
        k = len(q)
        r = linprog(np.r_[np.ones(k), np.zeros(len(self.low))],
                    A_eq=np.vstack([x, np.r_[np.zeros(k), np.ones(len(self.low))]]),
                    b_eq=np.r_[np.zeros(len(x)), 1], method="highs")  # fmt: skip
        if r.status == 0:
            z = np.zeros(self.n, bool)
            z[np.flatnonzero(a)[r.x[:k] > 1e-9]] = True
            self.bad = np.vstack([self.bad, z])
            return False
        r = linprog(np.zeros(q.shape[1]), A_ub=-np.vstack([q, self.low]),
                    b_ub=np.r_[np.zeros(k), -np.ones(len(self.low))], bounds=(None, None),
                    method="highs")  # fmt: skip
        assert r.status == 0, r.status
        self.good = np.vstack([self.good, self.s.q @ r.x > -1e-7])
        return True

    def upper(self, inn, out, prev):
        u = inn.copy()
        for i in np.flatnonzero(prev & ~inn & ~out):
            b = inn.copy()
            b[i] = True
            u[i] = self.protects(b)
        return u

    def run(self, seconds, inn=None, every=200):
        zero = np.zeros(self.n, bool)
        todo, t0, last = [(zero if inn is None else inn, zero.copy(), ~zero)], time.time(), 0
        while todo:
            if time.time() - t0 > seconds:
                return "open", len(todo)
            inn, out, prev = todo.pop()
            self.nodes += 1
            if self.nodes // every > last:
                last = self.nodes // every
                print("   nodes", self.nodes, "waiting", len(todo), "in", int(inn.sum()), "out", int(out.sum()),
                      "LPs", self.lps, round(time.time() - t0), "s", flush=True)  # fmt: skip
            dead = False
            while True:
                u = self.upper(inn, out, prev)
                if self.fails(u):
                    dead = True
                    break
                more = [
                    i for i in np.flatnonzero(u & ~inn) if self.fails(u & ~(np.arange(self.n) == i))
                ]
                prev = u
                if not more:
                    break
                inn = inn.copy()
                inn[more] = True
                if not self.protects(inn):
                    dead = True
                    break
            if dead:
                continue
            if self.protects(u):
                return "possible", [self.s.c.s[i] for i in np.flatnonzero(u)]
            # branch on the field in most conflicts inside u
            m = self.bad[~(self.bad & ~u).any(1)][:, :]
            w = m.sum(0) * (u & ~inn) if len(m) else (u & ~inn).astype(int)
            w = np.where(u & ~inn, w + 1, 0)
            i = int(np.argmax(w))
            a, b = inn.copy(), out.copy()
            a[i] = b[i] = True
            todo.append((inn, b, u))
            todo.append((a, out, u))
        return "impossible", self.nodes


def tree(path, want="all", seconds=500, need_up=3):
    """`want`: names of the matrices that must be complete, or all; Higgs pairs always."""
    c, t0 = content(path), time.time()
    s = AnyOrder(c, seeds=2, clash=False)
    names = ["d even", "d odd", "L odd", "e", "down", "lepton", "up"]
    names = names if want == "all" else [x for x in want.split(",") if x]

    def fails(a):
        x = s.lack(a)
        if x["Higgs pairs"] or any(x[k] for k in names if k != "up"):
            return True
        if "up" in names and x["up"] > 3 - int(need_up):
            return True
        return not s.reach(a)

    t = Tree(s, fails)
    print("start", round(time.time() - t0), "s", flush=True)
    r = t.run(float(seconds))
    print("tree", names, "up", need_up, "|", *r, "| nodes", t.nodes, "LPs", t.lps, round(time.time() - t0),
          "s", flush=True)  # fmt: skip
    return r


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
        "anneal": anneal,
        "clauses": clauses,
        "halls": halls,
        "tree": tree,
        "determinants": determinants,
    }[sys.argv[1]](*sys.argv[2:])
