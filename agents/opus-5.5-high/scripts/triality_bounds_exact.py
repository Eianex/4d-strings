# ruff: noqa: E501
"""Bounds of triality-bounds with integers only: counting with every field on, and a complete search tree over which neutral fields are on, for a file of triality_bounds_terms.py.

What is asked of a set for one cubic coupling (Q0, u0, h) with the light charges. The light H_u has a component along h, so row h of the H_u L mass matrix is a combination of the others and may be dropped;
the same for the columns Q0 and u0. So these are necessary for ANY mixture of light Higgses, with mu allowed or not:
  Q, u, d, e, W, 8   a complete matching of each mass matrix (without Q0, u0; pairs eaten by broken vectors taken off);
  L                  |H_u| - 1 disjoint entries outside row h;
  up, down, lepton   a complete matching of the enlarged matrices [[Yukawa, mass], [mass, 0]], the Higgs being any field of the right charge.
Count: the least order at which each matching exists with every invariant field on. No set can do better.
Tree: fields are switched on or off one at a time. A branch dies if a matching asked for is lost, if an F equation (W cut at the degree of the file) has one term fully on and every other one off, if a mu term
`H_u L` with fewer than M vevs is fully on (H_u = h alone), or if nothing that breaks some hidden root is left. No branch left: impossible, exactly, for every set, without D = 0. A leaf is a set, checked again.
NODES written as D2e5 adds D = 0 (Cartan part) by a linear programme at each node: fields that cannot be on are put off, so the search stays complete, but those answers are numerical.
Run: python FILE count FILE.json ...
     python FILE tree FILE.json TOP KMASS[,L=8,...] KYUK DEG[,DEG...] M NODES WHAT[+WHAT ...]        DEG 8,9,10: the F condition for W cut at each of these degrees at once; TOP: number in the list of cubic couplings, or * ; 0:97.0 asks for light Higgses that are the single fields h and 97.0; WHAT: names above joined by commas, or all, masses
"""

import json
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # before NumPy: one buffer for each core took 1 GB
os.environ.setdefault("OMP_NUM_THREADS", "1")
CAP = float(os.environ.get("CAP", 118))

MASS = {"Q": ("Qb", "Q"), "u": ("ub", "u"), "d": ("db", "d"), "e": ("eb", "e"), "W": ("W", "W"), "8": ("8", "8")}
ALL = ("Q", "u", "d", "e", "W", "8", "L", "up", "down", "lepton")


def matching(live, rows, cols):
    """Size of the largest matching; live: {row: columns}."""
    at = {}

    def go(r, seen):
        for c in live.get(r, ()):
            if c in cols and c not in seen:
                seen.add(c)
                if c not in at or go(at[c], seen):
                    at[c] = r
                    return True
        return False

    return sum(go(r, set()) for r in rows)


def least(z):
    out = []
    for _, m in sorted(z, key=lambda x: (x[0], x[1].bit_count())):
        if not any(p & m == p for p in out):
            out.append(m)
    return out


def memory():
    """Resident and committed memory of this process in MB, the larger one (Windows)."""
    import ctypes
    from ctypes import wintypes as w

    class Counters(ctypes.Structure):
        _fields_ = [("cb", w.DWORD), ("faults", w.DWORD), *((k, ctypes.c_size_t) for k in ("peak_ws", "ws", "a", "b", "c", "d", "pagefile", "peak_pagefile"))]

    c = Counters(cb=ctypes.sizeof(Counters))
    f = ctypes.WinDLL("psapi").GetProcessMemoryInfo
    f.argtypes = [w.HANDLE, ctypes.c_void_p, w.DWORD]
    ctypes.windll.kernel32.GetCurrentProcess.restype = w.HANDLE
    f(ctypes.windll.kernel32.GetCurrentProcess(), ctypes.byref(c), c.cb)
    return max(c.ws, c.pagefile) / 2**20


class Problem:
    def __init__(self, path):
        self.r = r = json.load(open(path, encoding="utf8"))
        self.ent = {tuple(k.split()): v for k, v in r["entries"].items()}
        self.type, self.n = r["types"], len(r["vevs"])
        lt = r["light"]
        self.tops = [c for c in r["cubic"] if all(r["phase"][x] == lt[t] for x, t in zip(c, ("Q", "u", "Hu"), strict=True))]

    def light_q(self, q):
        return not any(q in k and k[0] in self.type["Qb"] + self.type["Q"] and k[1] in self.type["Qb"] + self.type["Q"] for k in self.ent)

    def need(self, top, what, kmass, kyuk, more=None, hd=None):
        """[(name, rows, set of columns, {(row, column): [minimal masks]}, want)]."""
        t, r, more = self.type, self.r, more or {}
        q0, u0, h = top or (None, None, None)
        out = []

        def mass(a, b, name):
            return [x for x in self.ent.get((a, b), ()) if x[0] <= more.get(name, kmass)]

        def yuk(a, b, pool):
            return [x for c in pool for x in self.ent.get((a, b, c), ()) if x[0] <= kyuk]

        for name, (a, b) in MASS.items():
            if name in what and t[a] and t[b]:
                cols = [x for x in t[b] if x not in (q0, u0)]
                out.append((name, t[a], cols, {(x, y): mass(x, y, name) for x in t[a] for y in cols}, min(len(t[a]), len(t[b])) - r["eaten"].get(a, 0)))
        hus = [x for x in t["Hu"] if x != h]
        if "L" in what:
            ls = [x for x in t["L"] if x != hd]
            out.append(("L", hus, ls, {(x, y): mass(x, y, "L") for x in hus for y in ls}, len(t["Hu"]) - 1))
        for name, rows, bars, cols, spare, pool, off, mb, ms in (("up", "Q", "ub", "u", t["Qb"], [h] if hd else r["Hu"], 0, "u", "Q"), ("down", "Q", "db", "d", t["Qb"], [hd] if hd else r["Hd"], 0, "d", "Q"),
                                                                ("lepton", "L", "eb", "e", hus, [hd] if hd else r["Hd"], 1 + r["eaten"]["eb"], "e", "L")):  # fmt: skip
            if name not in what:
                continue
            e = {(x, y): yuk(x, y, pool) for x in t[rows] for y in t[cols]}
            e |= {(x, y): mass(x, y, mb) for x in t[bars] for y in t[cols]}
            e |= {(x, y): mass(*((y, x) if name != "lepton" else (y, x)), ms) for x in t[rows] for y in spare}
            out.append((name, [*t[rows], *t[bars]], [*t[cols], *spare], e, len(t[rows]) + len(t[bars]) - off))
        return out


def count(path):
    p = Problem(path)
    r = p.r
    km, ky = r["K"]
    for top in p.tops or [None]:
        line = {}
        for name, rows, cols, e, want in p.need(top, ALL, km, ky):
            got = []
            for k in range(max(km, ky) + 1):
                live = {}
                for (a, b), z in e.items():
                    if any(o <= k for o, _ in z):
                        live.setdefault(a, []).append(b)
                got.append(want - matching(live, rows, set(cols)))
            line[name] = next((k for k, v in enumerate(got) if v <= 0), f"never, {got[-1]} missing at {len(got) - 1}, {got[6]} at 6")
        mu = {b: min((o for o, _ in p.ent.get((top[2], b), ())), default=None) for b in r["types"]["L"]} if top else None
        print(r["key"], r["class"], "K", r["K"], "fields", p.n, "| top", top, "| least order of the whole matching", line, "| mu", {k: v for k, v in mu.items() if v is not None} if mu else None, flush=True)


def equations(w, deg):
    out = {}
    for c in w:
        if sum(c.values()) <= deg:
            full = sum(1 << int(i) for i in c)
            for i, k in c.items():
                out.setdefault(int(i), []).append(full if k > 1 else full & ~(1 << int(i)))
    return list(out.values())


def lone(eq, on):
    return sum(sum(q & on == q for q in v) == 1 for v in eq)


class Flat:
    """D = 0 for the Cartan generators with the Fayet-Iliopoulos term: the largest set of fields, among those not off, that can all be on together (linear programme, floating point).
    It is unique because the solutions form a convex set. 0 if there is none or if it leaves a U(1) besides hypercharge unbroken."""

    def __init__(self, r):
        import numpy as np
        from scipy.optimize import linprog

        q, t = np.array(r["q"], float), np.array(r["t"], float)
        x = np.vstack([q, t]) / np.abs(np.vstack([q, t])).max(0)
        self.a, self.t, self.lp, self.np, self.memo = x[:-1], x[-1], linprog, np, {}
        self.rank = np.linalg.matrix_rank(self.a, tol=1e-8)

    def __call__(self, off):
        if off not in self.memo:
            np, on = self.np, [i for i in range(len(self.a)) if not off >> i & 1]
            a, k = self.a[on], len(on)
            z = self.lp(np.r_[-np.ones(k), np.zeros(k + 1)], A_eq=np.c_[a.T, a.T, self.t], b_eq=np.zeros(a.shape[1]), bounds=[(0, 1)] * k + [(0, None)] * k + [(1, None)], method="highs") if k else None
            s = [i for i, v in zip(on, z.x[:k], strict=True) if v > 1e-7] if z is not None and z.status == 0 else []
            self.memo[off] = sum(1 << i for i in s) if s and np.linalg.matrix_rank(self.a[s], tol=1e-8) == self.rank else 0
        return self.memo[off]


def search(n, needs, eq, forbid, cover, most, seconds=1e9, flat=None):
    """(mask of a set or None, statistics). None with stat["cut"] False: no set exists."""
    needs = [(a, rows, set(cols), [(k, least(z)) for k, z in e.items() if z], want) for a, rows, cols, e, want in needs]
    weight = [0] * n
    for v in eq:
        for q in v:
            for i in range(n):
                weight[i] += q >> i & 1
    stat = {"nodes": 0, "matching": 0, "F": 0, "mu": 0, "roots": 0, "D": 0, "cut": False}
    full, t0 = (1 << n) - 1, time.time()

    def dead(on, off):
        """(dead, off): forced moves until nothing changes."""
        while True:
            force = 0
            for v in eq:
                live = [q for q in v if not q & off]
                if len(live) == 1:
                    x = live[0] & ~on
                    if not x:
                        stat["F"] += 1
                        return True, off
                    if x.bit_count() == 1:
                        force |= x
            for q in forbid:
                if not q & off:
                    x = q & ~on
                    if not x:
                        stat["mu"] += 1
                        return True, off
                    if x.bit_count() == 1:
                        force |= x
            if not force and flat:
                can = flat(off)
                if not can or on & ~can:
                    stat["D"] += 1
                    return True, off
                force = full & ~off & ~can
            if not force:
                break
            off |= force
        if any(not c & ~off for c in cover):
            stat["roots"] += 1
            return True, off
        for _, rows, cols, e, want in needs:
            live = {}
            for (a, b), z in e:
                if any(not q & off for q in z):
                    live.setdefault(a, []).append(b)
            if matching(live, rows, cols) < want:
                stat["matching"] += 1
                return True, off
        return False, off

    def go(on, off):
        stat["nodes"] += 1
        if stat["nodes"] % 16 == 1 and memory() > CAP:
            sys.exit(f"over {CAP} MB after {stat} : stopped")
        if stat["nodes"] > most or time.time() - t0 > seconds:
            stat["cut"] = True
            return None
        bad, off = dead(on, off)
        if bad:
            return None
        cand = 0
        for v in eq:
            live = [q for q in v if not q & off]
            if live and sum(q & on == q for q in live) < 2:
                for q in live:
                    cand |= q & ~on
        for q in forbid:
            if not q & off:
                cand |= q & ~on
        if not cand:
            return full & ~off
        i = max((j for j in range(n) if cand >> j & 1), key=lambda j: (weight[j], -j))
        for a, b in ((on | 1 << i, off), (on, off | 1 << i)):
            z = go(a, b)
            if z is not None or stat["cut"]:
                return z
        return None

    return go(0, 0), stat


def tree(path, top, kmass, kyuk, deg, mu, most, *groups):
    mu, *lepton = mu.split(":")  # M:N:X also asks that no Q L d of the light Q with an L other than X has fewer than N vevs
    p, d = Problem(path), most.startswith("D")
    most, flat = most.lstrip("D"), Flat(json.load(open(path, encoding="utf8"))) if d else None
    r, most = p.r, float(most)
    more = {a.split("=")[0]: int(a.split("=")[1]) for a in kmass.split(",")[1:]}
    kmass, kyuk, degs, mu = int(kmass.split(",")[0]), int(kyuk), [int(v) for v in deg.split(",")], int(mu)
    assert kmass <= r["K"][0] and all(v <= r.get("more", {}).get(k, r["K"][0]) for k, v in more.items()) and kyuk <= r["K"][1] and max(degs) <= r["deg"], "terms not in the file"
    eq = [v for k in degs for v in equations(r["W"], k)]
    top, _, hd = top.partition(":")
    tops = p.tops if top == "*" else [p.tops[int(top)]] if top != "-" else [None]
    for t in tops:
        for g in "+".join(groups).split("+"):
            what = ALL if g == "all" else ALL[:7] if g == "masses" else g.split(",")
            t0 = time.time()
            forbid = [m for b in r["types"]["L"] for o, m in p.ent.get((t[2], b), ()) if o < mu] if t else []
            if lepton:
                forbid += [m for (q, *y), v in p.ent.items() if len(y) == 2 and q in r["types"]["Q"] and p.light_q(q) and y[0] in r["types"]["d"] and y[1] in r["Hd"] and y[1] != lepton[1] for o, m in v if o < int(lepton[0])]
            cover = [sum(1 << i for i in c) for c in r["roots"]]
            needs = p.need(t, what, kmass, kyuk, more, hd or None)
            on, stat = search(p.n, needs, eq, least([[0, m] for m in forbid]), cover, most, flat=flat)
            say = "OPEN: nodes used up" if stat["cut"] else "IMPOSSIBLE" if on is None else f"possible with {on.bit_count()} fields, lone F equations {lone(eq, on)}"
            print(r["key"], r["class"], "top", t, f"H_d {hd} alone" if hd else "", "K", kmass, more or "", kyuk, "W", deg, "D" if d else "no D", "mu >=", mu, *(("Q L d >=", lepton[0], "but with", lepton[1]) if lepton else ()), g, "|", say, stat, f"{time.time() - t0:.1f} s", f"{memory():.0f} MB", [r["vevs"][i] for i in range(p.n) if on >> i & 1] if on is not None else "", flush=True)


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    if sys.argv[1] == "count":
        for x in sys.argv[2:]:
            count(x)
    else:
        tree(*sys.argv[2:])
