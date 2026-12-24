"""Discrete symmetries of content 28 of the A2^3 class and the proton (task a2cubed-28).

G0 = the labels (a2cubed_orders.py) that carry no Standard Model charge: 11 integers and a finite part. All
gauge-invariant operators live there, so the symmetries modulo the Standard Model torus are Hom(G0, Z_n),
W charged or not (R symmetries included). `Symmetries.scan(p)` lists all of order p; orders 4, 8, 9 are lifts
of the ones that survive, because the even fields of chi are even under p chi.
A symmetry is kept if its even neutral fields contain a D-flat set (Fayet-Iliopoulos term, 15 Cartan
charges) that breaks all forces but hypercharge, and the masses it allows leave no extra pair but one Higgs.
Off-diagonal D terms of the hidden SU(2) are not imposed here: a symmetry kept is a candidate.
`forced` first: a U(1) no D-flat vacuum can break.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [ORDERS, for example 2,3,4]
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_orders as ao
import a2cubed_rules as ru
import numpy as np
import sympy as sp
from scipy.optimize import linprog
from z3xz6_labels import smith

PAIRS = {"D d": ("D", "d"), "E e": ("E", "e"), "six": ("six", "sixb"), "W3": ("W+", "W-"), "Hu L": ("Hu+", "L-")}


class Flat:
    """D = 0 with the Fayet-Iliopoulos term on the Cartan charges."""

    def __init__(self, m):
        a = np.vstack([m.q[m.s], m.q.sum(0)]).T.astype(float) / ru.U
        u, s, _ = np.linalg.svd(a, full_matrices=False)
        a = u[:, : int((s > 1e-8 * s[0]).sum())].T @ a
        self.a, self.b, self.free = a[:, :-1], -a[:, -1], m.free[m.s]
        self.cache = {}

    def largest(self, on):
        """(largest set of fields that can be on together, rank of its charges) inside `on`, or None."""
        on = tuple(sorted(on))
        if on not in self.cache:
            a, n = self.a[:, on], len(on)
            r = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -self.b],
                        b_eq=np.zeros(len(a)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)],
                        method="highs")
            self.cache[on] = None
            if r.status == 0:
                part = [i for i, y in zip(on, r.x[:n], strict=True) if y > 1e-6]
                self.cache[on] = part, int(np.linalg.matrix_rank(self.free[part])) if part else 0
        return self.cache[on]


class Symmetries:
    def __init__(self, m):
        self.m, self.flat = m, Flat(m)
        nt = len(m.mods)
        w = [0] * 15 + m.wt.tolist()
        rows = [[*a, *b] for a, b in zip(m.free.tolist(), m.tors.tolist(), strict=True)]
        rel = [[0] * (15 + i) + [int(k)] + [0] * (nt - 1 - i) for i, k in enumerate(m.mods)]
        base = sp.Matrix(ao.echelon(np.array([*rows, w, *rel], dtype=object)).tolist())
        inv = base.inv()
        d, v = smith((sp.Matrix(rel) * inv).tolist())
        co = np.array((sp.Matrix([*rows, w]) * inv).tolist(), dtype=object) @ v
        tors = [i for i, x in enumerate(d) if x > 1]
        free = [i for i, x in enumerate(d) if x == 0]
        assert len(free) == 15
        # integer characters that vanish on the neutral fields: the Standard Model torus
        z = sp.Matrix(co[m.s][:, free].tolist())
        b = [list(x * sp.ilcm(*[y.q for y in x])) for x in z.nullspace()]
        assert len(b) == 4
        _, vv = smith([[int(x) for x in r] for r in b])
        y = co[:, free] @ np.array(sp.Matrix(vv.tolist()).inv().T.tolist(), dtype=object)
        # y = V^-1 x: the first four rows of V^-1 span the torus characters
        assert not y[m.s][:, :4].any()
        self.div = [0] * 11 + [int(d[i]) for i in tors]
        self.co = np.column_stack([y[:, 4:], co[:, tors]]).astype(object)
        self.co = np.array([[int(x) % k if k else int(x) for x, k in zip(r, self.div, strict=True)]
                            for r in self.co])
        self.w, self.co = self.co[-1], self.co[:-1]
        g = m.sets()
        self.g = g

    def values(self, chi, n):
        return self.co @ chi % n, int(self.w @ chi % n)

    def scan(self, p, least=12, base=None, n=None):
        """Characters chi with values in Z_n, n = p, or the lifts chi = base / p-th root (n = p n0), whose
        even neutral set has >= least fields and charge rank 11. [(even set, chi)]."""
        n = n or p
        step = [n // int(np.gcd(n, k)) if k else 1 for k in self.div]
        # chi = particular + (n / p) t, t in Z_p^dim
        g = [k for k, d in enumerate(self.div) if d % p == 0]
        part = np.zeros(len(self.div), int) if base is None else base
        c = self.co[self.m.s]
        dim = len(g)
        tail = min(dim, 11 if p == 2 else 9)
        t = np.array(list(itertools.product(range(p), repeat=tail)), dtype=np.float32)
        unit = [n // p * (1 if not self.div[k] else 1) for k in g]
        for u, k in zip(unit, g, strict=True):
            assert self.div[k] == 0 or u % step[k] == 0
        cg = (c[:, g] % p).astype(np.float32)
        at = np.rint(t @ cg[:, dim - tail:].T).astype(np.int16) % p
        off = (c @ part) % n
        out = []
        for h in itertools.product(range(p), repeat=dim - tail):
            v = (at + (cg[:, : dim - tail] @ np.array(h, np.float32)).astype(np.int16)) % p
            e = (v * (n // p) + off) % n == 0
            for i in np.flatnonzero(e.sum(1) >= least):
                on = np.flatnonzero(e[i])
                if np.linalg.matrix_rank(self.flat.free[on]) < 11:
                    continue
                chi = part.copy()
                chi[g] += n // p * np.r_[np.array(h, int), t[i].astype(int)]
                out.append((tuple(on.tolist()), chi % n))
        return out

    def light(self, chi, n):
        """{type: (unpaired rows by phase, unpaired columns by phase)}."""
        x, w = self.values(chi, n)
        out = {}
        for t, (a, b) in PAIRS.items():
            ca, cb = Counter(x[self.g[a]].tolist()), Counter(x[self.g[b]].tolist())
            left, right = Counter(), Counter()
            for q in range(n):
                k = min(ca[q], cb[(w - q) % n])
                left[q], right[(w - q) % n] = ca[q] - k, cb[(w - q) % n] - k
            out[t] = +left, +right
        return out, x, w

    def test(self, on, chi, n):
        """None, or the list of the possible phases of the light Higgs with what each one allows."""
        f = self.flat.largest(on)
        if f is None or f[1] < 11:
            return None
        light, x, w = self.light(chi, n)
        lack = {t: sum(a.values()) for t, (a, _) in light.items()}
        if lack["Hu L"] > 1 or any(lack[t] for t in lack if t != "Hu L"):
            return None
        g, res = self.g, []
        q, u = x[g["Q"]].tolist(), x[g["u"]].tolist()
        d, e = list(light["D d"][1].elements()), list(light["E e"][1].elements())
        rest = light["Hu L"][1]
        cand = list(light["Hu L"][0]) or sorted(set(x[g["Hu+"]].tolist()))
        rk = lambda a, b, s: ao.matching([(("r", i), ("c", j)) for i, y in enumerate(a) for j, z in  # noqa: E731
                                          enumerate(b) if (y + z + s - w) % n == 0])
        for h in cand:
            down = [h2 for h2 in rest if (h2 + h - w) % n] if lack["Hu L"] else [(w - h) % n]
            for hd in down:
                lep = Counter(rest)
                if lack["Hu L"]:
                    lep[hd] -= 1
                lep = list((+lep).elements())
                assert len(lep) == 3 and len(d) == 3 and len(e) == 3
                r = {
                    "Hu, Hd": [h, hd], "ranks up, down, lepton": [rk(q, u, h), rk(q, d, hd), rk(lep, e, hd)],
                    "udd": any((a + d[i] + d[j] - w) % n == 0 for a in u for i, j in
                               itertools.combinations(range(3), 2)),
                    "QLd": any((a + b + c - w) % n == 0 for a in q for b in lep for c in d),
                    "LLe": any((lep[i] + lep[j] + c - w) % n == 0 for c in e for i, j in
                               itertools.combinations(range(3), 2)),
                    "LHu": any((a + h - w) % n == 0 for a in lep),
                    "QQQL": any((sum(t) + b - w) % n == 0 for t in
                                itertools.combinations_with_replacement(q, 3) for b in lep),
                    "uude": any((a + b + c + s - w) % n == 0 for a, b in
                                itertools.combinations_with_replacement(u, 2) for c in d for s in e),
                }
                res.append(r)
        return {"n": n, "w": w, "even": list(on), "flat": f[0], "light d": d, "light e": e, "Q": q, "u": u,
                "leftover L": sorted(rest.elements()), "chi": [int(c) for c in chi], "options": res}


def verdict(r):
    """Best label over the Higgs options: proton protected with rank-3 Yukawas, with top bottom tau, no."""
    best = 0
    for o in r["options"]:
        a = o["ranks up, down, lepton"]
        safe = not o["udd"] or not (o["QLd"] or o["LLe"] or o["LHu"])
        if safe and min(a) >= 1:
            best = max(best, 2 if a == [3, 3, 3] else 1)
    return best


def forced(sy):
    """Largest D-flat set with all neutral fields; charge directions (besides the SM) it cannot break."""
    f = sy.flat.largest(range(len(sy.m.s)))
    return {"neutral fields": len(sy.m.s), "can be on": len(f[0]), "charge rank (11 = only hypercharge left)": f[1]}


def main(orders="2,3"):
    t0, m = time.time(), ao.Model()
    sy = Symmetries(m)
    res = {"divisors of G0": sy.div, "w": sy.w.tolist(), "forced": forced(sy)}
    print(res, round(time.time() - t0), "s", flush=True)
    kept = {}
    for n in map(int, orders.split(",")):
        p = 2 if n % 2 == 0 else 3
        if n == p:
            cand = sy.scan(p)
        else:
            cand = []
            for r in kept[n // p]:
                if r["n"] == n // p:
                    cand += sy.scan(p, base=np.array(r["chi"]), n=n)
        seen, good, flat = {}, [], 0
        for on, chi in cand:
            f = sy.flat.largest(on)
            if f is None or f[1] < 11:
                continue
            flat += 1
            x, w = sy.values(chi, n)
            units = [k for k in range(1, n) if np.gcd(k, n) == 1]
            key = min((*(x * k % n).tolist(), w * k % n) for k in units)
            if key in seen:
                continue
            seen[key] = 1
            r = sy.test(on, chi, n)
            seen[key] = r
            if r:
                good.append(r)
        # lifts need all D-flat characters, with or without masses
        kept[n] = [{"n": n, "chi": chi, "on": on} for on, chi in cand
                   if (f := sy.flat.largest(on)) is not None and f[1] == 11]
        v = Counter(verdict(r) for r in good)
        print("order", n, "| even set of rank 11:", len(cand), "| D-flat:", flat, "| up to units:", len(seen),
              "| masses allowed:", len(good), "| proton: none, top-bottom-tau, rank 3:", v[0], v[1], v[2],
              round(time.time() - t0), "s", flush=True)
        for r in sorted(good, key=verdict, reverse=True)[:12]:
            print("  ", verdict(r), "even", len(r["even"]), "flat", len(r["flat"]), "w", r["w"], "Q", r["Q"], "u", r["u"],
                  "d", r["light d"], "e", r["light e"], "L", r["leftover L"])
            for o in r["options"]:
                print("       ", o)
        res[str(n)] = {"even set of rank 11": len(cand), "D-flat": flat, "up to units": len(seen),
                       "kept": good, "verdicts": dict(v)}
    p = ru.DATA / "a2cubed_28_symmetries.json"
    p.write_text(json.dumps(res, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
