# ruff: noqa: E501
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
        # choose the complement of G0 so that colour and weak roots have label 0: then all the members of
        # a Standard Model multiplet have the same phase
        both, step = np.column_stack([y, co[:, tors]]), []
        for t in m.fl.up:
            i, j = next(iter(t.items()))
            if m.f[i].lab != m.f[j].lab:
                step.append(both[j] - both[i])
        step = np.array(step, dtype=object)
        assert step.shape[0] == 3
        v3 = self.section(step)
        both[:, 4:] = both[:, 4:] - both[:, :4] @ v3
        self.div = [0] * 11 + [int(d[i]) for i in tors]
        self.co = both[:, 4:]
        self.co = np.array([[int(x) % k if k else int(x) for x, k in zip(r, self.div, strict=True)]
                            for r in self.co])
        self.w, self.co = self.co[-1], self.co[:-1]
        for t in m.fl.up:
            for i, j in t.items():
                assert m.f[i].lab == m.f[j].lab or (self.co[i] == self.co[j]).all()
        self.g = m.sets()

    @staticmethod
    def section(step):
        """Integer M with step[:, :4] M = step[:, 4:] (the roots span a primitive sublattice)."""
        a = sp.Matrix(step[:, :4].tolist())
        d, v = smith(a.tolist())
        assert sorted(d) == [0, 1, 1, 1], "roots not primitive"
        av = np.array(a.tolist(), dtype=object) @ v
        k = [i for i, x in enumerate(d) if x == 1]
        z = np.zeros((4, step.shape[1] - 4), dtype=object)
        z[k] = np.array((sp.Matrix(av[:, k].tolist()).inv() * sp.Matrix(step[:, 4:].tolist())).tolist())
        z = v @ z
        assert all(sp.Integer(x) == x for x in z.ravel())
        z = np.array([[int(x) for x in r] for r in z], dtype=object)
        assert not (step[:, :4] @ z - step[:, 4:]).any()
        return z

    def values(self, chi, n):
        return self.co @ chi % n, int(self.w @ chi % n)

    def scan(self, n, parents=None, least=12, block=1 << 15):
        """[(even neutral positions, chi)] of all characters with values in Z_n (parents None), or of the
        p-th roots (n = p n0) of the given characters mod n0: masses allowed (count of phases), then even
        set of charge rank 11 and D-flat. A root of chi allows a mass only if chi does, and its even set is
        smaller, so nothing is lost by lifting only the survivors."""
        p = 2 if n % 2 == 0 else 3
        size = [n if k == 0 else int(np.gcd(n, k)) for k in self.div]          # values of chi_k
        unit = [n // z for z in size]
        if parents is not None:
            size = [z if z == 1 else p for z in size]
            unit = [n // p] * len(size)
        total = int(np.prod(size))
        co = np.vstack([self.co, self.w]).astype(np.int64)
        co = np.where(np.array(self.div) > 0, co, co % n)
        out, self.flat_count = [], 0
        for base in [np.zeros(len(size), int)] if parents is None else parents:
            for lo in range(0, total, block):
                chi = np.array(np.unravel_index(np.arange(lo, min(total, lo + block)), size)).T * unit + base
                x = chi @ co.T % n
                w = x[:, -1]
                ok = (x[:, self.m.s] == 0).sum(1) >= least
                for t, (a, b) in PAIRS.items():
                    ca = np.stack([(x[:, self.g[a]] == q).sum(1) for q in range(n)], 1)
                    cb = np.stack([(x[:, self.g[b]] == q).sum(1) for q in range(n)], 1)
                    other = np.take_along_axis(cb, (w[:, None] - np.arange(n)) % n, 1)
                    lack = min(len(self.g[a]), len(self.g[b])) - np.minimum(ca, other).sum(1)
                    ok &= lack <= (t == "Hu L")
                for i in np.flatnonzero(ok):
                    on = tuple(np.flatnonzero(x[i, self.m.s] == 0).tolist())
                    if np.linalg.matrix_rank(self.flat.free[list(on)]) < 11:
                        continue
                    f = self.flat.largest(on)
                    if f is not None and f[1] == 11:
                        out.append((on, chi[i] % n))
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


def show(sy, n, good, t0, few=8):
    v = Counter(verdict(r) for r in good)
    q3 = [r for r in good if verdict(r) == 2 and any(not o["QQQL"] and not o["udd"] and min(
        o["ranks up, down, lepton"]) == 3 for o in r["options"])]
    print("order", n, "| D-flat, only hypercharge, masses allowed, up to units:", len(good),
          "| proton: none, top-bottom-tau, rank 3:", v[0], v[1], v[2], "| rank 3, no udd and no QQQL:", len(q3),
          round(time.time() - t0), "s", flush=True)
    for r in (q3 + sorted((r for r in good if r not in q3), key=verdict, reverse=True))[:few]:
        print("  ", verdict(r), "even", len(r["even"]), "flat", len(r["flat"]), "w", r["w"], "Q", r["Q"], "u",
              r["u"], "d", r["light d"], "e", r["light e"], "L", r["leftover L"])
        for o in r["options"]:
            print("       ", o)
    return {"D-flat with masses": len(good), "verdicts": dict(v), "rank 3, no udd, no QQQL": len(q3)}


def main(orders="2,3,4"):
    t0, m = time.time(), ao.Model()
    sy = Symmetries(m)
    res = {"divisors of G0": sy.div, "w": sy.w.tolist(), "forced": forced(sy)}
    print(res, round(time.time() - t0), "s", flush=True)
    kept = {}
    for n in map(int, orders.split(",")):
        p = 2 if n % 2 == 0 else 3
        parents = None if n in (2, 3, 4) else [c for _, c in kept[n // p]]
        cand = kept[n] = sy.scan(n, parents)
        seen, good = set(), []
        for on, chi in cand:
            x, w = sy.values(chi, n)
            if np.gcd.reduce([n, w, *x.tolist()]) > 1:
                continue                                          # of smaller order
            key = min((*(x * k % n).tolist(), w * k % n) for k in range(1, n) if np.gcd(k, n) == 1)
            if key not in seen:
                seen.add(key)
                r = sy.test(on, chi, n)
                assert r
                good.append(r)
        res[str(n)] = show(sy, n, good, t0) | {
            "kept": [r for r in good if verdict(r) == 2 or (n < 4 and verdict(r))]}
    p = ru.DATA / "a2cubed_28_symmetries.json"
    p.write_text(json.dumps(res, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
