# ruff: noqa: E501
"""Bounds for EVERY set of vevs with a given baryon triality (triality-old): all invariant neutral components on at once, real terms with at most K vevs.

Exact integers. Matchings of the mass matrices and of the enlarged Yukawa matrices with entries of order <= k, k = 0 .. K; light Higgses are any mixture; no D = 0, no F = 0.
For each cubic top (Q, u, H_u): the light H_u contains that H_u only if the H-L matrix keeps its rank without that row; the same for Q and u.
`any order`: entries by charges and H-momentum only (linear programme over the cone of the invariant vevs, floating point).
Run: python FILE ROW CLASSES.json K [CLASS ...]        one line for each class with net 0 and D = 0
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
import protected_two_all_on as ao
import protected_two_real as re2
import triality_old_classes as tc
from scipy.optimize import linprog

Q, U, D, L, E, HU = ps.Q, ps.U, ps.D, ps.L, ps.E, ps.HU


def representatives(path, net=0):
    """{class: (chi, characters in the class, cubic tops)} with that net number of singlets and an exact D-flat point."""
    out = {}
    for r in json.load(open(path, encoding="utf8"))["characters"]:
        if r["net"] == net and r["D = 0, one component each"] and r["cubic tops"]:
            c = out.setdefault(r["class"], [r["chi"], 0, r["cubic tops"]])
            c[1] += 1
    return out


class Orders:
    """Lowest order of every entry, once."""

    def __init__(self, m, k):
        self.m, self.k = m, k
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        self.t = ao.First(m, min(k, 4))
        ao.deeper(self.t.v.st, k)
        self.a = np.c_[m.qf[m.vev], m.rf[m.vev]].T
        self.free = {}

    def order(self, *ids):
        if not self.m.ok(*ids):
            return 99
        x = self.t(ids, self.k)
        return x[0][0] if x else 98 if self.cone(ids) else 99

    def cone(self, ids):
        """Can invariant vevs with powers >= 0 complete the entry (charges, and r_B of at most -1 in each plane)?"""
        key = tuple(sorted(ids))
        if key not in self.free:
            m, n = self.m, len(self.m.vev)
            c = -sum(m.qf[i] for i in ids)
            r = -sum(m.rf[i] for i in ids) - 1
            z = linprog(np.zeros(n), A_eq=self.a[:-3], b_eq=c, A_ub=self.a[-3:], b_ub=r, bounds=(0, None), method="highs")
            self.free[key] = z.status == 0
        return self.free[key]


def curve(rows, cols, o, want, kmax):
    """Missing from `want` with entries of order <= 0, 1, .., K, and at any order."""
    return [want - ps.rank(rows, cols, lambda a, b, k=k: o.get((a, b), 99) <= k) for k in [*range(kmax + 1), 98]]


def table(m, x, pairs, pool=None):
    o = {}
    for a, b in pairs:
        o[a, b] = x.order(a, b) if pool is None else min((x.order(a, b, c) for c in pool if c not in (a, b)), default=99)
    return o


def study(m, k, tops):
    s = lambda t: co.sets(m, t)  # noqa: E731
    x, res = Orders(m, k), {}
    every = lambda a, b: [(i, j) for i in a for j in b]  # noqa: E731
    mass = {n: table(m, x, every(s(ps.bar(t)), s(t))) for n, t in {**re2.MASS, "L": L}.items() if s(t) and s(ps.bar(t))}
    for n, o in mass.items():
        t = {**re2.MASS, "L": L}[n]
        a, b = s(ps.bar(t)), s(t)
        res["mass " + n] = curve(a, b, o, min(len(a), len(b)) - (n == "L"), k)
    for h in sorted({t[2] for t in tops}):
        a = [i for i in s(HU) if i != h]
        res[f"L with H_u {m.name(h)} light"] = curve(a, s(L), mass["L"], len(a), k)
        res[f"mu of H_u {m.name(h)}"] = {m.name(j): mass["L"].get((h, j), 99) for j in s(L) if m.ok(h, j)}
    for i, ty, n in ((0, Q, "Q"), (1, U, "u")):
        for q in sorted({t[i] for t in tops}):
            b = [j for j in s(ty) if j != q]
            if n in mass:
                res[f"{n} with {m.name(q)} light"] = curve(s(ps.bar(ty)), b, mass[n], len(s(ps.bar(ty))), k)
    print("   masses", {a: b for a, b in res.items()}, round(cm.memory()), "MB", flush=True)
    qb = s(ps.bar(Q))
    qm = {(b, a): v for (a, b), v in mass.get("Q", {}).items()}
    for n, rows, bars, cols, spare, pools in (("up", s(Q), s(ps.bar(U)), s(U), qb, {"any H_u": s(HU), **{"H_u " + m.name(h): [h] for h in sorted({t[2] for t in tops})}}), ("down", s(Q), s(ps.bar(D)), s(D), qb, {"any H_d": s(L)}),
                                              ("lepton", s(L), s(ps.bar(E)), s(E), s(HU), {"any H_d": s(L)})):
        fix = {"up": mass.get("u", {}), "down": mass["d"], "lepton": mass["e"]}[n] | (qm if n != "lepton" else {(b, a): v for (a, b), v in mass["L"].items()})
        for pn, pool in pools.items():
            o = fix | table(m, x, every(rows, cols), pool)
            res[f"{n}, {pn}"] = curve([*rows, *bars], [*cols, *spare], o, len(rows) + len(bars) - (n == "lepton"), k)
            print("  ", n, pn, res[f"{n}, {pn}"], round(cm.memory()), "MB", flush=True)
    return res


def main(row, path, k, *which):
    tc.watch()
    m, k = co.Model(int(row)), int(k)
    cub = m.cubic_up()
    for c, (chi, n, tt) in representatives(path).items():
        if which and str(c) not in which:
            continue
        t0 = time.time()
        m.symmetry([(np.array(chi, dtype=object), 3)])
        tops = [t for t in cub if [m.name(i) for i in t] in tt]  # those with the phases of the light fields
        print("content", row, "class", c, "characters", n, "invariant", len(m.vev), "cubic tops", [[m.name(i) for i in t] for t in tops], "| missing, entries of order <= 0 .. ", k, "and at any order", flush=True)
        r = study(m, k, tops)
        with open(path.replace(".json", f"_ceiling_{k}.jsonl"), "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps({"row": int(row), "class": c, "chi": chi, "characters": n, "K": k, **r}, separators=(",", ":")) + "\n")
        print("  ", round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
