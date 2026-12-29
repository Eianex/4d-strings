# ruff: noqa: E501, E741
r"""Can the forces meet when every extra pair weighs at most what the order of its mass term allows?  All kinds of pairs at once, for every matter parity of a string  (task guarded-build, step 3)

For each parity (different on the neutral fields and on the particles): cubic top; D = 0; no U(1) left; every extra pair with a mass allowed; two Majorana masses allowed.
Top: one up-type Higgs component with a cubic top left without any cubic mass; the neutral fields that would give it one are off, and D = 0 with no cubic F term alone must still be solvable (Setting.solve of b_plus_l_colour.py).
Masses: every other even neutral field on at its largest size; least order n = 1 to 4 of the mass term of every pair with the exact selection rule (m33_orders.Terms), 5 beyond (generous); assignment with the largest product; largest mass 1e17 GeV x 0.56^n (unit g / sqrt(alpha') scale and size of m33_half.py), and SLACK = 3 above that.
Forces: one loop, no thresholds; every pair between m_S and its largest mass, one light Higgs pair, error at most 0.5 in every 1/alpha.  Generous: a string that fails here fails for any set of values; one that passes still needs a set.
Run: python FILE OUT.json ROWS.json [indices | all] [whole | open] [largest number of parities] [largest number of different mass patterns]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from asym_planes2_forces import shifts
from b_plus_l_colour import Setting
from b_plus_l_search import left, load, lost
from forces_filter_parity import neutrinos
from m32_forces import bare, top
from scipy.optimize import linear_sum_assignment, linprog
from sixth_susy_engine import cubics
from sixth_susy_orders import Orders
from sixth_susy_parity import Even, parities, species
from sixth_susy_vacuum import Vac, centre

UNIT, SIZE, SLACK = 1e17, .56, 3.
MS = (1e9, 10**9.5, 1e10, 10**10.5, 1e11, 5e11)


class Case(Setting):
    """Setting of b_plus_l_colour.py for a parity given as a list of odd fields, without a U(1) X."""

    def __init__(self, r, M, odd, v, T):
        self.r, self.M, self.odd, self.v, self.exact = r, M, odd, v, False
        self.h = {"never massive": [], "massless while X is exact": {}, "D = 0 with X exact": False}
        self.on = [i for k in v.i for i in v.kinds[k]]
        s, P = set(self.on), M.P
        self.T = T
        self.W = [t for t in T if all(i in s for i in t)]
        self.col, self.t3, self.y6, self.mass = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int), 6 * P @ M.Y, {}

    def tops(self):
        """{up Higgs component with a cubic top: neutral fields on that would give it a cubic mass}."""
        a, o, s = self.M.at, self.odd, set(self.on)
        t = {int(a["Hu-"][h]) for i, j, h in self.M.cubic(a["Q+"], a["u"], a["Hu-"]) if o[a["Q+"][i]] and o[a["u"][j]] and not o[a["Hu-"][h]]}
        H, L = np.array(sorted(t), int), a["L+"]
        L = L[~o[L]]
        N = np.array(sorted(s), int)
        out = {int(h): set() for h in H}
        for i, _, k in self.M.cubic(H, L, N):
            out[int(H[i])].add(int(N[k]))
        return out


def mirror(M, nm, y, J):
    """Mirrors with the opposite weak component."""
    if nm not in ("(1,2)", "(3,2)"):
        return J
    P = M.P
    return np.flatnonzero((np.abs(6 * P @ M.Y + y) < .02) & (np.round(P @ M.w[0]) == -1) & (np.round(P @ M.c.T) == ((-1, 0) if nm == "(3,2)" else (0, 0))).all(1))


def partner(M, i):
    """The other weak component (t3 = +1) of a field with t3 = -1."""
    j = np.flatnonzero((np.abs(M.P - M.P[i] - M.w[0]).max(1) < 1e-6) & (np.abs(M.k - M.k[i]).max(1) < 1e-6) & (np.abs(M.h - M.h[i]).max(1) < 1e-6))
    assert len(j) == 1, j
    return int(j[0])


class Deep:
    """Least orders up to top values with the same rule, by left momentum (m33_orders.Terms)."""

    def __init__(self, M, on, top_):
        from guarded_build_sets import Fields
        from m33_orders import Terms
        self.T = Terms(Fields(M, None), sorted(on), top_)

    def least(self, F):
        n = self.T.least(F)
        return None if n is None else (n,)


def order_list(M, odd, on, light=None, top_=2, split=False):
    """{(rep, 6Y): sorted least orders of the extra pairs}; top_ + 1: no term up to top_ values."""
    O, out = (Orders if top_ < 3 else Deep)(M, on, top_), {}
    todo = [(nm, float(y), I, mirror(M, nm, y, J)) for nm, y, I, J in species(M)]
    P = M.P
    D = np.flatnonzero((np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.abs(P @ M.w[0]) > .5))
    if len(D):
        todo.append(("(1,2)", 0., D[np.round(P[D] @ M.w[0]) == 1], D[np.round(P[D] @ M.w[0]) == -1]))
    for nm, y, I, J in todo:
        n, e_ = [], []
        for q in (True, False):
            A, B = [i for i in I if odd[i] == q], [j for j in J if odd[j] == q]
            higgs = (nm, y, q) == ("(1,2)", 3., False)
            if higgs and light is not None:
                A.remove(light)
            if not A or not B:
                continue
            L = np.array([[(O.least((a, b)) or (top_ + 1,))[0] for b in B] for a in A])
            i, j = linear_sum_assignment(L)
            n += sorted(L[i, j].tolist())
            e_ = sorted(L[i, j].tolist()) if not q else e_
        if (nm, y) == ("(1,2)", 0.):
            n = sorted(n)[::2]                                          # the matrix is symmetric: every pair twice
        if n:
            out[nm, y] = sorted(n)
        if split and (nm, y) == ("(3,1)", -2.):
            out["even d"] = e_
    return out


def window(N, kY, ms, err=.5, slack=SLACK, low=None, grid=None):
    """(least error, x) with every pair between m_S (or low: the same divisor below its largest mass) and its largest mass."""
    c = Counter((a, n) for a, l in N.items() for n in l)                # pairs of one kind and one order are one variable
    k = list(c)
    G = np.array([np.array(shifts(f"{a[0]} {a[1]:g}")) * 2 * c[a, n] for a, n in k])
    m = np.array([UNIT * SIZE**n * slack for _, n in k])
    best = (9e9, 0)
    for x in np.arange(1, 40, 1.) if grid is None else grid:
        M = top(x)
        lo = np.maximum(np.log(M / np.minimum(m, M)) / 2 / np.pi, 0)
        hi = np.full(len(k), np.log(M / ms) / 2 / np.pi) if low is None else np.minimum(lo + np.log(low) / 2 / np.pi, np.log(M / ms) / 2 / np.pi)
        lo = np.minimum(lo, hi)
        r = bare(x, ms) - x * np.array([kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(k)), 1], A_ub=np.c_[np.vstack([G.T, -G.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi, strict=True), (0, None)])
        best = min(best, (round(float(z.fun), 3), float(x)))
    return best


def largest(N, kY, **k):
    lo, hi = 3., 13.
    if window(N, kY, 1e3, **k)[0] > .5:
        return None
    while hi - lo > .1:
        m = (lo + hi) / 2
        lo, hi = (m, hi) if window(N, kY, 10**m, **k)[0] <= .5 else (lo, m)
    return round(lo, 1)


def study(r, setting="open", most=400, keep=200, tries=24):
    M = load(r)
    names, a, c = [], M.at, Counter()
    if setting == "whole":
        C = centre(M)
        for names, _ in C[:12]:
            v = Vac(M, names)
            if len(v.p) and v.solvable():
                break
        else:
            return {"stop": "no D = 0 with the confining groups whole"}
    _, X, Z = parities(M)
    c["parities"] = len(Z)
    if not len(Z):
        return {"counts": dict(c)}
    T = {tuple(sorted(int(i) for i in t)) for t in cubics(M.ch)}
    tc = [(a["Q+"][i], a["u"][j], a["Hu-"][h]) for i, j, h in M.cubic(a["Q+"], a["u"], a["Hu-"])]
    fam = np.concatenate([a["N"], *[a[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")]])
    seen, memo, done, out = set(), {}, Counter(), {}
    for z in Z[np.random.default_rng(0).permutation(len(Z))]:
        odd = (X @ z % 2).astype(bool)
        k = odd[fam].tobytes()
        if k in seen:
            continue
        seen.add(k)
        if not any(odd[i] and odd[j] and not odd[h] for i, j, h in tc):
            continue
        c["cubic top"] += 1
        if c["cubic top"] > most:
            c["cut"] = 1
            break
        k = odd[a["N"]].tobytes()
        if k not in memo:
            v = Even(M, odd, names)
            memo[k] = (v.prepare(), left(v)) if len(v.p) and v.solvable() else None
        if memo[k] is None:
            continue
        v, lo = memo[k]
        c["D = 0"] += 1
        if lo:
            continue
        c["no U(1) left"] += 1
        if done["tries"] >= tries * 4 or len(out) >= tries:
            c["tries cut"] = 1
            continue
        done["tries"] += 1
        n = lost(v, odd)
        if n:
            c["pairs without a mass"] += 1
            best = min(done.get("least", 99), sum(x[2] for x in n))
            done["least"] = best
            continue
        if neutrinos(v, odd) < 2:
            c["fewer than two Majorana"] += 1
            continue
        c["every pair massive, Majorana"] += 1
        s = Case(r, M, odd, v, T)
        for h, kill in s.tops().items():
            on, why = s.solve(off=kill, limit=40)
            if on is None:
                c[f"top lost ({why})"] += 1
                continue
            c["top kept"] += 1
            N = order_list(M, odd, [i for i in s.on if i not in kill], light=partner(M, h), top_=4)
            q = json.dumps(sorted((str(k), v) for k, v in N.items()))
            if q in out:
                out[q]["times"] += 1
                continue
            g = {f"{m:.1e}": window(N, r["kY"], m) for m in MS}
            out[q] = {"times": 1, "largest log10 m_S": largest(N, r["kY"]), "error and x by m_S": g, "orders of the pairs": {f"{a} {b:g}": x for (a, b), x in N.items()}, "z": z.tolist(), "light H_u": partner(M, h), "off for the top": sorted(kill), "on, a small set": on, "even neutral on": len(s.on)}
            break
    res = sorted(out.values(), key=lambda t: -(t["largest log10 m_S"] or 0))
    return {"counts": dict(c), "least pairs without a mass": done.get("least"), "passes": res[:keep]}


if __name__ == "__main__":
    D, res, t0 = json.load(open(sys.argv[2]))["rows"], [], time.time()
    pick = range(len(D)) if len(sys.argv) < 4 or sys.argv[3] == "all" else [int(i) for i in sys.argv[3].split(",")]
    setting, most = sys.argv[4] if len(sys.argv) > 4 else "open", int(sys.argv[5]) if len(sys.argv) > 5 else 400
    tries = int(sys.argv[6]) if len(sys.argv) > 6 else 24
    for i in pick:
        r = D[i]
        o = study(r, setting, most, tries=tries)
        res.append({"row": i} | r | o)
        print(i, r["list"], r.get("V", r.get("l")), round(r["kY"], 3), r["extra [Q, u, d, H, e]"], sum(r["fractional pairs"].values()), "{:.0e}".format(r["forces"].get("largest m_S", 0)), o.get("stop", ""), o.get("counts"), o.get("least pairs without a mass"), [(p["largest log10 m_S"], [v[0] for v in p["error and x by m_S"].values()], {k: Counter(v) for k, v in p["orders of the pairs"].items()}) for p in o.get("passes", [])[:1]], round(time.time() - t0), flush=True)
        json.dump(res, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
