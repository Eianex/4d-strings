# ruff: noqa: E501, E741
r"""Forces and proton on one value set, then masses, for children found by m46_screen.py  (task m46-children, step 3)

String: entry of m46_screen.py + one parity.  Light H_u: every even one whose leading Q u H_u term gives one heavy up quark; the values that give it a cubic mass are off.
Set: D = 0, no cubic F term alone, no U(1) left (Setting.solve); sizes by the chain of linear programmes of m43_proton.py with its rules for terms, charges and bounds.
Changes against m43_proton.py: any number of even d pairs (all products of couplings with the lightest even d mass: worst case) and a floor TOPX on the values in front of the top coupling, so that the top stays heavy.
Then on the set: up, down, lepton singular values (largest term of every entry, coefficients 1), doublet masses, seesaw (sizes only, 40 draws of coefficients with fixed seed).
Environment: M43_GAUGINO, M43_HIGGSINO, M43_FLOOR as in m43_proton.py.
STATUS: written, never run (the task was closed before): test it before use.
Run: python FILE OUT.json PARENTS.json INDEX SCREEN.json ENTRY log10_m_S FREE SEEDS [largest number of parities] [TOP]
"""
import itertools
import json
import sys
import time

import m43_proton as P43
import numpy as np
from guarded_build_sets import G0, Fields
from guarded_build_sizes import C0
from guarded_build_window import Case, partner
from m33_masses import masses
from m33_orders import Terms
from m43_tests import lists
from one_heavy_children_screen import build
from one_heavy_screen import families
from sixth_lattices_tests import model
from sixth_susy_engine import cubics
from sixth_susy_parity import Even, parities

TOPX = 3.


def lightest_even_d(sp):
    d = [s for s in sp if s[:3] == ("(3,1)", -2., False)]
    return min(d, key=lambda s: -30. if s[3] is None else s[3]) if d else (0, 0, 0, 0., None)


class Dangerous(P43.Couplings):
    def __init__(self, S, on, top_):
        self.on, at, f = on, {f: n for n, f in enumerate(on)}, S.f
        T = Terms(Fields(S.M, S.odd), on, top_)
        q, l, u, d, e, D, Db = f("Q+", 1), f("L-", 1), f("u", 1), f("d", 1), f("e", 1), f("d", 0), f("~d", 0)
        two, pr = itertools.combinations_with_replacement, itertools.product
        F = {"QQ~d": [(*t, x) for t in two(q, 2) for x in Db], "QLd": list(pr(q, l, D)), "ue~d": list(pr(u, e, Db)), "udd": list(pr(u, d, D)),
             "QQQL": [(*t, k) for t in two(q, 3) if len(set(t)) > 1 for k in l], "uude": [(*t, i, j) for t in itertools.combinations(u, 2) for i in d for j in e]}
        self.N, self.who = {}, {}
        for k, v in F.items():
            rows = {}
            for t in v:
                for m in (m for ms in T.coupled(t, 0, True).values() for m in ms):
                    c = [0] * len(on)
                    for i in m:
                        c[at[i]] += 1
                    rows.setdefault(tuple(c), t)
            self.N[k], self.who[k] = np.array(list(rows), float).reshape(-1, len(on)), list(rows.values())
        self.ab = [np.zeros((0, len(on)))] * 2


P43.deven = lightest_even_d


class Child(P43.String):
    def __init__(self, parent, e, m):
        P = model(parent["tag"], parent | {"y": np.array(parent["y"]), "V": tuple(parent["V"])})
        M = self.M = build(P.L, tuple(parent["V"]), e["l"], e["k"], P.c, P.w, np.array(e["Y"]))
        self.r, self.kY = {"kY": e["kY"]}, e["kY"]
        self.odd = (parities(M)[1] @ np.array(m["z"]) % 2).astype(bool)
        self.cub = {tuple(sorted(int(i) for i in t)) for t in cubics(M.ch)}
        self.s = Case(self.r, M, self.odd, Even(M, self.odd, m["confining"] or []).prepare(), self.cub)
        self.full = self.rank(self.s.on)

    def heavy(self):
        """[(H_u (t3 = -1), exponents, fields in front of the leading term)] with one heavy up quark."""
        out = []
        T = Terms(Fields(self.M, self.odd), self.s.on, 3)
        for h, (e, _, t, _) in families(self.M, self.odd, self.s.on)["up"].items():
            if e[0] < e[1]:
                lead = {f for q in self.f("Q+", 1) for u in self.f("u", 1) for m in T.coupled((q, u, h), lo=t, top=t).get(t, []) for f in m}
                out.append((h, e, sorted(lead)))
        return out

    def take(self, h):
        """h is the light H_u."""
        L, s = [i for i in self.f("L+", 0)], set(self.s.on)
        self.kill = sorted({k for t in self.cub if h in t for k in t if k in s and any(x in L for x in t)})
        self.light = partner(self.M, h)


def spectrum(S, X, light, top_=5):
    """Sizes of the Yukawa singular values, doublet masses (GeV / g^2 unit 1.94e17), light neutrinos (eV)."""
    L, on = lists(S), sorted(X)
    T, size = Terms(Fields(S.M, S.odd), on, top_), {f: np.exp(C0) * x**.5 for f, x in X.items()}

    def big(*F):
        return max((float(np.prod([size[i] for i in m])) for l in T.coupled(F).values() for m in l), default=0.)

    def table(A, B, h=()):
        return np.array([[big(i, j, *h) for j in B] for i in A]).reshape(len(A), len(B)) * (1 if h else np.exp(-C0))

    def spec(c):
        return [float(f"{np.exp(-x):.1e}") if x < 100 else 0. for x in masses(np.where(c > 0, -np.log(np.maximum(c, 1e-99)), 500.))]
    q = {"up": spec(table(L["Qu"], L["u"], (light,))), "down": {}, "lepton": {}, "doublets": spec(table(L["Hu+"], L["Hd-"]))}
    for h in L["Hd"]:
        q["down"][h], q["lepton"][h] = spec(table(L["Qd"], L["d"], (h,))), spec(table(L["L-"], L["e"], (h,)))
    MN, D = table(L["N"], L["N"]), table(L["nu"], L["N"], (light,))
    r, nu = np.random.default_rng(0), []
    for _ in range(40):
        c = r.normal(size=MN.shape)
        m, d = MN * (c + c.T) / 2**.5, D * r.normal(size=D.shape)
        k = np.abs(m).max(0) > 0
        w = d[:, k] @ np.linalg.pinv(m[np.ix_(k, k)], rcond=1e-14) @ d[:, k].T
        nu.append(np.sort(np.linalg.svd(w, compute_uv=False))[::-1])
    q["neutrinos, eV"] = [float(f"{x:.1e}") for x in np.median(nu, 0) * 174.**2 / 1.94e17 * 1e9]
    return q


if __name__ == "__main__":
    a, t0, res = sys.argv, time.time(), []
    parent, e = json.load(open(a[2]))[int(a[3])], json.load(open(a[4]))[int(a[5])]
    ms, free, seeds, most, top_ = 10**float(a[6]), float(a[7]), int(a[8]), int(a[9]) if len(a) > 9 else 3, int(a[10]) if len(a) > 10 else 5
    good = [m for m in e["models"] if m["one heavy"]["up"]]
    for j, m in enumerate(good[:most]):
        S = Child(parent, e, m)
        for h, ex, lead in S.heavy():
            S.take(h)
            lead_ = [f for f in lead if f not in S.kill]
            print("parity", j, "H_u", h, "partner", S.light, "exponents", ex, "lead", lead, "off", S.kill, "even neutral", len(S.s.on), "even d pairs", len(S.f("d", 0)), flush=True)
            if ex[0] and not lead_:
                print("   the top coupling and a mass of H_u need the same values", flush=True)
                continue
            seen = set()
            for seed in range(seeds):
                c = -np.ones(len(S.s.on)) if not seed else -np.random.default_rng(seed).uniform(0, 1, len(S.s.on))
                on, why = S.s.solve(off=S.kill, limit=30, cost=c, need=[lead_] if ex[0] else [])
                if on is None or tuple(on) in seen:
                    print("  ", seed, "no new set", why, flush=True)
                    if on is None and why == "none":
                        break
                    continue
                seen.add(tuple(on))
                P43.LOW.clear()
                if ex[0] == 1:
                    P43.LOW[next(f for f in lead_ if f in on)] = TOPX
                K, C = P43.Bound(S, on, top_), Dangerous(S, on, top_)
                b = P43.ascend(S.M, on, K, C, S.kY, ms, free)
                if b[0] > 1e3:
                    print("  ", seed, "no sizes", flush=True)
                    continue
                o = {"parity": j, "z": m["z"], "H_u": h, "exponents": ex, "seed": seed, "aim free": free, "U(1) left": S.full - S.rank(on), "top share": K.share(b[3])[0]} | P43.record(S, on, b, ms, top_)
                o["spectrum"] = spectrum(S, {f: x for f, x in zip(on, b[3], strict=True) if x > 1e-7}, h)
                res.append(o)
                print("  ", seed, "on", o["on"], o["values above 1e-6, free scales"], "U(1)", o["U(1) left"], "share", round(o["top share"], 2), "error", [x[0] for x in o["error (free 1, 3, 10)"]], "viol", o["violations, factors (M_d floor, exchange QQQL, exchange uude, direct)"], "M_d", o["M_d even"], round(time.time() - t0), "s", flush=True)
                print("     ", o["spectrum"], flush=True)
                json.dump(res, open(a[1], "w"), separators=(",", ":"), default=lambda x: x.item() if hasattr(x, "item") else x)
    print("G0", G0, round(time.time() - t0), "s")
