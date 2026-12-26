# ruff: noqa: E501
"""Vacua inside matter parity (or a Z3) where the H_u of a cubic top coupling has no mass term at any order (a2cubed-filters, second code).

Mixed-integer programme per symmetry and per H_u: |v|^2 >= 0 with D = 0 and the Fayet-Iliopoulos term, one component per hidden multiplet,
a direction y with y.q >= 0 on every vev and y.(H_u + L) >= 0.02 for every L that the symmetry lets pair with H_u. Random weights
of the vevs; kept if the group left is only the Standard Model. Then the rank of every pair matrix that charges and the symmetry
allow at any order (cone test: a missing rank is a proof), and the same for the up, down and lepton matrices with that H_u.
With KF > 0 no term of W with up to KF + 1 invariant neutral fields may have all its legs but one on: then F = 0 term by term to that order.
Run: python FILE KEY OUT.json DRAWS [SECONDS] [3 for the Z3 of W neutral instead of parity] [KF] [H_u multiplets, comma] [free: mu allowed]
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_51_check_rules as ru
import a2cubed_filters_second as se
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp


def term_rank(m):
    m = np.array(m, float)
    if not m.size:
        return 0
    i, j = linear_sum_assignment(-m)
    return int(m[i, j].sum())


class Vac:
    def __init__(self, key):
        self.c, _ = se.case(key)
        self.ru = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
        c = self.c
        u, s, vt = np.linalg.svd(c.a[[i for _, i in c.neutral]], full_matrices=False)
        self.u = vt[s > 1e-8 * s[0]]                                   # the broken directions
        scale = np.linalg.norm(c.a @ self.u.T, axis=1).max()
        self.a, self.t = c.a @ self.u.T / scale, self.u @ c.t / scale
        assert len(self.u) == c.rk - 4
        f = self.f = ru.Finder(self.ru, [], 0)
        lg = ru.legs(self.ru, "Q u H")
        self.cubic = [tuple(lg[k][i][0] for k, i in enumerate(z)) for z in np.ndindex(*map(len, lg)) if f.terms([lg[k][i][1] for k, i in enumerate(z)], 0)]

    def dot(self, *keys):
        """Total charge along the broken directions of a colour and weak singlet made of these fields: highest and lowest components add up."""
        c, best = self.c, None
        for z in itertools.product(*[c.at[k] for k in keys]):
            if not c.m.sm[list(z), :3].sum(0).any():
                best = self.a[list(z)].sum(0)
                break
        return best

    def fterms(self, even, k):
        """Sets of vevs that may not all be on: the other legs of a term of W with at most k + 1 invariant neutral fields."""
        if not k:
            return []
        comps = [self.ru.neutral[a] for a, _ in even]
        ix = {j: n for n, j in enumerate(comps)}
        f = ru.Finder(self.ru, comps, (k + 2) // 2)
        bad = set()
        for n in range(3, k + 2):
            for t in f.terms([], n):
                t = [ix[j] for j in t]
                bad |= {frozenset(t[:a] + t[a + 1:]) for a in range(n)}
        return [b for b in bad if not any(o < b for o in bad if len(o) < len(b))]

    def program(self, even, need, rng, low=0.02, big=30.0, seconds=20, bad=()):
        a = self.a[[i for _, i in even]].T
        r, n = a.shape
        q, m = a, np.array(need).reshape(-1, r)
        top = np.abs(q).sum(0).max()
        z0, eye = np.zeros, np.eye(n)
        ids = sorted({k[0] for k, _ in even})
        same = np.array([[float(k[0] == j) for k, _ in even] for j in ids])
        t = self.t / np.abs(self.t).max()
        off = np.zeros((len(bad), 2 * n + r))
        for i, b in enumerate(bad):
            off[i, [n + j for j in b]] = 1
        return milp(np.r_[z0(n), -(0.3 + rng.random(n)), z0(r)], integrality=np.r_[z0(n), np.ones(n), z0(r)],
                    bounds=Bounds(np.r_[z0(2 * n), -np.ones(r)], np.r_[np.full(n, big), np.ones(n + r)]), options={"time_limit": seconds, "mip_rel_gap": 0.05},
                    constraints=[LinearConstraint(np.c_[a, z0((r, n + r))], -t, -t), LinearConstraint(np.c_[eye, -big * eye, z0((n, r))], -np.inf, 0),
                                 LinearConstraint(np.c_[eye, -low * eye, z0((n, r))], 0, np.inf), LinearConstraint(np.c_[z0((len(ids), n)), same, z0((len(ids), r))], -np.inf, 1),
                                 LinearConstraint(np.c_[z0((n, n)), -top * eye, q.T], -top, np.inf), *([LinearConstraint(np.c_[z0((len(m), 2 * n)), m], 0.02, np.inf)] if len(m) else []),
                                 *([LinearConstraint(off, -np.inf, off.sum(1) - 1)] if len(bad) else [])])

    def cone(self, on, v):
        return linprog(np.zeros(len(on)), A_eq=self.a[on].T, b_eq=-v, bounds=(0, None), method="highs").status == 0

    def ranks(self, on, x, p, hu):
        """Rank allowed at any order for the pairs; and for the Yukawas with this H_u."""
        by = self.ru.by
        X = lambda *k: sum(int(x[self.c.top[z]]) for z in k) % p  # noqa: E731
        out = {}
        for a, b in (("Qb", "Q"), ("ub", "u"), ("db", "d"), ("eb", "e"), ("H", "L"), ("W3", "W3"), ("octet", "octet"), ("sixb", "six"), ("Xb", "X")):
            if by.get(a) and by.get(b):
                m = [[X(i, j) == 0 and self.cone(on, self.dot(i, j)) for j in by[b]] for i in by[a]]
                out[b] = [term_rank(m), min(len(by[a]), len(by[b]))]
        out["up with this H_u"] = term_rank([[X(i, j, hu) == 0 and self.cone(on, self.dot(i, j, hu)) for j in by["u"]] for i in by["Q"]])
        out["down with any H_d"] = term_rank([[any(X(i, j, h) == 0 and self.cone(on, self.dot(i, j, h)) for h in by["L"] if X(h, hu) == 0) for j in by["d"]] for i in by["Q"]])
        return out


def main(key, out, draws, seconds=20, p=2, kf=0, only="", mu="protected"):
    draws, seconds, p, kf = int(draws), float(seconds), int(p), int(kf)
    memo = {}
    v = Vac(key)
    c = v.c
    print(key, "cubic Q u H_u", v.cubic, flush=True)
    good, rng, t0 = [], np.random.default_rng(1), time.time()
    for chi in c.characters(p):
        for x, h, el in c.light(chi, p):
            if (h or el) and not (p == 3 and tuple(x) > tuple(-x % 3)) and (p == 2 or (h and el)):
                good.append((x, h, el))
    rng.shuffle(good)
    print("symmetries", len(good), f"{time.time() - t0:.0f} s", flush=True)
    tab, keep = Counter(), []
    for n in range(draws):
        x, h, el = good[n % len(good)]
        val = c.co @ x % p
        even = [(k, i) for k, i in c.neutral if not val[i]]
        if tuple(x) not in memo:
            memo[tuple(x)] = v.fterms(even, kf)
        for q, u, hu in v.cubic:
            if only and str(hu[0]) not in only.split(","):
                continue
            # the light Q, u have one phase each; the light H_u must be of the class that couples to them
            net = {r: Counter(int(val[c.top[k]]) for k in c.top if c.name[k] == r) for r in ("Q", "Qb", "u", "ub", "H", "L")}
            lq = max(range(p), key=lambda z: net["Q"][z] - net["Qb"][-z % p])
            lu = max(range(p), key=lambda z: net["u"][z] - net["ub"][-z % p])
            if int(val[c.top[q]]) != lq or int(val[c.top[u]]) != lu:
                tab["top not of the light phases"] += 1
                continue
            need = [v.dot(hu, k) for k in c.top if c.name[k] == "L" and (val[c.top[k]] + val[c.top[hu]]) % p == 0 and mu == "protected"]
            s = v.program(even, need, rng, seconds=seconds, bad=memo[tuple(x)])
            if s.x is None:
                tab[f"H_u {hu}: status {s.status}"] += 1
                continue
            on = [i for (k, i), b in zip(even, s.x[len(even):2 * len(even)], strict=True) if b > 0.5]
            left = c.rk - 4 - int(np.linalg.matrix_rank(v.a[on], 1e-7))
            if left:
                tab[f"H_u {hu}: {left} U(1) left"] += 1
                continue
            r = v.ranks(on, val, p, hu)
            lack = {k: z[1] - z[0] - (k == "L") for k, z in r.items() if isinstance(z, list) and z[1] - z[0] - (k == "L") > 0}
            tab[f"H_u {hu}: massless at every order {lack}, up rank {r['up with this H_u']}"] += 1
            inv = {i: k for k, i in c.neutral}
            keep.append({"H_u": hu, "chi": [int(z) for z in x], "p": p, "vevs": len(on), "lack": lack, "up rank": r["up with this H_u"], "set": [inv[i] for i in on],
                         "phases": {str(k): int(val[i]) for k, i in c.top.items()}, "|v|^2": [float(z) for z, b in zip(s.x[:len(even)], s.x[len(even):2 * len(even)], strict=True) if b > 0.5]})
        if n % 5 == 4 or n == draws - 1:
            print(n + 1, f"{time.time() - t0:.0f} s", dict(tab.most_common(12)), flush=True)
            keep.sort(key=lambda z: (sum(z["lack"].values()), -z["up rank"]))
            with open(out, "w", encoding="utf8") as f:
                json.dump({"key": key, "table": dict(tab), "sets": keep[:12]}, f, default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
