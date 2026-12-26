# ruff: noqa: E501
"""Sets of SU(3)-neutral vevs with everything at once: integer programme for one class of parities (task 551d-su3, step 1).

Built on b565_sets.Table; the Koenig condition for a light H_u of the cubic top follows b565_top_rule_sets.py of the task b565-top-rule. Generic coefficients, terms up to 6 vevs. Stages, one inside the next:
 abc  `rule`: a group of rows H_u with the one of the cubic top inside meets fewer columns H_d (its massless combination contains the top one); `tuned`: that row is free, one number is chosen;
      the other H_u rows, d, e, the other L, Qb Q, W3, octet and the seven pairs of SU(3) triplets have complete pairings;
 D    plus D = 0 with the Fayet-Iliopoulos term, |v|^2 <= 0.12, one component per hidden multiplet, every U(1) broken (cuts);
 F    plus: no F equation, of a field on or off, with exactly one term on, W up to degree 6.
Generic ranks of the set are computed again, Yukawas included; also the degree at which the terms that are on lose a common weight (before it, dW = 0 forces W = 0) and the count of
active F equations against directions (fields on minus broken generators). `infeasible` is a floating-point statement of HiGHS.
Run: python FILE OUT.jsonl SECONDS DRAWS TABLE.pkl ...
"""

import json
import sys
import time

import a2cubed_alist_flat as fl
import numpy as np
from b565_sets import Table, minimal
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

BIG, LOW = 0.12, 1e-5


def weight(terms, on, deg):
    """Is there a weight with value 1 on every term made of `on` up to degree deg? (number of terms, yes or no, most independent terms)."""
    ix = {a: i for i, a in enumerate(on)}
    s = [np.bincount([ix[a] for a in t], minlength=len(on)) for t in terms if len(t) <= deg and all(a in ix for a in t)]
    if not s:
        return 0, True, 0
    s = np.array(s, float)
    w = np.linalg.lstsq(s, np.ones(len(s)), rcond=None)[0]
    return len(s), bool(np.abs(s @ w - 1).max() < 1e-8), int(np.linalg.matrix_rank(s))


class Sets(Table):
    def __init__(self, path, km=6):
        super().__init__(path, km, 4)
        d, s = self.d, self.sup
        cub = [e for e in s["yu"] if frozenset() in s["yu"][e] and e[2] == d["cubic"][0]]
        assert len(cub) == 1
        self.oh = [j for j, z in enumerate(d["rows"]["L"]) if z == d["phase"]["Hu"]]
        self.ol = [j for j, z in enumerate(d["cols"]["L"]) if z == d["phase"]["Hd"]]
        self.top = self.oh[cub[0][2]]
        self.hd = {e: b for e, b in s["ML"].items() if e[0] in self.oh and e[1] in self.ol}
        assert not d["vec"]
        self.need = {"d": (d["shape"]["Md"][0], s["Md"]), "e": (d["shape"]["Me"][0], s["Me"]), "H_u H_d": (len(self.oh) - 1, {k: b for k, b in self.hd.items() if k[0] != self.top}),
                     "L": (len(d["rows"]["L"]) - len(self.oh), {k: b for k, b in s["ML"].items() if k[0] not in self.oh}), "Q": (1, s["MQ"]), "W3": (1, s["MW3"]), "octet": (1, s["Moctet"]), "T3": (7, s["T3"])}

    def solve(self, stage, tuned, deg, seconds, cuts=(), rng=None):
        d, n, s = self.d, self.n, np.abs(self.d["xi"]).max()
        r, c, v, lo, hi = [], [], [], [], []

        def add(t, a, b):
            for j, x in t:
                r.append(len(lo))
                c.append(j)
                v.append(x)
            lo.append(a)
            hi.append(b)
        nv, zz = 2 * n, {}
        if stage != "abc":
            for q, x in zip(d["Q"].T, d["xi"], strict=True):
                add([(n + i, float(z)) for i, z in enumerate(q) if abs(z) > 1e-12], x / s, x / s)
            for i in range(n):
                add([(n + i, 1), (i, -BIG / s)], -np.inf, 0)
                add([(n + i, 1), (i, -LOW / s)], 0, np.inf)
            for b in cuts:
                add([(i, 1) for i in b], 1, np.inf)
            m = {}
            for i, key in enumerate(d["keys"]):
                m.setdefault(key[0], []).append(i)
            for z in m.values():
                if len(z) > 1:
                    add([(i, 1) for i in z], 0, 1)

        def term(o, both=False):
            nonlocal nv
            if len(o) == 1:
                return next(iter(o))
            if o not in zz:
                zz[o] = [nv, False]
                nv += 1
                for i in o:
                    add([(zz[o][0], 1), (i, -1)], -np.inf, 0)
            if both and not zz[o][1]:
                zz[o][1] = True
                add([(i, 1) for i in o] + [(zz[o][0], -1)], -np.inf, len(o) - 1)
            return zz[o][0]
        if stage == "F":
            for e in fl.equations(d, deg).values():
                t = [term(b, True) for b in e.values()]
                for x in set(t):
                    if t.count(x) == 1:
                        add([(x, 1)] + [(y, -1) for y in set(t) if y != x], -np.inf, 0)
        ro = co = {}
        if not tuned:
            ro = {i: nv + k for k, i in enumerate(self.oh)}
            nv += len(ro)
            co = {j: nv + k for k, j in enumerate(self.ol)}
            nv += len(co)
            add([(ro[self.top], 1)], 1, 1)
            add([(x, 1) for x in ro.values()] + [(x, -1) for x in co.values()], 1, np.inf)
            for (i, j), b in self.hd.items():
                for o in b:
                    add([(x, 1) for x in o] + [(ro[i], 1), (co[j], -1)], -np.inf, len(o))
        for size, sup in self.need.values():
            line, xs = {}, []
            for e, b in sup.items():
                x = nv
                nv += 1
                xs.append(x)
                add([(x, -1)] + [(y, 1) for y in {term(o) for o in b}], 0, np.inf)
                line.setdefault(("r", e[0]), []).append(x)
                line.setdefault(("c", e[1]), []).append(x)
            for q in line.values():
                add([(x, 1) for x in q], 0, 1)
            add([(x, 1) for x in xs], size, np.inf)
        a = coo_matrix((v, (r, c)), shape=(len(lo), nv)).tocsr()
        w = np.zeros(nv)
        if rng is not None:
            w[:n] = rng.normal(size=n)
        up = np.r_[np.ones(n), np.full(n, BIG / s), np.ones(nv - 2 * n)]
        whole = np.r_[np.ones(n), np.zeros(nv - n)]
        whole[[*ro.values(), *co.values()]] = 1
        o = milp(w, integrality=whole, bounds=Bounds(np.zeros(nv), up), constraints=LinearConstraint(a, lo, hi), options={"time_limit": seconds, "mip_rel_gap": 0.5})
        if o.x is None:
            return {2: "infeasible", 1: "time"}.get(o.status, str(o.message)), None, None
        return "set", [i for i in range(n) if o.x[i] > 0.5], np.maximum(o.x[n:2 * n], 0) * s

    def whole(self, stage, tuned, deg, seconds, rng=None, cuts=None):
        cuts, q, t0 = [] if cuts is None else cuts, self.d["Q"], time.time()
        while True:
            left = seconds - (time.time() - t0)
            if left < 1:
                return "time", None, None
            st, on, y = self.solve(stage, tuned, deg, left, cuts, rng)
            if on is None or stage == "abc":
                return st, on, y
            u, z, _ = np.linalg.svd(q[on].T)
            k = q.shape[1] - int((z > 1e-7).sum())
            if not k:
                return st, on, y
            cuts.append([i for i in range(self.n) if np.abs(q[i] @ u[:, -k:]).max() > 1e-7])

    def check(self, on, seed=0):
        """Generic ranks with the fields `on`."""
        g, s, d = np.random.default_rng(seed), set(on), self.d

        def fill(shape, sup):
            m = np.zeros(shape, complex)
            for e, b in sup.items():
                k = sum(o <= s for o in b)
                if k:
                    m[e] = (g.normal(size=k) + 1j * g.normal(size=k)).sum()
            return m
        rk = lambda m: int(np.linalg.matrix_rank(m, 1e-9)) if m.size else 0  # noqa: E731
        ml, ph = fill(d["shape"]["ML"], self.sup["ML"]), d["phase"]
        a = ml[np.ix_(self.oh, self.ol)]
        rest = np.delete(a, self.oh.index(self.top), 0)
        m = {t: fill(d["shape"]["M" + t], self.sup["M" + t]) for t in ("Q", "d", "e", "W3", "octet")}
        out = {"without mass": {k: x for k, x in {**{t: min(z.shape) - rk(z) for t, z in m.items()}, "H_u H_d": len(rest) - rk(rest), "L": len(d["rows"]["L"]) - len(self.oh) - rk(np.delete(ml, self.oh, 0)), "T3": 7 - rk(fill((7, 7), self.sup["T3"]))}.items() if x}}
        out["massless H_u by rule"] = len(a) - rk(a)
        u, z, vh = np.linalg.svd(a)
        k = int((z > 1e-9).sum())
        zero = u[:, k:]
        out["its weight in the top H_u"] = round(float((np.abs(zero[self.oh.index(self.top)]) ** 2).sum()), 3) if zero.size else 0.0
        hu = np.zeros(len(self.oh))
        hu[self.oh.index(self.top)] = 1
        hd = g.normal(size=len(self.ol))
        od, ob = [j for j, z in enumerate(d["cols"]["d"]) if z == ph["d"]], [j for j, z in enumerate(d["rows"]["d"]) if z == ph["d"]]
        yu, yd, ye = fill(d["shape"]["yu"], self.sup["yu"]) @ hu, fill(d["shape"]["yd"], self.sup["yd"]) @ hd, fill(d["shape"]["ye"], self.sup["ye"]) @ hd

        def eff(y, a, b):
            return rk(np.block([[y, a.T], [b, np.zeros((len(b), len(a)))]])) - rk(a) - rk(b)
        hm = ml[np.ix_([i for i in range(len(ml)) if i not in self.oh], [j for j, z in enumerate(d["cols"]["L"]) if z == ph["L"]])]
        out["ranks up, down, lepton (4 vevs)"] = [eff(yu, m["Q"], np.zeros((0, 3))), eff(yd, m["Q"], m["d"][np.ix_(ob, od)]), eff(ye, hm, m["e"])]
        act = sum(any(b <= s for b in e.values()) for e in fl.equations(d, 6).values())
        out["F equations active, directions"] = [act, len(on) - d["Q"].shape[1]]
        out["W: degree, (terms, common weight, independent)"] = {k: weight(self.w, on, k) for k in range(4, d["kw"] + 1)}
        return out


def main(out, seconds, draws, *files):
    for f in files:
        t = Sets(f)
        full = t.check(list(range(t.n)))
        print("==", t.d["line"], "all", t.n, full, flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps({"class": t.d["line"], "all on": full}) + "\n")
        for tuned in (False, True):
            for stage in ("abc", "D", "F"):
                for k in range(int(draws) if stage == "F" else 1):
                    t0 = time.time()
                    st, on, y = t.whole(stage, tuned, 6, float(seconds), np.random.default_rng(k) if k else None)
                    r = {"class": t.d["line"], "tuned": tuned, "stage": stage, "draw": k, "result": st, "seconds": round(time.time() - t0)}
                    if on is not None:
                        r |= {"on": on, "check": t.check(on)}
                        if stage != "abc":
                            r["|v|^2"] = [float(f"{x:.6g}") for x in y[on]]
                    print({a: b for a, b in r.items() if a not in ("on", "|v|^2")}, len(on or []), flush=True)
                    with open(out, "a", encoding="utf8") as h:
                        h.write(json.dumps(r) + "\n")
                    if on is None:
                        break
                if st == "infeasible":
                    break


if __name__ == "__main__":
    main(*sys.argv[1:])
    _ = minimal
