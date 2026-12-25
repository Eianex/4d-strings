# ruff: noqa: E501
"""Sets of vevs of one class of parities with F = D = 0, every pair massive and three rank-3 Yukawas: integer programme (task b565-walk).

Unknown: which even fields are on and their |v|^2. Conditions, all on one set:
 D   Cartan D = 0 with the Fayet-Iliopoulos term, one component per hidden multiplet (then every off-diagonal D vanishes; checked again numerically in the walk);
 F   `strict`: no F equation, of a field on or off, has a term on (F = 0 term by term, W = 0 too) up to degree DEG;
     `weak`: no F equation has exactly one term on. A set found this way is then tested by `strong`: some term of W has all its fields on and they have a common rational
     weight y with y.t = 1 -> dW = 0 forces W = 0, impossible for generic coefficients (local-triality-old, R7344);
     `strong`: weak, and no term of W has all its fields on. If all terms up to DEG have a common weight (b565_weights.py) this is necessary for F = 0 with generic coefficients;
 M   with the H_u of the cubic top and one H_d (loop) left light, perfect matchings of allowed terms in the blocks
     (Q | u, Qb), (Q, odd db | odd d, Qb), (L, eb, gaugino | e, even H, gaugino), (even db | even d), (other H | other L), W3, octet: exactly the rank of the light Yukawas and masses;
 mu  no mass term of that H_u with any H_d up to MU vevs (MU = 0: free, the tuned column).
Generic rank of what the terms allow, not sizes. Every U(1) broken (cuts). An `infeasible` is of a floating-point solver (HiGHS).
Run: python FILE TABLE.pkl OUT.jsonl MODE DEG KM MU SECONDS [DRAWS]
"""

import json
import pickle
import sys
import time
from fractions import Fraction as Fr

import a2cubed_alist_flat as fl
import a2cubed_alist_walk as aw
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def minimal(b):
    b = sorted(set(b), key=len)
    out = []
    for q in b:
        if not any(o <= q for o in out):
            out.append(q)
    return out


class Table:
    def __init__(self, path, km=99, kc=99):
        with open(path, "rb") as h:
            d = self.d = pickle.load(h)
        d["cubic"] = aw.one_top(d)
        self.n, self.dg = d["n"], (d["pos"] < d["n"]).sum(1)
        self.sup = {}
        for t in d["names"]:
            if t in ("W", "MN", "yn", "A", "Ap", "B", "Bp", "F", "R"):
                continue
            k = (d["ten"] == d["names"].index(t)) & (self.dg <= (km if t[0] == "M" else kc))
            s = {}
            for e, p in zip(d["ent"][k].tolist(), d["pos"][k].tolist(), strict=True):
                s.setdefault(tuple(int(a) for a in np.unravel_index(e, d["shape"][t])), []).append(frozenset(a for a in p if a < self.n))
            self.sup[t] = {e: minimal(b) for e, b in s.items()}
        self.w = [tuple(a for a in p if a < self.n) for p in d["pos"][d["ten"] == 0].tolist()]

    def blocks(self, hd):
        """{name: (size, {(row, column): supports})}; hd: number of the light H_d among those of its parity."""
        d, s = self.d, self.sup
        row, col, ph = d["rows"], d["cols"], d["phase"]
        hu = d["cubic"][0]
        out = {}
        q = out["up"] = {}
        for (a, b, h), x in s["yu"].items():
            if h == hu:
                q[("Q", a), ("u", b)] = x
        r = out["down"] = {}
        od = [j for j, z in enumerate(col["d"]) if z == ph["d"]]
        for (a, b, h), x in s["yd"].items():
            if h == hd:
                r[("Q", a), ("d", od[b])] = x
        for (a, b), x in s["MQ"].items():
            q[("Q", b), ("Qb", a)] = x
            r[("Q", b), ("Qb", a)] = x
        ev = out["even d"] = {}
        for (a, b), x in s["Md"].items():
            (r if col["d"][b] == ph["d"] else ev)[("db", a), ("d", b)] = x
        lp = out["lepton"] = {}
        ol = [j for j, z in enumerate(col["L"]) if z == ph["L"]]
        oh = [j for j, z in enumerate(row["L"]) if z == ph["Hu"]]
        hl = [j for j, z in enumerate(col["L"]) if z == ph["Hd"]]
        for (a, b, h), x in s["ye"].items():
            if h == hd:
                lp[("L", ol[a]), ("e", b)] = x
        for (a, b), x in s["Me"].items():
            lp[("eb", a), ("e", b)] = x
        for i, (up, dn) in enumerate(d["vec"]):
            for m, f in ((up, lambda a: (("g", i), ("e", a))), (dn, lambda a: (("eb", a), ("g", i)))):  # noqa: B023
                for a in range(m.shape[0]):
                    z = [frozenset([int(j)]) for j in np.flatnonzero(m[a])]
                    if z:
                        lp[f(a)] = z
        hi = out["Higgs"] = {}
        self.mu = [x for (a, b), x in s["ML"].items() if a == oh[hu]]
        for (a, b), x in s["ML"].items():
            if col["L"][b] == ph["L"]:
                lp[("L", b), ("H", a)] = x
            elif a != oh[hu] and b != hl[hd]:
                hi[("H", a), ("L", b)] = x
        for t in ("W3", "octet"):
            out[t] = {("a", "b"): s["M" + t].get((0, 0), [])}
        nq, ndb = d["shape"]["MQ"][1], sum(z == ph["d"] for z in row["d"])
        size = {"up": nq, "down": nq + ndb, "even d": len(row["d"]) - ndb, "lepton": len(ol) + len(row["e"]) + len(d["vec"]), "Higgs": len(oh) - 1, "W3": 1, "octet": 1}
        return {k: (size[k], out[k]) for k in size}

    def solve(self, hd, mode, deg, mu, seconds, rng=None, cuts=(), big=0.12, low=1e-3, skip=()):
        d, n, s = self.d, self.n, np.abs(self.d["xi"]).max()
        r, c, v, lo, hi = [], [], [], [], []

        def add(t, a, b):
            for j, x in t:
                r.append(len(lo))
                c.append(j)
                v.append(x)
            lo.append(a)
            hi.append(b)
        for q, x in zip(d["Q"].T, d["xi"], strict=True):
            add([(n + i, float(z)) for i, z in enumerate(q) if abs(z) > 1e-12], x / s, x / s)
        for i in range(n):
            add([(n + i, 1), (i, -big / s)], -np.inf, 0)
            add([(n + i, 1), (i, -low / s)], 0, np.inf)
        nv, m, zz = 2 * n, {}, {}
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
        eq = fl.equations(d, deg)
        if mode == "strict":
            for b in minimal(b for e in eq.values() for b in e.values()):
                add([(i, 1) for i in b], 0, len(b) - 1)
        else:
            whole = minimal(frozenset(w) for w in self.w if len(w) <= deg)
            if mode == "strong":
                for b in whole:
                    add([(i, 1) for i in b], 0, len(b) - 1)
            for e in eq.values():
                t = [term(b, True) for b in e.values()]
                for a in range(len(t)):
                    add([(x, (1 if x == t[a] else 0) - (sum(y == x for y in t) - (x == t[a]))) for x in set(t)], -np.inf, 0)
        bl = self.blocks(hd)
        if mu:
            for b in minimal(o for x in self.mu for o in x if len(o)):
                if any(True for _ in b) and self.muorder(b) <= mu:
                    add([(i, 1) for i in b], 0, len(b) - 1)
        for b in cuts:
            add([(i, 1) for i in b], 1, np.inf)
        slack = {}
        for t, (size, sup) in bl.items():
            if t in skip:
                continue
            line, xs = {}, []
            for e, b in sup.items():
                x = nv
                nv += 1
                xs.append(x)
                if frozenset() not in b:
                    add([(x, -1)] + [(y, 1) for y in {term(o) for o in b}], 0, np.inf)
                line.setdefault(("r", e[0]), []).append(x)
                line.setdefault(("c", e[1]), []).append(x)
            for q in line.values():
                add([(x, 1) for x in q], 0, 1)
            slack[t] = nv
            nv += 1
            add([(slack[t], 1)] + [(x, 1) for x in xs], size, np.inf)
        a = coo_matrix((v, (r, c)), shape=(len(lo), nv)).tocsr()
        w = np.zeros(nv)
        w[:n] = 0.02 if rng is None else (rng.random(n) - rng.random()) * rng.choice([0.03, 0.1, 0.3])
        for x in slack.values():
            w[x] = 10
        up = np.r_[np.ones(n), np.full(n, big / s), np.ones(nv - 2 * n)]
        up[list(slack.values())] = 20
        o = milp(w, integrality=np.r_[np.ones(n), np.zeros(nv - n)], bounds=Bounds(np.zeros(nv), up), constraints=LinearConstraint(a, lo, hi), options={"time_limit": seconds, "mip_rel_gap": 0.02})
        if o.x is None:
            return o.status, None, None, None, None
        on = [i for i in range(n) if o.x[i] > 0.5]
        return o.status, on, np.maximum(o.x[n: 2 * n], 0) * s, {t: round(float(o.x[x]), 2) for t, x in slack.items() if o.x[x] > 0.01}, round(float(o.mip_dual_bound), 2)

    def muorder(self, b):
        if not hasattr(self, "_mu"):
            d = self.d
            hu = [j for j, z in enumerate(d["rows"]["L"]) if z == d["phase"]["Hu"]][d["cubic"][0]]
            k = (d["ten"] == d["names"].index("ML")) & (d["ent"] // d["shape"]["ML"][1] == hu)
            self._mu = {}
            for p, g in zip(d["pos"][k].tolist(), self.dg[k].tolist(), strict=True):
                b0 = frozenset(a for a in p if a < self.n)
                self._mu[b0] = min(g, self._mu.get(b0, 99))
        return self._mu[b]

    def whole(self, *a, tries=30, cuts=None, **k):
        cuts, q, r = [] if cuts is None else cuts, self.d["Q"], self.d["Q"].shape[1]
        for _ in range(tries):
            o = self.solve(*a, cuts=cuts, **k)
            if o[1] is None:
                return o
            u, z, _ = np.linalg.svd(q[o[1]].T)
            left = r - int((z > 1e-7).sum())
            if not left:
                return o
            cuts.append([i for i in range(self.n) if np.abs(q[i] @ u[:, -left:]).max() > 1e-7])
        return 1, None, None, None, None

    def strong(self, on, deg):
        """(terms of W with all fields on, a common weight exists): F = 0 is impossible for generic coefficients if both."""
        s, t = set(on), []
        for w in self.w:
            if len(w) <= deg and set(w) <= s:
                t.append([*np.bincount(w, minlength=self.n).tolist(), 1])
        return (len(t), weight(t, self.n)) if t else (0, False)

    def singles(self, on, deg):
        """F equations (all even fields) with exactly one term on."""
        s, out = set(on), {}
        for w in self.w:
            if len(w) <= deg:
                for i in set(w):
                    x = list(w)
                    x.remove(i)
                    if set(x) <= s:
                        out[i] = out.get(i, 0) + 1
        return sum(k == 1 for k in out.values()), len(out)


def weight(rows, n):
    """Is there a rational y with y.t = 1 for all the terms? Exact elimination."""
    base = {}
    for r in dict.fromkeys(map(tuple, rows)):
        v = [Fr(x) for x in r]
        for p, b in base.items():
            if v[p]:
                k = v[p]
                v = [x - k * w for x, w in zip(v, b, strict=True)]
        p = next((k for k in range(n) if v[k]), None)
        if p is None:
            if v[n]:
                return False
            continue
        k = v[p]
        base[p] = [x / k for x in v]
    return True


def main(path, out, mode, deg, km, mu, seconds, draws=1):
    t = Table(path, int(km))
    d, deg, mu = t.d, int(deg), int(mu)
    for hd in range(sum(z == d["phase"]["Hd"] for z in d["cols"]["L"])):
        cuts = []
        for s in range(int(draws)):
            t0 = time.time()
            st, on, y, lack, bound = t.whole(hd, mode, deg, mu, float(seconds), None if s == 0 else np.random.default_rng(s), cuts=cuts)
            r = {"key": d["key"], "class": d["line"], "H_d": hd, "mode": mode, "degree": deg, "masses up to": int(km), "mu absent up to": mu, "status": st, "missing": lack, "bound": bound, "on": on,
                 "|v|^2": y is not None and [float(f"{z:.6g}") for z in y[on]]}
            if on:
                r |= {"terms of W on, common weight": t.strong(on, 9), "equations with one term, with any, by degree": {k: t.singles(on, k) for k in (6, 7, 8, 9)}}
            print({k: v for k, v in r.items() if k not in ("|v|^2", "key")}, round(time.time() - t0), "s", flush=True)
            with open(out, "a", encoding="utf8") as h:
                h.write(json.dumps(r, separators=(",", ":"), default=int) + "\n")
            if on is None:
                break


if __name__ == "__main__":
    main(*sys.argv[1:])
