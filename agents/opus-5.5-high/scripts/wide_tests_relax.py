# ruff: noqa: E501
"""Real vacua for content 551D40AD725A: from D-flat sets to F = D = 0 in all neutral fields that the kept parity allows (all of them if
there is none; task wide-tests, last filter).

Uses the second code of a2cubed-filters (branch opus-5.5-high/a2cubed-filters @ e195485e, not copied here: a2cubed_filters_minimum.py and what it imports).
Added here: D terms of all hidden generators (step operators of every positive hidden root, matrix elements 1), the matter parity of the sets of
wide_tests_anneal.py, Newton polishing, a test of the protection of H_u at the relaxed point, and a short walk along the flat directions of F = D = 0
(idea of a2cubed_28_joint_walk.py @ d1db4c01), with penalties for pairs lighter than 1e-3 (d) or 1e-6, top weight and mu.
Units 1/sqrt(alpha') = 1.4e18 GeV. W: all terms of 3 to K even fields with random coefficients of modulus 0.5 to 1.5.
Run: python FILE sets KEY ANNEAL.jsonl MODEL OUT.json
     python FILE relax KEY SETS.json OUT.jsonl K KM DRAWS WALK_SECONDS [INDICES]
"""

import ast
import itertools
import json
import sys
import time
from math import pi

import a2cubed_51_check_rules as ru
import a2cubed_filters_minimum as mi
import a2cubed_filters_second as se
import numpy as np
from scipy.optimize import least_squares, linprog

OPS = ru.OPS | {"octet": (("octet", (1, 1, 0)), ("octet", (-1, -1, 0)))}
OPS = {o: OPS[o] for o in ("H L", "db d", "ub u", "Qb Q", "eb e", "W3 W3", "octet", "Q u H")}


def sets(key, anneal, model, out):
    c, _ = se.case(key)
    neutral = dict(c.neutral)
    good = [(x, h, el) for chi in c.characters(2) for x, h, el in c.light(chi, 2) if h or el]
    res = []
    for r in map(json.loads, open(anneal, encoding="utf8")):
        if r["model"] != model:
            continue
        for e in r.get("sets", []):
            on = [neutral[tuple(v)] for v in e["vevs"]]
            fit = [x for x, _, _ in good if not (c.co[on] @ x % 2).any()]
            print(e["copies (all, chosen, light)"], len(on), "vevs; matter parities that keep the set:", len(fit), flush=True)
            for x, p in [(x, 2) for x in fit[:1]] or [(0 * c.co[0], 1)]:       # no parity: every neutral field is free
                v = c.co @ x % p
                res.append({"H_u": e["H_u"], "chi": [int(z) for z in x], "p": p, "set": e["vevs"], "copies": e["copies (all, chosen, light)"], "phases": {str(k): int(v[i]) for k, i in c.top.items()}})
    with open(out, "w", encoding="utf8") as f:
        json.dump({"key": key, "sets": res}, f)


class Model:
    def __init__(self, key, s, k):
        c, _ = se.case(key)
        self.c, self.s = c, s
        x = c.co @ np.array(s["chi"]) % s["p"]
        self.even = [(a, i) for a, i in c.neutral if not x[i]]
        self.con = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
        self.comps = [self.con.neutral[a] for a, _ in self.even]
        ix, self.n = {j: m for m, j in enumerate(self.comps)}, len(self.even)
        f = ru.Finder(self.con, self.comps, (k + 1) // 2)
        self.terms = {m: np.array([[ix[j] for j in t] for t in f.terms([], m)], int).reshape(-1, m) for m in range(3, k + 1)}
        ids = [i for _, i in self.even]
        u, z, _ = np.linalg.svd(np.c_[c.a[ids].T, c.t], full_matrices=False)
        u = u[:, z > 1e-8 * z[0]]
        self.a, self.b = u.T @ c.a[ids].T, -(u.T @ c.t) / 48 / pi**2
        self.on = [m for m, (h, _) in enumerate(self.even) if list(h) in s["set"]]
        self.ops = self.steps()

    def steps(self):
        """Operators of the positive hidden roots on the even fields (those that act)."""
        c, n, q = self.c, self.n, [self.c.q[i].astype(int) for _, i in self.even]
        g = c.m.f.lat.gram
        hid = [r.astype(int) for r in c.m.f.roots if all(abs(r @ g @ x) < 1e-6 for x in c.m.f.sm)]
        v = np.random.default_rng(5).normal(size=22)
        out = [np.array([[float(self.even[i][0][0] == self.even[j][0][0] and np.array_equal(q[i], q[j] + r)) for j in range(n)] for i in range(n)]) for r in hid if r @ v > 0]
        return [o for o in out if o.any()]

    def draw(self, rng):
        self.co = {m: rng.uniform(0.5, 1.5, len(t)) * np.exp(2j * pi * rng.random(len(t))) for m, t in self.terms.items()}

    def f(self, v):
        """dW and its derivative."""
        n = self.n
        g, h = np.zeros(n, complex), np.zeros((n, n), complex)
        for m, t in self.terms.items():
            for i in range(m):
                np.add.at(g, t[:, i], self.co[m] * v[np.delete(t, i, 1)].prod(1))
                for j in range(m):
                    if i != j:
                        np.add.at(h, (t[:, i], t[:, j]), self.co[m] * v[np.delete(t, [i, j], 1)].prod(1))
        return g, h

    def residual(self, z):
        n = self.n
        v = z[:n] + 1j * z[n:]
        g, h = self.f(v)
        r = [g.real, g.imag, (self.a @ abs(v) ** 2 - self.b) / 2**0.5]
        jac = [np.c_[h.real, -h.imag], np.c_[h.imag, h.real], 2**0.5 * np.c_[self.a * v.real, self.a * v.imag]]
        for o in self.ops:
            d, x, y = v.conj() @ o @ v, o @ v, v.conj() @ o
            dr, di = x + y, 1j * (y - x)                               # derivatives by Re v and Im v
            r.append([d.real, d.imag])
            jac.append(np.array([np.r_[dr.real, di.real], np.r_[dr.imag, di.imag]]))
        return np.concatenate(r), np.vstack(jac)

    def newton(self, z, steps=40, goal=1e-26):
        for _ in range(steps):
            r, jac = self.residual(z)
            if r @ r < goal:
                break
            d = np.linalg.pinv(jac, rcond=1e-8) @ r
            z = z - d * min(1, 0.1 / np.abs(d).max())
            if np.abs(z).max() > 1.5:
                return z, np.inf
        r = self.residual(z)[0]
        return z, float(r @ r)

    def start(self, rng):
        a, b, on = self.a, self.b, self.on
        r = linprog(np.r_[rng.normal(size=len(on)), -30], A_eq=np.c_[a[:, on], np.zeros(len(a))], b_eq=b, A_ub=np.c_[-np.eye(len(on)), np.ones(len(on))], b_ub=np.zeros(len(on)),
                    bounds=(0, 20 * np.abs(b).max()), method="highs")
        v = np.zeros(self.n)
        v[on] = np.sqrt(np.maximum(r.x[:-1], 0))
        z = np.r_[v, 0 * v] + 1e-3 * rng.normal(size=2 * self.n)
        s = least_squares(lambda y: self.residual(y)[0] * 1e3, z, jac=lambda y: self.residual(y)[1] * 1e3, max_nfev=400, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        return v, *self.newton(s.x)

    def protected(self, v, cut):
        """Is there y with y.q >= 0 on the vevs above cut and y.(H_u + L) > 0 for every even partner L of the H_u of the top?"""
        c = self.c
        ph = {ast.literal_eval(a): b for a, b in self.s["phases"].items()}
        hu = tuple(self.s["H_u"])
        q = c.a[[self.even[m][1] for m in np.flatnonzero(abs(v) > cut)]]
        need = []
        for k in c.top:
            if c.name[k] == "L" and (ph[k] + ph[hu]) % self.s["p"] == 0:
                need.append(next(c.a[i] + c.a[j] for i, j in itertools.product(c.at[hu], c.at[k]) if not c.m.sm[[i, j], :3].sum(0).any()))
        need = np.array(need)
        n = q.shape[1]
        r = linprog(np.r_[np.zeros(n), -1], A_ub=np.r_[np.c_[-q, np.zeros(len(q))], np.c_[-need, np.ones(len(need))]], b_ub=np.zeros(len(q) + len(need)), bounds=[(-1, 1)] * (n + 1), method="highs")
        return bool(r.status == 0 and r.x[-1] > 1e-7)

    def table(self, km, draws=3):
        """All mass terms and up Yukawas with at most km even fields, as flat arrays; coefficients of modulus 0.5 to 2, `draws` draws."""
        ph = {ast.literal_eval(a): b for a, b in self.s["phases"].items()}
        ix, con = {j: m for m, j in enumerate(self.comps)}, self.con
        f, self.tab, rng = ru.Finder(con, self.comps, (km + 1) // 2), {}, np.random.default_rng(100)
        for o in OPS:
            lg = [[(k, con.comp(k, *w)) for k in con.by.get(r, ())] for r, w in OPS[o]]
            if not all(lg):
                continue
            at, t, sym = [], [], o in ("W3 W3", "octet")
            for e in itertools.product(*[range(len(z)) for z in lg]):
                if (sym and e[0] > e[1]) or sum(ph[lg[i][j][0]] for i, j in enumerate(e)) % self.s["p"]:
                    continue
                for m in range(3 - len(lg), km + 1):
                    for r in f.terms([lg[i][j][1] for i, j in enumerate(e)], m):
                        at.append(e)
                        t.append([ix[j] for j in r] + [self.n] * (km - m))
            co = rng.uniform(0.5, 2, (draws, len(at))) * np.exp(2j * pi * rng.random((draws, len(at))))
            self.tab[o] = tuple(len(z) for z in lg), np.array(at, int).reshape(-1, len(lg)), np.array(t, int).reshape(-1, km), co, sym
        self.hnames = [k for k in con.by["H"]]

    def measure(self, z):
        """Medians over the draws of the coefficients. Up matrix: with the massless Q and u and the lightest H (if several H are massless, the best direction among them)."""
        v = np.append(z[: self.n] + 1j * z[self.n :], 1)
        res = []
        for d in range(3):
            m, y = {}, {}
            for o, (shape, at, t, co, sym) in self.tab.items():
                x = np.zeros(shape, complex)
                np.add.at(x, tuple(at.T), co[d] * v[t].prod(1))
                if sym:
                    x = x + x.T - np.diag(np.diag(x))
                y[o] = x
                if len(shape) == 2:
                    m[o] = np.sort(np.linalg.svd(x, compute_uv=False))[::-1]
            q = np.linalg.svd(y["Qb Q"])[2][-3:].conj() if "Qb Q" in y else np.eye(3)
            u = np.linalg.svd(y["ub u"])[2][-3:].conj() if "ub u" in y else np.eye(3)
            left, sv, _ = np.linalg.svd(y["H L"])
            k = max(1, int((sv < 1e-10).sum()))
            h = left[:, -k:].conj().T
            yu = np.einsum("aij,xa,yi,zj->xyz", y["Q u H"].transpose(2, 0, 1), h, q, u)
            n = np.linalg.svd(yu.reshape(k, -1))[2][0].reshape(3, 3) if k > 1 else yu[0]
            if k > 1:
                n = n * np.linalg.svd(yu.reshape(k, -1), compute_uv=False)[0]
            top = self.hnames.index(tuple(self.s["H_u"]))
            m["mu"], m["H L"] = sv[-1:], sv[:-1]
            res.append((m, np.linalg.svd(n, compute_uv=False), float((abs(h[:, top]) ** 2).sum()), k))
        num = lambda a: [float(f"{t:.1e}") for t in np.median(a, 0)]  # noqa: E731
        return {o: num([r[0][o] for r in res]) for o in res[0][0]}, {"up": num([r[1] for r in res]), "weight of the H_u of the top in the lightest H": float(np.median([r[2] for r in res])), "massless H": int(np.median([r[3] for r in res]))}


def light(m, cut=1e-10):
    """Extra copies without mass (a pair below 1e8 GeV)."""
    out = {o: sum(abs(t) < cut for t in z) for o, z in m.items() if o != "mu"}
    return {o: n for o, n in out.items() if n}


def cost(m, y, z):
    c = sum(max(0.0, np.log10((1e-3 if o in ("db d", "ub u") else 1e-6) / max(abs(t), 1e-20))) for o, z in m.items() if o != "mu" for t in z)
    c += 20 * max(0, np.abs(z).max() - 0.5)
    return c / 4 + 4 * max(0, 0.5 - y["up"][0]) + 4 * max(0, 0.9 - y["weight of the H_u of the top in the lightest H"]) + 0.5 * max(0, np.log10(m["mu"][0] + 1e-30) + 8)


def walk(md, z, seconds, rng):
    m, y = md.measure(z)
    c, t0, step, n, ok = cost(m, y, z), time.time(), 0.05, 0, 0
    best = c, z, m, y
    while (t := time.time() - t0) < seconds:
        s, vt = np.linalg.svd(md.residual(z)[1])[1:]
        base = vt[np.r_[s, np.zeros(len(vt) - len(s))] < 1e-6]
        w = np.tile(np.hypot(z[: md.n], z[md.n :]) + 1e-2, 2)
        x, V = md.newton(z + step * base.T @ (base @ (w * rng.normal(size=2 * md.n))), 15)
        n += 1
        if V > 1e-18:
            step = max(step * 0.8, 1e-3)
            continue
        m, y = md.measure(x)
        c1 = cost(m, y, x)
        if c1 < c - (0.5 * (1 - t / seconds) ** 2 + 0.02) * np.log(rng.random() + 1e-300):
            z, c, ok, step = x, c1, ok + 1, min(step * 1.2, 0.5)
            if c < best[0]:
                best = c, z, m, y
    return best, n, ok


def report(md, z, V, m, y, forces=True):
    v = z[: md.n] + 1j * z[md.n :]
    w = np.sort(abs(v))[::-1]
    out = {"V": V, "largest vev": round(float(w[0]), 3), "vevs above 1e-1, 1e-2, 1e-3 of it": [int((w > p * w[0]).sum()) for p in (0.1, 0.01, 0.001)],
           "U(1) broken": [int(np.linalg.matrix_rank(md.a[:, abs(v) > 1e-3 * w[0]], 1e-7)), len(md.a)], "H_u protected by the vevs above 1e-3; 1e-8": [md.protected(v, p) for p in (1e-3, 1e-8)],
           "masses": m, "copies without mass": light(m), "Yukawas": y, "vevs": [[*map(int, a), round(float(x.real), 8), round(float(x.imag), 8)] for (a, _), x in zip(md.even, v, strict=True) if abs(x) > 1e-6]}  # fmt: skip
    if forces:
        out["forces, triplets >= 1e16 GeV"] = mi.forces(m, 1e16)
    return out


def relax(key, src, out, k, km, draws, seconds, which=""):
    s = json.load(open(src, encoding="utf8"))["sets"]
    for i in [int(x) for x in which.split(",")] if which else range(len(s)):
        md = Model(key, s[i], int(k))
        md.table(int(km))
        head = {"key": key, "from": src.split("/")[-1], "set": i, "K": int(k), "KM": int(km), "even fields": md.n, "terms of W": {m: len(t) for m, t in md.terms.items()}, "hidden roots that act": 2 * len(md.ops)}
        print(json.dumps(head), flush=True)
        for d in range(int(draws)):
            rng = np.random.default_rng(d)
            md.draw(rng)
            v0, z, V = md.start(rng)
            r = head | {"draw": d, "vevs of the set": len(md.on), "V at the set": float((abs(md.f(v0 + 0j)[0]) ** 2).sum())}
            if V < 1e-18:
                r["relaxed"] = report(md, z, V, *md.measure(z))
                if float(seconds):
                    b, n, ok = walk(md, z, float(seconds), rng)
                    r["walk"] = {"steps, accepted": [n, ok], "cost": b[0]} | report(md, b[1], md.newton(b[1])[1], b[2], b[3])
            else:
                r["relaxed"] = {"V": V}
            print(json.dumps({a: ({x: y for x, y in b.items() if x != "vevs"} if isinstance(b, dict) else b) for a, b in r.items() if a not in head}), flush=True)
            with open(out, "a", encoding="utf8") as f:
                f.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    {"sets": sets, "relax": relax}[sys.argv[1]](*sys.argv[2:])
