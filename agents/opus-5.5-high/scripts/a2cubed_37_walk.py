# ruff: noqa: E501
r"""Task a2cubed-37, part 2: points with F = 0 and D = 0 of content 37 and a walk along them. Own code; terms from a2cubed_37_terms.py.

Unknowns: every invariant neutral component (both components of the hidden doublets). Equations: F of all of them for W up to degree KW, D of the whole Cartan with the
Fayet-Iliopoulos term sum |v|^2 q = - Tr q / 48 pi^2, and D+- of the hidden SU(2). Units 1/sqrt(alpha'). One coefficient of modulus 0.5 to 1.5 and a free phase per invariant;
the cubic Q u H_u has 2^(1/3).
Modes:  single  FIELDS TERMS                                  number of F with exactly one term switched on, in the stored sets
        starts  FIELDS TERMS OUT.jsonl KW DRAW SECONDS SEED   many starts, each solution classified
        walk    FIELDS TERMS OUT.jsonl KW DRAW SECONDS SEED [SETS.jsonl]   from the best starts, along the flat directions; with SETS the starts keep to those supports
"""

import json
import sys
import time
from collections import Counter
from math import log10, pi
from pathlib import Path

import numpy as np
from a2cubed_37_model import DATA, D, Model, memory
from scipy.optimize import least_squares, linprog

PAIRS = ("Qb Q", "ub u", "db d", "eb e")
NEED = {"Qb Q": 1, "ub u": 2, "db d": 5, "eb e": 12, "H L": 6}  # one e pair is eaten by the vectors of the broken SU(2) that contains part of Y


class Vac:
    def __init__(self, fields, terms, kw, draw):
        m = self.m = Model(fields)
        z = self.z = np.load(terms)
        self.inv, self.chi = z["inv"].tolist(), z["chi"]
        self.n, self.kw = len(self.inv), kw
        q = m.q[self.inv].astype(float) / D
        t = np.array(m.d["Tr q"], float) / D
        u, s, _ = np.linalg.svd(np.c_[q.T, t], full_matrices=False)
        u = u[:, s > 1e-8 * s[0]]
        self.a, self.b = u.T @ q.T, -(u.T @ t) / 48 / pi**2
        self.rk = u.shape[1]
        hid = next(s for s in range(len(m.hid)) if m.d["6Y of hidden roots"][s] == 0)
        self.dbl = []
        for i, k in enumerate(self.inv):
            f, j = m.comp[k]
            js = m.f[f]["comps"][j]["down"]
            if m.f[f]["spins"][hid] and js[hid] == 0:
                low = m.at[f, next(b for b, x in enumerate(m.f[f]["comps"]) if x["down"] == [y + (a == hid) for a, y in enumerate(js)])]
                if low in self.inv:
                    self.dbl.append((i, self.inv.index(low)))
        self.dbl = np.array(self.dbl, int).reshape(-1, 2)
        self.w = {}
        for n in range(3, kw + 1):
            g = z[f"W{n} g"]
            r = np.random.default_rng(1000 * draw + n)
            c = r.uniform(0.5, 1.5, g.max() + 1) * np.exp(2j * pi * r.random(g.max() + 1))
            self.w[n] = z[f"W{n} t"].astype(int), z[f"W{n} c"] * c[g]
        ty = lambda x: np.array(m.by[x])  # noqa: E731
        self.rows = {o: [ty(x) for x in o.split()] for o in (*PAIRS, "H L")}
        self.top = m.by["H"].index(next(k for k in m.by["H"] if any(self.cubic(k))))

    def cubic(self, k):
        z, m = self.z, self.m
        sh = z["Q u H shape"]
        for w, t in zip(z["Q u H w"], z["Q u H t"], strict=True):
            if (t == self.n).all() and np.unravel_index(w, sh)[2] == m.by["H"].index(k):
                yield True

    # ------------------------------------------------ equations
    def eq(self, y, jac=True):
        n = self.n
        v = y[:n] + 1j * y[n:]
        g, h = np.zeros(n, complex), np.zeros((n, n), complex)
        for deg, (t, c) in self.w.items():
            x = v[t]
            for i in range(deg):
                np.add.at(g, t[:, i], c * np.delete(x, i, 1).prod(1))
                if jac:
                    for j in range(deg):
                        if j != i:
                            np.add.at(h, (t[:, i], t[:, j]), c * np.delete(x, [i, j], 1).prod(1))
        d = self.a @ abs(v) ** 2 - self.b
        u, lo = self.dbl[:, 0], self.dbl[:, 1]
        e = (v[u].conj() * v[lo]).sum()
        res = np.r_[g.real, g.imag, d, 2 * e.real, 2 * e.imag]
        if not jac:
            return res
        jd = np.c_[2 * self.a * v.real, 2 * self.a * v.imag]
        je = np.zeros((2, 2 * n))
        for a, b in self.dbl:
            je[0, [a, b, n + a, n + b]] += 2 * np.array([v[b].real, v[a].real, v[b].imag, v[a].imag])
            je[1, [a, b, n + a, n + b]] += 2 * np.array([v[b].imag, -v[a].imag, -v[b].real, v[a].real])
        return res, np.r_[np.c_[h.real, -h.imag], np.c_[h.imag, h.real], jd, je]

    def newton(self, y, steps=25):
        for _ in range(steps):
            r, j = self.eq(y)
            if np.abs(r).max() < 1e-13:
                break
            d = np.linalg.pinv(j, rcond=1e-9) @ r
            y = y - d * min(1, 0.1 / np.abs(d).max())
        return y, float(np.abs(self.eq(y, False)).max())

    def start(self, rng, frac):
        """Random D-flat point: random weights, a random part of the fields off."""
        n = self.n
        for _ in range(50):
            on = rng.random(n) > frac
            for a, b in self.dbl:
                if rng.random() < 0.8:
                    on[a if rng.random() < 0.5 else b] = False
            r = linprog(rng.exponential(size=n), A_eq=self.a, b_eq=self.b, bounds=[(0, 0.5 if o else 0) for o in on], method="highs")
            s = linprog(-rng.exponential(size=n), A_eq=self.a, b_eq=self.b, bounds=[(0, 0.05 if o else 0) for o in on], method="highs")
            c = [x.x for x in (r, s) if x.x is not None]
            if c:
                return np.sqrt(np.mean(c, 0) + 1e-6 * rng.random(n)) * np.exp(2j * pi * rng.random(n))
        return None

    def solve(self, v, nfev=200):
        s = least_squares(lambda x: self.eq(x, False) * 1e2, np.r_[v.real, v.imag], jac=lambda x: self.eq(x)[1] * 1e2, max_nfev=nfev, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        return self.newton(s.x)

    def solve_on(self, v, on, nfev=150):
        """The same with every field outside `on` kept at zero."""
        n, c = self.n, np.r_[on, on + self.n]

        def full(x):
            y = np.zeros(2 * n)
            y[c] = x
            return y

        s = least_squares(lambda x: self.eq(full(x), False) * 1e2, np.r_[v.real, v.imag][c], jac=lambda x: self.eq(full(x))[1][:, c] * 1e2, max_nfev=nfev, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
        for _ in range(25):
            r, j = self.eq(full(s))
            if np.abs(r).max() < 1e-13:
                break
            d = np.linalg.pinv(j[:, c], rcond=1e-9) @ r
            s = s - d * min(1, 0.1 / np.abs(d).max())
        return full(s), float(np.abs(self.eq(full(s), False)).max())

    # ------------------------------------------------ physics
    def tensor(self, o, v, draw):
        z = self.z
        g, c, w, t = z[o + " g"], z[o + " c"], z[o + " w"], z[o + " t"]
        r = np.random.default_rng([draw, len(o), ord(o[0]), ord(o[-1])])
        k = r.uniform(0.5, 1.5, g.max() + 1) * np.exp(2j * pi * r.random(g.max() + 1))
        if o == "Q u H":
            k[g[(t == self.n).all(1)]] = 2 ** (1 / 3)
        x = c * k[g] * np.r_[v, 1][t.astype(int)].prod(1)
        sh = z[o + " shape"]
        n = int(np.prod(sh))
        return (np.bincount(w, x.real, n) + 1j * np.bincount(w, x.imag, n)).reshape(sh)

    def study(self, y, draw):
        n, chi = self.n, self.chi
        v = y[:n] + 1j * y[n:]
        size = np.abs(v)
        on = size > 1e-5 * size.max()
        out = {"largest |v|": float(size.max()), "fields on": int(on.sum()), "U(1) broken": int(np.linalg.matrix_rank(self.a[:, on] * size[on], 1e-6)), "masses": {}}
        light = {}
        for o in PAIRS:
            x = self.tensor(o, v, draw)
            _, s, vt = np.linalg.svd(x)
            out["masses"][o] = s.tolist()
            light[o.split()[1]] = vt[len(vt) - 3:].conj()
        x = self.tensor("H L", v, draw)
        hc, lc = chi[self.rows["H L"][0]], chi[self.rows["H L"][1]]
        a, b = np.flatnonzero(hc == 2), np.flatnonzero(lc == 1)
        u, s, vt = np.linalg.svd(x[np.ix_(a, b)])
        hu, hd = np.zeros(len(hc), complex), np.zeros(len(lc), complex)
        hu[a], hd[b] = u[:, len(s) - 1].conj(), vt[len(s) - 1].conj()
        a0, b0 = np.flatnonzero(hc == 0), np.flatnonzero(lc == 0)
        out["masses"]["H L"] = sorted([*s[:-1].tolist(), *np.linalg.svd(x[np.ix_(a0, b0)], compute_uv=False).tolist()], reverse=True)
        out["mu"], out["next doublet"] = float(s[-1]), float(s[-2])
        out["weight of the cubic H_u"] = float(abs(hu[self.top]) ** 2)
        lep = np.eye(len(lc))[lc == 2]
        yu = np.einsum("ijk,ai,bj,k->ab", self.tensor("Q u H", v, draw), light["Q"], light["u"], hu)
        yd = np.einsum("ijk,ai,bj,k->ab", self.tensor("Q d L", v, draw), light["Q"], light["d"], hd)
        t = self.tensor("L L e", v, draw)
        yl = np.einsum("ijk,ai,j,bk->ab", t - t.transpose(1, 0, 2), lep, hd, light["e"])
        out["Yukawas"] = {k: np.linalg.svd(z, compute_uv=False).tolist() for k, z in (("up", yu), ("down", yd), ("lepton", yl))}
        out["pairs without mass"] = {o: k for o, w in NEED.items() if (k := w - sum(z > 1e-9 for z in out["masses"][o])) > 0}
        return out

    def cost(self, y, draws):
        tot = 0.0
        for d in draws:
            r = self.study(y, d)
            c = 3.0 * max(0, 14 - r["U(1) broken"])
            for o, w in NEED.items():
                c += sum(min(8, max(0, log10(3e-6 / (x + 1e-30)))) for x in r["masses"][o][:w])
            c += 4 * min(6, max(0, log10(0.3 / (r["Yukawas"]["up"][0] + 1e-30)))) + 2 * min(4, max(0, log10(0.1 / (r["weight of the cubic H_u"] + 1e-30))))
            c += 0.7 * max(0, log10(r["mu"] + 1e-30) + 6)
            for z in r["Yukawas"].values():
                c += sum(0.3 * min(8, max(0, log10(lim / (x + 1e-30)))) for x, lim in zip(z, (1e-2, 1e-4, 1e-6), strict=True))
            tot += c / len(draws)
        return tot + 15 * max(0, r["largest |v|"] - 0.5)

    def flat(self, y):
        s, vt = np.linalg.svd(self.eq(y)[1])[1:]
        return vt[np.r_[s, np.zeros(len(vt) - len(s))] < 1e-7]


def short(r):
    f = lambda z: [float(f"{x:.0e}") for x in z]  # noqa: E731
    return {"U(1)": r["U(1) broken"], "on": r["fields on"], "|v|": round(r["largest |v|"], 2), "massless": r["pairs without mass"], "mu": float(f"{r['mu']:.0e}"), "cubic H_u": round(r["weight of the cubic H_u"], 4), "Y": {k: f(z) for k, z in r["Yukawas"].items()}}


def single(v):
    import a2cubed_37_check as ck

    for name, s in json.loads((DATA / "a2cubed_37_sets.json").read_text(encoding="utf8"))["sets"].items():
        if not name.startswith("37"):
            continue
        on = {v.inv.index(k) for k in ck.find_vevs(v.m, s)}
        cnt, line = [Counter() for _ in range(v.n)], []
        for n in range(3, 9):
            for t in v.z[f"W{n} t"].tolist():
                for i in set(t):
                    rest = list(t)
                    rest.remove(i)
                    if set(rest) <= on:
                        cnt[i][tuple(rest)] += 1
            line.append((n, sum(len(c) == 1 for c in cnt), sum(len(c) > 1 for c in cnt)))
        print(name, "vevs", len(on), "| (degree of W, F with exactly one term, F with two or more):", line, flush=True)


def starts(v, out, seconds, seed):
    rng, t0, seen, good, tries = np.random.default_rng(seed), time.time(), Counter(), [], 0
    while time.time() - t0 < seconds:
        tries += 1
        p = v.start(rng, rng.choice([0, 0.2, 0.4, 0.6]))
        if p is None:
            seen["no D-flat start"] += 1
            continue
        y, res = v.solve(p)
        size = np.hypot(y[:v.n], y[v.n:]).max()
        if res > 1e-10 or size > 0.7:
            seen["no solution" if res > 1e-10 else "|v| > 0.7"] += 1
            continue
        r = v.study(y, 1)
        seen[f"U(1) broken {r['U(1) broken']}"] += 1
        good.append((v.cost(y, [1, 2]), len(v.flat(y)), y, r))
        memory()
    good.sort(key=lambda z: z[0])
    print("  tries", tries, dict(seen), f"[{memory()} MB]")
    full = [g for g in good if g[3]["U(1) broken"] == 14]
    print("  with only the Standard Model:", len(full), "| fewest pairs without mass", min((sum(g[3]["pairs without mass"].values()) for g in full), default=None), "| with cubic H_u weight > 0.1:", sum(g[3]["weight of the cubic H_u"] > 0.1 for g in full),
          "| of these fewest without mass", min((sum(g[3]["pairs without mass"].values()) for g in full if g[3]["weight of the cubic H_u"] > 0.1), default=None))
    for c, fl, _, r in good[:6]:
        print("   cost", round(c, 1), "flat (real, gauge included)", fl, short(r), flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as f:
        for c, fl, y, r in good[:20]:
            f.write(json.dumps({"mode": "start", "KW": v.kw, "seed": seed, "cost": c, "flat": fl, "y": y.tolist(), "study": r}) + "\n")
    return good


def seeded(v, sets, out, seconds, seed):
    """Starts inside the supports found by a2cubed_37_program.py, all other fields at zero."""
    rng, good = np.random.default_rng(seed), []
    recs = [json.loads(x) for x in open(sets, encoding="utf8")]
    recs = [r for r in recs if r["set"]]
    for num, r in enumerate(recs):
        on, seen, t0, best = np.array(r["set"]), Counter(), time.time(), None
        while time.time() - t0 < seconds / len(recs):
            w = [linprog(rng.exponential(size=len(on)) * z, A_eq=v.a[:, on], b_eq=v.b, bounds=(1e-4, 0.1), method="highs").x for z in (1, 1, -1, -1)]
            w = [z for z in w if z is not None]
            if not w:
                seen["no D-flat start with all on, 1e-4 to 0.1"] += 1
                break
            x = np.zeros(v.n, complex)
            x[on] = np.sqrt(rng.dirichlet(np.ones(len(w))) @ np.array(w)) * np.exp(2j * pi * rng.random(len(on)))
            y, res = v.solve_on(x, on)
            size = np.hypot(y[:v.n], y[v.n:])
            if res > 1e-10 or size.max() > 0.9:
                seen["no solution" if res > 1e-10 else "|v| > 0.9"] += 1
                continue
            seen[f"solution with {int((size[on] > 1e-6).sum())} of {len(on)} on"] += 1
            z = v.cost(y, [1, 2]), len(v.flat(y)), y, v.study(y, 1)
            good.append(z)
            if best is None or z[0] < best[0]:
                best = z
        print(" set", num, "asked:", r["Yukawas asked"], "|", r.get("pairs asked", "Q u d e L"), "| vevs", len(on), dict(seen), flush=True)
        if best:
            print("    best cost", round(best[0], 1), "flat", best[1], short(best[3]), flush=True)
    good.sort(key=lambda z: z[0])
    with open(out, "a", encoding="utf8", newline="\n") as f:
        for c, fl, y, r in good[:10]:
            f.write(json.dumps({"mode": "seeded", "KW": v.kw, "seed": seed, "cost": c, "flat": fl, "y": y.tolist(), "study": r}) + "\n")
    return good


def main(mode, fields, terms, out=None, kw=7, draw=1, seconds=60, seed=1, sets=None):
    v = Vac(fields, terms, int(kw), int(draw))
    print("components", v.n, "rank of D", v.rk, "doublets", len(v.dbl), "W", {n: len(t[0]) for n, t in v.w.items()}, "KW", kw, "draw", draw, flush=True)
    if mode == "single":
        return single(v)
    if sets:
        good = seeded(v, sets, out, float(seconds) * (1 if mode == "starts" else 0.5), int(seed))
        return walk(v, good, out, float(seconds) * 0.5, int(seed)) if mode == "walk" and good else None
    good = starts(v, out, float(seconds) if mode == "starts" else float(seconds) / 3, int(seed))
    if mode == "walk" and good:
        walk(v, good, out, float(seconds) * 2 / 3, int(seed))


def walk(v, good, out, seconds, seed):
    rng, t0 = np.random.default_rng(seed + 77), time.time()
    c0, _, y, _ = good[0]
    best, step, base, ok, tried, k = (c0, y), 0.05, v.flat(y), 0, 0, 0
    while (t := time.time() - t0) < seconds:
        temp = 0.7 * (1 - t / seconds) ** 2 + 0.02
        size = np.tile(np.hypot(y[:v.n], y[v.n:]) + 1e-3, 2)
        x, res = v.newton(y + step * (base.T @ (base @ (size * rng.normal(size=2 * v.n)))), 12)
        tried += 1
        if res > 1e-10 or np.abs(x).max() > 0.9:
            step = max(step * 0.9, 1e-4)
            continue
        c1 = v.cost(x, [1, 2])
        if c1 < c0 - temp * np.log(rng.random() + 1e-300):
            y, c0, ok, step, base = x, c1, ok + 1, min(step * 1.15, 0.5), v.flat(x)
            if c1 < best[0]:
                best = c1, x
        else:
            step = max(step * 0.96, 1e-4)
        if c0 > best[0] + 4:
            c0, y = best
            base = v.flat(y)
        if tried % 400 == 0:  # try another start from time to time
            k = (k + 1) % min(10, len(good))
            if best[0] > good[k][0] or rng.random() < 0.3:
                c0, y = good[k][0], good[k][2]
                base = v.flat(y)
    c, y = best
    r = v.study(y, 1)
    print("  walk", tried, ok, "best cost", round(c, 1), "residual", f"{np.abs(v.eq(y, False)).max():.0e}", "flat", len(v.flat(y)), short(r))
    for d in (101, 102):
        print("   draw", d, short(v.study(y, d)), {o: [float(f"{x:.0e}") for x in z] for o, z in r["masses"].items()}, flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as f:
        f.write(json.dumps({"mode": "walk", "KW": v.kw, "seed": seed, "cost": c, "y": y.tolist(), "study": r}) + "\n")


_ = Path
if __name__ == "__main__":
    main(*sys.argv[1:])
