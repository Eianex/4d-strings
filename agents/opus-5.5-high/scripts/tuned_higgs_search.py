# ruff: noqa: E501
r"""Task tuned-higgs: search for one set of vevs that passes as many points as possible when one doublet is tuned. Own code.

Run: python FILE anneal TABLE.npz SETS.json SECONDS SEED [NAME]     (table: tuned_higgs_table.py)
Sets are unions of vertices of the D-flat polytope with one component of each multiplet, so D = 0 holds for all generators.
Cost: F equations with a single term, unbroken U(1)s and hidden roots, pairs without mass, determinant without two monomials, then distances in powers of ten to the limits of the
report (top, ratios of masses, neutrinos) for one draw of coefficients, and the one-loop miss of the forces with one chosen copy. A search, not a bound.
"""

import json
import sys
import time
from math import log, pi

import numpy as np
import tuned_higgs_draws as td
from a2cubed_37_model import memory
from b8_forces import FLOOR, LU, XMIN, Tower
from scipy.optimize import linprog


class Class(td.Set):
    """The table restricted to a set, in the form of tuned_higgs_draws.Set."""

    def __init__(self, path, seed=0):
        z = self.z = dict(np.load(path))
        self.chi, self.n, self.kind = z["chi"], len(z["inv"]), str(z["kind"])
        self.ops = [k[:-5] for k in z if k.endswith(" mask") and k != "F mask"]
        self.full = {o: (z[o + " t"].astype(int), z[o + " e"].astype(int), (z[o + " t"] < self.n).sum(1), tuple(z[o + " rows"]), z[o + " mask"]) for o in self.ops}
        c = lambda o, a: self.chi[z[f"{o} {a}"]]  # noqa: E731
        a, b, *_ = td.SECTOR[self.kind]
        self.hu, self.hd = np.flatnonzero(c("H L", 0) == a), np.flatnonzero(c("H L", 1) == b)
        u, s, vt = np.linalg.svd(z["q"].T, full_matrices=False)
        self.r = int((s > 1e-9 * s[0]).sum())
        self.a, self.b = np.diag(s[: self.r]) @ vt[: self.r], -(u[:, : self.r].T @ z["tr"])
        self.need = int(z.get("rank", 18)) - 4  # rank of the whole group minus the Standard Model
        self.eaten = int(z["eaten e pairs"])

    def vertex(self, rng, ban=()):
        up = np.full(self.n, 120.0)
        up[rng.random(self.n) < rng.uniform(0, 0.5)] = 0
        up[list(ban)] = 0
        r = linprog(rng.exponential(size=self.n), A_eq=self.a, b_eq=self.b, bounds=np.c_[np.zeros(self.n), up], method="highs")
        return None if r.status else np.where(r.x > 1e-7, r.x, 0)

    def restrict(self, x):
        self.v2 = x
        on = x > 0
        s = sum(1 << int(i) for i in np.flatnonzero(on))
        self.mask = s
        self.t = {}
        for o, (t, e, k, shape, mask) in self.full.items():
            ok = (mask & ~np.int64(s)) == 0
            self.t[o] = t[ok], e[ok], k[ok], shape
        return s

    def lone(self):
        ok = (self.z["F mask"] & ~np.int64(self.mask)) == 0
        n = np.bincount(self.z["F x"][ok], minlength=self.n)
        return int((n == 1).sum()), int((n > 1).sum())


_T = {}


def fast_forces(mass):
    """One loop, m_S of the report, x free: least miss with one chosen copy (two-loop shift of B8 is small and left for the final check)."""
    gr = tuple(t for t in sorted(mass) for _ in mass[t])
    if gr not in _T:
        w = Tower([(t, 1) for t in gr], td.B8, 1)
        x, ms = (v.ravel() for v in np.meshgrid(np.linspace(XMIN, 14, 16), td.MS, indexing="ij"))
        end = w.end(x)
        f0 = w.at(x, np.log(ms), np.repeat(end[:, None], len(gr), 1))
        _T[gr] = x, np.log(ms), end, f0, w.b[1 : 1 + len(gr)] * 3 / 2 / 2 / pi
    x, ms, end, f0, ind = _T[gr]
    lm = np.log(np.maximum([m for t in sorted(mass) for m in mass[t]], 1e-18))
    lam = lambda m: 2 / 3 * (end - m) + 1 / 3 * (end - np.maximum(m, ms))  # noqa: E731
    nat = np.array([lam(np.clip(end + LU + v, 0, end)) for v in lm])
    f = f0 - nat.T @ ind
    best = np.abs(f).max(1).min()
    for i, t in enumerate(gr):
        top = lam(np.full(len(x), log(FLOOR.get(t, 1e3))))
        g = f + nat[i][:, None] * ind[i]
        for u in np.linspace(0, 1, 15):
            best = min(best, np.abs(g - (u * top)[:, None] * ind[i]).max(1).min())
    return float(best)


def cost(c, x, seed, limit=1e9):
    rng = np.random.default_rng(seed)
    s = c.restrict(x)
    on = x > 0
    p = {}
    p["lone F"] = 1.5 * c.lone()[0]
    p["U(1) left"] = 6.0 * (c.need - np.linalg.matrix_rank(c.z["q"][on], tol=1e-7))
    p["roots left"] = 4.0 * sum(1 for b in c.z["breaks"] if not int(b) & s)
    r = None
    if sum(p.values()) > limit:
        return sum(p.values()), p, r
    if p["U(1) left"] + p["roots left"] < 12:
        for k in range(12):
            r = td.draw(c, x, np.random.default_rng([seed, k]), None, with_forces=False)
            if r["tunable"]:
                break
    if not r or not r["tunable"]:
        t, e, _, _ = c.t["H L"]
        z = np.zeros((len(c.hu), len(c.hd)))
        for a in e:
            if a[0] in c.hu and a[1] in c.hd:
                z[np.flatnonzero(c.hu == a[0])[0], np.flatnonzero(c.hd == a[1])[0]] = rng.normal()
        p["not tunable"] = 45.0 + 4 * (min(z.shape) - np.linalg.matrix_rank(z)) + 1.5 * int((z == 0).sum())  # 25 flat was a plateau: sets without lone F and without a tunable block
        return sum(p.values()), p, r
    dec = lambda v: max(0.0, np.log10(max(v, 1e-30)))  # noqa: E731
    m = {t: np.array(v) / 1.22e18 / 1.12 for t, v in r["masses (GeV)"].items()}
    p["without mass"] = 5.0 * sum(int((v < 1e-14).sum()) for v in m.values())
    up, dn, le = r["up"], r["down"], r["lepton"]
    p["top"] = 3 * dec(0.4 / max(up[0], 1e-30))
    p["charm"] = dec(up[1] / max(up[0], 1e-30) / 0.03)
    p["up"] = dec(up[2] / max(up[0], 1e-30) / 1e-3) + (3 if up[2] < 1e-9 else 0)
    rb = dn[0] / max(up[0], 1e-30)
    p["bottom"] = dec(rb / 0.1) + dec(1e-3 / max(rb, 1e-30))
    rt = le[0] / max(dn[0], 1e-30)
    p["tau"] = dec(rt / 10) + dec(0.1 / max(rt, 1e-30))
    p["rank 3"] = 3.0 * ((dn[2] < 1e-9) + (le[2] < 1e-9))
    p["neutrino"] = 0.5 * (dec(r["seesaw (eV)"][0] / 0.5) + dec(0.03 / max(r["seesaw (eV)"][0], 1e-30))) if "seesaw (eV)" in r else 0.5 * dec(r.get("neutrino Yukawa", [1.0])[0] / 4e-12)
    p["forces"] = 4 * max(0.0, fast_forces({t: list(v) for t, v in m.items() if len(v)}) - 0.4)
    return sum(p.values()), p, r


def anneal(path, out, seconds, seed, name="", start=None):
    c, rng, seconds, seed = Class(path), np.random.default_rng(int(seed)), float(seconds), int(seed)
    mult = c.z["mult"]
    t0 = time.time()

    def ok(x):
        i = mult[x > 0]
        return len(set(i.tolist())) == len(i)

    pool = []
    while len(pool) < 150 and time.time() - t0 < seconds / 5:
        v = c.vertex(rng)
        if v is not None and ok(v):
            pool.append(v)
    print("  vertices with one component of each multiplet:", len(pool), flush=True)
    now = [pool[i] for i in rng.integers(len(pool), size=3)]
    if start:  # FILE:NUMBER of a set of an earlier search (list of component numbers)
        f, i = start.rsplit(":", 1)
        on = np.isin(c.z["inv"], json.load(open(f, encoding="utf8"))[int(i)]["components"])
        all_, now = [v for v in (c.vertex(rng, np.flatnonzero(~on)) for _ in range(300)) if v is not None], []
        while all_:  # greedy cover of the support
            got = sum(now) > 0 if now else np.zeros(c.n, bool)
            v = max(all_, key=lambda v: ((v > 0) & ~got).sum())
            if not ((v > 0) & ~got).any():
                break
            now.append(v)
        print("  start: vertices", len(now), "components on", int((sum(now) > 0).sum()), "of", int(on.sum()))
    while not start and not ok(sum(now)):
        now = [pool[i] for i in rng.integers(len(pool), size=2)]
    val = cost(c, sum(now) / len(now), seed)[0]
    best, n = (val, sum(now) / len(now)), 0
    while time.time() - t0 < seconds:
        n += 1
        f = (time.time() - t0) / seconds
        temp = 3.0 * (1 - f) ** 2 + 0.05
        new = list(now)
        u = rng.random()
        w = c.vertex(rng, np.flatnonzero(sum(now) == 0)[rng.random(int((sum(now) == 0).sum())) < 0.8]) if rng.random() < 0.3 else pool[rng.integers(len(pool))]
        if w is None:
            continue
        if u < 0.35 and len(new) < 8:
            new.append(w)
        elif u < 0.6 and len(new) > 1:
            new.pop(rng.integers(len(new)))
        else:
            new[rng.integers(len(new))] = w * rng.uniform(0.3, 1)
            # weights are normalised below: every convex mixture of D-flat points is D-flat
            new = [v / max(1e-12, (c.a @ v) @ c.b / (c.b @ c.b)) for v in new]
        x = sum(new) / len(new)
        if not ok(x) and not start:
            continue
        top = val - temp * np.log(rng.random())
        e = cost(c, x, seed, top)[0]
        if e < top:
            now, val = new, e
            if e < best[0]:
                best = e, x
        if n % 200 == 0:
            memory()
    e, p, r = cost(c, best[1], seed)
    x = best[1]
    print(f"  {name} seed {seed}: {n} steps, cost {e:.2f}, {int((x > 0).sum())} vevs, D residual {np.abs(c.a @ x - c.b).max():.1e}", {k: round(float(v), 2) for k, v in p.items() if v > 0.005}, f"[{memory()} MB]", flush=True)
    try:
        d = json.load(open(out, encoding="utf8"))
    except FileNotFoundError:
        d = []
    d.append({"class": name, "seed": seed, "cost": round(e, 3), "parts": {k: round(float(v), 3) for k, v in p.items()}, "components": c.z["inv"][x > 0].tolist(), "48 pi^2 |v|^2": x[x > 0].round(9).tolist()})
    json.dump(d, open(out, "w", encoding="utf8", newline="\n"), indent=None)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
