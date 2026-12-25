# ruff: noqa: E501
"""Vacua of content 28 followed in the degree of W, without a walk (a2cubed-28-tuned).

One draw of all coefficients of W up to degree K9 = 9 is fixed. F = D = 0 is solved in the 67 even fields with the terms of degree
<= 7; then the terms of degree 8 are switched on by a factor s from 0 to 1, with Newton steps of least norm at every s, and then
those of degree 9. So a vacuum at degree K + 1 is the end of the branch that starts at the vacuum of degree K.
Tools: a2cubed_28_joint_walk.py (F, D, Newton), a2cubed_28_joint.py (masses, proton, forces).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE cache OUT.pkl             light copy of the degree-9 terms (2.3 GB, 3 min)
     ... python FILE follow CACHE.pkl TABLE.pkl V24|S30 SEEDS OUT.json                 TABLE: a2cubed_28_joint_table.py
     ... python FILE improve CACHE.pkl TABLE.pkl IN.json "V24 4,V24 8" SECONDS OUT.json
     ... python FILE chosen IN.json "V24 8,V24 13"
     ... python FILE summary OUT.json
"""

import json
import pickle
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import a2cubed_28_joint as jt
import a2cubed_28_joint_relax as rx
import a2cubed_28_joint_walk as wk
import a2cubed_28_susybreak_full as fu
import numpy as np
from scipy.sparse import csr_matrix

SOLVED, LIT = 1e-30, 1e-6
SCALE = 1.36e18                                                          # 1/sqrt(alpha') in GeV with g_st = 1.12
# 30 vevs of a2cubed-28-cone ("all by 5 vevs, mu first at 8"), positions in "even neutral fields" of data/a2cubed_28_sets.json
CONE = Path(__file__).resolve().parents[1] / "data" / "a2cubed_28_cone.json"


def cache(out, k=9):
    m = wk.Fast(int(k))
    d = {"n": m.n, "k": m.k, "Q": m.Q, "xi": m.xi, "pairs": m.pairs, "space": m.vac.space, "size": m.vac.size, "mono": m.vac.mono}
    with open(out, "wb") as fh:
        pickle.dump(d, fh)


class Light(wk.Fast):
    """The equations of a cached wk.Fast; the terms of degree `turn[0]` carry the factor turn[1]."""

    def __init__(self, path):
        with open(path, "rb") as fh:
            d = pickle.load(fh)
        self.n, self.k, self.Q, self.xi, self.pairs = (d[x] for x in ("n", "k", "Q", "xi", "pairs"))
        self.vac = SimpleNamespace(space=[csr_matrix(s) for s in d["space"]], size=d["size"], mono=d["mono"])
        self.turn = None
        self.e = fu.av.Parity(4, 1)                                     # names of the fields, for the solution on a set

    def draw(self, rng):
        super().draw(rng)
        self.full, self.seen = self.c.copy(), None
        return self.x, self.c

    def set(self, degree=None, s=1.0):
        self.c = self.full * np.where(self.x.sum(1) == degree, s, 1.0)


def names():
    d = json.loads((fu.L.DATA / "a2cubed_28_sets.json").read_text())
    return d["even neutral fields"]


def first_set(J, name):
    if name == "V24":
        on, top = rx.OLD["V24"]
        return on, np.full(len(on), 0.012), top
    ev, on = names(), []
    for f in json.loads(CONE.read_text())["all by 5 vevs, mu first at 8"]["vevs (id.component)"]:
        on.append(next(ev.index(x) for x in f.split("/") if x in ev and ev.index(x) not in on))
    return sorted(on), np.full(len(on), 0.012), 6


def value(m, v, k):
    return float((m.residual(wk.real(v), k)[0] ** 2).sum())


def solve(m, v, k, big=1500):
    """Newton first, least squares if it stops, Newton again; (v, V)."""
    x, V = wk.project(m, v, k, 40, 1e-9, 1e-33)
    if V < SOLVED:
        return x, V
    x = m.solve(x if V < value(m, v, k) else v, k, None, big)[0]
    best = (x, value(m, x, k))
    for cut in (1e-8, 1e-10, 1e-12):
        y, V = wk.project(m, best[0], k, 60, cut, 1e-33)
        if V < best[1]:
            best = y, V
    return best


def branch(m, v, k, steps=20):
    """From a vacuum of degree k - 1 to one of degree k by the factor s; (v, V, s reached, vevs jumped)."""
    s, ds, jump = 0.0, 1 / steps, 0.0
    while s < 1 - 1e-12:
        t = min(1.0, s + ds)
        m.set(k, t)
        x, V = wk.project(m, v, k, 40, 1e-8, 1e-32)
        d = np.abs(x - v).max()
        if V > 1e-26 or d > 0.05:
            ds /= 2
            if ds < 1e-3:
                break
            continue
        v, s, jump, ds = x, t, max(jump, d), min(ds * 1.5, 0.1)
    m.set()
    return v, s, float(jump)


def shift(a, b):
    d = np.abs(np.abs(a) - np.abs(b))
    return {"largest": float(d.max()), "rms": float(np.sqrt((d**2).mean()))}


def describe(J, m, v, k, seeds=range(100, 112)):
    a = np.abs(v)
    on = a > LIT
    d = m.x.sum(1)
    lit = d[(m.x[:, ~on].sum(1) == 0) & (np.abs(m.c) > 0)] if (~on).any() else d
    rec = {"degree": k, "V": value(m, v, k), "largest vev": float(a.max()), "median vev": float(np.median(a[on])), "lit fields": int(on.sum()),
           "rank of charges": int(np.linalg.matrix_rank(m.Q[on], 1e-6)), "flat directions": len(wk.flat(m, v, k)),
           "W terms of lit fields by degree": np.bincount(lit.astype(int), minlength=10)[3:].tolist(), "v": [[float(z.real), float(z.imag)] for z in v]}
    # size of the terms of each degree in F: does the series fall?
    f = [m.f(v, j)[0] for j in range(2, m.k + 1)]
    rec["largest part of F by degree"] = [float(np.abs(f[i + 1] - f[i]).max()) for i in range(len(f) - 1)]
    rec["draws of masses"] = [{**r, "points": rx.pts(r)} for _, r in rx.numbers(J, v, seeds)]
    return rec


def med(rec, f):
    return float(np.median([f(r) for r in rec["draws of masses"]]))


def line(rec):
    p = np.array([r["points"] for r in rec["draws of masses"]])
    return (f"deg {rec['degree']} V {rec['V']:.0e} |v| {rec['largest vev']:.2f} lit {rec['lit fields']} rank {rec['rank of charges']} flat {rec['flat directions']} top {med(rec, lambda r: r['top weight']):.2f} "
            f"mu {med(rec, lambda r: r['mu']) * SCALE:.1e} GeV forces {med(rec, lambda r: r['forces']):.1f} pass {(p == 2).mean(0).round(1).tolist()} F by degree {[f'{x:.0e}' for x in rec['largest part of F by degree']]}")


def follow(path, table, name, seeds, out):
    J, m, t0 = jt.Joint(table), Light(path), time.time()
    jt.so.invariants = jt.blocks_of_invariants
    on, y, top = first_set(J, name)
    print(name, on, flush=True)
    for seed in map(int, seeds.split(",")):
        rec = {"start": name, "seed": seed, "vacua": [], "shifts": []}
        rng = np.random.default_rng(seed)
        small = jt.Vacuum(m.e, on, 3)
        small.top = min(top, 6)
        off = np.setdiff1d(np.arange(m.n), on)
        x, c = m.draw(rng)
        ok = (x[:, off].sum(1) <= 1) & (x.sum(1) <= 7)
        v = small.near(rng, np.sqrt(y), (x[ok], c[ok]), 4)
        v = v + 1e-7 * (rng.normal(size=m.n) + 1j * rng.normal(size=m.n))
        v, V = solve(m, v, 7)
        for k in (7, 8, 9):
            if k > 7:
                old = v
                w, s, jump = branch(m, v, k)
                way = "branch"
                if s > 1 - 1e-9:
                    v, V = solve(m, w, k)
                if s < 1 - 1e-9 or V > SOLVED:
                    way = f"jump (branch ended at s = {s:.3f})"
                    v, V = solve(m, old, k)
                rec["shifts"].append({"to degree": k, "way": way, "largest step on the way": jump, "V": V, **shift(v, old)})
                print("   shift to", k, way, {a: round(b, 4) for a, b in shift(v, old).items()}, f"V {V:.0e}", round(time.time() - t0), "s", flush=True)
            if V > SOLVED:
                print("   not solved at degree", k, f"V {V:.1e}", round(time.time() - t0), "s", flush=True)
                break
            rec["vacua"].append(describe(J, m, v, k))
            print(name, seed, line(rec["vacua"][-1]), round(time.time() - t0), "s", flush=True)
        p = Path(out)
        q = json.loads(p.read_text()) if p.exists() else {}
        q[f"{name} {seed}"] = rec
        p.write_text(json.dumps(q, separators=(",", ":"), default=float) + "\n")


def improve(path, table, src, keys, seconds, out, k=9):
    """Walk (a2cubed_28_joint_walk.walk) at degree k inside the vacua stored for `keys` ("V24 4,V24 8"), every step with V < 1e-30;
    then the best vacuum is followed back to degree k - 1, to see how much the last degree moves it."""
    wk.GOOD, wk.project.__defaults__ = SOLVED, (20, 1e-8, 1e-32)
    J, m, k = jt.Joint(table), Light(path), int(k)
    q = json.loads(Path(src).read_text())
    for key in keys.split(","):
        rec, seed = next(x for x in q[key]["vacua"] if x["degree"] == k), q[key]["seed"]
        m.draw(np.random.default_rng(seed))
        v = np.array([complex(*z) for z in rec["v"]])
        assert value(m, v, k) < 10 * SOLVED
        print(key, "V", value(m, v, k), flush=True)
        v = wk.walk(J, m, v, k, float(seconds), np.random.default_rng(seed), range(2))[1]
        v, V = solve(m, v, k)
        new = {"start": key, "seed": seed, "vacua": [describe(J, m, v, k)], "shifts": []}
        back, V = solve(m, v, k - 1)
        new["shifts"].append({"to degree": k - 1, "way": "back", "V": V, **shift(back, v)})
        new["vacua"].append(describe(J, m, back, k - 1))
        for x in new["vacua"]:
            print(key, line(x), flush=True)
        print("   back to", k - 1, new["shifts"][-1], flush=True)
        p = Path(out)
        old = json.loads(p.read_text()) if p.exists() else {}
        old["walk " + key] = new
        p.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


def chosen(src, keys, draws=3, most=4):
    """Least number of pair masses that must be set by hand (any value from 1 TeV to 1e17 GeV) for the forces to miss by <= 0.5,
    with the other masses as the vacuum gives them. One mass: all; two: all pairs; then greedy. Per draw of masses."""
    f, grid = jt.Forces(), 10 ** np.arange(3, 17.1, 1.0)
    q = json.loads(Path(src).read_text())
    for key in keys.split(","):
        rec = q[key]["vacua"][-1]
        for r in rec["draws of masses"][: int(draws)]:
            base = {"6": [r["six, W3"][0]], "T": [r["six, W3"][1]], "d": r["d"], "L": r["L"], "e": r["e"]}
            base = {t: jt.MS * np.maximum(np.array(m), 1e-30) for t, m in base.items()}
            slots = [(t, i) for t, m in base.items() for i in range(len(m))]

            def miss(sets, base=base):
                p = {t: m.copy() for t, m in base.items()}
                for (t, i), x in sets:
                    p[t][i] = x
                return float(f(p).min())

            best, fixed, hist = miss(()), (), []
            hist.append(round(best, 2))
            one = min((miss(((s, x),)), ((s, x),)) for s in slots for x in grid)
            two = min((miss(((a, x), (b, y))), ((a, x), (b, y))) for i, a in enumerate(slots) for b in slots[i + 1:] for x in grid[::2] for y in grid[::2])
            hist += [round(one[0], 2), round(two[0], 2)]
            best, fixed = min(one, two) if two[0] < one[0] else one
            fixed = two[1]
            best = two[0]
            while best > 0.5 and len(fixed) < int(most):
                best, fixed = min((miss((*fixed, (s, x))), (*fixed, (s, x))) for s in slots if s not in [a for a, _ in fixed] for x in grid)
                hist.append(round(best, 2))
            print(key, "degree", rec["degree"], "miss with 0, 1, 2, ... chosen masses", hist, "chosen", [(a, f"{x:.0e}") for a, x in fixed], flush=True)


def summary(out):
    for name, r in json.loads(Path(out).read_text()).items():
        print(name, "shifts", [(s["to degree"], round(s["largest"], 3), s["way"][:6]) for s in r["shifts"]])
        for x in r["vacua"]:
            print("  ", line(x))


if __name__ == "__main__":
    {"cache": cache, "follow": follow, "improve": improve, "chosen": chosen, "summary": summary}[sys.argv[1]](*sys.argv[2:])
