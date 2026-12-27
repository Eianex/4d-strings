# ruff: noqa: E501
"""From a set of vevs of parity_ceiling_sets.py to points with F = 0 and D = 0, and what they give (parity-ceiling, step 3).

W: all terms with 3 to DEG neutral fields of the content, one random invariant tensor for each set of hidden multiplets, so W is invariant under the whole hidden group (tested).
Asked: F = 0 for ALL neutral components even under the parity (the odd ones follow), D = 0 for the Cartan part with the Fayet-Iliopoulos term and for every hidden root;
only the vevs of the set may be on. No walk: independent random starts, least squares, then the point is measured with all terms of at most K vevs:
the ranks its support allows (matrices of parity_ceiling_sets.py, K vevs), then masses, light fields, Yukawas, mu, dimension-5 operators (direct with at most 2 vevs, and by triplet exchange), one-loop forces with 0, 1, 2 chosen masses.
Units: vevs in 1/sqrt(alpha'), |v|^2 = solution / (48 pi^2); 1/sqrt(alpha') = 1.22e18 GeV g_st, g_st = 1.1 (local-units-rerun).
Run: python FILE DEFS.json a2cubed_wide.json CLASSES.jsonl SETS.jsonl OUT.jsonl DEG K STARTS DRAWS SECONDS KEY:POINT:MODE ...
"""

import json
import sys
import time
from collections import Counter
from math import factorial, pi, prod
from types import SimpleNamespace

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import parity_ceiling_joint as pj
import parity_ceiling_sets as pc
import protected_two_all_on as ao
import wide_proton_scan as ws
import wide_proton_set as st
import wide_tests_point as wp
from scipy.optimize import least_squares

UNIT = 1.22e18 * 1.1


class W:
    """Terms of W on the invariant components, with coefficients; F and its derivative."""

    def __init__(self, study, deg, seed):
        self.n, study.ten, self.t = len(study.v), rt.Tensors(study.f, seed), {}
        f = study.f
        for d in range(3, deg + 1):
            rows, co = [], []
            for t in study.monomials((), np.zeros(22, int), d, d):
                ids, cc = [study.v[k][0] for k in t], [study.v[k][1] for k in t]
                o = sorted(range(d), key=lambda k: ids[k])
                if not f.rule_n(ids, [study.vq[k] for k in t]):
                    continue
                c = study.ten(tuple(ids[k] for k in o), tuple(cc[k] for k in o))
                if c:
                    same = prod(factorial(x) for x in Counter(ids).values()) / prod(factorial(x) for x in Counter(t).values())
                    rows.append(t)
                    co.append(c * same)
            if rows:
                self.t[d] = np.array(rows), np.array(co)

    def gradient(self, v):
        g, h = np.zeros(self.n, complex), np.zeros((self.n, self.n), complex)
        for d, (t, c) in self.t.items():
            x = v[t]
            for i in range(d):
                np.add.at(g, t[:, i], c * np.delete(x, i, 1).prod(1))
                for j in range(d):
                    if i != j:
                        np.add.at(h, (t[:, i], t[:, j]), c * np.delete(x, [i, j], 1).prod(1))
        return g, h


def action(g):
    """pv.hidden_action when a multiplet also has components with hypercharge (a hidden root may carry it): built on all its components, then cut to the neutral ones."""
    whole = SimpleNamespace(f=g.f)
    ids = sorted({g.comp[p][0] for p in g.s})
    whole.comp = [(i, c) for i in ids for c in range(prod(len(x.irrep(y)[0]) for x, y in zip(g.f.factors, g.f.mult[i]["hid"], strict=True)))]
    whole.s = range(len(whole.comp))
    at = [whole.comp.index(tuple(g.comp[p])) for p in g.s]
    return [x[np.ix_(at, at)] for x in pv.hidden_action(whole)]


class Vacua:
    def __init__(self, m, w, on):
        g, self.w, self.on, self.n = m.g, w, np.array(on), len(on)
        pos = [g.s.index(i) for i in m.vev]
        self.a, self.b = g.A[:, pos][:, on], g.b / 48 / pi**2
        every = [x[np.ix_(pos, pos)] for x in action(g)]
        self.every = [x for x in every if np.abs(x).max() > 0]
        self.ops = [x for x in (y[np.ix_(on, on)] for y in self.every) if np.abs(x).max() > 0]
        self.size = np.linalg.norm(self.b)

    def full(self, z):
        v = np.zeros(self.w.n, complex)
        v[self.on] = z[: self.n] + 1j * z[self.n :]
        return v

    def eq(self, z, jac=False):
        v = self.full(z)
        g, h = self.w.gradient(v)
        x = v[self.on]
        dv = [x.conj() @ (o @ x) for o in self.ops]
        r = np.r_[g.real, g.imag, self.a @ abs(x) ** 2 - self.b, *[[d.real, d.imag] for d in dv]]
        if not jac:
            return r
        h = h[:, self.on]
        rows = [np.c_[h.real, -h.imag], np.c_[h.imag, h.real], np.c_[2 * self.a * x.real, 2 * self.a * x.imag]]
        for o in self.ops:
            re, im = o @ x + o.T @ x.conj(), 1j * (o.T @ x.conj()) - 1j * (o @ x)
            rows.append(np.array([np.r_[re.real, im.real], np.r_[re.imag, im.imag]]))
        return np.vstack(rows)

    def solve(self, rng):
        s = (self.size / self.n) ** 0.5
        z = rng.normal(size=2 * self.n) * s * np.tile(np.exp(rng.normal(size=self.n) * rng.choice([0, 0.5, 1])), 2)
        try:
            r = least_squares(lambda y: self.eq(y) * 1e3, z, jac=lambda y: self.eq(y, True) * 1e3, max_nfev=300, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        except np.linalg.LinAlgError:
            return None
        z = r.x
        for _ in range(15):
            e = self.eq(z)
            if (e**2).sum() < 1e-26:
                break
            z = z - np.linalg.pinv(self.eq(z, True), rcond=1e-9) @ e
        return z, float((self.eq(z) ** 2).sum())

    def left(self, m, v):
        """Neutral generators that leave v invariant, hypercharge not counted: Cartan and hidden roots (both signs)."""
        pos = [m.g.s.index(i) for i in m.vev]
        gen = [q * v for q in m.g.A[:, pos]] + [o @ v for o in self.every] + [o.T @ v for o in self.every]
        s = np.linalg.svd(np.array(gen), compute_uv=False)
        return len(gen) - int((s > 1e-6 * s[0]).sum())


class Point(wp.Point):
    def __init__(self, study, vevs, v, kmax, seed):
        self.st, self.f, self.kmax, self.size, self.seen = study, study.f, kmax, np.asarray(v), {}
        study.ten = rt.Tensors(study.f, seed)
        study.set_vevs(vevs)
        study.tables()
        ao.deeper(study, kmax)
        self.light = {t: self.null(t) for t in (wp.wf.Q, wp.wf.U, wp.wf.D, wp.wf.L, wp.wf.E)}


wp.Point = Point
wp.UNIT = UNIT


def main(defs, wide, classes, sets, out, deg, kmax, starts, draws, seconds, *which):
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(classes, encoding="utf8"))}
    found = [json.loads(x) for x in open(sets, encoding="utf8")]
    tables = {}
    for z in which:
        key, point, mode = z.split(":")
        t0, q = time.time(), rows[key]["points"][int(point)]
        s = next(r for r in reversed(found) if (r["key"], r["class"], r["mode"], r["asked"], r["answer"]) == (key, q["class"], mode, "all", "found"))
        n, x = known[key]
        f = rf.load(defs, n, *x["engine (order of planes, torsion)"])
        g = ps.Group(f)
        m = st.model(f, g, key)
        m.symmetry([(np.array(q["chi"]), 2)])
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        at = {m.name(i): i for i in range(len(g.comp))}
        comps = [g.comp[i] for i in m.vev]
        study = rt.Study(f, 0)
        study.set_vevs(comps)
        study.tables()
        ao.deeper(study, int(deg))
        w = W(study, int(deg), 0)
        vac = Vacua(m, w, [m.vev.index(at[c]) for c in s["set"]])
        rng = np.random.default_rng(1)
        v = rng.normal(size=w.n) + 1j * rng.normal(size=w.n)
        zero = vac.left(m, v)  # linear relations among the listed generators themselves: subtracted
        g0 = w.gradient(v)[0]
        cov = max((abs(g0 @ (o @ v)) / np.linalg.norm(g0) / np.linalg.norm(o @ v) for o in vac.every), default=0)
        e = rng.normal(size=2 * vac.n) * 0.1
        k = rng.normal(size=2 * vac.n) * 1e-6
        dj = np.abs((vac.eq(e + k) - vac.eq(e - k)) / 2 - vac.eq(e, True) @ k).max() / 1e-6
        print(z, "vevs", vac.n, "terms of W", {d: len(t) for d, (t, _) in w.t.items()}, "hidden invariance of W, worst", f"{cov:.0e}", "Jacobian error", f"{dj:.0e}", "relations among generators", zero, "hidden roots with a D term", len(vac.ops), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        if (key, point) not in tables:
            ent = pc.Entries(m, int(kmax))
            tables = {(key, point): [pc.Matrix(m, k, d, ent) for k, d in pj.wanted(m, at["5.0"]).items()]}
            print("   matrices", f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        phase = {g.comp[i]: m.ph[i][0] for i in range(len(g.comp))}
        hist, best = Counter(), None
        t1 = time.time()
        for i in range(int(starts)):
            if time.time() - t1 > float(seconds):
                break
            y = vac.solve(np.random.default_rng(100 + i))
            if y is None or y[1] > 1e-20 or np.abs(y[0]).max() > 1:
                hist["no zero"] += 1
                continue
            v = vac.full(y[0])
            on = abs(v) > 1e-5 * abs(v).max()
            left, mask = vac.left(m, v) - zero, sum(1 << int(k) for k in np.flatnonzero(on))
            miss = {x.name: x.want - x.rank(mask) for x in tables[key, point] if x.rank(mask) < x.want}
            hist[f"{int(on.sum())} on, {left} generators left, missing {miss}"] += 1
            if best is None or (-left - sum(miss.values()), on.sum()) > best[0]:
                best = (-left - sum(miss.values()), int(on.sum())), v, y[1], left, miss
        print("  starts", dict(hist.most_common(12)), f"{time.time() - t1:.0f} s", flush=True)
        r = {"key": key, "class": q["class"], "mode": mode, "degree of W": int(deg), "starts": dict(hist)}
        if best:
            v = best[1]
            keep = [k for k in range(w.n) if abs(v[k]) > 1e-9]
            r |= {"V": best[2], "generators left": best[3], "missing": best[4], "vevs": {m.name(m.vev[k]): [float(v[k].real), float(v[k].imag)] for k in keep}}
            print("  best", best[0], f"V {best[2]:.0e}", "|v| sorted", [float(f"{t:.2g}") for t in sorted(abs(v[keep]), reverse=True)], flush=True)
            if int(draws) and not best[4] and not best[3]:
                r["measured"] = wp.all_measures(study, [comps[k] for k in keep], v[keep], g.comp[at["5.0"]], phase, int(kmax), int(draws))
                print(json.dumps(r["measured"]), flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as fo:
            fo.write(json.dumps(r, default=lambda t: t.item()) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
