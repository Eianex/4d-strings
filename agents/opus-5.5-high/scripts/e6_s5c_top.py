"""S5c: how large can the top Yukawa y_t(M_s) be? Rules in reports/s5c-top.md.

The up matrix has only terms of order 2 through order 5: s x (field 40) with s = 5, 6 or 20, and
each of the 384 supports has exactly one of the three. y = g_st^3 |I(z)| alpha' |s s'| / 4 pi^2.
`bound`    largest |s s'| of every support from D = 0 and |vev| <= V. |s s'| is the geometric mean
           of x = |s|^2 and y = |s'|^2, so for any t > 0 the linear program max (t x + y / t) / 2
           is an upper bound, and its minimum over t is the maximum.
`maxima`   F = D = 0 with the computed couplings at the tori of e6_six_couplings, y_t maximised.
`vectors`  massless vectors of S5c neutral under the 14 Cartan charges.
`serve`    all the tests at those tori: top, charm, pairs, forces with m_S = m_3/2.
`tuned`    the same at tori where the second up entry is tuned to zero (one more condition).
`gauge`    lightest state that takes a vev to any other field.
`walk`     along the last free modulus from two of the tuned tori.
Run: python FILE bound|vectors|weights [--save]
     python FILE maxima|serve|check TORUS.pkl [--save]
     python FILE tuned|gauge|walk TORUS.pkl ORB5.pkl [--save]
"""

import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize_scalar

ROOT = Path(__file__).resolve().parents[1] / "data"
OUT = ROOT / "e6_s5c_top.json"
PI, G_ST = math.pi, 1.42
TOPS, PARTNER = (5, 6, 20), 40


def yukawa(ss, i=78.29, g=G_ST):
    return g**3 * i * ss / 4 / PI**2


def largest(q, xi, a, b, v):
    """max sqrt(x_a x_b) with q^T x = -xi, 0 <= x <= v^2; None without solution."""
    n = len(q)

    def lp(t):
        c = np.zeros(n)
        c[a], c[b] = -math.exp(t) / 2, -math.exp(-t) / 2
        return linprog(c, A_eq=q.T, b_eq=-xi, bounds=[(0, v * v if v else None)] * n)
    s = lp(0.)
    if s.status == 2:
        return None
    if s.status == 3:
        return math.inf
    return max(0., minimize_scalar(lambda t: -lp(t).fun, bounds=(-8, 8), method="bounded",
                                   options={"xatol": 1e-4}).fun)


def bound():
    import e6_s5c_decision as sd
    sup = json.loads(sd.OUT.read_text())["census"]["supports"]
    v = sd.Vevs(sd.T, sd.S[sd.E24], 3)
    up = {str(k): [[a, b, sorted(sd.INV[i] for i in m), kind] for a in sd.ROLE["Q"]
                   for b in sd.ROLE["u"] for m, kind in v.terms((a, b, sd.HU_BAR), k).items()]
          for k in range(6)}
    rows = []
    for on in sup:
        (s,) = [i for i in TOPS if i in on]
        q = sd.T.q[sd.S[on]].astype(float)
        a, b = on.index(s), on.index(PARTNER)
        rows.append([s, len(on), *(largest(q, sd.XI, a, b, x) for x in (.2, .25, .3, .35, None))])
    out = {"up entries by order (Q, u, vevs, 2 = odd in the moduli)": up,
           "columns": ["s", "vevs", "max |s s'| for |vev| < 0.2", "0.25", "0.3", "0.35", "free"],
           "rows": rows, "summary": {}}
    for s in TOPS:
        for k, x in enumerate((.2, .25, .3, .35)):
            y = [r[2 + k] for r in rows if r[0] == s and r[2 + k] is not None]
            out["summary"][f"s = {s}, |vev| < {x}"] = {
                "supports with D = 0": len(y), "|s s'|": [min(y), max(y)] if y else None,
                "largest y_t at |I| = 78.29 and 110": [yukawa(max(y)), yukawa(max(y), 110.)]
                if y else None, "y_t >= 0.3 at |I| = 78.29, 110": [
                    sum(yukawa(z, i) >= .3 for z in y) for i in (78.29, 110.)]}
    out["unbounded without a cap"] = sum(r[-1] == math.inf for r in rows)
    return out


def vectors():
    """Massless vectors at the rational point by charge, and vectors of the lattice N of norm 2."""
    import s5c_check_spectrum as sc
    d = json.loads((sc.DATA / "s5c_check_definition.json").read_text())
    m, n = sc.Spectrum(d, "S5c"), Counter()
    for (k, q, r, _, _), c in m.all().items():
        if k == 0 and r[0] == -3 and abs(sum(r[1:])) == 9:
            n["charged" if any(q) else "neutral"] += c
    b = m.eu(m.full)
    x = sc.short(b, 0 * b[0], 2.)
    ok = (abs(x[:, :24] @ m.uni.T).max(1) < 1e-6) & (abs(x[:, 24:]).max(1) < 1e-6)
    return dict(n) | {"norms of the vectors of N up to 2": sorted(set(
        np.round((x[ok]**2).sum(1), 6).tolist()))}


def biggest():
    """The largest support of each kind (18 vevs); with their subsets they give the 48 supports of
    one generic condition, up to the Weyl reflection that exchanges the triplet places 8 and 9."""
    import e6_s5c_decision as sd
    sup = json.loads(sd.OUT.read_text())["census"]["supports"]
    return {s: next(x for x in sup if len(x) == 18 and s in x and 28 not in x) for s in TOPS}


SKIP = {5: (28, 20), 6: (28, 20), 20: (28,)}          # F that must follow from the others on v1, v2


class Vacuum:
    """F = D = 0 on one support at one torus; W: the 27 monomials of e6_six_couplings."""

    def __init__(self, s, on, w, side, g=G_ST):
        import e6_s5c_decision as sd
        self.s, self.on, self.n = s, on, len(on)
        self.at = {i: k for k, i in enumerate(on)}
        self.q, self.xi = sd.T.q[sd.S[on]].astype(float), sd.XI
        self.eqs = {}
        for mon, c in w:
            c = complex(*c) * (g if len(mon) == 5 else 1)
            off = [i for i in mon if i not in self.at]
            assert off
            if len(off) == 1:
                self.eqs.setdefault(off[0], []).append((c, [self.at[i] for i in mon if i
                                                            != off[0]]))
        skip = (*SKIP[s], *((5 if side == "v1" else 6,) if s == 20 else ()))
        self.used = [i for i in self.eqs if i not in skip]

    def terms(self, i, x):
        n = self.n
        return np.array([c * np.exp(x[m].sum() + 1j * x[n:][m].sum()) for c, m in self.eqs[i]])

    def relative(self, x):
        return {i: abs(t.sum()) / abs(t).max() for i in self.eqs for t in [self.terms(i, x)]}

    def equations(self, x):
        out, n = [], self.n
        for i in self.used:
            t = self.terms(i, x)
            out += [t.sum() / abs(t).max()]
        return np.r_[np.real(out), np.imag(out), (self.q.T @ np.exp(2 * x[:n]) + self.xi) * 3]

    def maximum(self, cap, seeds=12, least=.003, ratio=None):
        """Largest |s s'| with every vev in [least, cap]."""
        from scipy.optimize import least_squares, minimize
        n, a, b = self.n, self.at[self.s], self.at[PARTNER]
        box = [(math.log(least), math.log(cap))] * n + [(None, None)] * n
        lo, hi = np.r_[np.full(n, box[0][0]), np.full(n, -np.inf)], np.r_[
            np.full(n, box[0][1]), np.full(n, np.inf)]
        found = []
        for k in range(seeds):
            rng = np.random.default_rng([3, k])
            ends = [linprog(-c, A_eq=self.q.T, b_eq=-self.xi, bounds=[(least**2, cap**2)] * n).x
                    for c in rng.exponential(size=(3, n)) if True]
            if ends[0] is None:
                return []
            y = rng.dirichlet([1, 1, 1]) @ np.array(ends)
            x = np.r_[np.log(np.clip(y, 1.1 * least**2, .98 * cap**2)) / 2, 2 * PI * rng.random(n)]
            x = least_squares(self.equations, x, bounds=(lo, hi), max_nfev=200).x
            # equations of rank below their number (D: 8 of 14) are projected on their range
            jac = self.jacobian(x)
            u, sv, _ = np.linalg.svd(jac, full_matrices=False)
            u = u[:, sv > 1e-7 * sv[0]]
            r = minimize(lambda x: -x[a] - x[b], x, jac=lambda x: -np.eye(2 * n)[a] - np.eye(
                2 * n)[b], bounds=box, method="SLSQP", constraints={
                    "type": "eq", "fun": lambda x, u=u: u.T @ self.equations(x),
                    "jac": lambda x, u=u: u.T @ self.jacobian(x)},
                         options={"maxiter": 400, "ftol": 1e-10})
            err = abs(self.equations(r.x)).max()
            if err < 1e-6:
                found.append((math.exp(-r.fun), r.x))
        return sorted(found, key=lambda y: -y[0])

    def jacobian(self, x, h=1e-6):
        return np.array([(self.equations(x + h * e) - self.equations(x - h * e)) / 2 / h
                         for e in np.eye(len(x))]).T


def up_pairs(s):
    return {5: ((132, 146), (198, 157)), 6: ((128, 146), (198, 155)),
            20: ((128, 157), (132, 155))}[s]


def cap(lightest, g=G_ST):
    """C1 and C2 of the report."""
    return min(lightest / g, .7 / 1.41 / g)


def maxima(args):
    import e6_six_couplings as six
    rows = json.loads(six.OUT.read_text())["vacua"]
    out = []
    for i, row in enumerate(rows):
        if "W" not in row:
            continue
        for s, on in biggest().items():
            if {5: "v2", 6: "v1"}.get(s) == row["on"]:
                continue
            vac = Vacuum(s, on, row["W"], row["on"])
            v = cap(row["lightest"][0])
            got = vac.maximum(v)
            new = {"torus": i, "s": s, "on": row["on"], "|z|": row["|z|"], "cap": v,
                   "solved": len(got)}
            if got:
                ss, x = got[0]
                new |= {"|s s'|": ss, "others": [y[0] for y in got[1:4]],
                        "largest vev": math.exp(x[:vac.n].max()), "sum |vev|^2": float(
                            np.exp(2 * x[:vac.n]).sum()), "vevs": np.exp(x[:vac.n]).tolist(),
                        "phases": x[vac.n:].tolist(), "F over largest term": vac.relative(x)}
            out.append(new)
            print({k: y for k, y in new.items() if k != "phases"}, flush=True)
    return out


class Yukawa:
    """|I| of the two up entries of each s at a point of the plane-3 torus."""

    def __init__(self, fam):
        import e6_down_leptons_s5c as dl
        import e6_six_couplings as six
        self.c = {s: [dl.Coupling(fam.t, (*p, dl.HU, six.SING[s], six.SING[PARTNER]))
                      for p in up_pairs(s)] for s in TOPS}

    def __call__(self, s, z, grid=None):
        import e6_charm_s5c as cc
        import e6_large_torus_s5c as lt
        p = lt.boost(cc.boost(z))
        return [abs((c.value(p, grid) if grid else c.value(p))[0]) for c in self.c[s]]


def pairs(on, x, z, fam, seed):
    """Masses of the pairs and of the hidden 3 3bar (e6_s5c_decision.Model: couplings not computed
    have a random coefficient of the usual size)."""
    import e6_s5c_decision as sd
    m = sd.Model(on, seed, -1)
    m.f, m.z = np.exp(x[:len(on)] + 1j * x[len(on):]), fam.t.free @ z
    return {"masses": {k: sd.sv(m.matrix(*y, top=7)) for k, y in sd.BLOCKS.items()},
            "hidden 3 3bar": abs(m.value(m.terms(sd.MESON, 5), m.f, m.z))}


CORNER = [dict(zip(("octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair"), (
    a, a, 1 / 3, 1 / 3, 3), strict=True)) for a in (1 / 3, 3**-.5, 1, 3**.5, 3)]


def judge(fam, up, row, s, seeds=(1, 2, 3, 4), least=.01, k=None):
    """Everything at one torus: vacuum of largest y_t, up entries, pairs, forces. The corner of the
    box (light triplets, heavy (3,2)) has the smallest miss of 1/alpha_1; octets move only
    1/alpha_3."""
    import e6_six_couplings as six
    z, on = np.array(row["z"][0]) + 1j * np.array(row["z"][1]), biggest()[s]
    i, out = sorted(up(s, z)), []
    vac, g = Vacuum(s, on, row["W"], row["on"]), G_ST
    for _ in range(2):                              # the cap needs g_st, and g_st needs the pairs
        v = cap(row["lightest"][0], g)
        got = vac.maximum(v, 4, least)
        if not got:
            return {"torus": k, "s": s, "cap": v, "vacuum": None}
        ss, x = got[0]
        ps = [pairs(on, x, z, fam, q) for q in seeds]
        eq = [six.balance(q, row["thresholds"]) for q in ps]
        if None in eq:
            return {"torus": k, "s": s, "cap": v, "|s s'|": ss, "forces": "no solution"}
        g = float(np.mean([e["g_st"] for e in eq]))
    for q, e in zip(ps, eq, strict=True):
        box = [b for f in CORNER if (b := six.balance(q, row["thresholds"], f))]
        both = min(box, key=lambda b: max(abs(b["miss 1/alpha_1"]), abs(b["miss 1/alpha_3"])))
        m, u = [y for a in q["masses"].values() for y in a], e["g_st"] * 1.22e18
        out.append({"m_S": e["m_S"], "g_st": e["g_st"], "misses, equal masses": [
            e["miss 1/alpha_1"], e["miss 1/alpha_3"]], "misses, best corner": [
                both["miss 1/alpha_1"], both["miss 1/alpha_3"]], "lightest pair (GeV)": min(m) * u,
            "pairs below m_S": sum(y * u < e["m_S"] for y in m), "3 3bar": q["hidden 3 3bar"],
            "y_t": yukawa(ss, i[1], e["g_st"]), "y_c": yukawa(ss, i[0], e["g_st"])})
    rel = vac.relative(x)
    return {"torus": k, "s": s, "on": row["on"], "|z|": row["|z|"], "lightest": row["lightest"][0],
            "|I|": i[::-1], "|s s'|": ss, "vevs": np.exp(x[:vac.n]).tolist(),
            "phases": x[vac.n:].tolist(), "epsilon": 1.41 * g * math.exp(x[:vac.n].max()),
            "sum |vev|^2": float(np.exp(2 * x[:vac.n]).sum()), "worst F": max(rel.values()),
            "draws": out, "passes": {
                "top": min(d["y_t"] for d in out) >= .3, "charm": i[0] <= .1 * i[1],
                "pairs": [d["pairs below m_S"] == 0 for d in out], "forces": [
                    max(map(abs, d["misses, best corner"])) < 2 for d in out]}}


def serve(args):
    import e6_six_couplings as six
    fam = six.Family(args[0])
    up, out = Yukawa(fam), []
    for k, row in enumerate(json.loads(six.OUT.read_text())["vacua"]):
        if "W" not in row or max(row["equations left out"]) > 5e-3:
            continue
        for s in ((5, 20) if row["on"] == "v1" else (6, 20)):
            out.append(judge(fam, up, row, s, k=k))
            show(out[-1])
    return out


class Gauge:
    """Lightest state of the torus that takes a vev of the 24 even fields to any field of the table
    (e6_six_couplings.Light only had the exchanges between two vevs of STAR)."""

    def __init__(self, fam, orb):
        import e6_s5c_decision as sd
        import e6_six_couplings as six
        self.light = g = six.Light(fam, orb)
        f, seen = fam.t.f, {tuple(k) for k in g.charges}
        for a in (six.SING[i] for i in sd.E24):
            for b in range(len(f)):
                d = np.array(f[a].q, float) - np.array(f[b].q, float)
                if a != b and (f[a].a, f[a].b) == (f[b].a, f[b].b) and not {
                        tuple(d), tuple(-d)} & seen:
                    seen.add(tuple(d))
                    g.add(d, " - ".join(str(six.SING.index(i)) if i in six.SING else f"f{i}"
                                        for i in (a, b)))
        g.add(np.zeros(14), "neutral")

    def __call__(self, z):
        import e6_charm_s5c as cc
        import e6_large_torus_s5c as lt
        return self.light.lightest(lt.boost(cc.boost(z)))


def gauge(args):
    """Lightest state coupled to the vevs at every torus used, old and tuned."""
    import e6_six_couplings as six
    g, out = Gauge(six.Family(args[0]), args[1]), []
    rows = list(enumerate(json.loads(six.OUT.read_text())["vacua"]))
    for name, row in rows + [(f"from {x['start']}, s = {x['s']}", x) for x in json.loads(
            OUT.read_text()).get("tuned", []) if "z" in x]:
        m, what = g(np.array(row["z"][0]) + 1j * np.array(row["z"][1]))
        out.append([name, row["|z|"], row["lightest"], float(m), what])
        print(out[-1], flush=True)
    return out


def tuned(args, starts=((7, 5), (7, 20), (0, 5), (0, 20), (13, 20), (3, 6), (3, 20), (13, 5))):
    """Tori where the second up entry vanishes too: a third condition on the plane-3 moduli."""
    import e6_charm_s5c as cc
    import e6_large_torus_s5c as lt
    import e6_six_couplings as six
    from scipy.optimize import root
    fam = six.Family(args[0])
    light, up, out = six.Light(fam, args[1]), Yukawa(fam), []
    old = json.loads(six.OUT.read_text())
    for n, (k, s) in enumerate(starts):
        row = old["vacua"][k]
        z0 = np.array(row["z"][0]) + 1j * np.array(row["z"][1])
        i = up(s, z0)
        c, first = up.c[s][int(np.argmin(i))], max(i)
        field = 5 if row["on"] == "v1" else 6
        plane = fam.plane(np.array(old["couplings"]["vectors"][row["on"]]))
        rng = np.random.default_rng([5, n])
        d = np.linalg.qr(rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2)))[0].T @ plane

        def at(x, z0=z0, d=d):
            return z0 + (x[:2] + 1j * x[2:]) @ d

        def f(x, c=c, first=first, at=at, field=field):
            z = at(x)
            if np.linalg.norm(z) > 2:
                return np.full(4, 9.)
            a = six.second(fam, field, z) / (fam.n[2] @ z)
            b = c.value(lt.boost(cc.boost(z)))[0] / first
            return np.array([a.real, a.imag, b.real, b.imag])
        r = root(f, np.zeros(4), options={"xtol": 1e-4, "maxfev": 45, "eps": 1e-6})
        z = at(r.x)
        new = {"start": k, "s": s, "|z|": float(np.linalg.norm(z)), "residual": float(abs(
            r.fun).max())}
        if new["residual"] < 3e-3 and new["|z|"] < 2:
            p = lt.boost(cc.boost(z))
            row = {"on": row["on"], "|z|": new["|z|"], "z": [z.real.tolist(), z.imag.tolist()],
                   "lightest": light.lightest(p)}
            new |= {"z": row["z"], "lightest": row["lightest"]}
            if row["lightest"][0] > .2:
                e, _, x, h = fam.t.thresholds(p)
                row |= {"thresholds": [*e, h, h - x[-1] + x[1]], "W": [
                    [m, [v.real, v.imag]] for m, v in six.monomials(fam, z)]}
                new |= {"thresholds": row["thresholds"], "W": row["W"],
                        "judge": judge(fam, up, row, s, k=f"from {k}")}
        out.append(new)
        print({a: b for a, b in new.items() if a not in ("W", "judge", "z")}, flush=True)
        if "judge" in new:
            show(new["judge"])
    return out


def walk(args, starts=((13, 20), (3, 6)), steps=8, size=.12):
    """From two tuned tori, along the last free complex modulus, down delta_12 - ln |I|."""
    import e6_charm_s5c as cc
    import e6_large_torus_s5c as lt
    import e6_six_couplings as six
    from scipy.optimize import root
    fam = six.Family(args[0])
    g, up, out = Gauge(fam, args[1]), Yukawa(fam), []
    vec = json.loads(six.OUT.read_text())["couplings"]["vectors"]
    old = {(x["start"], x["s"]): x for x in json.loads(OUT.read_text())["tuned"]}
    for start in starts:
        x0, s = old[start], start[1]
        z = np.array(x0["z"][0]) + 1j * np.array(x0["z"][1])
        side = x0["judge"]["on"]
        field, h, step = 5 if side == "v1" else 6, .02, size
        plane = fam.plane(np.array(vec[side]))
        i = up(s, z)
        norm = max(i)
        c, first = up.c[s][int(np.argmin(i))], up.c[s][int(np.argmax(i))]

        def two(z, c=c, field=field, norm=norm):
            return np.array([six.second(fam, field, z) / (fam.n[2] @ z), c.value(lt.boost(
                cc.boost(z)))[0] / norm])

        def cost(z, first=first):
            p = lt.boost(cc.boost(z))
            t, _, x, w = fam.t.thresholds(p)
            return t[0] - math.log(abs(first.value(p)[0])), [*t, w, w - x[-1] + x[1]]

        def tangent(z, plane=plane, two=two):
            f = two(z)
            j = np.array([(two(z + 1e-3 * d) - f) / 1e-3 for d in plane]).T       # 2 x 3
            u, _, v = np.linalg.svd(j)
            return v[2].conj() @ plane, v[:2].conj() @ plane

        def project(z, across, two=two):
            def f(x):
                y = two(z + (x[:2] + 1j * x[2:]) @ across)
                return np.r_[y.real, y.imag]
            r = root(f, np.zeros(4), options={"xtol": 1e-5, "maxfev": 30, "eps": 1e-6})
            return z + (r.x[:2] + 1j * r.x[2:]) @ across, abs(r.fun).max()
        now, th = cost(z)
        for n in range(steps):
            t, across = tangent(z)
            d = complex(*(cost(z + h * w * t)[0] - cost(z - h * w * t)[0] for w in (1, 1j)))
            y, bad = project(z - step * d / abs(d) * t, across)
            m, what = g(y)
            new, th = cost(y)
            row = {"start": list(start), "step": n, "|z|": float(np.linalg.norm(y)), "z": [
                y.real.tolist(), y.imag.tolist()], "residual": float(bad), "lightest": [
                    float(m), what], "cost": float(new), "thresholds": th}
            if bad < 3e-3 and m > .2:
                a = row | {"on": side, "W": [[q, [v.real, v.imag]] for q, v in six.monomials(
                    fam, y)]}
                row["judge"] = judge(fam, up, a, s, k=f"{start[0]}, step {n}")
            out.append(row)
            print({a: b for a, b in row.items() if a not in ("judge", "z")}, flush=True)
            if "judge" in row:
                show(row["judge"])
            if bad < 3e-3 and m > .2 and new < now and row["|z|"] < 2.2:
                z, now, step = y, new, min(1.5 * step, .3)
            else:
                step /= 2.5
    return out


def check(args):
    """Largest y_t against the cap on the vevs at the valid tori; finer grids for |I|, the
    conditions and the couplings; size of W of order 18."""
    import e6_s5c_decision as sd
    import e6_six_couplings as six
    fam, old = six.Family(args[0]), json.loads(OUT.read_text())
    up, high, out = Yukawa(fam), {}, []
    rows = json.loads(six.OUT.read_text())["vacua"]
    todo = [(f"torus {k}", s, rows[k], rows[k]["on"]) for k, s in ((3, 6), (3, 20), (13, 20), (
        11, 20), (1, 20), (9, 5))]
    todo += [(f"from {x['start']}", x["s"], x, x["judge"]["on"]) for x in old["tuned"]
             if "judge" in x and x["start"] in (3, 13)]
    for name, s, row, side in todo:
        on, z = biggest()[s], np.array(row["z"][0]) + 1j * np.array(row["z"][1])
        vac, field = Vacuum(s, on, row["W"], side), 5 if side == "v1" else 6
        i, fine = up(s, z), up(s, z, (6, 16, 14, 12))
        if s not in high:
            v = sd.Vevs(sd.T, sd.S[on], 9)
            high[s] = np.array([[m.count(int(sd.S[j])) for j in on] for m in v.terms((), 18)], int)
        w = np.array([2 if j in (38, 39, 40) else 1 for j in on]) / 5
        assert np.allclose(high[s] @ w, 4)
        new = {"torus": name, "s": s, "|I|": i, "|I|, finer grid": fine, "second, finer grid": abs(
            six.second(fam, field, z, (10, 16))), "gaps |1 + R|, finer grid": [abs(fam.gap(
                k, z, (4, 18, 16, 12))) for k in (0 if side == "v1" else 1, 2)], "by cap": []}
        for v in (.2, .22, .25, .3, .35):
            if got := vac.maximum(v, 4, .01):
                f = np.exp(got[0][1][:vac.n])
                h = math.sqrt((f**(2 * high[s])).prod(1).sum())
                new["by cap"].append({
                    "cap": v, "|s s'|": got[0][0], "y_t, g_st = 1.38": yukawa(
                        got[0][0], max(i), 1.38), "sum |vev|^2": (f**2).sum(),
                    "W of order 18, unit coefficients": h, "least V / |W|^2": 16 / (
                        w**2 * f**2).sum()})
        out.append(new)
        print(json.dumps(new, default=float), flush=True)
    return out


def weights():
    """R weights 1/5 and 2/5 (fields 38, 39, 40) of the 24 even fields: W has weight 1 modulo 3
    at every order; and their extension to the 52 neutral fields through order 5."""
    import e6_s5c_decision as sd
    from e6_v21 import relations, vector

    from strings4d.front_a3 import _int_row_reduce
    w = np.array([2 if i in (38, 39, 40) else 1 for i in sd.E24])
    rel = [list(map(int, r)) for r in relations(sd.T)]
    n = len(rel[0])
    rows = [r + [0] * 24 for r in rel] + [
        [int(x) for x in vector(sd.T, sd.S[i])] + [int(i == j) for j in sd.E24] for i in sd.E24]
    ker = [r[n:] for r in _int_row_reduce(rows)[0] if not any(r[:n]) and any(r[n:])]
    v, a = sd.Vevs(sd.T, sd.S, 3), []
    for k in range(1, 6):
        a += [np.bincount([sd.INV[i] for i in m], minlength=52) for m in v.terms((), k)]
    a, odd = np.array(a, float), [i for i in range(52) if i not in sd.E24]
    rhs = 1 - a[:, sd.E24] @ w / 5
    x = np.linalg.lstsq(a[:, odd], rhs, rcond=None)[0]
    return {"rank of the neutral products": len(ker), "gcd of 5 x weight on them": math.gcd(
        *[abs(int(w @ r)) for r in ker]), "monomials of the 52 fields to order 5": len(a),
            "error of the extension to the 28 odd fields": abs(a[:, odd] @ x - rhs).max()}


def show(r):
    print({k: v for k, v in r.items() if k not in ("vevs", "phases", "draws")}, flush=True)
    for d in r.get("draws", ()):
        print("   ", {k: [float(f"{x:.3g}") for x in np.atleast_1d(v)] for k, v in d.items()},
              flush=True)


def main(args):
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    run = {"bound": bound, "vectors": vectors, "weights": weights,
           "check": lambda: check(args[1:]), "maxima": lambda: maxima(args[1:]),
           "serve": lambda: serve(args[1:]), "tuned": lambda: tuned(args[1:]),
           "gauge": lambda: gauge(args[1:]), "walk": lambda: walk(args[1:])}
    new = {args[0]: run[args[0]]()}
    new = json.loads(json.dumps(new, default=lambda y: y.tolist() if hasattr(
        y, "tolist") else float(y)).replace("Infinity", '"unbounded"'),
                     parse_float=lambda x: float(f"{float(x):.5g}"))
    if isinstance(new[args[0]], dict):
        print(json.dumps({k: x for k, x in new[args[0]].items() if k != "rows"}, indent=1))
    if "--save" in args:
        OUT.write_text(json.dumps(old | new) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
