"""S5c: is there one point that passes everything at once? Rules in reports/s5c-joint.md, section 0.

`table`   lowest order of the bottom and tau entries, and which field Q the bottom couples to.
`filter`  the 384 supports: tops, bottom, and F conditions left on v1.z = 0, v2.z = 0 and at
          generic moduli (with the computed W, `conditions`).
`judge`   everything at the tori of a pickle of `e6_s5c_search`, or at the ones already saved:
          F = D = 0 with windows for bottom and tau, Kahler metric to order |v|^2, pairs with
          computed couplings of order 2 and 3, forces. Then the same with |delta| < 0.5.
`check`   candidate 3 with finer grids; states that couple to the vevs; more draws of the pairs.
Run: python FILE table [--save]
     python FILE filter TORUS.pkl [--save]
     python FILE judge|check TORUS.pkl ORB5.pkl [IN.pkl] [--save]
The stored delta and y_t of data/e6_s5c_joint.json (`judge`, `check`) are from before the correction
of R6202, with the own terms of s and s' at twice their weight: point 3 has delta 0.85, not 0.50.
Supports "5" and "20": the ones with 18 vevs without field 3, and without field 11 (17 vevs).
"""

import itertools
import json
import math
import pickle
import sys
from pathlib import Path

import e6_charm_s5c as cc
import e6_down_leptons_s5c as dl
import e6_large_torus_s5c as lt
import e6_s5c_decision as sd
import e6_s5c_top as st
import e6_six_couplings as six
import numpy as np
from e6_s5c_kahler import Kahler, total
from scipy.optimize import least_squares, linprog, minimize

ROOT = Path(__file__).resolve().parents[1] / "data"
OUT = ROOT / "e6_s5c_joint.json"
PI, S = math.pi, six.SING
OFF, SKIP = {5: 3, 20: 11}, {5: (28, 20), 20: (28, 5)}
ENTRY = {5: ((132, 146), (198, 157)), 20: ((132, 155), (128, 157))}         # top, charm
BOTTOM, TAU = (132, 171), (119, 201)                                        # with 10, 27 and 204
WINDOW = {"b": (.0055, .089), "tau": (.0088, .145)}                         # ratios to y_t


def support(s):
    sup = json.loads(sd.OUT.read_text())["census"]["supports"]
    return max((x for x in sup if s in x and OFF[s] not in x and 28 not in x), key=len)


def boost(z):
    return lt.boost(cc.boost(z))


class Entries:
    def __init__(self, fam):
        t = fam.t
        self.up = {s: [dl.Coupling(t, (*p, dl.HU, S[s], S[40])) for p in ENTRY[s]] for s in ENTRY}
        self.b, self.tau = (dl.Coupling(t, (*p, 204, S[10], S[27])) for p in (BOTTOM, TAU))

    def __call__(self, s, z, grid=(3, 16, 10, 7)):
        return dict(zip(("t", "c", "b", "tau"), (abs(c.value(boost(z), grid)[0]) for c in (
            *self.up[s], self.b, self.tau)), strict=True))


class Vacuum(st.Vacuum):
    """F = D = 0 with y_t (times its Kahler factor) maximal, bottom and tau in their windows."""

    def __init__(self, s, w, g):
        super().__init__(s, support(s), w, "v1", g)
        self.used = [i for i in self.eqs if i not in SKIP[s]]

    def best(self, cap, i, kahler=None, seeds=6, least=.01, window=True,
             delta=None):
        """kahler: change of y_t / y_t per |v|^2. Returns [(logarithm of |s s'| x factor), x]."""
        n, at = self.n, self.at
        c = np.zeros(n) if kahler is None else np.asarray(kahler)
        a, b, d, e = at[self.s], at[40], at[10], at[27]
        box = [(math.log(least), math.log(cap))] * n + [(None, None)] * n
        lo = np.r_[np.full(n, math.log(least)), np.full(n, -np.inf)]
        hi = np.r_[np.full(n, math.log(cap)), np.full(n, np.inf)]
        row = np.eye(2 * n)[d] + np.eye(2 * n)[e] - np.eye(2 * n)[a] - np.eye(2 * n)[b]
        r = [math.log(i[k] / i["t"]) for k in ("b", "tau")]
        low = max(math.log(WINDOW[k][0]) - y for k, y in zip(WINDOW, r, strict=True))
        high = min(math.log(WINDOW[k][1]) - y for k, y in zip(WINDOW, r, strict=True))
        if low > high and window:
            return []

        def cost(x):
            return -x[a] - x[b] - math.log(max(1 + c @ np.exp(2 * x[:n]), .1))

        def grad(x):
            f = np.exp(2 * x[:n])
            return -np.eye(2 * n)[a] - np.eye(2 * n)[b] - np.r_[2 * c * f / max(
                1 + c @ f, .1), np.zeros(n)]
        out = []
        for k in range(seeds):
            rng = np.random.default_rng([3, k])
            ends = [linprog(-y, A_eq=self.q.T, b_eq=-self.xi, bounds=[(least**2, cap**2)] * n).x
                    for y in rng.exponential(size=(3, n))]
            if ends[0] is None:
                return []
            y = rng.dirichlet([1, 1, 1]) @ np.array(ends)
            x = np.r_[np.log(np.clip(y, 1.1 * least**2, .98 * cap**2)) / 2, 2 * PI * rng.random(n)]
            x = least_squares(self.equations, x, bounds=(lo, hi), max_nfev=200).x
            u, sv, _ = np.linalg.svd(self.jacobian(x), full_matrices=False)
            u = u[:, sv > 1e-7 * sv[0]]
            con = [{"type": "eq", "fun": lambda x, u=u: u.T @ self.equations(x),
                    "jac": lambda x, u=u: u.T @ self.jacobian(x)}]
            if window:
                con += [{"type": "ineq", "fun": lambda x: row @ x - low, "jac": lambda x: row},
                        {"type": "ineq", "fun": lambda x: high - row @ x, "jac": lambda x: -row}]
            if delta:                                       # 1 - y / y0 below delta / 2
                con += [{"type": "ineq", "fun": lambda x: delta / 2 + c @ np.exp(2 * x[:n]),
                         "jac": lambda x: np.r_[2 * c * np.exp(2 * x[:n]), np.zeros(n)]}]
            m = minimize(cost, x, jac=grad, bounds=box, method="SLSQP", constraints=con,
                         options={"maxiter": 400, "ftol": 1e-10})
            if abs(self.equations(m.x)).max() < 1e-6 and (not window or low - 1e-6 < row @ m.x
                                                          < high + 1e-6) and (
                    not delta or c @ np.exp(2 * m.x[:n]) > -delta / 2 - 1e-6):
                out.append((-m.fun, m.x))
        return sorted(out, key=lambda y: -y[0])


def table():
    """Orders of Q dbar H_d and L ebar H_d with the light H_d (204) and with the heavy ones."""
    from e6_v18_family import low
    out = {}
    for s, on in st.biggest().items():
        v, rows = sd.Vevs(sd.T, sd.S[on], 5), {}
        for name, a, b in (("bottom", sd.ROLE["Q"], 171), ("tau", sd.ROLE["e"], 119)):
            for x in a:
                rows[f"{name} {x} {b} 204"] = [low((x, b, 204), on), [
                    sorted(sd.INV[k] for k in m) for m in v.terms((x, b, 204), 2)
                    if not sd.vanishes((x, b, 204, *m))]]
        rows["H_u with 204"] = low((104, 204), on)
        rows["204 with 47, 83, 85"] = [low((x, 204), on) for x in (47, 83, 85)]
        rows["up"] = {f"{a} {b}": [[sd.INV[k] for k in m] for m in v.terms((
            a, b, sd.HU_BAR), 2)] for a in sd.ROLE["Q"] for b in sd.ROLE["u"]}
        out[f"largest support with field {s}"] = {"vevs": on} | rows
    return out


def conditions(on, w, tol=.02):
    """F conditions on the moduli that the vevs cannot solve, with the numbers of W. Equations of
    two terms fix monomial ratios; the others are reduced with them."""
    import sympy as sp
    at, eq = {i: k for k, i in enumerate(on)}, {}
    for mon, c in w:
        c = complex(*c) * (1.4 if len(mon) == 5 else 1)
        off = [i for i in mon if i not in at]
        if len(off) == 1:
            eq.setdefault(off[0], []).append((c, np.bincount([at[i] for i in mon if i != off[
                0]], minlength=len(on))))
    rows = [(t[0][1] - t[1][1], -t[1][0] / t[0][0]) for t in eq.values() if len(t) == 2]

    def broken():
        n = 0
        for v in sp.Matrix([list(map(int, r[0])) for r in rows]).T.nullspace():
            v = v * sp.ilcm(*[x.q for x in v])
            v = [int(x / sp.igcd(*v)) for x in v]
            n += abs(np.prod([r[1]**a for r, a in zip(rows, v, strict=True)]) - 1) > tol
        return n
    bad = broken()
    for t in (t for t in eq.values() if len(t) > 2):
        m, groups = np.array([r[0] for r in rows], float), []
        for c, e in t:
            for g in groups:
                x = np.linalg.lstsq(m.T, d := (e - g[1]).astype(float), rcond=None)[0]
                if abs(m.T @ x - d).max() < 1e-9:
                    g[0] += c * np.prod([r[1]**complex(round(2 * y) / 2) for r, y in zip(
                        rows, x, strict=True)])
                    g[2] = max(g[2], abs(c))
                    break
            else:
                groups.append([c, e, abs(c)])
        val = [g for g in groups if abs(g[0]) > tol * g[2]]
        if len(val) == 1:
            bad += 1
        elif len(val) == 2:
            rows.append((val[0][1] - val[1][1], -val[1][0] / val[0][0]))
            bad += broken()
    return int(bad)


def filters(args):
    """All 384 supports: top entries, field Q of the bottom at order 2, conditions left."""
    from collections import Counter
    fam, rng = six.Family(args[0]), np.random.default_rng(11)
    vec = json.loads(six.OUT.read_text())["couplings"]["vectors"]
    sup, out = json.loads(sd.OUT.read_text())["census"]["supports"], {}
    for side in ("v1", "v2", "generic"):
        base = fam.t.free if side == "generic" else fam.plane(np.array(vec[side]))
        z = (rng.normal(size=len(base)) + 1j * rng.normal(size=len(base))) @ base
        w = [[m, [v.real, v.imag]] for m, v in six.monomials(fam, .8 * z / np.linalg.norm(z))]
        n = Counter()
        for on in sup:
            s = next(i for i in st.TOPS if i in on)
            q = [x for i, x in ((10, 132), (3, 198), (11, 128)) if i in on]
            n[f"s = {s}, bottom with Q {q}, conditions left {conditions(on, w)}"] += 1
        out[side] = dict(sorted(n.items()))
    return {"supports": len(sup), "with fields 27 and 40": sum({27, 40} <= set(x) for x in sup),
            "by side": out}


def pairs(fam, on, x, z, seed, g, cache):
    """Pairs in units of 1/sqrt(alpha') divided by g_st; orders 2, 3 computed, others random."""
    m = sd.Model(on, seed, -1)
    m.f, m.z, p = np.exp(x[:len(on)] + 1j * x[len(on):]), fam.t.free @ z, boost(z)
    old, f, on_x = m.coef, fam.t.f, {S[i] for i in on}

    def coef(full, kind):
        key = tuple(sorted(full))
        if len(set(key) - on_x) != 2 or len(key) > 5 or all(i in S for i in key):
            return old(full, kind)
        if key not in cache:
            o = sorted(full, key=lambda i: f[i].a % 2 == 0)
            try:
                if len(key) == 4:
                    v = abs(lt.Four(fam.t, list(key)).value(p)) / 2 / PI
                else:
                    c = six.Plane2(fam.t, [*o[:2], o[4], *o[2:4]])
                    v = abs(c(z)) * g / 4 / PI**2
            except (AssertionError, IndexError, ValueError) as err:
                print("not computed", key, repr(err)[:60])
                v = None
            cache[key] = v
        if cache[key] is None:
            return old(full, kind)
        r = np.random.default_rng([seed, *key])                     # the phase is not computed
        return np.r_[g**2 * cache[key] * np.exp(2j * PI * r.random()), 0, 0, 0, 0]
    m.coef = coef
    return {"masses": {k: sd.sv(m.matrix(*y, top=7)) for k, y in sd.BLOCKS.items()},
            "hidden 3 3bar": abs(m.value(m.terms(sd.MESON, 5), m.f, m.z))}


def metric(fam, s, on, z, extra=()):
    """zeta / kappa^2 of each vev with the fields of the top coupling (and `extra`)."""
    names = {f"Q{ENTRY[s][0][0]}": ENTRY[s][0][0], f"u{ENTRY[s][0][1]}": ENTRY[s][0][1],
             "Hu": dl.HU, f"s{s}": S[s], "s40": S[40]} | dict(extra)
    out, bad, seen = {}, 0., {}
    for name, f in names.items():
        for i in on:
            key = tuple(sorted((f, S[i])))
            if key not in seen:
                k = Kahler(fam.t, *key)
                seen[key] = (2 if k.same else 1) + k.value(boost(z))["C"] / PI
                bad = max(bad, k.closure)
            out.setdefault(name, []).append(seen[key])
    return out, bad


def ready(fam, gauge, ent, s, z):
    """Everything at one torus that does not depend on the vevs."""
    e, _, x, h = fam.t.thresholds(boost(z))
    return {"s": s, "z": [z.real.tolist(), z.imag.tolist()], "|z|": float(np.linalg.norm(z)),
            "lightest": gauge(z), "thresholds": [*e, h, h - x[-1] + x[1]], "I": ent(s, z),
            "second condition": abs(six.second(fam, 5, z)),
            "W": [[m, [v.real, v.imag]] for m, v in six.monomials(fam, z)]}


def verdict(fam, row, seeds=(1, 2, 3), full=True, window=True, delta=None, zeta=None):
    s, on, i = row["s"], support(row["s"]), row["I"]
    z, g, cache = np.array(row["z"][0]) + 1j * np.array(row["z"][1]), 1.38, {}
    vac = Vacuum(s, row["W"], g)
    v = st.cap(row["lightest"][0], st.G_ST)
    free = vac.best(v, i, window=False, seeds=4)
    got = vac.best(v, i, seeds=4) if window else free
    out = {"cap": v, "|s s'| without windows": math.exp(free[0][0]) if free else None}
    if not got:
        return out | {"vacuum": None}
    out |= {"|s s'|": math.exp(got[0][0]), "y_t, metric 1": st.yukawa(math.exp(got[0][0]), i["t"])}
    if not full:
        return out
    zeta, bad = zeta or metric(fam, s, on, z)
    k2 = g * g / 4
    # y / y0 = 1 - delta / 2 = 1 + kappa^2 / 2 sum x_a (1 - sum over Q, u, Hu, s, s' of zeta_a /
    # kappa^2), with the own terms of s and s' halved (R6202); the error of the rule is delta^2 / 2
    c = k2 / 2 * (1 - total(zeta, on))
    best = vac.best(v, i, c, seeds=8 if delta else 4, window=window, delta=delta)
    if not best:
        return out | {"zeta/kappa^2": zeta, "with the limit on delta": None}
    best = best[0][1]
    f2 = np.exp(2 * best[:vac.n])
    a, b = vac.at[s], vac.at[40]
    ss, one = math.sqrt(f2[a] * f2[b]), k2 * f2 * np.array(list(zeta.values()))
    ps = [pairs(fam, on, best, z, q, g, cache) for q in seeds]
    draws, d = [], float(c @ f2)
    for q in ps:
        eq = six.balance(q, row["thresholds"])
        box = [y for x in st.CORNER if (y := six.balance(q, row["thresholds"], x))]
        if not box or not eq:
            draws.append(None)
            continue
        both = min(box, key=lambda b: max(abs(b["miss 1/alpha_1"]), abs(b["miss 1/alpha_3"])))
        m, u = [y for a in q["masses"].values() for y in a], both["g_st"] * 1.22e18
        y0 = st.yukawa(ss, i["t"], both["g_st"])
        draws.append({"m_S": both["m_S"], "g_st": both["g_st"], "misses, equal masses": [
            eq["miss 1/alpha_1"], eq["miss 1/alpha_3"]], "misses, best corner": [
                both["miss 1/alpha_1"], both["miss 1/alpha_3"]], "lightest pairs (GeV)": sorted(
                    y * u for y in m)[:3], "y_t, metric 1": y0, "y_t": y0 * (1 + d),
                      "error": 2 * d * d * y0})
    ratio = math.sqrt(f2[vac.at[10]] * f2[vac.at[27]]) / ss / i["t"]
    return out | {"|s s'| with the metric": ss, "supports": on, "vevs": np.sqrt(f2).tolist(),
                  "phases": best[vac.n:].tolist(), "sum |v|^2": f2.sum(), "zeta/kappa^2": zeta,
                  "closure of zeta": bad, "sum zeta |v|^2": dict(
                      zip(zeta, one.sum(1), strict=True)),
                  "delta": -2 * d, "worst F": max(vac.relative(best).values()),
                  "D": abs(vac.q.T @ f2 + vac.xi).max(), "epsilon": 1.41 * g * math.sqrt(f2.max()),
                  "y_b / y_t": i["b"] * ratio, "y_tau / y_t": i["tau"] * ratio,
                  "y_c / y_t": i["c"] / i["t"], "draws": draws}


def short(r):
    return {k: v for k, v in r.items() if k not in ("W", "z", "phases", "zeta/kappa^2")}


def judge(args):
    fam = six.Family(args[0])
    gauge, ent = st.Gauge(fam, args[1]), Entries(fam)
    if len(args) > 2:
        todo = [(x["s"], x["z"]) for x in pickle.loads(Path(args[2]).read_bytes())]
    else:
        old = json.loads(OUT.read_text())
        todo = [(x["s"], np.array(x["z"][0]) + 1j * np.array(x["z"][1]))
                for k, x in old.items() if k.startswith("candidate")]
    out = {}
    for s, z in todo:
        r = ready(fam, gauge, ent, s, z)
        r["verdict"] = v = verdict(fam, r)
        if "zeta/kappa^2" in v:
            r["verdict, delta < 0.5"] = verdict(fam, r, delta=.495, zeta=(
                v["zeta/kappa^2"], v["closure of zeta"]))
        out[f"candidate {len(out) + 1}"] = r
        print(short(r), flush=True)
    return out


def check(args):
    fam, r = six.Family(args[0]), json.loads(OUT.read_text())["candidate 3"]
    s, v, z = r["s"], r["verdict"], np.array(r["z"][0]) + 1j * np.array(r["z"][1])
    on, g, k2, f2 = v["supports"], 1.38, 1.38**2 / 4, np.array(v["vevs"])**2
    out, w = {"I": Entries(fam)(s, z, (5, 20, 14, 12))}, []
    for m, _ in r["W"]:
        if len(m) == 4:
            c = fam.quartic(next(x for x in six.QUARTIC if x in m and six.QUARTIC[x] in m), next(
                k for k in range(3) if six.G[k] in m), z, (12, 22))
        else:
            c = next(fam.quintic(k, p, z, (4, 18, 14, 12)) / 2 / PI for k, (h, a, b) in enumerate(
                six.TRIPLES) for p in itertools.permutations(range(3)) if sorted(
                    [*h, a[p[0]], b[p[1]], six.G[p[2]]]) == sorted(m))
        w.append([m, [c.real, c.imag]])
    out["largest change of W"] = max(abs(complex(*a[1]) / complex(*b[1]) - 1) for a, b in zip(
        w, r["W"], strict=True))
    zeta = {}
    for name, f in (("Q132", 132), ("u155", 155), ("Hu", dl.HU), ("s20", S[20]), ("s40", S[40])):
        zeta[name] = []
        for i in on:
            k = Kahler(fam.t, *sorted((f, S[i])))
            zeta[name].append((2 if k.same else 1) + k.value(boost(z), 11.)["C"] / PI)
    c = k2 / 2 * (1 - total(zeta, on))
    out |= {"zeta/kappa^2": zeta, "delta at the old vevs": -2 * float(c @ f2)}
    vac = Vacuum(s, w, g)
    x = vac.best(v["cap"], out["I"], c, seeds=4, delta=.495)[0][1]
    f, a, b = np.exp(2 * x[:vac.n]), vac.at[s], vac.at[40]
    ss = math.sqrt(f[a] * f[b])
    y, d = st.yukawa(ss, out["I"]["t"], 1.349), float(c @ f)
    q = math.sqrt(f[vac.at[10]] * f[vac.at[27]]) / ss / out["I"]["t"]
    out |= {"solved again": {"|s s'|": ss, "delta": -2 * d, "y_t, g_st = 1.349": y * (
        1 + d), "error": 2 * d * d * y, "worst F": max(vac.relative(x).values()), "y_b / y_t": q
        * out["I"]["b"], "y_tau / y_t": q * out["I"]["tau"], "vevs": np.sqrt(f)}}
    fields, light, near = fam.t.f, st.Gauge(fam, args[1]).light, []
    mass = {d: light.masses(d, boost(z), 1.) for d in light.charges}
    for i, e in zip(on, np.sqrt(f), strict=True):
        for n, y in enumerate(fields):
            if n != S[i] and (y.a, y.b) == (fields[S[i]].a, fields[S[i]].b):
                d = np.array(fields[S[i]].q, float) - np.array(y.q, float)
                near += [(float(mass[k][0]), i, n, g * e / float(mass[k][0])) for k in (
                    tuple(d), tuple(-d)) if k in mass and len(mass[k])]
    out["states between a vev and another field: mass, vev, field, g v / mass"] = sorted(near)[:14]
    cache, out["misses, 8 draws"], out["share of 27 mass choices"] = {}, [], []
    for seed in range(1, 9):
        p = pairs(fam, on, x, z, seed, 1.36, cache)
        t = [six.balance(p, r["thresholds"], m) for m in (*st.CORNER, *six.FACTORS)]
        e = [(b["miss 1/alpha_1"], b["miss 1/alpha_3"]) if b else (9, 9) for b in t]
        out["misses, 8 draws"].append(min(e[:len(st.CORNER)], key=lambda y: max(map(abs, y))))
        out["share of 27 mass choices"].append(float(np.mean([max(map(abs, y)) < 2 for y in e[
            len(st.CORNER):]])))
    return out


if __name__ == "__main__":
    run = {"table": lambda a: table(), "filter": filters, "judge": judge, "check": check}
    new = run[sys.argv[1]]([a for a in sys.argv[2:] if a != "--save"])
    new = json.loads(json.dumps(new, default=lambda y: y.tolist() if hasattr(
        y, "tolist") else float(y)))
    print(json.dumps(new, indent=1)[:9000])
    if "--save" in sys.argv:
        old = json.loads(OUT.read_text()) if OUT.exists() else {}
        OUT.write_text(json.dumps(old | (new if sys.argv[1] == "judge" else {
            sys.argv[1]: new})) + "\n")
