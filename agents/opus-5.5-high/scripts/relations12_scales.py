# ruff: noqa: E501, E741
r"""The three measured numbers against y_top = c1 g, lambda = c2 g^2 at the string scale  (task relations-12, part 3; declared in commit 4fba589f before running).

Standard Model at two loops (e6_high_scale.sm_rhs), extra matter added to the forces at one loop, not coupled to the Higgs.  M_s = 5.27e17 g GeV from gravity.
P1 scales with the Standard Model alone; P2 lambda >= 0; P3 contents of strings without supersymmetry; P4 supersymmetry above m_S.
Run: python FILE FILTERED.json OUT.json      (FILTERED: nosusy_confine_scan + nosusy_confine_filter on the four strings)
"""
import json
import sys

import numpy as np
from e6_high_scale import L, sm_rhs, standard
from nosusy_e6_forces import MZ, SM, A, beta
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog

IN = {"mt": (172.60, .27), "mh": (125.13, .11), "a3": (.1180, .0009)}
KY = [5 / 3, 13 / 6, 34 / 15, 8 / 3, 3, 19 / 6, 11 / 3, 25 / 6, 14 / 3, 31 / 6, 17 / 3]
T0, T1 = np.log(200.), np.log(1.25e19)
C = {k: v[0] for k, v in IN.items()}


def moves():
    """(name, inputs) for one sigma each, the theory errors 0.0005 of y_t and 0.0003 of lambda at M_t written as moves of m_t and m_h."""
    for s in (1, -1):
        for k, (v, d) in IN.items():
            yield k, C | {k: v + s * d}
        yield "theory y_t", C | {"mt": C["mt"] + s * .0005 / .00556}
        yield "theory lambda", C | {"mh": C["mh"] + s * .0003 / .00206}


def error(f):
    """Central value and quadrature of the largest move of each input."""
    v, d = f(**C), {}
    for k, c in moves():
        w = f(**c)
        d[k] = max(d.get(k, 0), abs(w - v) if None not in (v, w) else np.inf)
    return v, float(np.sqrt(sum(x * x for x in d.values()))), d


def root(f, lo=T0, hi=T1):
    t = np.linspace(lo, hi, 400)
    v = [f(x) for x in t]
    z = [brentq(f, t[i], t[i + 1]) / np.log(10) for i in range(len(t) - 1) if v[i] * v[i + 1] < 0]
    return z[0] if z else None


def gravity(s):
    return root(lambda t: t - np.log(5.27e17 * s(t)[1]))


def p1():
    f = {"g2 = g3": lambda z: z[1] - z[2], "y_t = g2": lambda z: z[3] - z[1], "y_t = g3": lambda z: z[3] - z[2], "lambda = 0": lambda z: z[4],
         "lambda = (g2^2 + gY^2)/8": lambda z: z[4] - (z[1]**2 + .6 * z[0]**2) / 8, "lambda = g2^2/2": lambda z: z[4] - z[1]**2 / 2}
    out = {}
    for k, h in f.items():
        v, e, _ = error(lambda **c: root(lambda t: h(standard(**c)(t))))  # noqa: B023
        out[k] = [v, e]
    out["gravity"] = list(error(lambda **c: gravity(standard(**c)))[:2])
    k = error(lambda **c: (lambda z: z[1]**2 / (.6 * z[0]**2))(standard(**c)(root(lambda t: standard(**c)(t)[1] - standard(**c)(t)[2]) * np.log(10))))
    return out, [k[0], k[1], min(KY, key=lambda x: abs(x - k[0]))]


def at_gravity(**c):
    s = standard(**c)
    return s(gravity(s) * np.log(10))


def p2():
    v, e, d = error(lambda **c: at_gravity(**c)[4])
    z = at_gravity(**C)
    mt = brentq(lambda m: at_gravity(**(C | {"mt": m}))[4], 165, C["mt"])
    return {"lambda": v, "error": e, "parts": d, "sigmas": v / e, "couplings (g1, g2, g3, y_t, lambda)": z.tolist(), "y_t/g2, y_t/g3": [z[3] / z[1], z[3] / z[2]], "c2 measured": z[4] / z[1]**2,
            "missing / (g^4/16 pi^2)": -v / (z[1]**4 * L), "m_t with lambda = 0": mt}


def masses(sp, kY):
    """Largest 1/alpha = x where the forces join within 0.4 and the solution with least total ln(M_s/m); sp = [(name, (c, w, Y), number)]; every kind free between 1 TeV and M_s."""
    b = np.array([n * beta(k) for _, k, n in sp]) / (2 * np.pi)
    best = None
    for x in np.arange(2, 50, .5):
        Ms = 5.27e17 * np.sqrt(4 * np.pi / x)
        need = A - SM / (2 * np.pi) * np.log(Ms / MZ) - np.array([1, 1, kY]) * x
        m = len(sp)
        r = linprog(np.r_[np.ones(m), 1e4], A_ub=np.vstack([np.c_[b.T, -np.ones(3)], np.c_[-b.T, -np.ones(3)]]), b_ub=np.r_[need, -need], bounds=[(0, np.log(Ms / 1e3))] * m + [(0, None)], method="highs")
        if r.status == 0 and r.x[-1] < .4:
            best = float(x), float(Ms), r.x[:-1], float(r.x[-1])
    return best


def run(sp, sol, scale=1., **c):
    """Couplings at M_s with the extra pairs entering at their masses."""
    x, Ms, l, _ = sol
    b = np.array([n * beta(k) for _, k, n in sp])
    b = np.c_[.6 * b[:, 2], b[:, 1], b[:, 0]]                             # (b1, b2, b3)
    z, t = standard(**c)(np.log(1e3)), np.log(1e3)
    for u in [*sorted(np.log(Ms) - l), np.log(Ms)]:
        u = max(u, t)
        d = b[np.log(Ms) - l < t + 1e-9].sum(0)
        f = lambda t, z, d=d: np.array(sm_rhs(t, z)) + np.r_[z[:3]**3 * d * L, 0, 0]  # noqa: E731
        if u > t:
            r = solve_ivp(f, (t, u), z, rtol=1e-8, atol=1e-10)
            z = r.y[:, -1]
        t = u
    return z


def p3(path):
    done, out = set(), []
    for o in json.loads(open(path).read()):
        if not o.get("gap"):
            continue
        sp = [("", tuple(t[:3]), t[3]) for t in o["neutral pairs"]] + [("H", tuple(t[:3]), t[4]) for t in o["charged pairs"] + o["held pairs"]]
        key = json.dumps([o["V"], o["kY"], sorted(sp)])
        if key in done:
            continue
        done.add(key)
        sol = masses(sp, o["kY"])
        e = {"V": o["V"], "kY": o["kY"], "H": o["HN"], "protected": o["extra"], "meets": sol is not None}
        out.append(e)
        if sol:
            z = run(sp, sol, **C)
            d = {}
            for k, c in moves():
                w = run(sp, sol, **c)
                d[k] = np.maximum(d.get(k, 0), np.abs([w[3] / w[1] - z[3] / z[1], w[4] / w[1]**2 - z[4] / z[1]**2]))
            err = np.sqrt(sum(v**2 for v in d.values()))
            e |= {"1/alpha": sol[0], "M_s": sol[1], "gap": sol[3], "masses": {f"{s}{k}": float(sol[1] * np.exp(-q)) for (s, k, _), q in zip(sp, sol[2], strict=True) if q > 1e-6},
                  "g1 g2 g3 y lambda": z.tolist(), "y_t/g2, y_t/g3": [z[3] / z[1], z[3] / z[2]], "c2": z[4] / z[1]**2, "errors": err.tolist(), "c2 allowed": [0, (1 + 1 / o["kY"]) / 8, .5]}
    return out


def above(ms, tb, **c):
    """(M, 1/alpha_1, 1/alpha_2, 1/alpha_3, y_t) at the scale of gravity, one loop, supersymmetric Standard Model above m_S."""
    z = standard(**c)(np.log(ms))
    b = np.array([33 / 5, 1, -3])
    f = lambda t, y: np.r_[y[:3]**3 * b * L, y[3] * L * (6 * y[3]**2 - 16 / 3 * y[2]**2 - 3 * y[1]**2 - 13 / 15 * y[0]**2)]  # noqa: E731
    hit = lambda t, y: t - np.log(5.27e17 * y[1])  # noqa: E731
    big = lambda t, y: y[3] - 6  # noqa: E731
    hit.terminal = big.terminal = True
    r = solve_ivp(f, (np.log(ms), np.log(3e18)), np.r_[z[:3], z[3] / np.sin(np.arctan(tb))], events=(hit, big), rtol=1e-8, atol=1e-10)
    return None if not r.t_events[0].size else (float(np.exp(r.t[-1])), *(4 * np.pi / r.y[:3, -1]**2), r.y[3, -1], r.y[1, -1])


def tan_top(ms, **c):
    f = lambda q: (lambda r: 5. if r is None else r[4] - r[5])(above(ms, np.exp(q), **c))  # noqa: E731
    return None if f(4.) > 0 or f(-.5) < 0 else float(np.exp(brentq(f, -.5, 4., xtol=1e-8)))


def p4(**c):
    def f(q):
        tb = tan_top(np.exp(q), **c)
        z = standard(**c)(q)
        return None if tb is None else z[4] - (z[1]**2 + .6 * z[0]**2) / 8 * np.cos(2 * np.arctan(tb))**2
    t = np.linspace(np.log(1e3), np.log(1e16), 60)
    v = [f(x) for x in t]
    z = [brentq(f, t[i], t[i + 1]) for i in range(59) if None not in (v[i], v[i + 1]) and v[i] * v[i + 1] < 0]
    table = [[round(x / np.log(10), 2), tan_top(np.exp(x), **c), y] for x, y in list(zip(t, v, strict=True))[::6]]
    return [{"m_S": float(np.exp(x)), "tan beta": tan_top(np.exp(x), **c), "M, 1/a1, 1/a2, 1/a3, y_t, g2": above(np.exp(x), tan_top(np.exp(x), **c), **c)} for x in z], table


if __name__ == "__main__":
    a, k = p1()
    res = {"P1 log10 of the scale in GeV, error": a, "P1 k_Y asked by g2 = g3 = sqrt(k_Y) g_Y, error, nearest of the list": k, "P2": p2(), "P3": p3(sys.argv[1])}
    s, t = p4(**C)
    res["P4"], res["P4 table: log10 m_S, tan beta from y_t = g, lambda minus D-term"] = s, t
    res["P4 moved inputs"] = {f"{n} {i}": [[x["m_S"], x["tan beta"], x["M, 1/a1, 1/a2, 1/a3, y_t, g2"][1:4]] for x in p4(**c)[0]] for i, (n, c) in enumerate(moves())}
    with open(sys.argv[2], "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))
