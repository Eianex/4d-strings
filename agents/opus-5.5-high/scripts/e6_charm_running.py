"""Model S5c, vacuum V: is the mass of its octets, triplets and (3, 2) pair natural? And m_t again.

`runup`    two-loop gauge couplings from M_Z with thresholds (contents, not b coefficients); the
           top Yukawa enters at one loop. One loop with loops=1.
`onemass`  the single mass M that gives alpha_1 = alpha_2 at the heterotic scale, and what is
           left of the second condition: alpha_3 predicted. Scenarios: superpartners at 1 or 10 TeV;
           at M itself; or only the scalars at M (gauginos and higgsinos at 1 TeV).
`spread`   the same with independent factors on the five adjoint masses.
`hidden`   gaugino condensate of the hidden SU(3) (level 1) at the g_st of each scenario:
           W / M_P^2 = m_3/2, for a massless pair (W = 2 (Lambda^8 / qq)^(1/2)) or a heavy one.
`orders`   size of a term with n vevs, with the growth per vev of the computed amplitudes.
`sympy_check`  |m_A| = m_3/2 for an untwisted adjoint: K = -log(T U - A^2 / ..), constant W.
mirrors    (option) two (Q, Qbar) pairs and one (D, Dbar) pair, which the charm modulus lifts.
`ratios`   b / tau and c / t from M_Z to M_s (one loop, gauge couplings and y_t).
Inputs as in e6_top_running.py; masses at M_Z: c .619, b 2.89, tau 1.746, t 171.7 GeV.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [--save]
"""

import json
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from e6_top_running import MP, MZ, VEV, measured
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_charm_running.json"
DIM, CAS = np.array([1, 3, 8]), np.array([0, 2, 3])
# chiral multiplets: (copies, 6Y, dim SU(2), dim SU(3)); two-component spinors / complex scalars
SMF = [(3, 1, 2, 3), (3, -4, 1, 3), (3, 2, 1, 3), (3, -3, 2, 1), (3, 6, 1, 1)]
HIGGS = [(1, 3, 2, 1), (1, -3, 2, 1)]
OCT, TRI, XY = (1, 0, 1, 8), (1, 0, 3, 1), (2, 5, 2, 3)
C5, SS = 1.9828, .05066


def casimir(y, d2, d3):
    return np.array([3 / 5 * y * y / 36, {1: 0, 2: 3 / 4, 3: 2}[d2], {1: 0, 3: 4 / 3, 8: 3}[d3]])


def coefficients(fermions, scalars, gauginos=False):
    """(b_i, b_ij) of d(1/alpha)/dt = -b/2pi - b_ij alpha_j/8pi^2; no Yukawas, and none of the
    gaugino-scalar terms unless the content is supersymmetric (then `susy` is used)."""
    b = -11 / 3 * CAS + (2 / 3 * CAS if gauginos else 0)
    bb = np.diag(-34 / 3 * CAS**2 + (16 / 3 * CAS**2 if gauginos else 0)).astype(float)
    for reps, one, own, mix in ((fermions, 2 / 3, 10 / 3, 2), (scalars, 1 / 3, 2 / 3, 4)):
        for n, y, d2, d3 in reps:
            c = casimir(y, d2, d3)
            s = n * d2 * d3 * c / DIM
            b = b + one * s
            bb += np.diag(own * CAS * s) + mix * np.outer(s, c)
    return b, bb


def susy(reps):
    b, bb = -3. * CAS, np.diag(-6. * CAS**2)
    for n, y, d2, d3 in reps:
        c = casimir(y, d2, d3)
        s = n * d2 * d3 * c / DIM
        b, bb = b + s, bb + np.diag(2 * CAS * s) + 4 * np.outer(s, c)
    return b, bb


SM = coefficients(SMF, [(1, 3, 2, 1)])
SPLIT = coefficients([*SMF, *HIGGS], [(1, 3, 2, 1)], True)
assert np.allclose(SM[0], [4.1, -19 / 6, -7]) and np.allclose(SM[1][0], [3.98, 2.7, 8.8])
assert np.allclose(susy([*SMF, *HIGGS])[1], [[7.96, 5.4, 17.6], [1.8, 25, 24], [2.2, 9, 14]])


def runup(steps, loops=2, start=None):
    """steps: [(mass, coefficients above it, supersymmetric?)]. Returns z(log mu) = (1/alpha, y_t),
    integrated upwards to 2e18 GeV or to the end of perturbation theory."""
    edges = [(MZ, SM, False), *steps]
    out, z = [], np.r_[measured() if start is None else start, .94]
    for i, (m, (b, bb), sus) in enumerate(edges):
        top = edges[i + 1][0] if i + 1 < len(edges) else 2e18

        def rhs(t, z, b=b, bb=bb, sus=sus):
            a, y = 1 / z[:3], z[3]
            g = 4 * np.pi * a
            c = np.array([26 / 5, 6, 4]) if sus else np.array([17 / 10, 3 / 2, 2])
            r = (6 * y**2 - 16 / 3 * g[2] - 3 * g[1] - 13 / 15 * g[0] if sus else
                 4.5 * y**2 - 8 * g[2] - 9 / 4 * g[1] - 17 / 20 * g[0])
            two = (bb @ a / (8 * np.pi**2) - c * y**2 / (32 * np.pi**3)) if loops == 2 else 0
            return np.r_[-b / (2 * np.pi) - two, y * r / (16 * np.pi**2)]

        def stop(t, z):
            return z[:3].min() - 1.5
        stop.terminal = True
        s = solve_ivp(rhs, (np.log(m), np.log(top)), z, rtol=1e-8, atol=1e-9, dense_output=True,
                      events=stop, max_step=1.)
        out.append((s.t[0], s.t[-1], s.sol))
        z = s.y[:, -1].copy()
        if s.t_events[0].size:
            break
        if i == 0 and steps and steps[0][2]:
            z[3] *= np.sqrt(1.01)                              # sin(beta), tan(beta) = 10
    return lambda t: next(f(t) for a, b, f in out if t <= b) if t <= out[-1][1] else None


def string_point(z):
    """(M_s, g_st, 1/alpha at M_s) with 1/alpha_2 on the heterotic relation."""
    def f(t):
        v = z(t)
        return -1. if v is None else t - np.log(5.27e17 * np.sqrt(8 * np.pi / v[1]))
    ts = np.linspace(np.log(1e17), np.log(1.99e18), 60)
    v = [f(t) for t in ts]
    i = next((i for i in range(59) if v[i] < 0 <= v[i + 1] and z(ts[i + 1]) is not None), None)
    if i is None:
        return None
    t = brentq(f, ts[i], ts[i + 1])
    a = z(t)[:3]
    return np.exp(t), np.sqrt(8 * np.pi / a[1]), a


def scenario(kind, m, factors=(1, 1, 1, 1, 1), mirrors=None):
    """Thresholds. The five factors multiply m for two octets, two triplets and the (3, 2) pair."""
    extra = list(zip([m * x for x in factors], [OCT, OCT, TRI, TRI, XY], strict=True))
    extra = sorted(extra + ([(mirrors, (4, 1, 2, 3)), (mirrors, (2, 2, 1, 3))] if mirrors else []))
    steps, reps = [], [*SMF, *HIGGS]
    if kind == "split":
        steps.append((1e3, SPLIT, False))
        steps.append((m, susy(reps), True))
    else:
        steps.append(({"1 TeV": 1e3, "10 TeV": 1e4}.get(kind, m), susy(reps), True))
    for x, r in extra:
        reps = [*reps, r]
        steps.append((max(x, steps[-1][0] * 1.0001), susy(reps), True))
    return steps


def onemass(kind, loops, factors=(1, 1, 1, 1, 1), mirrors=None):
    def gap(log, full=False):
        p = string_point(runup(scenario(kind, np.exp(log), factors, mirrors), loops))
        if p is None:
            return p if full else np.nan
        return p if full else p[2][0] - p[2][1]
    logs = np.log(np.logspace(10, 16.5, 27))
    v = [gap(x) for x in logs]
    for i in range(26):
        if v[i] * v[i + 1] <= 0:
            x = brentq(gap, logs[i], logs[i + 1], xtol=1e-4)
            ms, g, a = gap(x, True)
            # alpha_3 at M_Z if 1/alpha_3 were equal to 1/alpha_2 at M_s (linear)
            return {"M": float(np.exp(x)), "g_st": float(g), "M_s": float(ms),
                    "1/alpha_2, 1/alpha_3 at M_s": [float(a[1]), float(a[2])],
                    "alpha_3(M_Z) predicted": float(1 / (1 / .118 + a[1] - a[2]))}
    return None


def hidden(g, ms):
    """m_3/2 = W / M_P^2 in GeV."""
    ia = 4 * np.pi / g**2
    l8, l9 = (ms * np.exp(-2 * np.pi * ia / b) for b in (8, 9))
    unit = g * MP / 2                                                   # 1 / sqrt(alpha')
    return {"Lambda, b = 8 and 9": [l8, l9],
            "m_3/2, massless pair with sqrt(qq) = 0.2 and 1 / sqrt(alpha')":
            [2 * l8**4 / (x * unit) / MP**2 for x in (.2, 1.)],
            "m_3/2, no light pair": 3 * l9**3 / MP**2}


def orders():
    """Number n of vevs in m = (g_st / sqrt(alpha')) (c g_st v)^n that gives 3e12 GeV."""
    out = {}
    for g in (1., 1.5):
        for v in (.16, .225):
            for c in (1., 1.4):
                out[f"g_st {g}, v {v}, growth {c}"] = float(np.log(3e12 / (g * g * MP / 2))
                                                            / np.log(c * g * v))
    return out


def sympy_check():
    t, u, a, tb, ub, ab = sp.symbols("t u a tb ub ab", positive=True)
    z, zb = [t, u, a], [tb, ub, ab]
    k = -sp.log((t + tb) * (u + ub) - (a + ab) ** 2)
    at = {a: 0, ab: 0}
    metric = sp.Matrix(3, 3, lambda i, j: sp.diff(k, z[i], zb[j]))
    inv = metric.subs(at).inv()
    d = sp.diff(k, a, a) + sp.diff(k, a) ** 2 - sum(
        sp.diff(k, a, a, zb[j]).subs(at) * inv[j, i] * sp.diff(k, z[i]).subs(at)
        for i in range(3) for j in range(3))
    return sp.simplify(d.subs(at) / metric[2, 2].subs(at))


def top_mass(steps, loops, y):
    """Pole mass for y_t(M_s) = y: y_t runs homogeneously up to its own square."""
    z = runup(steps, loops)
    ms = string_point(z)[0]
    msusy = next(m for m, _, s in steps if s)

    def rhs(t, w):
        g = 4 * np.pi / z(t)[:3]
        r = (6 * w[0]**2 - 16 / 3 * g[2] - 3 * g[1] - 13 / 15 * g[0] if t > np.log(msusy) else
             4.5 * w[0]**2 - 8 * g[2] - 9 / 4 * g[1] - 17 / 20 * g[0])
        return [w[0] * r / (16 * np.pi**2)]
    w = solve_ivp(rhs, (np.log(ms), np.log(msusy)), [y], rtol=1e-8, max_step=.5).y[0, -1]
    w *= np.sin(np.arctan(10.))
    w = solve_ivp(rhs, (np.log(msusy), np.log(163.)), [w], rtol=1e-8, max_step=.5).y[0, -1]
    return w * VEV * (1 + 4 / 3 * .1085 / np.pi + 10.9 * (.1085 / np.pi) ** 2)


def ratios(kind, loops, r):
    z, ms = runup(scenario(kind, r["M"]), loops), {"1 TeV": 1e3, "10 TeV": 1e4}[kind]
    ts, w = np.linspace(np.log(MZ), np.log(r["M_s"]), 3000), np.zeros(2)
    for t in ts:
        v = z(t)
        g, y = 4 * np.pi / v[:3], v[3]
        w += ([y * y - 16 / 3 * g[2] + 4 / 3 * g[0], -3 * y * y] if t > np.log(ms) else
              [2 * g[0] - 8 * g[2] - 1.5 * y * y, -1.5 * y * y])
    w *= (ts[1] - ts[0]) / (16 * np.pi**2)
    return {"b / tau at M_s": 2.89 / 1.746 * np.exp(w[0]), "c / t at M_s": .619 / 171.7
            * np.exp(w[1])}


def main(save):
    out = {"untwisted adjoint, m_A / m_3/2 for constant W": str(sympy_check()), "orders": orders()}
    for loops in (1, 2):
        for kind in ("1 TeV", "10 TeV", "split", "all at M"):
            r = onemass(kind, loops)
            if r:
                r["hidden SU(3)"] = hidden(r["g_st"], r["M_s"])
                st = scenario(kind, r["M"])
                r["m_t (tan beta 10): coefficient x 0.86, 1, 1.09"] = [
                    top_mass(st, loops, C5 * x * r["g_st"]**3 * SS) for x in (.86, 1., 1.09)]
                if "TeV" in kind:
                    r["measured ratios"] = ratios(kind, loops, r)
                    r["with the mirrors of the charm at 3e15, 3e16, 1e17"] = [
                        x and [x["M"], x["alpha_3(M_Z) predicted"], x["g_st"]]
                        for x in (onemass(kind, loops, mirrors=y) for y in (3e15, 3e16, 1e17))]
            out[f"{loops} loop, superpartners {kind}"] = r
            print(loops, kind, json.dumps(r, default=float), flush=True)
    rng, rows = np.random.default_rng(5), []
    for _ in range(40):
        r = onemass("1 TeV", 1, np.exp(rng.uniform(-np.log(3), np.log(3), 5)))
        if r:
            rows.append((r["alpha_3(M_Z) predicted"], r["M"], r["g_st"]))
    q = np.quantile(np.array(rows), (.16, .5, .84), axis=0)
    out["spread, factors 1/3 to 3 (alpha_3, M, g_st: 16, 50, 84 %)"] = q.T.tolist()
    out["spread, solved"] = [len(rows), 40]
    out = json.loads(json.dumps(out, default=float), parse_float=lambda x: float(f"{float(x):.4g}"))
    print(json.dumps(out, indent=1))
    if save:
        DATA.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
