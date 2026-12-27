# ruff: noqa: E501, N806
r"""Forces, Higgs, proton, hidden group and top together, content by content (task high-scale, questions 3 to 5).  Uses high_scale_forces.py and high_scale_higgs.py.

ceiling    largest m_S when the d, L and e pairs may have any mass at all: independent of the floors
joint      window of the forces, cut by the Higgs mass, and the tan(beta) that it implies at both ends
hidden     m_3/2 of one condensate of the largest hidden simple group of level 1 (gauge group stored in the content lists; colour is SU(3) and weak SU(2) of level 2), at the x of the forces, with every hidden multiplet heavy:
           P = m_S / m_3/2(P = 1) is the product of hidden masses that would be needed (at most 1), written as a number of vevs of size 0.2; with a constant W0 put by hand, and as a runaway value without it
top        y_t and y_b/y_t at the string scale for the measured masses
proton     orders of magnitude: dimension six by d scalars, by the Q pair, dimension five; lifetimes of the Q pair and of the lightest superpartner
Run: python FILE OUT.json
"""

import json
import sys
from math import log, pi, sqrt

import high_scale_forces as f
import high_scale_higgs as h
import numpy as np
from e6_high_scale import standard
from hidden_condense_min import single
from triangle import amplitude

HBAR, YEAR = 6.582e-25, 3.156e7


def ceiling(light="Q", loops=1, eps=0.0, extra=()):
    """Largest log10 m_S if d, L, e pairs (many, any mass) and extra [(kind, number, floor)] help; finer than the grid by linear interpolation."""
    m = f.miss([("d", 50, 1e-15), ("L", 50, 1e-15), ("e", 50, 1e-15), *extra], light, loops)
    ok = np.flatnonzero(m <= eps + 1e-9)
    if not len(ok) or ok[-1] == len(m) - 1:
        return None if not len(ok) else 15.0
    i = ok[-1]
    a, b = m[i], m[i + 1]
    return round(float(f.LOGS[i] + 0.1 * (eps - a) / (b - a)), 2) if b > a else float(f.LOGS[i])


def xrange(g, light, loops, eps):
    """For each m_S the couplings x that close the forces: (least, largest) or None."""
    q = f.left(light, loops)
    keep = f.X >= f.XMIN - 1e-9
    n, B = f.normals(sorted({k for k, *_ in g})), f.big(f.X[keep])
    v = q[:, keep] @ n.T
    for k, c, z in g:
        cap = np.log(B / z(10.0 ** f.LOGS[:, None], B)) if callable(z) else np.full((1, len(B)), -log(z))
        v = v - np.maximum(0, n @ f.beta(k)) * (c * np.maximum(cap, 0))[..., None] / 2 / pi
    ok = v.max(2) <= eps + 1e-9
    return [(float(f.X[keep][r].min()), float(f.X[keep][r].max())) if r.any() else None for r in ok]


def hidden_groups():
    out = {}
    for name, q in (("wide2", "gauge group"), ("wide2_b", "gauge group"), ("wide2_c", "gauge group"), ("a2cubed_wide", "gauge group [roots/level/short roots]")):
        for m in json.load(open(f.DATA / f"{name}.json"))["models"]:
            out.setdefault(m["key"], m[q])
    return out


def largest(s):
    """Largest hidden simple group of level 1: (name, C); the groups with level 2 are colour, weak or partly visible."""
    r = [int(z.split("/")[0]) for z in s.split() if z.split("/")[1] == "1"]
    n = {2: 2, 6: 3, 12: 4, 20: 5, 30: 6}.get(max(r))
    return (f"SU({n})", n) if n else (f"{max(r)} roots", None)


def stored_powers():
    """{key: {group: [K with matter parity, K without symmetry]}}: least power of the vevs in P found by hidden_condense.py (lowest orders, no Z3)."""
    out = {}
    for i, s in enumerate(("protect", "none")):
        for r in json.load(open(f.DATA / "hidden_condense_table.json"))["table"][s]:
            for z in r["single"]:
                c = int(z["group"].split()[1])
                if z["group"].endswith("level 1"):
                    out.setdefault(r["key"], {}).setdefault(f"SU({c})" if z["H"].startswith("A") else "Sp(4)", [None, None])[i] = z["K"]
    return out


def crossing(c, power, xs, eps=0.2):
    """log10 m_S of the window where m_S = m_3/2 for P = eps^power: (with W0, runaway), each [least, largest] or None."""
    out = []
    for i in ("with W0", "runaway"):
        e = [float(e) for e, x in zip(f.LOGS, xs, strict=True) if x and (lambda r: r[0] - 0.1 <= power <= r[1] + 0.1)(condensate(c, 10**e, x, eps)[i])]
        out.append([min(e), max(e)] if e else None)
    return out


def condensate(c, ms, xs, eps=0.2):
    """Number of vevs of size eps that P must contain (negative: impossible, even P = 1 is too small), over the x allowed; with W0 and as a runaway."""
    out = {}
    for name in ("with W0", "runaway"):
        r = [single(x, 1, c)[1] / (1 if name == "with W0" else 4 * pi * x / c) for x in xs]
        out[name] = sorted(round(log(ms / z) / log(eps), 1) for z in r)
    return out


def yukawas(ms, tanb, light="Q"):
    """(1/alpha_string, y_t(M_s), g_st) one loop above m_S with the light set, and y_b/y_t at m_S times tan(beta): the ratio of the two supersymmetric couplings."""
    z = standard(h.MT, h.MH, h.AS)(log(ms))
    lt = sum((n * f.beta(k) for k, n in f.SETS[light].items()), np.zeros(3))
    x = 11.5
    B = f.big(x)
    b3, b2, bY = f.SM + f.SUSY + lt
    a = np.array([4 * pi / z[2] ** 2, 4 * pi / z[1] ** 2, 5 / 3 * 4 * pi / z[0] ** 2])
    y, n = z[3] / np.sin(np.arctan(tanb)), 2000
    dt = log(B / ms) / n
    for i in range(n):
        g = 4 * pi / (a - np.array([b3, b2, bY]) * i * dt / 2 / pi)
        y += dt * y / 16 / pi**2 * (6 * y * y - 16 / 3 * g[0] - 3 * g[1] - 13 / 9 * g[2])
        if y > 5:
            return None
    # b/t in the Standard Model from M_Z: masses 2.89 and 171.7 GeV (e6_charm_running.py), d ln(y_b/y_t)/dt = (-3 y_t^2 - g'^2) / 16 pi^2 (one loop, 3/2 (y_b^2 - y_t^2) twice, hypercharge -5/12 + 17/12)
    s, r = standard(h.MT, h.MH, h.AS), log(2.89 / 171.7)
    ts = np.linspace(log(h.MT), log(ms), 400)
    r += np.trapezoid([(-3 * s(t)[3] ** 2 + 0.6 * s(t)[0] ** 2) / 16 / pi**2 for t in ts], ts)
    return {"y_t(M_s)": round(float(y), 2), "y_t / g_st at x = 11.5": round(float(y / sqrt(4 * pi / x)), 2), "y_b / y_t (supersymmetric couplings) at m_S": float(f"{np.exp(r) * tanb:.2g}")}


def proton(ms, big=5.4e17):
    """Orders of magnitude at m_S, couplings of order one unless said."""
    al = 0.04
    A = {"p to e pi0": amplitude(2.4e34), "p to nu K": amplitude(5.9e33)}
    life = lambda g: HBAR / g  # noqa: E731
    lam = ms / big                                                              # u d d and Q d L generated from K
    v = 174.1
    return {
        "least mass of a d pair by scalar exchange, product of couplings 1 (GeV)": {k: float(f"{a**-0.5:.1e}") for k, a in A.items()},
        "largest product of couplings by dimension five with the d pair at M_s (no Z3)": float(f"{A['p to nu K'] * 4 * pi / al * big * ms:.1e}"),
        "Q pair: life by the terms of K alone (s)": float(f"{life(ms**3 / 16 / pi / big**2):.0e}"),
        "Q pair: amplitude v / (M_s m_S^2) over the limit, couplings 1": float(f"{v / big / ms**2 / A['p to nu K']:.0e}"),
        "least m_S for that exchange, couplings 1 (GeV)": float(f"{sqrt(v / big / A['p to nu K']):.0e}"),
        "u d d times Q d L from K over the limit 3e-27 (m/100 GeV)^2": float(f"{lam**2 / (3e-27 * (ms / 100) ** 2):.0e}"),
        "lightest superpartner: life by those couplings, mass m_S/3 (s)": float(f"{life(lam**2 * 4 * pi * al * (ms / 3) ** 5 / 512 / pi**3 / ms**4):.0e}"),
        "tuning of the weak scale (100 GeV / m_S)^2": float(f"{(100 / ms) ** 2:.0e}"),
    }


def top_limit(e, light_mix=0.0):
    """Largest M_t for which some tan(beta) >= 1 gives M_h with m_S = 10^e (boundary lowest at tan(beta) near 1)."""
    from scipy.optimize import brentq

    def g(mt):
        z = standard(round(mt, 6), h.MH, h.AS)(e * log(10))
        return z[4] - min(h.boundary(z, t) for t in (1.0, 1.1, 1.2, 1.3))
    return round(float(brentq(g, 165, 185, xtol=1e-3)), 1)


def main(out):
    res = {"note": __doc__, "ceiling": {}, "joint": {}, "top": {}, "proton": {}, "largest M_t": {}}
    for lo in (1, 2):
        for e in (0.0, 0.3, 1.0):
            res["ceiling"][f"loops {lo}, allowance {e:g}"] = {"one Q pair, heavy pairs d, L, e": ceiling("Q", lo, e), "one more Q pair above 0.01": ceiling("Q", lo, e, [("Q", 1, 1e-2)]), "one octet above 0.01": ceiling("Q", lo, e, [("8", 1, 1e-2)]), "one weak triplet above 0.01": ceiling("Q", lo, e, [("W", 1, 1e-2)]), "no light pair": ceiling("none", lo, e)}
    print(json.dumps(res["ceiling"], indent=0))
    cs, dz, hg, power = f.contents(), f.dangerous(), hidden_groups(), stored_powers()
    for k, n in dz.items():
        row = {"name": f.NAMES.get(k), "gauge group": hg[k]}
        for lab, fl, d in (("0.01", 1e-2, None), ("0.001", 1e-3, None), ("dangerous d by the proton (product 1), others 0.01", 1e-2, f.dfloor(1.0)), ("dangerous d by the proton (product 1), others 0.001", 1e-3, f.dfloor(1.0))):
            for lo in (1, 2):
                g = f.groups(cs[k], "Q", fl, d, n if d else None)
                w = f.window(f.miss(g, "Q", lo))
                if not w:
                    row[f"{lab}, loops {lo}"] = None
                    continue
                tb = [h.tan_range(10 ** min(e, 11.7)) for e in w]
                xs = xrange(g, "Q", lo, f.EPS)
                r = {"log10 m_S": w, "tan beta at the lower and upper end (one sigma, mixing)": [[round(z, 2) for z in t] if t else None for t in tb], "inside the Higgs window": bool(h.scale(50) <= 10 ** w[1] and 10 ** w[0] <= h.band(1.0)[1])}
                if lab == "0.01":
                    name, c = largest(hg[k])
                    hid = {}
                    for e in np.arange(np.ceil(w[0] * 2) / 2, w[1] + 1e-9, 0.5):
                        x = xs[int(np.argmin(abs(f.LOGS - e)))]
                        if x:
                            hid[f"1e{e:g}"] = {"x": x, **condensate(c, 10**e, x)}
                    r["hidden " + name] = hid
                    ks = {"0": 0, "2": 2, "4": 4, **{f"{q} stored {['parity', 'no symmetry'][i]}: {v}": v for q, z in power.get(k, {}).items() if q == name for i, v in enumerate(z) if v is not None}}
                    r["m_S = m_3/2 of " + name + " for P = 0.2^K, by K: with W0, runaway"] = {q: crossing(c, v, xs) for q, v in ks.items()}
                row[f"{lab}, loops {lo}"] = r
        res["joint"][k] = row
        print(k, json.dumps(row), flush=True)
    for e, t in ((7, 1.95), (8, 1.65), (8.5, 1.55), (9, 1.45), (9.5, 1.35), (10, 1.2)):
        res["top"][f"1e{e:g}, tan beta {t}"] = yukawas(10**e, t)
        res["proton"][f"1e{e:g}"] = proton(10**e)
        res["largest M_t"][f"1e{e:g}"] = top_limit(e)
    print(json.dumps({k: res[k] for k in ("top", "proton", "largest M_t")}, indent=0))
    res["hidden groups of level 1, all contents with the group stored"] = {}
    for k in cs:
        if k in hg:
            z = largest(hg[k])[0] if any(s.split("/")[1] == "1" for s in hg[k].split()) else "none of level 1"
            d = res["hidden groups of level 1, all contents with the group stored"]
            d[z] = d.get(z, 0) + 1
    print(res["hidden groups of level 1, all contents with the group stored"])
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(sys.argv[1])
