# ruff: noqa: E501
r"""build-topbottom: the one-top rule 3 - 1 - 1 = 1 against two measured masses, top and bottom  (report build-topbottom.md, R17377 to R17396)

At the string scale M:  y_t = c g, and y_b = c g too when both Higgses sit in the spent plane;  c = sqrt 2 for two fused copies, 1 for one copy;  g = mean of the weak and colour couplings there.
Below m_S: Standard Model, two loops with y_b and y_tau (1307.3536, appendix A; y_tau one loop), start of 1307.3536 eqs. (57)-(60).  Above m_S: MSSM, two loops (hep-ph/9311340).
All superpartners and the second Higgs at m_S.  Matching: y_t sin b, y_b cos b (1 + D_b), MS to DR.  Not included: extra pairs of the string, string thresholds, electroweak thresholds of m_b.

control        : published values, and the numbers of build-17
both [c]       : case A.  the share tan b from the bottom -> top, Higgs mass; and the other way round
later          : case B.  bottom left for a later step; top against the share; the share from the Higgs mass
bare           : case C.  no superpartners, one Higgs, two Higgses with one heavy, two light ones (one loop)
pull           : the same with the starting coupling 0.7, 1, 1.4, 2 times g
band           : case A and case B, every error alone and together
plot           : progress/build-topbottom.png
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_topbottom.py <command>
"""

import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from high_scale_higgs import boundary
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "agents/opus-5.5-high/data/build_topbottom.json"
L, PI, R2 = 1 / (16 * np.pi**2), np.pi, 2**0.5
MT, MB, MTAU, MH, A3 = 172.60, 4.186, 1.77693, 125.13, 0.1180  # PDG 2026; 0.27, 0.006 (90 %), -, 0.11, 0.0009
VEV, TAU_LOW = 174.1, 1.747  # m_tau running at M_t (QED, rounded)
SC = (3e3, 1e5, 1e8)
np.seterr(all="ignore")  # couplings that blow up give nan and are handled


def save(key, val):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(d | {key: val}, indent=1, default=lambda x: np.asarray(x).tolist()) + "\n")


@lru_cache(None)
def mb_run(mb=MB, a3=A3, to=173.0):
    """MS bottom mass at `to`, QCD, five flavours, three loops"""
    n, z3 = 5, 1.2020569
    be = ((11 - 2 * n / 3) / 4, (102 - 38 * n / 3) / 16, (2857 / 2 - 5033 * n / 18 + 325 * n * n / 54) / 64)
    ga = (1, (202 / 3 - 20 * n / 9) / 16, (1249 - (2216 / 27 + 160 * z3 / 3) * n - 140 * n * n / 81) / 64)

    def f(t, x):
        a = x[0]
        return [-2 * a * sum(b * a ** (i + 1) for i, b in enumerate(be)), -2 * sum(g * a ** (i + 1) for i, g in enumerate(ga))]

    lo = solve_ivp(f, (np.log(91.19), np.log(mb)), [a3 / PI, 0], rtol=1e-9).y[:, -1]
    return mb * np.exp(solve_ivp(f, (np.log(mb), np.log(to)), [lo[0], 0], rtol=1e-9).y[1, -1])


def sm(t, z):
    """g1 (5/3), g2, g3, y_t, y_b, y_tau, lambda (V = lambda |H|^4); 1307.3536 appendix A, two loops"""
    a, b, c, u, d, e = z[:6] ** 2
    k = z[6]
    dg = np.array([a * (41 / 10 + L * (44 * c / 5 + 27 * b / 10 + 199 * a / 50 - 17 * u / 10 - d / 2 - 3 * e / 2)),
                   b * (-19 / 6 + L * (12 * c + 35 * b / 6 + 9 * a / 10 - 3 * u / 2 - 3 * d / 2 - e / 2)),
                   c * (-7 + L * (-26 * c + 9 * b / 2 + 11 * a / 10 - 2 * u - 2 * d))])
    com = 6 * k * k - 108 * c * c - 23 * b * b / 4 + 9 * c * b + e * (-9 * e / 4 + 15 * (a + b) / 8)
    dt = 9 * u / 2 + 3 * d / 2 + e - 8 * c - 9 * b / 4 - 17 * a / 20 + L * (
        u * (-12 * u - 11 * d / 4 - 9 * e / 4 - 12 * k + 36 * c + 225 * b / 16 + 393 * a / 80) + d * (-d / 4 + 5 * e / 4 + 4 * c + 99 * b / 16 + 7 * a / 80)
        + com + 1187 * a * a / 600 + 19 * c * a / 15 - 9 * a * b / 20)
    db = 3 * u / 2 + 9 * d / 2 + e - 8 * c - 9 * b / 4 - a / 4 + L * (
        u * (-u / 4 - 11 * d / 4 + 5 * e / 4 + 4 * c + 99 * b / 16 + 91 * a / 80) + d * (-12 * d - 9 * e / 4 - 12 * k + 36 * c + 225 * b / 16 + 237 * a / 80)
        + com - 127 * a * a / 600 + 31 * c * a / 15 - 27 * a * b / 20)
    de = 5 * e / 2 + 3 * u + 3 * d - 9 * (a + b) / 4
    # quartic: y_b and y_tau at one loop only
    gp = 0.6 * a
    dk = 24 * k * k - 6 * u * u - 6 * d * d - 2 * e * e + 3 / 8 * (2 * b * b + (b + gp) ** 2) + k * (12 * u + 12 * d + 4 * e - 9 * b - 3 * gp) + L * (
        -312 * k**3 - 144 * k * k * u + 36 * k * k * (3 * b + gp) - 3 * k * u * u + k * u * (80 * c + 45 / 2 * b + 85 / 6 * gp)
        + k * (-73 / 8 * b * b + 39 / 4 * b * gp + 629 / 24 * gp**2) + 30 * u**3 - 32 * u * u * c - 8 / 3 * u * u * gp
        + u * (-9 / 4 * b * b + 21 / 2 * b * gp - 19 / 4 * gp**2) + 305 / 16 * b**3 - 289 / 48 * b * b * gp - 559 / 48 * b * gp**2 - 379 / 48 * gp**3)
    return np.concatenate([z[:3] * dg, z[3:6] * np.array([dt, db, de]), np.asarray(dk)[None]]) * L


def rk(f, t0, t1, z, n):
    """fixed-step Runge-Kutta 4; z may hold many starting points as columns"""
    h, t = (t1 - t0) / n, t0
    for _ in range(n):
        a = f(t, z)
        b = f(t + h / 2, z + h / 2 * a)
        c = f(t + h / 2, z + h / 2 * b)
        z, t = z + h / 6 * (a + 2 * b + 2 * c + f(t + h, z + h * c)), t + h
    return z


TOPS, HIGGS = np.arange(60.0, 341.0, 20.0), np.arange(60.0, 201.0, 14.0)


def start(mt, mh, a3, mb):
    d, s = mt - 173.34, (a3 - 0.1184) / 0.0007
    o = np.ones_like(d)
    return np.array([np.sqrt(5 / 3) * (0.35830 + 0.00011 * d), 0.64779 + 0.00004 * d, 1.1666 + 0.00314 * s - 0.00046 * d, 0.93690 + 0.00556 * d - 0.00042 * s,
                     o * mb_run(mb, a3) / VEV, o * TAU_LOW / VEV, 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * d])


def exact(mt, ms, mh=MH, a3=A3, mb=MB):
    """Standard Model from M_t up to ms, no interpolation"""
    mt = np.asarray(mt, float)
    u = np.log(ms / mt)  # one unit of `time` for every column
    return rk(lambda t, z: sm(t, z) * u, 0.0, 1.0, start(mt, mh, a3, mb), 150)


@lru_cache(None)
def grid(ms, a3, mb):
    a, b = np.meshgrid(TOPS, HIGGS, indexing="ij")
    with np.errstate(all="ignore"):
        z = exact(a.ravel(), ms, b.ravel(), a3, mb).reshape(7, *a.shape)
    k = int(np.argmin(abs(HIGGS - MH)))
    ok = [i for i in range(len(TOPS)) if np.isfinite(z[:6, i, k]).all() and z[3, i, k] < 6]
    return CubicSpline(TOPS[ok], z[:6, ok, k], axis=1), z[6]


def low(mt, mh=MH, a3=A3, mb=MB):
    return lambda t: exact(mt, float(np.exp(t)), mh, a3, mb)


B2 = np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])
CY = np.array([[26 / 5, 14 / 5, 18 / 5], [6, 6, 2], [4, 4, 0]])


def mssm(t, z):
    """g1 g2 g3 y_t y_b y_tau; hep-ph/9311340, two loops, third family"""
    a, b, c, u, d, e = z**2
    g = z[:3] ** 2
    dg = g * (np.array([33 / 5, 1, -3]) + L * (B2 @ g - CY @ z[3:] ** 2))
    q = -16 / 9 * c * c + 8 * c * b + 7.5 * b * b + a * b
    dt = 6 * u + d - 16 / 3 * c - 3 * b - 13 / 15 * a + L * (-22 * u * u - 5 * d * d - 5 * u * d - d * e + u * (16 * c + 6 * b + 6 / 5 * a) + 2 / 5 * a * d + q + 136 / 45 * c * a + 2743 / 450 * a * a)
    db = 6 * d + u + e - 16 / 3 * c - 3 * b - 7 / 15 * a + L * (-22 * d * d - 5 * u * u - 5 * u * d - 3 * e * e - 3 * d * e + d * (16 * c + 6 * b + 2 / 5 * a) + 4 / 5 * a * u + 6 / 5 * a * e + q + 8 / 9 * c * a + 287 / 90 * a * a)
    de = 4 * e + 3 * d - 3 * b - 9 / 5 * a + L * (-10 * e * e - 9 * d * d - 3 * u * d - 9 * d * e + d * (16 * c - 2 / 5 * a) + e * (6 * b + 6 / 5 * a) + 7.5 * b * b + 9 / 5 * a * b + 13.5 * a * a)
    return np.r_[z[:3] * dg, z[3:] * np.array([dt, db, de])] * L


def thdm(t, z):
    """two light Higgses without superpartners, one for the ups and one for downs and leptons; one loop"""
    a, b, c, u, d, e = z**2
    dt = 4.5 * u + d / 2 - 8 * c - 9 / 4 * b - 17 / 20 * a
    db = 4.5 * d + u / 2 + e - 8 * c - 9 / 4 * b - a / 4
    de = 2.5 * e + 3 * d - 9 / 4 * (a + b)
    return np.r_[z[:3] * z[:3] ** 2 * np.array([21 / 5, -3, -7]), z[3:] * np.array([dt, db, de])] * L


def common(G, how="mean"):
    return {"mean": (G[1] + G[2]) / 2, "weak": G[1], "colour": G[2]}[how]


def match(mt, ms, a3, mb, dr=True):
    """g1 g2 g3 y_t y_b y_tau at m_S of the Standard Model, turned to DR"""
    z = grid(ms, a3, mb)[0](mt)
    if dr:
        z[:3] = (1 / z[:3] ** 2 - np.array([0, 2, 3]) / (48 * PI**2)) ** -0.5
        z[3:5] *= 1 - z[2] ** 2 / (12 * PI**2)
    return z


LAST = {}  # last solution, only as a starting point


def fall(c, ms, tb=None, down=None, tau="measured", eps=0.0, et=0.0, M=None, a3=A3, mb=MB, how="mean", rhs=mssm, dr=True, fix=None):
    """From the string down.  y_t = c g.  tb None: the share is found from the measured bottom.  down: y_b / g there, None = it is the measured one (case B).
    tau: 'measured' or a number times g.  eps: D_b = eps tan b.  et: the same for the top (stop mixing).  fix: value of g for the Yukawa couplings.  Returns the top mass and what goes with it."""
    t0, key = np.log(ms), (rhs, down is None, ms)
    G, mt, share, yb, ye = LAST.get(key, (np.full(3, 0.52 if rhs is thdm else 0.70 - 0.0165 * (np.log10(ms) - 3)), 175.0, 10.0, 0.05, 0.05))
    share = tb or share
    for n in range(200):
        s = M or 5.27e17 * R2 * common(G)
        g = fix or common(G, how)
        top = c * g
        b = down * g if down is not None else yb
        e = tau * g if tau != "measured" else ye
        x = rk(rhs, np.log(s), t0, np.r_[G, top, b, e], 50)
        z = match(mt, ms, a3, mb, dr)
        new = (1 / G**2 + 1 / z[:3] ** 2 - 1 / x[:3] ** 2) ** -0.5
        if tb is None:  # y_b cos b (1 + eps tan b) = z
            q = x[4] / z[4]
            fun = lambda w: np.log(q * np.cos(np.arctan(np.exp(w))) * max(1 + eps * np.exp(w), 1e-9))  # noqa: E731
            hi = np.log(400.0) if eps >= 0 else np.log(min(400.0, -0.97 / eps))
            aim = np.exp(brentq(fun, 0, hi)) if fun(0) * fun(hi) < 0 else np.nan
            if np.isnan(aim):
                return None
            aim = share * (aim / share) ** 0.6
        else:
            aim = tb
        be = np.arctan(aim)
        if down is None:
            yb *= z[4] / (x[4] * np.cos(be))
        if tau == "measured":
            ye *= z[5] / (x[5] * np.cos(be))
        want = x[3] * np.sin(be) * (1 + et)
        t1 = brentq(lambda m: match(m, ms, a3, mb, dr)[3] - want, 60, 300, xtol=2e-3)  # noqa: B023
        go = abs(new - G).max() < 1e-5 and abs(t1 - mt) < 0.01 and abs(aim / share - 1) < 1e-5
        G, mt, share = new, t1, aim
        if go:
            LAST[key] = (G, mt, share, yb, ye)
            break
    else:
        print("   no convergence", c, ms, tb)
    cb = np.cos(np.arctan(share)) * (1 + eps * share)
    return {"top": mt, "tan b": share, "bottom": mb * x[4] * cb / z[4], "tau": MTAU * x[5] * np.cos(np.arctan(share)) / z[5], "g": g, "gs": G, "y at string": [top, b, e], "y at m_S": list(x[3:]), "M": s, "a3 mS": x[2] ** 2 / 4 / PI}


def higgs(mt, tb, ms, a3=A3, mix=0.0):
    """Higgs mass that supersymmetry gives (sbottoms and staus left out)"""
    a = np.arange(60.0, 200.0, 7.0)
    z = exact(np.full_like(a, mt), ms, a, a3)
    v = z[6] - np.array([boundary(z[[0, 1, 2, 3, 6], i], tb, mix) for i in range(len(a))])
    i = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
    return brentq(CubicSpline(a, v), a[i[0]], a[i[0] + 1]) if len(i) else (np.nan if v[0] > 0 else 200.0)  # 200: above the grid


def share_from_higgs(c, ms, a3=A3, mh=MH, mix=0.0, **k):
    """case B: tan b >= 1 with the measured Higgs mass"""
    f = lambda w: higgs(fall(c, ms, np.exp(w), a3=a3, **k)["top"], np.exp(w), ms, a3, mix) - mh  # noqa: E731
    lo, hi = 1e-4, np.log(40)
    if f(lo) > 0:
        return 1.0, f(lo)
    if f(hi) < 0:
        return 40.0, f(hi)
    return float(np.exp(brentq(f, lo, hi, xtol=5e-3))), 0.0


def say(k, r, extra=""):
    if r is None:
        print(f"{k:44s} no solution")
        return
    print(f"{k:44s} top {r['top']:6.1f} | bottom {r['bottom']:6.2f} | tau {r['tau']:5.2f} | tan b {r['tan b']:5.1f} | string: g {r['g']:.3f}, y_t y_b y_tau {np.round(r['y at string'], 3)} | m_S: {np.round(r['y at m_S'], 3)} {extra}", flush=True)


def control():
    z = low(173.34, 125.15, 0.1184)(np.log(1.2209e19))
    print("Standard Model at the Planck mass, y_t g_3 g_2 lambda", z[[3, 2, 1, 6]].round(4), "| 1307.3536: 0.3825 0.4873 0.5057 -0.0143")
    print("m_b(173)", round(mb_run(), 3), "GeV; y_b", round(mb_run() / VEV, 5))
    for ms, m in ((1e5, 182), (1e6, 178), (1e7, 175)):
        t, off = share_from_higgs(R2, ms, dr=False)
        say(f"case B m_S {ms:.0e}, build-17: {m} (gauginos 3 TeV there)", fall(R2, ms, t, dr=False), f"Higgs off {off:.1f}")
    # up and down agree
    r = fall(R2, 1e5)
    x = np.r_[r["gs"], r["y at string"]]
    d = solve_ivp(mssm, (np.log(r["M"]), np.log(1e5)), x, rtol=1e-10).y[:, -1]
    u = solve_ivp(mssm, (np.log(1e5), np.log(r["M"])), d, rtol=1e-10).y[:, -1]
    print("down and up again", abs(u - x).max())


def eps_unit(r):
    """D_b / tan b with every superpartner mass, mu and A_t equal: gluino and higgsino parts"""
    return r["a3 mS"] / 3 / PI, r["y at m_S"][0] ** 2 / 32 / PI**2


def both(c=R2):
    c, out = float(c), {}
    for ms in (*SC, 1e4, 4e7):
        rows = {"tau as measured": fall(c, ms, down=c)}
        r = rows["tau as measured"]
        e = eps_unit(r)
        rows["tau = the same coupling"] = fall(c, ms, down=c, tau=c)
        for s in (-1, -0.3, 0.3, 1):
            rows[f"bottom threshold {s:+} of the full size"] = fall(c, ms, down=c, eps=s * sum(e))
        print(f"\nm_S {ms:.0e}: D_b / tan b, gluino {e[0]:.4f} higgsino {e[1]:.4f}")
        for k, v in rows.items():
            if v:
                v["Higgs"] = higgs(v["top"], v["tan b"], ms)
            say(k, v, "" if v is None else f"Higgs {v['Higgs']:.0f}")
        out[f"{ms:.0e}"] = rows
        way = {}
        for tb in (5, 10, 20, 30, 40, 50, 60, 70):
            q = fall(c, ms, tb, down=c)
            way[tb] = [round(float(q[k]), 2) for k in ("top", "bottom")]
        print("   the other way: tan b: top, bottom, no threshold", way)
        out[f"{ms:.0e} other way"] = way
        t = float(np.exp(brentq(lambda w: fall(c, ms, np.exp(w), down=c)["top"] - MT, np.log(0.3), np.log(20), xtol=1e-3)))  # noqa: B023
        q = fall(c, ms, t, down=c)
        say("   share that gives the measured top", q)
        out[f"{ms:.0e} top right"] = q
        w = brentq(lambda k: fall(k, ms, down=k)["top"] - MT, 0.6, 1.0, xtol=2e-3)  # noqa: B023
        print(f"   common start that gives both masses: {w:.3f} g", flush=True)
        out[f"{ms:.0e} start needed"] = w
    save(f"both {c:.3f}", out)
    lim = {}
    for mh, mix, real in ((MH, 0.0, 0), (MH + 2, 0.0, 0), (MH, 0.0, 1), (MH + 2, 0.0, 1), (MH, 6.0, 1)):
        def f(w, mh=mh, mix=mix, real=real):
            q = {"top": MT, "tan b": 50.0} if real else fall(c, np.exp(w), down=c)
            return higgs(q["top"], q["tan b"], np.exp(w), mix=mix) - mh
        a, b = np.log(4e2), np.log(1e8)
        v = np.exp(brentq(f, a, b, xtol=0.02)) if f(a) < 0 < f(b) else None
        lim[f"Higgs {mh}, mixing {mix}, measured top {real}"] = v
        print("superpartner scale that gives the Higgs mass in case A; measured top", bool(real), mh, mix, v if v is None else f"{v:.2e}")
    save(f"both limit {c:.3f}", lim)


def later():
    out = {}
    for ms in SC:
        v = {}
        for tb in (1, 1.2, 1.5, 2, 3, 5, 10, 20, 40):
            r = fall(R2, ms, tb)
            v[tb] = [round(r["top"], 1), round(higgs(r["top"], tb, ms), 1), round(r["y at string"][1] / r["g"], 4), round(r["y at string"][2] / r["g"], 4)]
        print(f"m_S {ms:.0e}  tan b: top, Higgs, y_b / g, y_tau / g at the string", v, flush=True)
        out[f"{ms:.0e}"] = v
    for ms in (3e3, 1e4, 1e5, 1e6, 1e7, 4e7, 1e8, 1e9, 1e10):
        t, off = share_from_higgs(R2, ms)
        r = fall(R2, ms, t)
        r["Higgs off"] = off
        say(f"share from the Higgs mass, m_S {ms:.0e}", r, f"Higgs off {off:+.1f}")
        out[f"Higgs {ms:.0e}"] = r
    save("later", out)


def bare():
    out = {}
    M = {"M": 5e17}

    def up(m, f):  # f(state at the string); nan (blow-up) counts as too large
        v = f(low(m)(np.log(5e17)))
        return v if np.isfinite(v) else 9.0

    z = low(MT)(np.log(5e17))
    print("measured masses taken up to 5e17 GeV: y_t, y_b, y_tau", z[3:6].round(5), "g_2 g_3", z[1:3].round(4), "y_t / g", round(z[3] / common(z), 3), "y_t / y_b", round(z[3] / z[4], 1))
    out["needed"] = {"y": z[3:6], "y_t / g": z[3] / common(z)}
    for c in (0.7, 1.0, R2, 2.0):
        m = brentq(lambda m: up(m, lambda q: q[3] - c * common(q)), 100, 300, xtol=0.05)  # noqa: B023
        tb = (lambda q: q[3] / q[4])(low(m)(np.log(5e17)))
        ms = brentq(lambda m: up(m, lambda q: q[3] - c * common(q) * np.sin(np.arctan(tb))), 100, 300, xtol=0.05)  # noqa: B023
        print(f"c {c:.2f}: one Higgs, only the top {m:.1f} | the second Higgs heavy, share from the bottom {tb:.0f}: top {ms:.1f}", flush=True)
        r = fall(c, 1e3, down=c, rhs=thdm, dr=False, **M)
        say("   two light Higgses from 1 TeV, both quarks", r)
        q = fall(c, 1e3, 40.0, rhs=thdm, dr=False, **M)
        say("   two light Higgses, only the top, tan b 40", q)
        out[f"{c:.2f}"] = {"one": m, "one heavy": ms, "tan b": tb, "two, both": r, "two, top": q}
    save("bare", out)


def pull():
    out = {}
    for ms in SC:
        for c in (0.7, 1.0, R2, 2.0):
            a = fall(c, ms, down=c)
            t, off = share_from_higgs(c, ms)
            b = fall(c, ms, t)
            f = fall(c, ms, 3.0)
            print(f"m_S {ms:.0e} start {c:.2f} g | A: top {a['top'] if a else np.nan:.1f} tan b {a['tan b'] if a else np.nan:.0f} | B, tan b 3: {f['top']:.1f} | B, tan b from the Higgs {t:.2f} (off {off:+.1f}): {b['top']:.1f}", flush=True)
            out[f"{ms:.0e} {c:.2f}"] = {"A": a, "B": b, "B3": f["top"], "off": off}
    save("pull", out)


def band(ms):
    """one superpartner mass per call, 3e3, 1e5 or 1e8 GeV"""
    out = {}
    for ms in (float(ms),):
        def one(kind, k, c=R2):
            k = dict(k)
            sig = k.pop("sig", 0.0)
            q = {"ms": ms} | k
            if kind == "A":
                return fall(c, down=c, eps=sig, **q)
            mh, mix = q.pop("mh", MH), q.pop("mix", 0.0)
            t, _ = share_from_higgs(c, q.pop("ms"), mh=mh, mix=mix, **q)
            return fall(c, k.get("ms", ms), t, **{a: b for a, b in q.items()})
        r0 = one("A", {})
        e = sum(eps_unit(r0))
        et = r0["a3 mS"] / 3 / PI * 6**0.5
        com = {"top threshold +": {"et": et}, "top threshold -": {"et": -et}, "alpha_3 +": {"a3": 0.1189}, "alpha_3 -": {"a3": 0.1171}, "string scale 2e16": {"M": 2e16}, "string scale 1e18": {"M": 1e18}, "g = weak": {"how": "weak"}, "g = colour": {"how": "colour"},
               "1/alpha 24": {"fix": np.sqrt(4 * PI / 24)}, "1/alpha 27": {"fix": np.sqrt(4 * PI / 27)}}
        more = {"A": {"bottom threshold -0.3": {"sig": -0.3 * e}, "bottom threshold +0.3": {"sig": 0.3 * e}, "bottom threshold -1": {"sig": -e}, "bottom threshold +1": {"sig": e}},
                "B": {"Higgs theory +2": {"mh": MH + 2}, "Higgs theory -2": {"mh": MH - 2}, "stop mixing largest": {"mix": 6.0}}}
        for kind in "AB":
            c0 = one(kind, {})
            v = {}
            for k, a in {**com, **more[kind]}.items():
                r = one(kind, a)
                v[k] = None if r is None else [round(r["top"] - c0["top"], 1), round(float(r["tan b"]), 1)]
            for f in (0.9, 1.1):
                r = one(kind, {}, R2 * f)
                v[f"coupling x {f}"] = [round(r["top"] - c0["top"], 1), round(float(r["tan b"]), 1)]
            def width(skip):
                x = [q[0] for k, q in v.items() if q and k not in skip]
                return -np.sqrt(sum(min(i, 0) ** 2 for i in x) + 4), np.sqrt(sum(max(i, 0) ** 2 for i in x) + 4)
            w = width(("bottom threshold -0.3", "bottom threshold +0.3"))
            s = width(("bottom threshold -1", "bottom threshold +1"))
            print(f"{kind} m_S {ms:.0e}: top {c0['top']:.1f}, tan b {c0['tan b']:.1f}; band {c0['top'] + w[0]:.0f} to {c0['top'] + w[1]:.0f}, small threshold {c0['top'] + s[0]:.0f} to {c0['top'] + s[1]:.0f}\n    {v}", flush=True)
            out[f"{kind} {ms:.0e}"] = {"top": c0["top"], "tan b": c0["tan b"], "band": [c0["top"] + i for i in w], "band, small threshold": [c0["top"] + i for i in s], "shifts": v}
    save(f"band {ms:.0e}", out)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = np.array([0.4, 0.5, 0.6, 0.7, 0.85, 1.0, 1.2, R2, 1.7, 2.0])
    A = [(fall(c, 1e4, down=c) or {"top": np.nan})["top"] for c in x]
    B = [fall(c, 1e6, share_from_higgs(c, 1e6)[0])["top"] for c in x]
    C = [brentq(lambda m, c=c: np.nan_to_num((lambda q: q[3] - c * common(q))(low(m)(np.log(5e17))), nan=9.0), 60, 300, xtol=0.05) for c in x]
    save("plot", {"x": list(x), "A 1e4": A, "B 1e6": B, "C": C})
    f, a = plt.subplots(figsize=(8.4, 5.2), dpi=150)
    a.axhspan(MT - 1.5, MT + 1.5, color="0.85", lw=0, label="medido: 172,6 GeV (franja de ±1,5)")
    for y, col, mk, s in ((C, "#b5482a", "s", "sin supercompañeras, un Higgs"), (B, "#2b6cb0", "o", "bottom más tarde, supercompañeras en 10⁶ GeV"), (A, "#2f855a", "^", "top y bottom iguales, supercompañeras en 10⁴ GeV")):
        a.plot(x, y, color=col, marker=mk, lw=2, ms=6, label=s)
    a.axvline(R2, color="0.35", ls="--", lw=1.2)
    a.annotate("la regla: √2 veces", (R2, 118), xytext=(6, 0), textcoords="offset points", color="0.25")
    a.set_xlabel("acoplo inicial del top en la cuerda, en unidades de nuestra fuerza g")
    a.set_ylabel("masa del top que sale (GeV)")
    a.set_ylim(110, 235)
    a.grid(alpha=0.25)
    a.legend(loc="upper left", frameon=False)
    a.spines[["top", "right"]].set_visible(False)
    f.tight_layout()
    f.savefig(ROOT / "progress/build-topbottom.png")


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True)
    globals()[sys.argv[1]](*sys.argv[2:])
