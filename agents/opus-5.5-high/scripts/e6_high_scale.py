"""Model S5c with superpartners and exotics at the same high scale m_S: the three forces, m_h, m_t.

Below m_S only the Standard Model (two loops: gauge, y_t, quartic lambda), with the values at M_t of
arXiv:1307.3536, eqs. (55)-(60). Above m_S the MSSM plus two octets, two weak triplets and the
(3, 2)_{5/6} pair (two loops: gauge and y_t). A particle of mass M_k near m_S enters by the one-loop
logarithm Db_k ln(m_S / M_k) / 2 pi. Heterotic condition: 1/alpha_a = k_a / k_2 / alpha at
M_s = 5.27e17 GeV g_st, g_st^2 = 2 g^2. Quartic: V = lambda |H|^4, lambda(m_S) = (g_2^2 + 3/5 g_1^2)
/ 8 cos^2(2 beta) + stop mixing (1108.6077, eq. 7).
`gap`       d12 = 1/alpha_1 - 1/alpha_2 and d32 = 1/alpha_3 - 1/alpha_2 at M_s for a given m_S.
`solve`     m_S from d12 = 0; what is left is alpha_3(M_Z).
`scan`      independent factors in [1/3, 3] on every mass: how many draws unify.
`higgs`     tan(beta) needed at m_S; tan(beta) from equal Higgs masses at M_s; m_h predicted.
`top`       |s s'| needed for m_t; m_t predicted with the vevs of V.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [--save]
"""

import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from e6_charm_running import HIGGS, OCT, SMF, TRI, XY, hidden, susy
from e6_charm_running import SM as SMB
from e6_high_scale_vacuum import split
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_high_scale.json"
MT, MH, A3, VEV = 172.6, 125.2, .118, 174.1
C5, SS = 1.983, .05066                                               # R6121; alpha' |s s'| in V
L = 1 / (16 * np.pi**2)
# one-loop contributions (b_1, b_2, b_3) of what is added at m_S
PART = {"gluino": [0, 0, 2], "wino": [0, 4 / 3, 0], "higgsino": [2 / 5, 2 / 3, 0],
        "squarks, sleptons": [2, 2, 2], "second doublet": [1 / 10, 1 / 6, 0],
        "octet 1": [0, 0, 3], "octet 2": [0, 0, 3], "triplet 1": [0, 2, 0], "triplet 2": [0, 2, 0],
        "(3,2) pair": [5, 3, 2]}
PART = {k: np.array(v, float) for k, v in PART.items()}
EXOTIC = [OCT, OCT, TRI, TRI, XY]
FULL = susy([*SMF, *HIGGS, *EXOTIC])
assert np.allclose(sum(PART.values()) + SMB[0], FULL[0])


# ------------------------------------------------------------------ Standard Model
def sm_rhs(t, z):
    g1, g2, g3, y, lam = z
    a, b, c = g1 * g1, g2 * g2, g3 * g3                               # a = 5/3 g'^2
    gp, y2 = .6 * a, y * y
    gg = np.array([a, b, c])
    dg = z[:3] * (SMB[0] * L * gg + gg * (SMB[1] @ gg - np.array([1.7, 1.5, 2]) * y2) * L * L)
    dy = y * L * (4.5 * y2 - 8 * c - 9 / 4 * b - 17 / 12 * gp) + y * L * L * (
        -12 * y2 * y2 + y2 * (131 / 16 * gp + 225 / 16 * b + 36 * c - 12 * lam) + 6 * lam**2
        + 1187 / 216 * gp**2 - .75 * b * gp + 19 / 9 * gp * c - 23 / 4 * b * b + 9 * b * c
        - 108 * c * c)
    dl = L * (24 * lam**2 - 6 * y2**2 + 3 / 8 * (2 * b * b + (b + gp) ** 2)
              + lam * (12 * y2 - 9 * b - 3 * gp)) + L * L * (
        -312 * lam**3 - 144 * lam**2 * y2 + 36 * lam**2 * (3 * b + gp) - 3 * lam * y2**2
        + lam * y2 * (80 * c + 45 / 2 * b + 85 / 6 * gp)
        + lam * (-73 / 8 * b * b + 39 / 4 * b * gp + 629 / 24 * gp**2)
        + 30 * y2**3 - 32 * y2**2 * c - 8 / 3 * y2**2 * gp
        + y2 * (-9 / 4 * b * b + 21 / 2 * b * gp - 19 / 4 * gp**2)
        + 305 / 16 * b**3 - 289 / 48 * b * b * gp - 559 / 48 * b * gp**2 - 379 / 48 * gp**3)
    return [*dg, dy, dl]


@lru_cache(4000)
def standard(mt=MT, mh=MH, a3=A3):
    d, s = mt - 173.34, (a3 - .1184) / .0007
    z = [np.sqrt(5 / 3) * (.35830 + .00011 * d), .64779 + .00004 * d,
         1.1666 + .00314 * s - .00046 * d, .93690 + .00556 * d - .00042 * s,
         .12604 + .00206 * (mh - 125.15) - .00004 * d]
    return solve_ivp(sm_rhs, (np.log(mt), np.log(1.3e19)), z, rtol=1e-9, atol=1e-11,
                     dense_output=True).sol


# ------------------------------------------------------------------ above m_S
CAS = {"Q": (1 / 60, 3 / 4, 4 / 3), "u": (4 / 15, 0, 4 / 3), "H": (3 / 20, 3 / 4, 0)}
CAS = {k: np.array(v) for k, v in CAS.items()}


def high_rhs(t, z, loops=2):
    a, y2 = 1 / z[:3], z[3]**2
    g = 4 * np.pi * a
    b, bb = FULL
    top = np.array([26 / 5, 6, 4])
    da = -b / (2 * np.pi) - (loops > 1) * (bb @ a / (8 * np.pi**2) - top * y2 / (32 * np.pi**3))
    s = sum(CAS.values())
    dy = 6 * y2 - 2 * s @ g
    if loops > 1:
        dy += L * (-22 * y2 * y2 + y2 * (16 * g[2] + 6 * g[1] + 6 / 5 * g[0])
                   + sum(2 * (c * g) @ (b * g) + 4 * (c @ g) ** 2 for c in CAS.values()))
    return np.r_[da, z[3] * L * dy]


def content(factors):
    """Shift of 1/alpha at m_S from masses factors[k] m_S."""
    return sum((PART[k] * np.log(f) for k, f in factors.items()), np.zeros(3)) / (2 * np.pi)


def run(ms, tanb=1.2, factors=None, loops=2, mt=MT, a3=A3, shift=0.):
    """(g_st, M_s, d12, d32, y_t(M_s)) or None if the coupling is strong below M_s."""
    z = standard(mt, MH, a3)(np.log(ms))
    start = np.r_[4 * np.pi / z[:3]**2 + content(factors or {}) + shift,
                  z[3] / np.sin(np.arctan(tanb))]

    def hit(t, z, *_):
        return t - np.log(5.27e17 * np.sqrt(8 * np.pi / max(z[1], .1)))

    def strong(t, z, *_):
        return z[:3].min() - 1.5
    hit.terminal = strong.terminal = True
    s = solve_ivp(high_rhs, (np.log(ms), np.log(3e18)), start, args=(loops,), rtol=1e-8, atol=1e-9,
                  events=(hit, strong))
    if not s.t_events[0].size:
        return None
    a = s.y_events[0][0]
    return {"m_S": ms, "g_st": np.sqrt(8 * np.pi / a[1]), "M_s": np.exp(s.t_events[0][0]),
            "d12": a[0] - a[1], "d32": a[2] - a[1], "1/alpha_2": a[1], "y_t(M_s)": a[3]}


def solve(factors=None, loops=2, lo=1e6, hi=3e16, tanb=1.2, n=24, shift=0.):
    """m_S with d12 = 0, and alpha_3(M_Z) if d32 were zero too (linear). d12 falls with m_S, so
    search downwards from hi; below some m_S the couplings are strong before M_s (None)."""
    def f(x):
        r = run(np.exp(x), tanb, factors, loops, shift=shift)
        return None if r is None else r["d12"]
    up = None
    for x in np.linspace(np.log(hi), np.log(lo), n):
        v = f(x)
        if v is None and up is not None:                              # the edge of strong coupling
            low, high = x, up
            for _ in range(14):
                mid = (low + high) / 2
                v = f(mid)
                if v is not None and v > 0:
                    x = mid
                    break
                low, high = (mid, high) if v is None else (low, mid)
            else:
                return None
        if v is not None and v > 0:
            if up is None:
                return None
            r = run(np.exp(brentq(f, x, up, xtol=1e-3)), tanb, factors, loops, shift=shift)
            return r | {"alpha_3 predicted": 1 / (1 / A3 - r["d32"])}
        if v is not None:
            up = x
    return None


def running_masses(ms):
    """Growth of the masses of octets, triplets and the pair from M_s to m_S (one loop), relative
    to their geometric mean: equal masses at M_s are not equal at m_S."""
    r = run(ms)
    low = 4 * np.pi / standard()(np.log(ms))[:3] ** 2
    grow = 2 / FULL[0] * np.log(low / r["1/alpha_2"])                 # int alpha dt / pi
    cas = np.array([[0, 0, 3], [0, 2, 0], [5 / 12, 3 / 4, 4 / 3]])
    x = np.exp(cas @ grow)
    return x / np.exp(np.log(x) @ [2 / 5, 2 / 5, 1 / 5])


# ------------------------------------------------------------------ Higgs and top
def higgs(ms, mt=MT, a3=A3):
    """cos^2(2 beta) and tan(beta) that match lambda(m_S), without and with maximal stop mixing."""
    z = standard(mt, MH, a3)(np.log(ms))
    d = (z[1]**2 + .6 * z[0]**2) / 8
    out = {"lambda": z[4], "D-term": d}
    for name, x in (("no mixing", 0.), ("maximal mixing", 9 * L * z[3]**4)):
        c = (z[4] - x) / d
        out[name] = [c, float(np.sqrt((1 + np.sqrt(c)) / (1 - np.sqrt(c)))) if 0 <= c < 1 else None]
    return out


def tan_beta(ms, r, m0=1., gaugino=0., mu=0., a0=0.):
    """tan^2(beta) = (m_Hd^2 + mu^2) / (m_Hu^2 + mu^2) at m_S from equal soft masses at M_s:
    one loop, y_t and gluino, wino terms with the couplings frozen at their mean."""
    n = 400
    dt = np.log(ms / r["M_s"]) / n
    y0, y1 = r["y_t(M_s)"], standard()(np.log(ms))[3] * 1.3
    a1 = np.array([4 * np.pi / x**2 for x in standard()(np.log(ms))[:3]])
    q = u = hu = hd = m0**2
    at = a0
    for i in range(n):
        x = i / n
        g = 4 * np.pi / (r["1/alpha_2"] * (1 - x) + a1 * x)
        m = gaugino * g / (r["g_st"]**2 / 2)
        y2 = (y0 * (1 - x) + y1 * x) ** 2
        s = 2 * y2 * (q + u + hu + at**2)
        gq, gu, gh = (8 * CAS[k] @ (g * m * m) for k in "QuH")
        at += dt * L * (12 * y2 * at + 4 * sum(CAS.values()) @ (g * m))
        q, u, hu, hd = (q + dt * L * (s - gq), u + dt * L * (2 * s - gu),
                        hu + dt * L * (3 * s - gh), hd - dt * L * gh)
    t = (hd + mu**2) / (hu + mu**2)
    return np.sqrt(t) if t > 0 else np.nan


def higgs_mass(ms, tanb, mixing=0., mt=MT):
    """m_h from the boundary condition at m_S."""
    def f(mh):
        z = standard(mt, mh)(np.log(ms))
        c = ((tanb**2 - 1) / (tanb**2 + 1)) ** 2
        return z[4] - (z[1]**2 + .6 * z[0]**2) / 8 * c - mixing * 9 * L * z[3]**4
    return brentq(f, 100., 170., xtol=1e-3)


def top_mass(ms, tanb, ss=SS, factors=None, shift=0.):
    """Pole mass of the top if y_t(M_s) = C5 g_st^3 alpha' |s s'|."""
    def f(mt):
        r = run(ms, tanb, factors, mt=mt, shift=shift)
        return r["y_t(M_s)"] - C5 * r["g_st"]**3 * ss
    lo = 60.
    return brentq(f, lo, 200., xtol=1e-2) if f(lo) * f(200.) < 0 else None


def judge(r, factors=None, shift=0.):
    """Higgs and top for one solution of the gauge couplings."""
    ms, h = r["m_S"], higgs(r["m_S"])
    out = {"higgs": h}
    tb = h["no mixing"][1] or 1.
    r = run(ms, tb, factors, shift=shift)
    need = r["y_t(M_s)"] / C5 / r["g_st"]**3
    natural = [tan_beta(ms, r, gaugino=x, mu=m, a0=a) for x, m, a in (
        (0, 0, 0), (0, 1, 0), (1, 0, 0), (1, 1, 0), (1, 1, -1))]
    ok = [x for x in natural if x == x]
    out |= {"g_st": r["g_st"], "M_s": r["M_s"], "tan beta used": tb, "y_t(M_s) for 172.6":
            r["y_t(M_s)"], "alpha' |s s'| needed": need, "over V": need / SS,
            "tan beta, equal Higgs masses at M_s": natural,
            "m_h for them: no mixing, maximal": [[higgs_mass(ms, x, y) for y in (0, 1)]
                                                 for x in (min(ok), max(ok))],
            "m_t with the vevs of V": top_mass(ms, tb, SS, factors, shift)}
    return out


def consequences(ms, unit=1.65):
    """Order-of-magnitude numbers, all heuristic. Years, GeV."""
    r = run(ms)
    ms_s = r["M_s"] if r else 8.7e17
    al = (r["g_st"] if r else unit) ** 2 / 8 / np.pi
    # dimension 6: 0601023 quotes 1e35 yr at 2e16 GeV, alpha_H = .01 GeV^3; scaled as (M / g)^4
    six = 1e35 * (ms_s / 2e16) ** 4 * (.04 / al) ** 2
    # dimension 5: kappa / M times a loop alpha / 4 pi / m_S against the amplitude of 5e33 yr
    limit = 4 * np.pi * .04 / (2e16) ** 2 * np.sqrt(1e35 / 5e33)
    reach = limit * 4 * np.pi / .04 * ms * (r["g_st"] if r else unit) * 1.22e18
    vev = VEV**2 / 2 / 1.5
    return {"tuning (100 GeV / m_S)^2": (100 / ms) ** 2, "p -> e pi, dimension 6 (yr)": six,
            "largest kappa of QQQL allowed": reach,
            "largest |lambda' lambda''| (barrier 2e-27 at 100 GeV)": 2e-27 * (ms / 100) ** 2,
            "m_nu for y = 1, .1, .01 and M_N = m_S (eV)":
            [y * y * 2 * vev / ms * 1e9 for y in (1, .1, .01)],
            "hidden SU(3)": hidden(r["g_st"], ms_s) if r else None,
            "sneutrino-Higgsino mixing for .05 eV": float(np.sqrt(.05e-9 * ms / 80**2))}


def condensate(factors, shift=0.):
    """m_S equal to the gravitino mass of the hidden SU(3) with its massless pair, for sqrt(qq) =
    0.2 and 1 / sqrt(alpha'): m_S, g_st, d12, d32, tan(beta) for m_h, m_t with the vevs of V."""
    out = []
    for i in (0, 1):
        def gap(x, i=i):
            r = run(np.exp(x), 1.4, factors, shift=shift)
            return 30. if r is None else np.log(hidden(r["g_st"], r["M_s"])[
                "m_3/2, massless pair with sqrt(qq) = 0.2 and 1 / sqrt(alpha')"][i]) - x
        r = run(np.exp(brentq(gap, np.log(1e8), np.log(1e15))), 1.4, factors, shift=shift)
        tb = higgs(r["m_S"])["no mixing"][1]
        out.append([*(r[k] for k in ("m_S", "g_st", "d12", "d32")), tb,
                    top_mass(r["m_S"], tb, SS, factors, shift)])
    return out


def scan(n=300, width=3., seed=7):
    rng, rows = np.random.default_rng(seed), []
    for _ in range(n):
        f = dict(zip(PART, np.exp(rng.uniform(-1, 1, len(PART)) * np.log(width)), strict=True))
        r = solve(f, lo=1e7, hi=1e14, n=8)
        rows.append((r["m_S"], r["alpha_3 predicted"], r["g_st"], *f.values()) if r else None)
    return rows


def main(save):
    z = standard(173.34, 125.15, .1184)(np.log(1.2209e19))
    out = {"check at M_Planck (g1, g2, g3, y_t, lambda)": {
        "here": z.tolist(), "1307.3536 eq. (61)": [.6154, .5055, .4873, .3825, -.0143]}}
    zero = [np.exp(brentq(lambda t, m=m, a=a: standard(m, MH, a)(t)[4], np.log(1e7), np.log(1e18)))
            for m, a in ((172.6, .118), (172.0, .119), (173.2, .117))]
    out["lambda = 0 at (m_t, alpha_3) = (172.6, .118), (172.0, .119), (173.2, .117)"] = zero
    out["mismatch at M_s, everything at m_S"] = {
        f"{m:.0e}": [r and [r["d12"], r["d32"], r["g_st"]] for r in (run(m, loops=1), run(m))]
        for m in (1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14)}
    ex = ["octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair"]
    grow = running_masses(1e10)
    rg = dict(zip(ex, grow[[0, 0, 1, 1, 2]], strict=True))
    out["masses run from equal ones at M_s: octet, triplet, pair"] = grow.tolist()
    ino = {"gluino": 1.4, "wino": .9}
    cases = {"one mass": {}, "exotics 1/3 m_S": dict.fromkeys(ex, 1 / 3),
             "exotics 3 m_S": dict.fromkeys(ex, 3.), "exotics equal at M_s": rg,
             "exotics equal at M_s, x 3": {k: 3 * v for k, v in rg.items()},
             "exotics and gauginos equal at M_s": rg | ino,
             "best corner: triplets 1/3, octets and pair 3": dict(zip(ex, (3, 3, 1 / 3, 1 / 3, 3),
                                                                      strict=True))}
    for k, f in cases.items():
        rows = [solve(f, n) for n in (1, 2)]
        out[k] = {"1 loop": rows[0], "2 loops": rows[1]}
        if rows[1] and rows[1]["m_S"] < 1e13:
            out[k]["judge"] = judge(rows[1], f)
        print(k, json.dumps(out[k], default=float), flush=True)
    for x in (.1, .01, 1e-3):
        f = dict.fromkeys(("gluino", "wino", "higgsino"), x)
        r = solve(f)
        out[f"gauginos and higgsinos at {x:g} m_S"] = r and r | {"tan beta": higgs(r["m_S"])}
    vac = json.loads((DATA.parent / "e6_high_scale_vacuum.json").read_text())
    rng = np.random.default_rng(1)
    for t in (.25, .35, .45):
        rows = []
        for _ in range(40):
            sh = split(vac, t, 1.75, 9.2e17, rng)[2]
            r = solve(rg, lo=1e7, hi=1e14, n=8, shift=sh)
            rows.append([*sh, *((r["m_S"], r["g_st"], r["alpha_3 predicted"], top_mass(
                r["m_S"], higgs(r["m_S"])["no mixing"][1], SS, rg, sh) or np.nan) if r else
                [np.nan] * 4)])
        out[f"with the D-d^c and H_u-L pairs of V, t = {t}"] = {
            "solved": int(np.isfinite(np.array(rows)[:, 3]).sum()), "of": 40,
            "median shift of 1/alpha (1, 2, 3), m_S, g_st, alpha_3, m_t with V":
            np.nanmedian(np.array(rows), 0).tolist(), "spread of alpha_3 (16, 84 %)":
            np.nanquantile(np.array(rows)[:, 5], (.16, .84)).tolist()}
    out["m_S = gravitino mass of the condensate: m_S, g_st, d12, d32, tan beta, m_t; "
        "without and with the pairs of V"] = [
        condensate(rg), condensate(rg, -2.2)]
    out["consequences"] = {f"{m:.0e}": consequences(m) for m in (1e9, 1e10, 1e12)}
    rows = scan()
    good = [r for r in rows if r]
    a = np.array(good)
    hit = (abs(a[:, 1] - A3) < .002)
    out["scan, factors 1/3 to 3"] = {
        "draws": len(rows), "alpha_1 = alpha_2 somewhere in 1e7-1e14": len(good),
        "m_S: 5, 50, 95 %": np.quantile(a[:, 0], (.05, .5, .95)).tolist(),
        "alpha_3: 5, 50, 95 %": np.quantile(a[:, 1], (.05, .5, .95)).tolist(),
        "alpha_3 within .002": int(hit.sum()), "within .01": int((abs(a[:, 1] - A3) < .01).sum()),
        "m_S of the ones within .002": sorted(a[hit, 0].tolist()),
        "mean log factor of those": dict(zip(PART, np.log(a[hit, 3:]).mean(0).tolist(),
                                             strict=True)) if hit.any() else None}
    out = json.loads(json.dumps(out, default=float), parse_float=lambda x: float(f"{float(x):.4g}"))
    print(json.dumps(out, indent=1))
    if save:
        DATA.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
