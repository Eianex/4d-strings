"""S5c with the light content of the vacua V20, V18 and V12: three forces, gravitino mass.

Light at m_S besides the content of e6_high_scale.py (vacuum V): n pairs D + D^c and n pairs H_u + L
without a supersymmetric mass, n = 4 (V20), 5 (V18), 6 (V12, e6_v18_family.py). Two loops, no
Yukawa of the new fields. d12, d32 = 1/alpha_1 - 1/alpha_2 and 1/alpha_3 - 1/alpha_2 at M_s; the
string thresholds must give the same numbers, delta_12 and delta_32 (e6_thresholds_s5c.py).
`edge`       lowest m_S without a strong coupling (some 1/alpha < 1.5) below M_s.
`crossing`   m_S and area where the two curves (d12, d32)(m_S) and (delta_12, delta_32)(A) meet.
`gravitino`  hidden SU(3), one massless flavour: W = 2 (Lambda^8 / q qbar)^(1/2), level 1,
             1/alpha_h = 1/(2 alpha_2) + (Delta_h - Delta_w/2)/4 pi; m_3/2 = W / M_P^2.
Run: python FILE table TORUS.pkl     thresholds along the eleven classes of large tori (30 minutes);
             TORUS.pkl is the object Torus of e6_large_torus_s5c.py with model = lat.vh = None
     python FILE [--save]            the rest, from data/e6_v18_forces.json (5 minutes)
"""

import json
import math
import sys
from pathlib import Path

import e6_high_scale as hs
import numpy as np
from e6_charm_running import HIGGS, OCT, SMF, TRI, XY, susy
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_v18_forces.json"
D_PAIR, L_PAIR = [(1, -2, 1, 3), (1, 2, 1, 3)], [(1, 3, 2, 1), (1, -3, 2, 1)]
MP = 2.435e18
KEY = "classes of large tori: A, delta_12, delta_32, Delta_h, Delta_w"
EX = ["octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair"]
NAMES = {0: "V (0 pairs)", 4: "V20 (4 pairs)", 5: "V18 (5 pairs)", 6: "V12 (6 pairs)"}
for j in range(6):
    hs.PART |= {f"D{j}": np.array([4 / 15, 0, 2 / 3]), f"L{j}": np.array([2 / 5, 2 / 3, 0]),
                f"sD{j}": np.array([2 / 15, 0, 1 / 3]), f"sL{j}": np.array([1 / 5, 1 / 3, 0])}


def content(n):
    hs.FULL = susy([*SMF, *HIGGS, OCT, OCT, TRI, TRI, XY, *D_PAIR * n, *L_PAIR * n])


def point(x, fac=None):
    return hs.run(math.exp(x), 1.3, fac)


def edge(fac=None, lo=1e7, hi=1e15):
    a, b = math.log(lo), math.log(hi)
    while b - a > 1e-3:
        x = (a + b) / 2
        a, b = (x, b) if point(x, fac) is None else (a, x)
    return b


def solve(d12, d32, fac=None):
    """m_S from alpha_1 = alpha_2, then alpha_3(M_Z); None if no weak coupling does it."""
    e = edge(fac)

    def f(x):
        return point(x, fac)["d12"] - d12
    if f(e) < 0 or f(math.log(1e16)) > 0:
        return None
    r = point(brentq(f, e, math.log(1e16), xtol=1e-3), fac)
    return {"m_S": r["m_S"], "g_st": r["g_st"], "alpha_3(M_Z)": 1 / (1 / .118 - r["d32"] + d32)}


def curve(fac=None, n=36):
    xs = np.linspace(edge(fac) + 1e-2, math.log(1e15), n)
    r = [point(x, fac) for x in xs]
    return xs, np.array([[a["d12"], a["d32"], a["g_st"], a["M_s"]] for a in r])


def crossing(xs, c, table):
    """[(class, A, m_S, g_st)] where thresholds and running agree, and per class the smallest
    miss of 1/alpha_3 when m_S is fixed by 1/alpha_1 = 1/alpha_2."""
    f = CubicSpline(-c[:, 0], np.c_[c[:, 1], xs, c[:, 2]])          # d12 falls with m_S
    meet, miss = [], {}
    for key, rows in table.items():
        a = np.array(rows)
        s = CubicSpline(np.log(a[:, 0]), a[:, 1:3])
        u = np.linspace(*np.log(a[[0, -1], 0]), 400)
        d = s(u)
        ok = (-d[:, 0] > -c[0, 0]) & (-d[:, 0] < -c[-1, 0])
        if not ok.any():
            miss[key] = None
            continue
        g = np.where(ok, f(-d[:, 0])[:, 0] - d[:, 1], np.nan)
        i = np.nanargmin(abs(g))
        miss[key] = [round(math.exp(u[i]), 1), float(g[i])]
        for i in np.flatnonzero(g[1:] * g[:-1] < 0):
            v = f(-d[i, 0])
            meet.append([key, math.exp(u[i]), math.exp(v[1]), float(v[2])])
    return meet, miss


def lam(alpha2, ms, dh, dw, b=8):
    """Scale of the hidden SU(3); dh, dw: Delta/k of the theta^2 sector (hidden, weak)."""
    inv = alpha2 / 2 + ((-4.2734 - 4.1819 + dh) - (-3.2538 - 3.6378 + dw)) / 4 / math.pi
    return ms * math.exp(-2 * math.pi * inv / b), inv


def gravitino(x, dh, dw, quark=1., fac=None):
    """m_3/2 with one massless flavour, <q> = quark / sqrt(alpha')."""
    r = point(x, fac)
    if r is None:
        return None
    s, inv = lam(r["1/alpha_2"], r["M_s"], dh, dw)
    w = 2 * s**4 / (quark * r["g_st"] * MP / 2)
    return {"m_S": r["m_S"], "g_st": r["g_st"], "1/alpha_h": inv, "Lambda": s, "m_3/2": w / MP**2,
            "d12": r["d12"], "d32": r["d32"]}


def balance(dh, dw, ratio=1., quark=1., fac=None):
    """m_S = ratio x m_3/2."""
    def f(x):
        g = gravitino(x, dh, dw, quark, fac)
        return math.log(ratio * g["m_3/2"] / g["m_S"])
    a, b = edge(fac) + 1e-3, math.log(1e15)
    if f(a) < 0 or f(b) > 0:
        return None
    return gravitino(brentq(f, a, b, xtol=1e-3), dh, dw, quark, fac)


def draw(rng, n, ms=3e11):
    """Masses in units of m_S: gauginos, scalars, Higgsino, octets, triplets and the (3,2) pair
    1/3 to 3; one D and one L pair with a Kahler term without vevs, the rest with two vevs. The
    last pair of V18 and V12 also has a W mass with 12 vevs."""
    def u(a, b, size=None):
        return np.exp(rng.uniform(math.log(a), math.log(b), size))
    f = dict(zip([k for k in hs.PART if k[0] not in "DL" and k[:2] not in ("sD", "sL")],
                 u(1 / 3, 3, 10), strict=True))
    t = u(.25, .45)
    for k in "DL":
        m = np.r_[u(1 / 3, 3), t**2 * u(1 / 2, 4, n - 1)]
        if n > 4:
            m[-1] = max(m[-1], t**12 * u(1 / 2, 2) * 2.4e18 / ms)
        for i, x in enumerate(m):
            f[f"{k}{i}"], f[f"s{k}{i}"] = x, math.hypot(x, u(1 / 3, 3))
    return f


def table(path):
    import pickle

    t = pickle.loads(Path(path).read_bytes())
    seen, out = {}, {}
    for b, c, z in sorted(t.planes, key=lambda x: x[1]):
        seen.setdefault((tuple((np.round(b[1:], 2) + 0.).tolist()), round(c, 2)), z)
    for k, z in seen.items():
        rows = out[f"{list(k[0])}, {k[1]}"] = []
        for a in (2, 4, 6, 9, 13, 18, 25, 32, 40, 50):
            d, _, x, h = t.thresholds(t.cusp(z, a))
            rows.append([a, *map(float, d), float(h), float(h - x[-1] + x[1])])
        print(k, rows, flush=True)
        old = json.loads(DATA.read_text()) if DATA.exists() else {}
        DATA.write_text(json.dumps(old | {
            KEY: out}, indent=1) + "\n")


def main(save):
    tab = json.loads(DATA.read_text())[KEY]
    out = {}
    good = json.loads((DATA.parent / "e6_large_torus_s5c.json").read_text())[
        "(-0.4x, -x), points with l = 0"]
    grow = dict(zip(EX, hs.running_masses(1e10)[[0, 0, 1, 1, 2]], strict=True))
    for n, name in NAMES.items():
        content(n)
        row = out[name] = {"b above m_S": hs.FULL[0].tolist()}
        r = point(edge())
        row["edge of weak coupling"] = {k: r[k] for k in ("m_S", "g_st", "d12", "d32")}
        row["fit of R6137-R6139 (A, one mass / exotics equal at M_s)"] = [
            [x["A"], solve(*x["delta"]), solve(*x["delta"], grow)] for x in good]
        xs, c = curve()
        meet, miss = crossing(xs, c, tab)
        row["class, A, m_S, g_st where the three forces meet"] = meet
        row["per class: A, closest 1/alpha_3 miss"] = miss
        row["d12, d32 at m_S"] = {f"{m:.0e}": (lambda r: r and [r["d12"], r["d32"], r["g_st"]])(
            hs.run(m, 1.3)) for m in (1e9, 1e10, 1e11, 3e11, 1e12, 1e13)}
    key = next(k for k in tab if k.startswith("[6.0, 3.6"))
    a = np.array(tab[key])
    s = CubicSpline(np.log(a[:, 0]), a[:, 1:])
    d25 = s(math.log(25.))
    out["(-0.4x, -x) at A = 25: delta_12, delta_32, Delta_h, Delta_w"] = d25.tolist()
    for n in (0, 4, 5, 6):
        content(n)
        rows = out[NAMES[n]]["m_S = ratio x m_3/2 at A = 25: ratio, <q> sqrt(alpha')"] = []
        for ratio, q in ((1, 1), (1, .3), (.1, 1), (10, 1)):
            g = balance(d25[2], d25[3], ratio, q)
            rows.append([ratio, q, g and g | {"miss of 1/alpha_1, 1/alpha_3": [
                g["d12"] - d25[0], g["d32"] - d25[1]]}])
        out[NAMES[n]]["same at the rational point"] = balance(-.1383 - .89694, -.1383 + .59814)
    # masses of the leftovers
    rng = np.random.default_rng(3)
    for n in (4, 5, 6):
        content(n)
        rows, count = [], 0
        for _ in range(60):
            f = draw(rng, n)
            r = point(edge(f) + 1e-3, f)
            fit = solve(*good[1]["delta"], f)
            meet = crossing(*curve(f, 14), tab)[0]
            count += bool(meet)
            rows.append([r["m_S"], r["d12"], r["d32"], bool(fit), *(meet[0][:3] if meet else ())])
        a = np.array([x[:4] for x in rows], float)
        out[NAMES[n]]["60 draws of the masses"] = {
            "edge m_S, d12, d32: 16, 50, 84 %": np.quantile(a[:, :3], (.16, .5, .84), 0).tolist(),
            "draws where A = 25 keeps weak coupling": int(a[:, 3].sum()),
            "draws where some class and area fit": count,
            "those": [x[4:] for x in rows if len(x) > 4]}
    # how heavy must the pairs be for the fit of A = 25
    content(5)
    out["V18: common mass of the 5 pairs / m_S, and the fit at A = 25"] = [
        [f, solve(*good[1]["delta"], dict.fromkeys(
            [f"{a}{i}" for a in ("D", "L", "sD", "sL") for i in range(5)], f) | grow)]
        for f in (1, 10, 100, 1e3, 1e4, 1e5)]
    out = json.loads(json.dumps(out, default=float), parse_float=lambda x: float(f"{float(x):.4g}"))
    print(json.dumps(out, indent=1))
    if save:
        DATA.write_text(json.dumps(json.loads(DATA.read_text()) | out, indent=1) + "\n")


if __name__ == "__main__":
    if sys.argv[1:2] == ["table"]:
        table(sys.argv[2])
    else:
        main("--save" in sys.argv)
