# ruff: noqa: E501
r"""J1 at stored vacua with every pair massive and ranks 3, 3, 3, against the value that the measured couplings ask (task relations).

M1 = 551D40AD725A (R7326, no broken charged root) with the program of a2cubed_filters_walk.py, and B565D9970A05 with relations_point.py.  At p = m_S <= mu and with the Yukawas of the model itself,
    asked J1 = 9 ln(L/m_S) + ln(det Ye/det Yd) - pi (1/alpha_em - 8/(3 alpha_3)) - ln g2^2 + 4 ln g3^2 ;      (asked - found)/pi = miss of 1/alpha_em - 8/(3 alpha_3) at the string scale.
Last: how much of the asked value one light pair at m_S gives, and the smallest total logarithm of heavy pairs that completes the two conditions.
Run: python FILE T23.pkl OUT.json
"""

import json
import sys
from math import log, pi

import numpy as np
from relations_rg import low
from scipy.optimize import linprog

LAM = 1.22e18 * 1.1                                                          # 1/sqrt(alpha') in GeV with g_st = 1.1
SCALES = (3e3, 1e6, 1e9, 3e10, 1e12)


def left(ms):
    a, _ = low(ms)
    g = 4 * pi / a
    return pi * (5 / 3 * a[0] + a[1] - 8 / 3 * a[2]) + log(g[1]) - 4 * log(g[2]), 2 * pi * (a[1] - a[2]) + 2 * log(g[1]) - 3 * log(g[2])


def asked(x, ms):
    return 9 * log(LAM / ms) + x["det Ye"] - x["det Yd"] - left(ms)[0]


def m1():
    import a2cubed_filters_all as al
    import a2cubed_filters_protect as pr
    import a2cubed_filters_walk as wa
    from vacua_recheck import DATA

    r0 = json.loads((DATA / "a2cubed_filters_walks2.json").read_text())["551D40AD725A matter parity 39 K6 s1"]
    c = pr.Vac(r0["key"]).c
    chi, h, el = next(z for z in al.characters(c, 2) if z[0].tolist() == r0["chi"] and al.TYPE.get((2, *z[1:])) == r0["symmetry"])
    m = wa.Model(r0["key"], 2, chi, h, el, 6, r0["KM"], r0["seed"], 1e16)
    con = m.v.ru
    keys = [list(m.even[i][0]) for i in range(m.N)]
    m.on = [keys.index(k) for k in r0["on"]]
    m.n = len(m.on)
    m.table(con, {con.neutral[a]: n for n, (a, _) in enumerate(m.even)}, r0["KM"])
    y, rows = np.array(r0["v"]).T.ravel(), []
    s = lambda z: float(np.log(np.maximum(np.abs(np.ravel(z)), 1e-300)).sum())  # noqa: E731
    for seed in range(100, 130):
        a, yk = m.numbers(y, m.draw(seed))
        f = {k: s(v) for k, v in a.items() if k != "mu"}
        x = {"mu": s(a["mu"][0]), "det Yu": s(yk["up"]), "det Yd": s(yk["down"]), "det Ye": s(yk["lepton"])} | f
        x["ln J1"] = x["mu"] + x["det Ye"] - x["det Yd"] + sum(w * f[k] for k, w in (("H L", 1), ("eb e", 1), ("W3 W3", 1), ("db d", -1), ("Qb Q", -1), ("octet octet", -4)))
        x["number of pairs"] = {k: int(np.size(v)) for k, v in a.items() if k != "mu"}
        rows.append(x)
    return rows


def b565(path):
    import relations_point as rp

    d, m, p = rp.bz.setup(path, 8)
    r = json.loads((rp.bz.ru.DATA / "b565_vacua.json").read_text())["B565D9970A05 class 23, seed 1, degree 8"]
    v, rows = np.array([complex(*z) for z in r["v"]]), []
    for seed in range(100, 130):
        p.draw(np.random.default_rng(seed))
        x = rp.logs(p, v)
        x["ln J1"], x["ln J2"] = rp.j(x)
        rows.append(x)
    return rows


def light(ms=3e3, lam=1.3e18):
    """What the two conditions need from the pairs: sum c_p l_p = need1, sum a_p l_p = need2 with l_p = ln(L/M_p) >= 0 (one-loop form, mu and m_S together, logarithms of g left in)."""
    l1, l2 = left(ms)
    x = log(lam / ms)
    need = np.array([l1 - 10 * x, l2 - 4 * x])                               # pi D = 10 x + sum c l;  2 pi B = 4 x + sum a l
    w = {"Q": (-1, 1), "u": (0, -1), "d": (-1, -1), "L": (1, 1), "e": (1, 0), "octet": (-4, -3), "W": (1, 2)}
    out = {"asked of the pairs [c, a]": need.tolist(), "ln(L/m_S)": x}
    for name, n in {"none": {}, "d": {"d": 1}, "Q": {"Q": 1}, "octet": {"octet": 1}, "2 L": {"L": 2}, "2 e": {"e": 2}, "L + e": {"L": 1, "e": 1}, "L + W": {"L": 1, "W": 1}, "e + W": {"e": 1, "W": 1}}.items():
        rest = need - x * sum((np.array(w[k]) * v for k, v in n.items()), np.zeros(2))
        s = linprog(np.ones(len(w)), A_eq=np.array(list(w.values())).T, b_eq=rest)
        out[name] = {"rest [c, a]": rest.tolist(), "least total logarithm": float(s.fun), "with": {k: round(float(z), 1) for k, z in zip(w, s.x, strict=True) if z > 1e-6}}
    return out


def main(path, out):
    res = {}
    for name, rows in (("M1, R7326", m1()), ("B565, class 23", b565(path))):
        j1 = np.array([r["ln J1"] for r in rows])
        need = {f"{ms:.0e}": float(np.median([asked(r, ms) for r in rows])) for ms in SCALES}
        res[name] = {"ln J1, 30 draws of the couplings: median, least, largest": [float(np.median(j1)), float(j1.min()), float(j1.max())], "asked by the couplings at m_S": need, "miss of 1/alpha_em - 8/(3 alpha_3)": {k: (v - float(np.median(j1))) / pi for k, v in need.items()},
                     "first draw": rows[0]}
        print(name, json.dumps(res[name]), flush=True)
    res["one light pair"] = {f"{ms:.0e}": light(ms) for ms in (3e3, 1e6)}
    print(json.dumps(res["one light pair"], indent=0))
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
