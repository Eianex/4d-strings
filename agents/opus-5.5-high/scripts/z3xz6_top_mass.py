"""Top mass from y_t(M_s) = g_2 = g_3 = g_st / sqrt(2) (z3xz6_couplings.py), one loop.

y_t is the coupling to the light Higgs: y_t(M_s) = r g, r <= 1 the product of the mixing cosines.
`needed`  y_t(M_s) that gives the measured top, and r, for a superpartner mass and tan beta.
Contents: `minimal`  MSSM above msusy. The forces do not meet; g is taken as g_2(M_s), and the
          spread to g_3 is given.
          `united`   the extra pairs of A6 with one free mass per type, chosen by a linear program
          so that the three forces meet at M_s = 5.27e17 GeV g_st for a given 1/alpha.
`tbt`     y_t = y_b = y_tau = g at M_s: tan beta from the tau, then top and bottom.
`higgs`   m_h from the tree relation
          lambda(msusy) = (g^2 + g'^2) cos^2(2 beta) / 8, V = lambda |H|^4.
One loop, sharp thresholds, no string thresholds, Kahler metric 1. MSbar inputs at 173 GeV: y_t
0.937 (pole 172.6), m_b 2.76 GeV, m_tau 1.77 GeV.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [--save]
"""

import json
import sys
from pathlib import Path

import numpy as np
from e6_top_running import MSSM, MZ, SM, measured
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog

DATA = Path(__file__).resolve().parents[1] / "data/z3xz6_top_mass.json"
MT, VEV, YT, MB, MTAU = 173.0, 174.1, 0.937, 2.76, 1.77
PAIRS = {  # type: (pairs, b of one pair for (g1, g2, g3))
    "d": (4, (0.4, 0, 1)), "L, H": (7, (0.6, 1, 0)), "e": (5, (1.2, 0, 0)), "W3": (1, (0, 2, 0)),
    "f3": (7, (0.1, 0, 1)), "f2": (7, (0, 1, 0)), "f1": (23, (0.3, 0, 0)),
}  # fmt: skip


def heterotic(inv):
    return 5.27e17 * np.sqrt(8 * np.pi / inv)


class Run:
    """Gauge couplings from M_Z up; steps [(mass, b)] above the SM, the first one is msusy."""

    def __init__(self, steps, ms):
        self.ms, self.msusy = ms, steps[0][0]
        self.s = [(np.log(m), np.array(b, float)) for m, b in steps]

    def inv(self, t):
        return (
            measured()
            - SM * (t - np.log(MZ)) / (2 * np.pi)
            - sum(b * max(0.0, t - m) for m, b in self.s) / (2 * np.pi)
        )

    def rhs(self, t, y):
        a, b, c = 4 * np.pi / self.inv(t)  # g1^2 (5/3), g2^2, g3^2
        t2, b2, l2 = y**2
        if t > np.log(self.msusy):
            r = [6 * t2 + b2 - 16 / 3 * c - 3 * b - 13 / 15 * a,
                 6 * b2 + t2 + l2 - 16 / 3 * c - 3 * b - 7 / 15 * a,
                 4 * l2 + 3 * b2 - 3 * b - 9 / 5 * a]  # fmt: skip
        else:
            r = [4.5 * t2 + 1.5 * b2 + l2 - 8 * c - 9 / 4 * b - 17 / 20 * a,
                 4.5 * b2 + 1.5 * t2 + l2 - 8 * c - 9 / 4 * b - a / 4,
                 2.5 * l2 + 3 * t2 + 3 * b2 - 9 / 4 * b - 9 / 4 * a]  # fmt: skip
        return y * np.array(r) / (16 * np.pi**2)

    def go(self, y, lo, hi):
        return solve_ivp(self.rhs, (np.log(lo), np.log(hi)), y, rtol=1e-9, max_step=0.7).y[:, -1]

    def down(self, y, tanb):
        """(y_t, y_b, y_tau) of the MSSM at M_s -> SM Yukawas at MT."""
        be = np.arctan(tanb)
        z = self.go(np.array(y, float), self.ms, self.msusy)
        return self.go(z * [np.sin(be), np.cos(be), np.cos(be)], self.msusy, MT)

    def needed(self, tanb):
        """The three MSSM Yukawas at M_s that give the measured masses, or None (Landau pole)."""
        be = np.arctan(tanb)
        z = self.go(np.array([YT, MB / VEV, MTAU / VEV]), MT, self.msusy)
        z = z / [np.sin(be), np.cos(be), np.cos(be)]
        try:
            with np.errstate(all="ignore"):
                s = solve_ivp(self.rhs, (np.log(self.msusy), np.log(self.ms)), z, rtol=1e-9,
                              max_step=0.7, events=self.stop)  # fmt: skip
        except ValueError:
            return None
        return s.y[:, -1] if s.status == 0 else None

    @staticmethod
    def stop(t, y):
        return np.abs(y).max() - 10


Run.stop.terminal = True


def minimal(msusy):
    ms = 7e17
    for _ in range(50):
        r = Run([(msusy, MSSM - SM)], ms)
        x = r.inv(np.log(ms))
        ms = heterotic(x[1])
    return r, x


def united(msusy, inv, heavy=True, low=1e12):
    """Masses per type for 1/alpha_2 = 1/alpha_3 = 3/5 1/alpha_Y = inv; heavy: total log minimal."""
    ms = heterotic(inv)
    x = Run([(msusy, MSSM - SM)], ms).inv(np.log(ms)) - inv
    b = np.array([n * np.array(v) for n, v in PAIRS.values()]).T / (2 * np.pi)
    top = np.log(ms / low)
    c = np.ones(len(PAIRS)) * (1 if heavy else -1)
    s = linprog(c, A_eq=b, b_eq=x, bounds=[(0, top)] * len(PAIRS))
    if s.status:
        return None
    m = ms * np.exp(-s.x)
    st = [(msusy, MSSM - SM)] + [
        (a, n * np.array(v)) for a, (n, v) in zip(m, PAIRS.values(), strict=True)
    ]
    r = Run(st, ms)
    assert np.abs(r.inv(np.log(ms)) - inv).max() < 1e-6
    return r, dict(zip(PAIRS, m.tolist(), strict=True))


def tanb_for(run, g):
    """tan beta where the needed y_t(M_s) is exactly g (the smaller solution), or None."""

    def f(lt):
        n = run.needed(np.exp(lt))
        return (n[0] if n is not None else 10.0) - g

    lo, hi = np.log(1.0), np.log(20)
    if f(lo) < 0 or f(hi) > 0:
        return None
    return float(np.exp(brentq(f, lo, hi, xtol=1e-6)))


def higgs(run, tanb):
    a, b, _ = 4 * np.pi / run.inv(np.log(run.msusy))
    lam = (0.6 * a + b) / 8 * np.cos(2 * np.arctan(tanb)) ** 2  # V = lam |H|^4, m_h^2 = 4 lam v^2
    y = run.go(np.array([YT, MB / VEV, MTAU / VEV]), MT, run.msusy)

    def rhs(t, z):
        g1, g2, _ = 4 * np.pi / run.inv(t)
        gp = 0.6 * g1
        d = (24 * z[3] ** 2 - 6 * z[0] ** 4 + 3 / 8 * (2 * g2**2 + (g2 + gp) ** 2)
             + z[3] * (12 * z[0] ** 2 - 9 * g2 - 3 * gp)) / (16 * np.pi**2)  # fmt: skip
        return [*run.rhs(t, z[:3]), d]

    s = solve_ivp(rhs, (np.log(run.msusy), np.log(MT)), [*y, lam], rtol=1e-9)
    return float(2 * VEV * np.sqrt(max(s.y[3, -1], 0)))


def tbt(run, g):
    """All three equal g: tan beta from m_tau, then the top pole mass and m_b(MT)."""

    def f(lt):
        return run.down([g] * 3, np.exp(lt))[2] * VEV - MTAU

    if f(0) * f(np.log(200)) > 0:
        return None
    tb = np.exp(brentq(f, 0, np.log(200)))
    y = run.down([g] * 3, tb)
    pole = y[0] / YT * 172.6
    return {"tan beta": tb, "top pole mass": pole, "m_b(173), measured 2.76": y[1] * VEV}


def row(run, g, extra):
    out = {**extra, "g": g, "M_s": run.ms, "needed y_t(M_s)": {}, "r = needed / g": {}}
    for tb in (1, 1.5, 2, 3, 5, 10, 30, 50):
        n = run.needed(tb)
        out["needed y_t(M_s)"][tb] = None if n is None else n[0]
        out["r = needed / g"][tb] = None if n is None else n[0] / g
    n = run.needed(10)
    out["needed y_b, y_tau over g at tan beta 10"] = None if n is None else (n[1:] / g).tolist()
    y0 = brentq(lambda y: run.down([y, 0, 0], 1e6)[0] - YT, 0.05, 5)
    out["needed y_t, sin beta = 1, no y_b"] = y0
    out["top pole mass for y_t = g, sin beta = 1, no y_b"] = (
        run.down([g, 0, 0], 1e6)[0] / YT * 172.6
    )
    tb = tanb_for(run, g)
    out["tan beta with r = 1"] = tb
    out["m_h there, one loop"] = higgs(run, tb) if tb else None
    out["y_t = y_b = y_tau = g"] = tbt(run, g)
    return out


def main(save):
    res = {"minimal": [], "united": []}
    for lg in (3, 4, 5, 6, 8, 10, 12):
        r, x = minimal(10.0**lg)
        g2, g3 = np.sqrt(4 * np.pi / x[1:])
        res["minimal"].append(
            row(r, g2, {"msusy": 10.0**lg, "1/alpha": x.tolist(), "g3(M_s)": g3})
        )
        for inv in (5, 8, 11, 14, 18, 22, 26, 30, 35):
            for heavy in (True, False):
                u = united(10.0**lg, inv, heavy, max(1e12, 10.0**lg))
                if u:
                    res["united"].append(
                        row(u[0], np.sqrt(4 * np.pi / inv),
                            {"msusy": 10.0**lg, "1/alpha": inv, "heavy": heavy, "masses": u[1]})
                    )  # fmt: skip
    for k, v in res.items():
        for x in v:
            t = x["y_t = y_b = y_tau = g"]
            nd = x["needed y_t(M_s)"]
            print(k, f"{x['msusy']:.0e}", np.round(x["1/alpha"], 1), x.get("heavy", ""),
                  f"g {x['g']:.3f}", "need", {a: b and round(b, 2) for a, b in nd.items()},
                  "mt(g)", round(x["top pole mass for y_t = g, sin beta = 1, no y_b"]),
                  "tanb", x["tan beta with r = 1"] and round(x["tan beta with r = 1"], 2),
                  "mh", x["m_h there, one loop"] and round(x["m_h there, one loop"]),
                  "tbt", t and [round(a, 1) for a in t.values()],
                  "yb/g", x["needed y_b, y_tau over g at tan beta 10"]
                  and np.round(x["needed y_b, y_tau over g at tan beta 10"], 2))  # fmt: skip
    if save:
        DATA.write_text(json.dumps(res, default=lambda a: a.item(), separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
