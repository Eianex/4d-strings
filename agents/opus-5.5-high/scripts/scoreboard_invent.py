# ruff: noqa: E501
"""Power of the force tests on one common set of invented contents (task scoreboard). One loop, no string thresholds, k = (2, 2, 10/3).

A content is a list of extra pairs. Its number of pairs is uniform in 11..18, the type of each pair is drawn one by one:
  prior "wide": mean share of each type in the 91 contents of a2cubed-wide;   prior "flat": the nine types equally likely.
Mass orders (for the natural-mass test) are drawn from the published lowest orders pooled in ORDERS.
Tests: free masses with three floors at m_S = 1 TeV and 1e10 GeV (linear programme); at most two chosen copies with the rest at M_s (integer programme);
natural masses min(M_s, 1.22e18 g_st eps^k) with eps and m_S free and 0 or 1 copy chosen by hand (scan; the coupling is solved exactly).
Control: B8CDD4279DA2 against a2cubed_filters_all.json and local-b8-hidden.   Run: python FILE OUT.json [NUMBER]
"""

import json
import sys
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
import psutil
from scipy.optimize import Bounds, LinearConstraint, milp

DATA = Path(__file__).resolve().parents[1] / "data"
MZ = 91.19
INV = np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
SM, SUSY, K = np.array([-7, -19 / 6, 41 / 6]), np.array([4.0, 25 / 6, 25 / 6]), np.array([2, 2, 10 / 3])
# one-loop weight of a pair (colour, weak, Y with k = 5/3 inside the 10/3)
DB = {"d": (1, 0, 2 / 3), "u": (1, 0, 8 / 3), "Q": (2, 3, 1 / 3), "L": (0, 1, 1), "e": (0, 0, 2), "8": (3, 0, 0), "W": (0, 2, 0), "sextet": (5, 0, 4 / 3), "X": (2, 3, 25 / 3)}
TYPES = list(DB)
NAMES = {"(2, 0, 0, -2)": "sextet", "(1, 0, 1, 5)": "X"}
COLOUR = {"d", "u", "Q", "8", "sextet", "X"}
FLOORS = {"low": lambda t: 2.5e3 if t in COLOUR else 1e3, "du": lambda t: 1e16 if t in "du" else 2.5e3 if t in COLOUR else 1e3, "all": lambda t: 1e16 if t in COLOUR else 1e3}
ORDERS = {"d": (2, 2, 2, 3, 7), "L": (1, 1, 2, 3, 3, 4), "e": (1, 1, 2), "Q": (1, 3), "u": (2,)}
HEAVYREP = (4, 5, 6, 7, 8)  # octet, weak triplet, sextet, (3,2,5/6): published orders 5 to 8, few data
SEED = 7430


def guard():
    m = psutil.Process().memory_info().rss / 1e6
    if m > 190:
        sys.exit(f"memory {m:.0f} MB")


def target(x0, ms):
    big = 5.27e17 * sqrt(4 * pi / x0)
    return big, INV - SM * log(big / MZ) / 2 / pi - SUSY * log(big / ms) / 2 / pi


def fit(con, ms, floor, whole=False, goal=0.5):
    """Least miss with free masses, or least number of chosen copies (None if impossible)."""
    ts = [t for t in con if con[t]]
    n, best = len(ts), None
    b = np.array([DB[t] for t in ts], float).T / 2 / pi
    num = np.array([con[t] for t in ts], float)
    low = np.array([floor(t) for t in ts])
    for x0 in np.arange(6.5, 20, 1.0):
        big, r = target(x0, ms)
        a1, a2 = np.log(big / np.maximum(low, ms)), np.log(np.maximum(low, ms) / low)
        g = np.c_[b, b * 2 / 3, np.zeros((3, n)), K]
        z, e = np.zeros((n, n)), np.eye(n)
        A = np.r_[np.c_[g, -np.ones(3)], np.c_[-g, -np.ones(3)], np.c_[e, z, -np.diag(a1), np.zeros((n, 2))], np.c_[z, e, -np.diag(a2), np.zeros((n, 2))]]
        hi = np.r_[num * a1, num * a2, num, x0 + 0.5, goal if whole else 99]
        c = np.r_[np.zeros(2 * n), np.full(n, float(whole)), 0, 0 if whole else 1]
        s = milp(c, constraints=LinearConstraint(A, -np.inf, np.r_[r, -r, np.zeros(2 * n)]), bounds=Bounds(np.r_[np.zeros(3 * n), x0 - 0.5, 0], hi),
                 integrality=np.r_[np.zeros(2 * n), np.full(n, int(whole)), 0, 0], options={"time_limit": 5})
        if s.x is not None and (best is None or s.fun < best):
            best = float(s.fun)
        if not whole and best is not None and best < 1e-6:
            break
    return best if best is None or not whole else round(best)


EPS = np.array([0.03, 0.05, 0.08, 0.12, 0.17, 0.23, 0.3, 0.4, 0.5, 0.6])
MSS = 10.0 ** np.arange(3, 13)
PAIRS = [(0, 1), (0, 2), (1, 2)]


def natural(orders, copies):
    """Least miss for each m_S: every pair at min(M_s, U eps^k), `copies` (0 or 1) of them with a free mass."""
    items = sorted({(t, k) for t, o in orders.items() for k in o})
    count = np.array([orders[t].count(k) for t, k in items], float)
    b = np.array([DB[t] for t, _ in items], float) / 2 / pi
    kk = np.array([k for _, k in items], float)
    low = np.array([FLOORS["low"](t) for t, _ in items])
    out = np.full(len(MSS), 99.0)
    for x0 in (7.5, 10.5, 13.5, 16.5, 19.0):
        g = sqrt(4 * pi / x0)
        for j, ms in enumerate(MSS):
            big, r = target(x0, ms)
            def shift(m, big=big, ms=ms):  # logs of fermions, and of scalars at max(M, m_S)
                return np.log(big / np.maximum(m, ms)) + 2 / 3 * np.log(np.maximum(m, ms) / m)
            m = np.clip(1.22e18 * g * EPS[:, None] ** kk, 1e3, big)
            s = shift(m) * count  # eps, item
            res = r - s @ b  # eps, 3   (1/alpha - k x = 0 wanted)
            if copies:
                free = np.exp(np.linspace(np.log(low), log(big), 120))  # mass, item
                res = res[:, None, None, :] + shift(m)[:, None, :, None] * b - shift(free)[None, :, :, None] * b
            x = np.stack([(res[..., a] * K[c] - res[..., c] * K[a]) / (K[a] + K[c]) for a, c in PAIRS])
            y = np.abs(x)
            miss = y.max(0)
            w = y.argmax(0)
            xs = np.stack([(res[..., a] + res[..., c]) / (K[a] + K[c]) for a, c in PAIRS])
            at = np.take_along_axis(xs, w[None], 0)[0]
            miss = np.where(np.abs(at - x0) <= 1.75, miss, 99)
            out[j] = min(out[j], miss.min())
    return out


def prior():
    d = json.loads((DATA / "a2cubed_filters_all.json").read_text())
    s = np.zeros(len(TYPES))
    for key, e in d.items():
        if len(key) == 12:
            p = e["forces"]["pairs"]
            v = np.zeros(len(TYPES))
            for t, n in p.items():
                v[TYPES.index(NAMES.get(t, t))] += n
            s += v / v.sum()
    return s / s.sum()


def study(con, orders):
    r = {"pairs": con}
    for ms in (1e3, 1e10):
        for f, fl in FLOORS.items():
            r[f"free {f} {ms:.0e}"] = round(fit(con, ms, fl), 3)
    for f in ("low", "du"):
        r[f"copies {f}"] = fit(con, 3e3, FLOORS[f], True) if r[f"free {f} 1e+03"] <= 0.5 else None
    for c in (0, 1):
        r[f"natural {c}"] = [round(float(v), 2) for v in natural(orders, c)]
    return r


def main(path, number=1000):
    p = Path(path)
    out = {"seed": SEED, "types": TYPES, "prior wide": prior().round(4).tolist()}
    b8 = {"d": 5, "L": 6, "e": 3, "Q": 2, "u": 1}
    out["control B8CDD4279DA2"] = study(b8, ORDERS)
    print(out["prior wide"], out["control B8CDD4279DA2"], flush=True)
    for name, pr in (("wide", prior()), ("flat", np.full(len(TYPES), 1 / len(TYPES)))):
        rng, rows = np.random.default_rng(SEED), []
        for i in range(int(number)):
            draw = rng.choice(len(TYPES), rng.integers(11, 19), p=pr)
            con = {t: int((draw == j).sum()) for j, t in enumerate(TYPES) if (draw == j).any()}
            orders = {t: tuple(int(v) for v in rng.choice(ORDERS.get(t, HEAVYREP), n)) for t, n in con.items()}
            rows.append(study(con, orders) | {"orders": orders})
            if i % 50 == 49:
                guard()
                out[name] = rows
                p.write_text(json.dumps(out, separators=(",", ":")))
                print(name, i + 1, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
