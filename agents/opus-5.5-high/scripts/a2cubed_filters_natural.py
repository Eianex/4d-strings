# ruff: noqa: E501
"""One-loop forces with the pair masses that the selection rules give: m = U e^k for a pair of order k (a2cubed-filters, own constants).

U = 1/sqrt(alpha') = 1.4e18 GeV, one common vev e in units of U; the running starts at 5.27e17 g_st GeV with 1/alpha_a = k_a / alpha_st,
k = (2, 2, 10/3), superpartners at m_S and the scalars of a lighter pair at m_S too. A pair without order below K is 'open':
its mass must be chosen. Smallest number of further chosen masses (between the floor and U) for a miss of 0.5 in every 1/alpha.
Run: python FILE KEY_IN_LIGHT_JSON [FLOOR of colour triplets in GeV] [octet: the content has one, its order is not computed]    (data/a2cubed_filters_light.json)
"""

import itertools
import json
import sys
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

U, MZ = 1.4e18, 91.19
INV = np.array([1 / 0.1180, 127.95 * 0.2312, 127.95 * 0.7688])
SM, SPLIT, K = np.array([-7, -19 / 6, 41 / 6]), np.array([4, 25 / 6, 25 / 6]), np.array([2, 2, 10 / 3])
TYPE = {"Qb Q": ("Q", 3, 2, 1 / 6, 0.5), "db d": ("d", 3, 1, 1 / 3, 0.5), "ub u": ("u", 3, 1, 2 / 3, 0.5), "eb e": ("e", 1, 1, 1, 0), "H L": ("L", 1, 2, 1 / 2, 0),
        "W3 W3": ("W", 1, 3, 0, 0), "octet": ("8", 8, 1, 0, 3), "octet octet": ("8", 8, 1, 0, 3),
        "Xb X": ("X", 3, 2, 5 / 6, 0.5), "sixb six": ("6", 6, 1, 1 / 3, 2.5)}


def step(op):
    """Shift of b_a from one pair (or one adjoint field)."""
    _, c, w, y, t = TYPE[op]
    return np.array([(1 if op.startswith("octet") else 2) * t * w, 2 if w == 3 else (0.5 * c * 2 if w == 2 else 0), 2 * c * w * y * y])


def miss(fixed, free, e, ms, floor):
    """fixed: [(op, order)], free: [op]. Least miss and the masses of the free ones."""
    x, z = 12.0, None
    for _ in range(4):
        big = 5.27e17 * sqrt(4 * pi / x)

        def run(op, m, big=big):
            b = step(op)
            return b * (log(big / max(m, ms)) + (2 / 3) * log(ms / m) if m < ms else max(0.0, log(big / m))) / 2 / pi
        r = INV - (SM * log(big / MZ) + SPLIT * log(big / ms)) / 2 / pi - sum((run(o, U * e**k) for o, k in fixed), np.zeros(3))
        n = len(free)
        b = np.array([step(o) / 2 / pi for o in free]).reshape(-1, 3).T
        top = [log(big / max(ms, floor if TYPE[o][1] == 3 and TYPE[o][2] == 1 else 2.5e3 if TYPE[o][1] > 1 else 1e3)) for o in free]
        a = np.c_[b, K]
        z = linprog(np.r_[np.zeros(n + 1), 1], A_ub=np.r_[np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]], b_ub=np.r_[r, -r], bounds=[*((0, t) for t in top), (4, 40), (0, None)], method="highs")
        x = float(z.x[n])
    return float(z.x[-1]), [float(f"{big * np.exp(-y):.1e}") for y in z.x[:n]], x


def fewest(orders, floor=2.5e3, most=4):
    open_ = [o for o, k in orders for q in k if q is None]
    pairs = [(o, float(q)) for o, k in orders for q in k if q is not None]
    best = []
    for extra in range(max(0, most - len(open_)) + 1):
        for ms in (1e3, 1e4, 1e6, 1e8, 1e10, 1e12):
            for e in (0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5):
                seen = set()
                for c in itertools.combinations(range(len(pairs)), extra):
                    t = tuple(sorted(pairs[i] for i in c))
                    if t in seen:
                        continue
                    seen.add(t)
                    m, w, x = miss([p for i, p in enumerate(pairs) if i not in c], open_ + [pairs[i][0] for i in c], e, ms, floor)
                    best.append((m, extra, ms, e, open_ + [pairs[i][0] for i in c], w, round(x, 1)))
        if min(best)[0] <= 0.5:
            break
    return open_, sorted(best)[:3]


def main(key, floor=2.5e3, octet=""):
    d = json.loads((Path(__file__).resolve().parents[1] / "data" / "a2cubed_filters_light.json").read_text())[key]["orders of the masses"]
    d = {("W3 W3" if o == "W3" else o): k for o, k in d.items()}
    orders = [("octet", [None])] if octet == "octet" else []
    for o, k in d.items():
        if o == "mu":
            continue
        k = list(k)
        if o == "H L":
            k.remove(d["mu"][0])                                       # the light Higgs pair
        orders.append((o, k))
    print(key, {o: k for o, k in orders})
    o, b = fewest(orders, float(floor))
    print("open masses", o)
    for z in b:
        print("  miss", round(z[0], 2), "further chosen", z[1], "m_S", f"{z[2]:.0e}", "e", z[3], "chosen", dict(zip(z[4], z[5], strict=False)), z[5], "1/alpha_st", z[6])


if __name__ == "__main__":
    main(*sys.argv[1:])
