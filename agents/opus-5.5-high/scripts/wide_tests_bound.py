# ruff: noqa: E501
"""Least number of single masses that must be chosen in ANY vacuum of a given content (task wide-tests).

Test 5 of a2cubed_rank_tests.py (712eb02b) lets a copy weigh M_0 eps^k with one 0.05 <= eps <= 0.5 (M_0 = 1/sqrt(alpha') = 1.4e18 GeV here; unit=None: M_s, as there), or be chosen (or left light), down to its floor.
k = 0 is impossible: a mass term needs at least one vev (rule R: sum m_i = n - 3 >= 0 for n fields). Here k is relaxed to any real number between 1 and
KMAX for each copy, so the count is a lower bound over all sets of vevs and all mass orders up to KMAX.
One loop, k = (2, 2, 10/3), miss <= 0.5 in 1/alpha, superpartners between 1 and 10 TeV, 1/alpha_st between 5 and 25. No string thresholds.
Run: python FILE rank37.jsonl OUT.json
"""

import itertools
import json
import sys
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog

TYPE = {v: k for k, v in rt.NAME.items()}


def compositions(sizes, total):
    if not sizes:
        if total == 0:
            yield ()
        return
    for n in range(min(sizes[0], total) + 1):
        for rest in compositions(sizes[1:], total - n):
            yield (n, *rest)


def miss(pairs, chosen, kmax, strict=False, shift=rt.NO_THRESHOLD, heavy=None, unit=1.4e18):
    """Least miss over eps, orders in [1, kmax], chosen masses, superpartners and 1/alpha_st (cells of width 1, M_s fixed inside)."""
    ts, best = list(pairs), (99.0, None)
    n = len(ts)
    for x0, small in itertools.product(np.arange(5.5, 25, 1.0), (False, True)):
        ms = 5.27e17 * sqrt(4 * pi / x0)
        de = log((unit or ms) / ms)  # log(M_s / M) = k E - de for a natural copy, or 0 above M_s (small: E < de, order 1 above M_s)
        if small and de <= log(2):
            continue
        r = rt.INV - rt.SM * log(ms / rt.MZ) / 2 / pi - shift
        a = np.zeros((3, 2 * n + 4))  # L natural and L chosen of each type, superpartners, E = log 1/eps, x, miss
        for i, t in enumerate(ts):
            a[:, i] = a[:, n + i] = rt.db(t) / 2 / pi
        a[:, 2 * n], a[:, 2 * n + 2] = rt.SUSY / 2 / pi, rt.K
        m = np.zeros((3, 2 * n + 4))
        m[:, -1] = 1
        ub, rhs = [*(a - m), *(-a - m)], [*r, *(-r)]
        lo, up = np.zeros(2 * n + 4), np.full(2 * n + 4, np.inf)
        for i, (t, c) in enumerate(zip(ts, chosen, strict=True)):
            k, low = pairs[t] - c, log(ms / rt.floor(t, strict))
            if k:
                for s, v, w0 in ((-1, 0 if small else k, 0 if small else k * de), (1, -k * kmax, -k * de)):
                    w = np.zeros(2 * n + 4)
                    w[i], w[2 * n + 1] = s, v
                    ub.append(w)
                    rhs.append(w0)
            up[i], up[n + i] = k * low, c * low
        lo[2 * n : 2 * n + 3] = (log(ms / 1e4), log(2), x0 - 0.5) if heavy is None else (log(ms / heavy), log(2), x0 - 0.5)
        up[2 * n : 2 * n + 3] = (log(ms / 1e3), log(20), x0 + 0.5) if heavy is None else (log(ms / heavy), log(20), x0 + 0.5)
        if small:
            up[2 * n + 1] = de
        elif unit:
            lo[2 * n + 1] = max(log(2), de)
        c = np.zeros(2 * n + 4)
        c[-1] = 1
        s = linprog(c, A_ub=np.array(ub), b_ub=rhs, bounds=list(zip(lo, up, strict=True)), method="highs")
        if s.status == 0 and s.x[-1] < best[0] - 1e-9:
            best = float(s.x[-1]), s.x
    return best[0]


def least(pairs, kmax, most=4, goal=0.5, strict=False):
    """(least number of chosen copies, choices that reach it, miss) or (None, None, best miss with every copy free)."""
    free = miss(pairs, tuple(pairs.values()), kmax, strict)
    if free > goal:
        return None, None, round(free, 2)
    for n in range(most + 1):
        got = [(miss(pairs, c, kmax, strict), c) for c in compositions(list(pairs.values()), n)]
        ok = [{rt.name(t): k for t, k in zip(pairs, c, strict=True) if k} for v, c in got if v <= goal]
        if ok:
            return n, ok, round(min(got)[0], 2)
        if n == 0:
            zero = round(got[0][0], 2)
    return most + 1, f"or more (miss with none chosen {zero})", None


def main(src, out):
    res = {}
    for name, p in (("28", {"d": 9, "L": 8, "e": 7, "(2, 0, 0, -2)": 1, "W": 1}), ("5", {"d": 9, "L": 5, "Q": 3, "e": 1})):
        p = {TYPE.get(k) or tuple(int(v) for v in k.strip("()").split(",")): n for k, n in p.items()}
        res[f"control: content {name}"] = {f"k <= {k}": least(p, k) for k in (4, 8)}
        print(name, res[f"control: content {name}"], flush=True)
    with open(src, encoding="utf8") as fo:
        rows = [json.loads(x) for x in fo]
    for r in sorted(rows, key=lambda r: int(r["model"].split(":")[0])):
        c = r["content"]
        pairs = {}
        for k, n in c.items():
            if k == "singlets":
                continue
            t = TYPE.get(k) or tuple(int(v) for v in k.strip("()").split(","))
            n -= r["eaten by the extra vectors"].get(k, 0)
            if n:
                pairs[t] = n
        x = {f"k <= {k}": least(pairs, k) for k in (4, 8)}
        res[r["model"]] = {"pairs": {rt.name(t): n for t, n in pairs.items()}, "P": sum(pairs.values()), "extra vectors": r["extra vectors"], **x}
        print(r["model"], res[r["model"]], flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=0)
        fo.write("\n")


if __name__ == "__main__":
    assert next(itertools.islice(compositions([1, 2], 2), 1)) == (0, 2)
    main(*sys.argv[1:])
