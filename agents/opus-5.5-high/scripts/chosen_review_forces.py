# ruff: noqa: E501
"""Forces at a certified vacuum when pair masses may be chosen by hand: how many are needed.

Usage: chosen_review_forces.py TABLE VACUA NAME OUT [KMAX] [CAP] [LOG10 OF THE LEAST m_S] [PRESET]

TABLE is the class table of b565_walk.py (`table`), VACUA a file like data/b565_top_rule_vacua.json and NAME one
of its keys. The vevs are not touched. For each of twelve draws of the unknown coefficients (seeds 100 to 111,
as in b565_walk.rows_of) the masses of the extra pairs are computed at the point, and then the least number K of
copies whose mass has to be replaced by a chosen one so that the three couplings meet within 0.5 in 1/alpha
(one loop, the grid of x and m_S of a2cubed_28_joint.Forces; x and m_S are two chosen numbers more).

A chosen mass lies between m_S (and at least 2.5 TeV) and the scale where the couplings meet, so only its
fermion-plus-scalar running counts and the problem is linear: a bounded least-squares fit per subset and grid
point. With CAP = R > 0 a chosen mass may not exceed R times the one computed at the point (R = 10 stands for
what unknown coefficients of size 0.5 to 1.5 in a sum of a few terms can do); it may be as low as wanted, which
means a cancellation between terms. With CAP = 0 any mass is allowed, as in the filter lists.
PRESET = TYPE:COUNT:LOG10 MASS puts the COUNT lightest copies of a type at a mass chosen beforehand; they are then
left out of the search. TYPE = even takes the lightest d pairs that are even under the matter parity, the triplets
that mediate proton decay (chosen_review_proton.py). All subsets up to size 2; for sizes 3 to KMAX, per type only the lightest or the heaviest copies. The
result is therefore an upper bound on K for K >= 3 and exact within the grid for K <= 2.
"""

import itertools
import json
import sys

import a2cubed_28_joint as jt
import a2cubed_alist_walk as aw
import b565_top_rule_walk as tw
import numpy as np
from scipy.optimize import lsq_linear

LIMIT, FLOOR = 0.5, np.log(2.5e3)


def copies(p, r):
    """[(type, ln mass in GeV)] of every extra pair at the point; a vector counts as two e with the sign reversed (left as computed)."""
    out = []
    for k in p.kinds:
        t = aw.TYPE[k]
        out += [(t, float(np.log(aw.MS * max(x, 1e-15)))) for x in np.atleast_1d(r[k])]
    return out


def base(p, r, cs, skip=(), more=()):
    """f(x, m_S, 3) with every copy at its computed mass except those in `skip`."""
    f = p.f.f0.copy()
    by = {}
    for i, (t, m) in enumerate(cs):
        if i not in skip:
            by.setdefault(t, []).append(m)
    for t, m in by.items():
        f = f - p.f.shift(t, np.array(m))
    for t, m in more:
        f = f - p.f.shift(t, np.array([m]))
    if len(r["vector"]):
        f = f + 2 * p.f.shift("e", np.log(aw.MS * np.maximum(r["vector"], 1e-15)))
    return f


def fit(p, f, types, xs, ss, cap=None):
    """`cap`: the largest ln mass allowed to each chosen copy, or None."""
    """Least max |f - sum_i b_i t_i| over the coarse grid, t_i = ln(unification scale / mass) in [0, top]; returns (miss, x, m_S, ln masses)."""
    best = (9e9, None, None, None)
    b = np.array([np.add(*p.f.b[t]) for t in types]).T                    # 3 x K
    for i in xs:
        for j in ss:
            top = p.f.end[i] - max(np.log(jt.FMS[j]), FLOOR)
            if top <= 0:
                continue
            g = f[i, j]
            if not len(types):
                miss, t = float(np.abs(g).max()), np.zeros(0)
            else:
                lo = np.maximum(p.f.end[i] - np.array(cap), 0) if cap else np.zeros(len(types))
                if (lo >= top).any():
                    continue
                t = lsq_linear(b, g, (lo, top), method="bvls").x
                miss = float(np.abs(g - b @ t).max())
            if miss < best[0]:
                best = (miss, float(p.f.x[i]), float(jt.FMS[j]), (p.f.end[i] - t).tolist())
    return best


def subsets(cs, kmax):
    n = len(cs)
    for k in range(0, min(2, kmax) + 1):
        yield from itertools.combinations(range(n), k)
    by = {}
    for i, (t, m) in enumerate(cs):
        by.setdefault(t, []).append((m, i))
    ends = {}
    for t, lst in by.items():
        lst.sort()
        ends[t] = [[]]
        for k in range(1, len(lst) + 1):
            ends[t] += [[i for _, i in lst[:k]], [i for _, i in lst[-k:]]]
    kinds = sorted(ends)
    seen = set()
    for pick in itertools.product(*(ends[t] for t in kinds)):
        s = tuple(sorted(i for part in pick for i in part))
        if 3 <= len(s) <= kmax and s not in seen:
            seen.add(s)
            yield s


def main(table, vacua, name, out, kmax=5, cap=0, least=0, preset=""):
    rec = json.loads(open(vacua, encoding="utf8").read())[name]
    d, m, p = tw.setup(table, rec["degree of W"])
    m.draw(np.random.default_rng(rec["seed"]))
    v = np.array([complex(*z) for z in rec["certified"]["v"]])
    xs, ss = range(0, len(p.f.x), 2), [j for j in range(0, len(jt.FMS), 2) if np.log10(jt.FMS[j]) >= float(least) - 1e-9]
    rows = []
    for seed in range(100, 112):
        p.draw(np.random.default_rng(seed))
        r = p.numbers(v, True)
        cs = copies(p, r)
        fixed = []
        if preset:
            t, n, lm = preset.split(":")
            low = sorted((x, i) for i, (q, x) in enumerate(cs) if q == t)[:int(n)]
            if t == "even":                                              # the triplets that mediate proton decay: the even d pairs
                t, low = "d", []
                for x in np.log(aw.MS * np.maximum(np.sort(r["even d"])[:int(n)], 1e-15)):
                    low.append(min(((abs(y - x), i) for i, (q, y) in enumerate(cs) if q == "d" and i not in {j for _, j in low}))[::1])
            fixed = [(t, float(lm) * np.log(10))] * len(low)
            cs = [c for i, c in enumerate(cs) if i not in {i for _, i in low}]
        row = {"draw": seed, "as computed": float(np.min(r["forces"])), "octet and W3 chosen": r["forces, octet and W3 chosen"],
               "log10 masses GeV": {t: sorted(round(x / np.log(10), 2) for q, x in cs if q == t) for t in sorted({q for q, _ in cs})}, "by K": {}}
        for s in subsets(cs, int(kmax)):
            k = len(s)
            if row["by K"].get(k, {"miss": 9})["miss"] <= LIMIT:
                continue
            miss, x, ms, lm = fit(p, base(p, r, cs, s, fixed), [cs[i][0] for i in s], xs, ss, [cs[i][1] + np.log(float(cap)) for i in s] if float(cap) else None)
            if miss < row["by K"].get(k, {"miss": 9e9})["miss"]:
                row["by K"][k] = {"miss": round(miss, 3), "x": x, "m_S": ms, "chosen": [[cs[i][0], round(float(cs[i][1] / np.log(10)), 2), round(float(z / np.log(10)), 2)] for i, z in zip(s, lm, strict=True)]}
        row["least K"] = min((k for k, z in row["by K"].items() if z["miss"] <= LIMIT), default=None)
        rows.append(row)
        print(name, "draw", seed, "as computed", round(row["as computed"], 2), "least K", row["least K"], {k: z["miss"] for k, z in sorted(row["by K"].items())},
              row["by K"].get(row["least K"], {}).get("chosen"), flush=True)
    ks = [r["least K"] for r in rows]
    res = {"point": name, "V": rec["certified"]["V"], "limit": LIMIT, "draws": rows,
           "least K by draw": ks, "median least K": float(np.median([k if k is not None else int(kmax) + 1 for k in ks]))}
    try:
        q = json.loads(open(out, encoding="utf8").read())
    except FileNotFoundError:
        q = {}
    q[name + (f", chosen masses at most {cap} times the computed ones" if float(cap) else "") + (f", m_S at least 1e{least} GeV" if float(least) else "") + (f", preset {preset}" if preset else "")] = res
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(q, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
