# ruff: noqa: E501
"""One-loop forces at (2, 2, 10/3) with the light pairs of a character at m_S and the rest at M_s, but for one or two copies of free mass (task light-pairs, R7427).

`table SCAN.jsonl DEFS.json OUT.json`: every model and light set with D = 0 and cubic top found by light_pairs_scan.py. The free copies are taken from the
extra pairs that the model really has once the light ones and the eaten ones are removed; their masses lie between 10 TeV (or m_S) and M_s.
`power SCAN.jsonl`: the same test on light sets that no symmetry has to admit and on invented lists of extra pairs.
"""

import itertools
import json
import sys
from collections import Counter
from math import pi

import numpy as np

MZ, OBS = 91.19, np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
SM, SU, K = np.array([-7, -19 / 6, 41 / 6]), np.array([-3, 1, 11.0]), np.array([2, 2, 10 / 3])
DB = {"L": (0, 1, 1), "d": (1, 0, 2 / 3), "e": (0, 0, 2), "Q": (2, 3, 1 / 3), "u": (1, 0, 8 / 3), "W3": (0, 2, 0), "octet": (3, 0, 0)}
GRID = 10 ** np.arange(3, 10.51, 0.75)
X = np.arange(2, 25, 0.1)
MST = 5.27e17 * np.sqrt(4 * pi / X)


def least(light, copies, fixed=None):
    """Least max |miss| over 1/alpha_st >= 2 and the free masses of the copies; one number per m_S of GRID."""
    out = []
    b = SU + sum(n * np.array(DB[k]) for k, n in light.items())
    for ms in GRID:
        t = np.log(MST / ms) / 2 / pi
        r = OBS - SM * np.log(ms / MZ) / 2 / pi - t[:, None] * b - X[:, None] * K                    # (x, 3): miss without the copies
        low = np.log(MST / max(ms, 1e4)) / 2 / pi
        if not copies:
            out.append(float(np.abs(r).max(1).min()))
            continue
        f = np.linspace(0, 1, 61 if len(copies) < 3 else 25)
        g = np.stack(np.meshgrid(*[f] * len(copies), indexing="ij"), -1).reshape(-1, len(copies))    # fraction of the way down in log M
        d = np.array([DB[c] for c in copies])
        z = r[:, None, :] - (low[:, None, None] * (g @ d)[None])
        out.append(float(np.abs(z).max(2).min()))
    return out


MEMO = {}


def fits(light, rest):
    """(number of chosen copies 0, 1, 2 or 3 = more, which, [m_S that fit], least miss of the case with one copy)."""
    light = {k: n for k, n in light.items() if n}
    one = None
    for n in (0, 1, 2):
        best = None
        for c in itertools.combinations_with_replacement(sorted(k for k, v in rest.items() if v > 0), n):
            if any(m > rest[k] for k, m in Counter(c).items()):
                continue
            key = (tuple(sorted(light.items())), c)
            if key not in MEMO:
                MEMO[key] = least(light, c)
            z = MEMO[key]
            if best is None or min(z) < best[0]:
                best = (min(z), c, [f"{m:.0e}" for m, v in zip(GRID, z, strict=True) if v <= 0.5])
        if best and n < 2:
            one = round(best[0], 2)
        if best and best[0] <= 0.5:
            return n, best[1], best[2], one
    return 3, (), [], one


def pairs(d, key):
    import a2cubed_rank_tests as rt
    c = d.case(key)[0]
    st = rt.Study(c.m.f)
    n = st.content()
    nm = lambda t: {"8": "octet", "W": "W3"}.get(rt.name(t), rt.name(t))  # noqa: E731
    p = {nm(t): n.get(rt.name(t), 0) - st.eaten[t] for t in st.types()}
    DB.update({nm(t): tuple(rt.db(t)) for t in st.types()})              # sextets and (3, 2, 5/6)
    return {k: v for k, v in p.items() if v}, {rt.name(t): v for t, v in st.eaten.items() if v}


def table(scan, defs, out):
    import other_torsions as ot
    ot.guard()
    d, res = ot.Models(defs), {}
    for line in open(scan, encoding="utf8"):
        r = json.loads(line)
        if not r.get("good"):
            continue
        p, eaten = pairs(d, r["key"])
        for name in r["good"]:
            light = parse(name)
            rest = {k: v - light.get(k, 0) for k, v in p.items()}
            z = fits(light, rest)
            res.setdefault(r["key"], {"pairs": p, "eaten": eaten, "sets": {}})["sets"][name] = z
            if z[0] <= 1:
                print(r["key"], p, "|", name, "|", z, flush=True)
    json.dump(res, open(out, "w", encoding="utf8"), indent=0)
    print("models", len(res), "with at most one chosen copy:", sum(any(z[0] <= 1 for z in v["sets"].values()) for v in res.values()))
    print("light sets by number of chosen copies", {n: Counter(k.split(" | ")[1] for v in res.values() for k, z in v["sets"].items() if z[0] == n).most_common(12) for n in range(4)})


def parse(name):
    out = {}
    for s in name.split(" | ")[1].split("+"):
        if s != "Higgs only":
            n, k = (int(s[0]), s[1:]) if s[0].isdigit() else (1, s)
            out[k] = n
    return out


def power(scan, seed=0, tries=400):
    """Invented models: extra pairs drawn from the numbers that the real models have; light set drawn at random (1 to 4 pairs) from them."""
    import light_pairs_hand as h
    rng, tries = np.random.default_rng(int(seed)), int(tries)
    tab = [v["pairs"] for v in json.load(open(scan, encoding="utf8")).values()]
    types = sorted({k for p in tab for k in p if k[0] != '('})
    c = Counter()
    for _ in range(tries):
        p = {k: int(rng.choice([q.get(k, 0) for q in tab])) for k in types}
        pool = [k for k in types for _ in range(max(p[k], 0)) if k in ("L", "d", "e", "Q", "u", "W3", "octet")]
        if len(pool) < 5:
            continue
        light = Counter(rng.permutation(pool)[: int(rng.integers(1, 5))].tolist())
        z = fits(dict(light), {k: v - light.get(k, 0) for k, v in p.items()})
        n = tuple(light.get({"W": "W3", "8": "octet"}.get(k, k), 0) for k in h.KEYS)
        a = h.rule(n, 0) or h.rule(n, 1)
        c["drawn"] += 1
        c["forces, at most one copy"] += z[0] <= 1
        c["admitted by the rule"] += a
        c["both"] += a and z[0] <= 1
        c["forces, no copy"] += z[0] == 0
    print(dict(c))


if __name__ == "__main__":
    {"table": table, "power": power}[sys.argv[1]](*sys.argv[2:])
