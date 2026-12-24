# ruff: noqa: E501
"""A sample of the models rejected by a2cubed-rank, again with own code (skeptic-3).

up:     generic rank of the cubic up matrix of every H_u, with the rules of skeptic3_masses.py.
forces: least number of masses that must be chosen by hand (mixed integer program written here), one loop, for the mass
        orders published as the best of each model; then the same with the extra vectors at a free mass.
Run: python FILE up F_A.json F_B.json ...   |   python FILE forces RANK.json
"""

import json
import random
import sys
from ast import literal_eval
from collections import Counter
from math import log, pi

import numpy as np
import skeptic3_forces as sf
from scipy.optimize import Bounds, LinearConstraint, milp
from skeptic3_masses import Model, rank_p

NAME = {"(2, 0, 0, -2)": "sextet", "8": "octet", "W": "triplet"}


def up(path):
    md, sign = Model(path), json.load(open(path, encoding="utf8"))["family sign"]
    want = [((0, 1, 1), 1), ((1, 0, 0), -4), ((0, 0, 1), 3)] if sign == 1 else [((1, 0, 1), -1), ((0, 1, 0), 4), ((0, 0, 1), -3)]
    q, u, h = ([r for r in md.rep if (r[0][:3], r[1]) == w] for w in want)
    rnd, got = random.Random(1), Counter()

    def comps(r, w):  # components of the hidden representation at one fixed Standard Model weight
        return [i for (s, _), i in sorted(r[2].items()) if s[:3] == w]

    top_q = (0, 0, 0)
    low_u = (1, 1, 0)  # lowest weight of a triplet or antitriplet
    for r in h:
        coef, best = {}, 0
        for hi in comps(r, (0, 0, 1)):
            m = [[0] * sum(len(comps(b, low_u)) for b in u) for _ in range(sum(len(comps(a, top_q)) for a in q))]
            rows = [i for a in q for i in comps(a, top_q)]
            cols = [i for b in u for i in comps(b, low_u)]
            for a, i in enumerate(rows):
                for b, j in enumerate(cols):
                    if not (md.x[i] + md.x[j] + md.x[hi]).any() and md.passes((i, j, hi)):
                        key = md.of[i][0], md.of[j][0]
                        m[a][b] = coef.setdefault(key, rnd.randrange(1, 2**60))
            best = max(best, rank_p(m)) if m and m[0] else 0
        got[best] += 1
    print(path.split("/")[-1], "Q, u, H_u:", len(q), len(u), len(h), "| number of H_u by rank of the up matrix:", dict(sorted(got.items())))


def chosen(copies, vectors=(), msusy=(1e3, 1e4), goal=0.5):
    """Least number of copies with a free mass; the others weigh M_s eps^k, one eps in [0.05, 0.5]. Pairs without mass
    (k = None) lie anywhere below M_s eps^5. Returns (number, 1/alpha_st, miss)."""
    best = (99,)
    n, nv = len(copies), len(vectors)
    for x in np.arange(6, 20, 1.0):
        m = sf.ms(x)
        size = 2 * n + 2 * nv + 4  # logs, choices, vector logs, vector choices, log 1/eps, x, log(M_s/m_susy), slack
        e, ix, isu, sl = size - 4, size - 3, size - 2, size - 1
        a = np.zeros((3, size))
        for j, (t, _) in enumerate(copies):
            a[:, j] = np.array(sf.beta(t), float) / 2 / pi
        for j, t in enumerate(vectors):
            a[:, 2 * n + j] = -2 * np.array(sf.beta(t), float) / 2 / pi
        a[:, ix] = (2, 2, 10 / 3)
        a[:, isu] = (sf.MSSM - sf.SM) / 2 / pi
        r = sf.INV - sf.SM * log(m / sf.MZ) / 2 / pi
        plus, minus = a.copy(), a.copy()
        plus[:, sl], minus[:, sl] = -1, 1
        rows, hi = [], []
        lo, top = np.zeros(size), np.ones(size)
        for j, (t, k) in enumerate(copies):
            top[j] = log(m / (1e16 if t in "du" else 2.5e3 if t in ("Q", "sextet", "octet") else 1e3))
            v = np.zeros(size)
            if k is None:
                v[j], v[e] = -1, 5
                rows.append(v)
                hi.append(0)
                top[n + j] = 0
                continue
            for s in (1, -1):
                w = np.zeros(size)
                w[j], w[e], w[n + j] = s, -s * k, -40
                rows.append(w)
                hi.append(0)
        for j in range(nv):
            top[2 * n + j] = log(m / 1e3)
            w = np.zeros(size)
            w[2 * n + j], w[2 * n + nv + j] = 1, -40
            rows.append(w)
            hi.append(0)
        lo[e], top[e], lo[ix], top[ix] = log(2), log(20), x - 0.5, x + 0.5
        lo[isu], top[isu], top[sl] = log(m / msusy[1]), log(m / msusy[0]), goal
        c = np.zeros(size)
        c[n : 2 * n] = 1
        c[2 * n + nv : 2 * n + 2 * nv] = 1
        integ = c.copy()
        c[sl] = 1e-3
        con = [LinearConstraint(plus, -np.inf, r), LinearConstraint(minus, r, np.inf)]
        if rows:
            con.append(LinearConstraint(np.array(rows), -np.inf, hi))
        s = milp(c, constraints=con, integrality=integ, bounds=Bounds(lo, top), options={"time_limit": 30})
        if s.x is not None:
            k = round(s.x[n : 2 * n].sum() + s.x[2 * n + nv : 2 * n + 2 * nv].sum())
            got = k, float(x), round(float(s.x[sl]), 2), [f"{t} {m * np.exp(-s.x[2 * n + j]):.0e}" for j, t in enumerate(vectors)]
            best = min(best, got)
    return best


def main(what, *paths):
    if what == "up":
        for p in paths:
            up(p)
        return
    d = json.load(open(paths[0], encoding="utf8"))
    eaten = {t["model"].removesuffix(":0"): t["eaten by them"] for t in d["tests"]}
    for name, c in d["counts over many flat sets (chosen + light)"].items():
        b = c.get("d, u >= 1e16", {}).get("best")
        if not b:
            continue
        copies = [(NAME.get(t, t), k) for t, ks in literal_eval(b[2]) for k in ks]
        vec = [t for t, n in eaten.get(name, {}).items() for _ in range(n) if t != "L"]
        res = chosen(copies)
        print(name, "published", b[:2], "| mine", res, "| with the massive vectors free", (vec, chosen(copies, vec)) if vec else "-", flush=True)
    print("nothing below M_s but one e-type vector:", chosen([], ["e"]), "| everything at M_s, no vector:", chosen([]))
    for r in d["larger groups, contents after breaking"]:
        if r["eaten"].get("e") and r["miss, every copy free"][0] > 2.7:
            copies = [(t, 1) for t, n in r["pairs left"].items() for _ in range(n)]
            print(r["model"], "all pairs at order 1, W_R free:", chosen(copies, ["e"]), "| up:", r["up"]["H_u by rank"], r["up"]["one heavy family"], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
