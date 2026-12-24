# ruff: noqa: E501
"""Lepton-number violation with baryon triality (a2cubed-51, content 27): orders in vevs of every coupling of the light fields.

With this symmetry L and H_d have the same charge: there are four light doublets of hypercharge -1/2 and H_d is one direction among them.
For each light doublet c: Y^d_c = the matrix Q d L_c; for each pair: L_c L_c' e. The one with the best bottom and tau is called H_d; what is
left are the couplings lambda' (Q d L) and lambda (L L e). Heavy fields are integrated out: order = least cost of the enlarged matching minus
the heavy part (generic coefficients). Bilinears H_u L_c: forbidden at every order if the covector exists (a2cubed_51_anneal.Score.protected).
Run: python FILE TABLE.npz SETS.jsonl [NUMBER]  (sets as lists of [multiplet, component])
"""

import itertools
import json
import sys

import a2cubed_51_anneal as an
import numpy as np
from scipy.optimize import linear_sum_assignment

INF = 200.0


def match(c):
    i, j = linear_sum_assignment(c)
    return float(c[i, j].sum()), dict(zip(i.tolist(), j.tolist(), strict=True))


def two(d, a, b, mask):
    """Mass table with rows a, columns b."""
    s = {k: len(v) for k, v in d.pos.items()}
    key = f"{a}-{b}"
    if f"T {key} at" in d.z:
        return d.table(key, (s[a], s[b]), mask)
    return d.table(f"{b}-{a}", (s[b], s[a]), mask).T if f"T {b}-{a} at" in d.z else np.full((s[a], s[b]), an.BIG)


def lepton(d, sc, a):
    """All orders of the set a (mask of vevs)."""
    m = sc.mask(a)
    s = {k: len(v) for k, v in d.pos.items()}
    hl = two(d, "H", "L", m)
    hl[~d.even] = INF
    rows = [i for i in range(s["H"]) if i != sc.h]
    base, at = match(hl[rows])
    used = sorted(at.values())
    light = [c for c in range(s["L"]) if c not in used]
    vec = {}
    for c in light:
        v = np.full(s["L"], INF)
        v[c] = 0
        for j in used:
            cols = [x for x in used if x != j] + [c]
            v[j] = match(hl[np.ix_(rows, cols)])[0] - base
        vec[c] = v
    out = {"light L": [d.sets["L"][c] for c in light], "H_u L": [float(min(hl[sc.h, x] + vec[c][x] for x in range(s["L"]))) for c in light]}
    # heavy parts of Q, d, e
    qb, db, eb = two(d, "Q", "Qb", m), two(d, "db", "d", m), two(d, "eb", "e", m)
    cq, mq = match(qb.T) if s["Qb"] else (0.0, {})
    cd, md = match(db)
    ce, me = match(eb)
    hq, hd, he = sorted(mq.values()), sorted(md.values()), sorted(me.values())
    lq, ld, le = ([x for x in range(s[n]) if x not in h] for n, h in (("Q", hq), ("d", hd), ("e", he)))
    at3, k3, x3 = d.tm["L-Q-d"]
    on = (x3 & ~m) == 0
    y = np.full((len(light), s["Q"], s["d"]), INF)
    for n, c in enumerate(light):
        np.minimum.at(y[n], (at3[on, 1], at3[on, 2]), k3[on] + vec[c][at3[on, 0]])
    lam1 = np.full((len(light), len(lq), len(ld)), INF)
    for n, i, j in np.ndindex(lam1.shape):
        r, c = [*hq, lq[i]], [*hd, ld[j]]
        x = np.full((len(r) + s["db"], len(c) + s["Qb"]), INF)
        x[: len(r), : len(c)] = y[n][np.ix_(r, c)]
        x[len(r):, : len(c)] = db[:, c]
        if s["Qb"]:
            x[: len(r), len(c):] = qb[r]
        lam1[n, i, j] = match(x)[0] - cq - cd
    at3, k3, x3 = d.tm["L-L-e"]
    on = (x3 & ~m) == 0
    lam = {}
    for (n, c), (p, b) in itertools.combinations(enumerate(light), 2):
        z = np.full(s["e"], INF)
        np.minimum.at(z, at3[on, 2], k3[on] + np.minimum(vec[c][at3[on, 0]] + vec[b][at3[on, 1]], vec[c][at3[on, 1]] + vec[b][at3[on, 0]]))
        v = []
        for e in le:
            cols = [*he, e]
            v.append(match(np.vstack([z[cols], eb[:, cols]]))[0] - ce)
        lam[n, p] = v
    # H_d: the light doublet with the best bottom and tau
    def price(n):
        return min(lam1[n].min(), 40) + min(min((min(v) for k, v in lam.items() if n in k), default=40), 40)
    h = min(range(len(light)), key=price)
    rest = [n for n in range(len(light)) if n != h]
    ye = np.array([lam[tuple(sorted((h, n)))] for n in rest])
    out |= {"H_d": out["light L"][h], "Y_d": lam1[h].tolist(), "Y_e": ye.tolist(), "lambda' (one 3 x 3 matrix for each lepton)": lam1[rest].tolist(),
            "lambda (pairs of leptons)": [lam[p] for p in itertools.combinations(rest, 2)], "down": an.costs(np.minimum(lam1[h], INF)), "e": an.costs(np.minimum(ye, INF)),
            "least lambda'": float(lam1[rest].min()), "least lambda": float(min(min(lam[p]) for p in itertools.combinations(rest, 2)))}
    return out


def main(table, sets, number=5):
    d = an.Data(table)
    vev = d.z["vev"].tolist()
    n = 0
    for line in open(sets, encoding="utf8"):
        r = json.loads(line)
        if r["row"] != int(d.z["row"]) or any(list(c) not in vev for c in r["set"]) or n >= int(number):
            continue
        n += 1
        a = np.array([c in [list(x) for x in r["set"]] for c in vev])
        for h in d.h:
            s = an.Score(d, h)
            miss, bad = s.flat(a)
            o = s.orders(a)
            print("==", len(r["set"]), "vevs, H_u", d.sets["H"][h], "charges unbroken", miss, "D-flat", not bad, "mu forbidden at every order", s.protected(a),
                  {k: ([int(x) for x in v] if isinstance(v, list) else v) for k, v in o.items() if k in ("L", "d", "u", "e", "Q", "W", "up", "mu")}, "forces", an.natural(o))
            for k, v in lepton(d, s, a).items():
                print("    ", k, v, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
