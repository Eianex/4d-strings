# ruff: noqa: E501
"""The four Z6-II three-family models with T = 0 of the transposition census, and the three models without supersymmetry
(task exact-point). The Z6-II ones are taken at a generic point of plane 3, where only the roots of I and of level two survive.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ORB5.pkl OUT.json
"""

import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import e6_siblings as es
import exact_point as ep
import numpy as np


def top_by_sector(left, g, emb):
    """Component triples Q u^c H with zero total charge, by order-6 sectors (allowed only if they add to 0 mod 6)."""
    q = np.array([z for _, z in left], float) / 6 @ np.linalg.inv(g)
    f, a, b, w = (np.array(t, float) for t in emb)
    lab = np.stack([2 * (q @ g @ r) / (r @ g @ r) for r in (a / 2, b / 2, w / 2)] + [6 * (q @ g @ (f - (a + 2 * b) / 3 - w / 2))], 1)
    lab = [tuple(int(t) for t in x) for x in np.round(lab)]
    anti = {(-1, 0), (1, -1), (0, 1)}
    kind = {"Q": [], "u": [], "H": []}
    for i, (x, y, t, h) in enumerate(lab):
        if (-x, -y) in anti and abs(t) == 1 and h == 1:
            kind["Q"].append(i)
        elif (x, y) in anti and t == 0 and h == -4:
            kind["u"].append(i)
        elif (x, y) == (0, 0) and abs(t) == 1 and h == 3:
            kind["H"].append(i)
    key = {}
    for i in kind["H"]:
        key.setdefault(tuple(np.round(q[i], 4) + 0.0), []).append(i)
    sec = [s for s, _ in left]
    return {str(k): n for k, n in Counter((sec[i], sec[j], sec[m]) for i in kind["Q"] for j in kind["u"]
                                          for m in key.get(tuple(np.round(-q[i] - q[j], 4) + 0.0), [])).items()}


def main(pkl, out):
    like, data, res = es.twist_of(pkl), json.loads(es.DATA.read_text()), {}
    for k, i in ((0, 0), (4, 6), (2, 7), (12, 0)):
        c = data[k]
        g, m = np.array(c["gram of I"]), c["three families"][i]
        gi = np.linalg.inv(g)
        h = np.array(m["x"]) / 3 + np.array(m["y"]) / 2
        left = es.Only(g, like).left(h)
        h6 = np.round(6 * h @ g).astype(int)
        two = [tuple(int(t) for t in np.round(3 * r @ g)) for r in es.pf.level_two_roots(g) if r @ h6 % 6 == 0]
        one = [tuple(int(t) for t in 6 * r @ g) for r in es.pf.of_norm(g, 2) if r @ h6 % 6 == 0]
        s0 = {q: n for (a, q), n in left.items() if a == 0}
        gauge = Counter({q: 1 for q in two if s0.get(q, 0)})
        gauge.update({q: 1 for q in one})
        gauge[(0,) * 14] = 14
        ferm = Counter()
        for (_, q), n in left.items():
            ferm[q] += n
        chi = ferm - gauge
        q, n = np.array(list(chi), float) / 6 @ gi, np.array(list(chi.values()))
        f, a, b, w = (np.array(t, float) for t in m["contents"][0]["embedding"])
        roots = np.array([r for r in gauge if any(r)], float).reshape(-1, 14) / 6 @ gi
        res[f"lattice {k}, class {i}"] = {
            "group at the enhanced point": m["roots"], "T max": float(np.abs(n @ q).max()), "chirals": int(n.sum()),
            "flat": ep.count_flat(q, n, roots, (a / 2, b / 2, w / 2, f - (a + 2 * b) / 3 - w / 2), lambda u, v, g=g: u @ g @ v.T),
            "Q u H by charge, sectors": top_by_sector(left, g, m["contents"][0]["embedding"]),
            "content (l1, l2, 2T, 6Y)": {str(z): int(t) for z, t in es.pf.content(chi, m["contents"][0]["embedding"]).items()}}
    d = json.loads((ep.DATA / "e6_no_susy_orbits.json").read_text())
    gi = np.array(d["ginv"], float)
    for m in d["models"]:
        t = np.array([[float(Fraction(y)) for y in x[0].split()] for x in m["weyl"]]).T @ np.array([x[1] for x in m["weyl"]], float)
        res[f"no supersymmetry, {m['index']}"] = {"T2": round(float(t @ gi @ t), 6)}
    Path(out).write_text(json.dumps(res))
    print(res)


if __name__ == "__main__":
    main(*sys.argv[1:])
