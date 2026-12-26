# ruff: noqa: E501, E741, E731, B007, B023
"""Second code for T3 (task t3-vacuum): spectrum, anomalies and cubic top from the glue code of A4^6, without strings4d.

Left lattice: A4^6 in R^30 with the glue words 1(01441) and cyclic shifts of the last five letters.  Plane u, w and left shift s are read from
data/t3_vacuum_defs.json.  Right lattice, twist and projection as in t2_vacuum_check.py (dual of A2 + D4, phi = (0, 2, -2; 0, 3, 2, 1)/6, v = (1/6, 1/3, -1/2)),
whose three numerical tools (row reduction, LLL, shell enumeration) are used; the glue map I*/I = N*/N is rebuilt from the norms.
Run: python FILE DEFS.json [TABLE.json.gz]   (numpy only)
"""

import gzip
import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from t2_vacuum_check import PHI, V, lll, reduce_int, shell


def near(x, m=1):
    return abs((x + 1e-9) % m) < 1e-6


def lattice(u, w):
    """A Z-basis of the Niemeier lattice N(A4^6) that contains u and w."""
    root = np.zeros((24, 30))
    for f in range(6):
        for i in range(4):
            root[4 * f + i, 5 * f + i], root[4 * f + i, 5 * f + i + 1] = 1, -1
    glue = [np.r_[np.ones(5 - i), -np.zeros(i)] * i / 5 - np.r_[np.zeros(5 - i), np.ones(i)] * (5 - i) / 5 for i in range(5)]
    word = [0, 1, 4, 4, 1]
    gen = np.array([*root, *[np.concatenate([glue[c] for c in [1, *word[k:], *word[:k]]]) for k in range(5)]])
    base = reduce_int(np.round(gen * 5)) / 5
    g = base @ base.T
    assert np.abs(g - np.round(g)).max() < 1e-9 and abs(np.linalg.det(g) - 1) < 1e-6 and all(round(x) % 2 == 0 for x in np.diag(g))
    for x in (u @ root, w @ root):
        assert np.abs(base @ x - np.round(base @ x)).max() < 1e-9, "u, w are not in the lattice"
    return root, base


def spectrum(d):
    """(gauge roots, left-handed massless matter [(sector, p_L, H-momentum, p_R)], charge basis) of the model d."""
    six = lambda z: np.array([float(Fr(x)) for x in z])
    root, base = lattice(six(d["u"]), six(d["w"]))
    u, w, s = (six(d[k]) @ root for k in ("u", "w", "s"))
    f = np.array([u, w])
    pr = np.eye(30) - f.T @ np.linalg.inv(f @ f.T) @ f
    dual = lll(reduce_int(np.round(base @ pr * 60)) / 60)
    det = 1 / np.linalg.det(dual @ dual.T)
    cls = lambda p: tuple(np.round((p @ dual.T) * 12).astype(int) % 12)
    reps = {}
    for a in itertools.product(range(-1, 2), repeat=3):
        for c in itertools.combinations(range(22), 3):
            p = sum(x * dual[i] for x, i in zip(a, c, strict=True))
            reps.setdefault(cls(p), p)
    assert len(dual) == 22 and round(det, 6) == len(reps) == 12 and np.abs(s @ f.T).max() < 1e-9
    zero = cls(0 * s)
    a2 = [np.zeros(3), np.array([1, 1, -2]) / 3, np.array([2, -1, -1]) / 3]
    d4 = [np.zeros(4), np.array([1, 0, 0, 0]), np.full(4, 0.5), np.array([0.5, 0.5, 0.5, -0.5])]
    rb = np.array([[1, -1, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0, 0], [0, 0, 0, 1, -1, 0, 0], [0, 0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 0, 1, -1], [0, 0, 0, 0, 0, 1, 1]], float)
    g3 = next(p for c, p in reps.items() if c != zero and cls(3 * p) == zero)
    g2 = [p for c, p in reps.items() if c != zero and cls(2 * p) == zero]
    maps = [(np.r_[x, d4[0]], np.r_[a2[0], y], np.r_[a2[0], z]) for x in a2[1:] for y, z in itertools.permutations(d4[1:], 2)
            if near(g3 @ g3 - x @ x, 2) and near(g2[0] @ g2[0] - 1, 2) and near(g2[1] @ g2[1] - 1, 2) and near(g2[0] @ g2[1] - y @ z)]
    assert len(maps) == 12  # isometries of the glue group: all are tried below
    lev = s @ s - PHI @ PHI - V @ V
    assert near(3 * lev)
    shells = [shell(dual, k * s, 2.0) for k in range(6)]
    spins = []
    for k in range(6):
        c = []
        for q in itertools.product(np.arange(-3.5, 4), repeat=3):
            r = np.array([0.5, *q]) + k * V
            if round(0.5 + sum(q)) % 2 == 0 and r @ r <= 1 + 1e-9:
                c.append(r)
        spins.append(c)
    gauge = [p for p in shells[0] if cls(p) == zero and near(p @ s)]
    out = []
    lb = lll(rb)
    for r3, r2, r2b in maps:
        gl = {cls(x * g3 + y * g2[0] + z * g2[1]): x * r3 + y * r2 + z * r2b for x in range(3) for y in range(2) for z in range(2)}
        fields, memo = [], {}
        for k in range(6):
            for p in shells[k]:
                cc = cls(p - k * s)
                for n, r in enumerate(spins[k]):
                    key = (k, cc, n)
                    if key not in memo:
                        c, left = gl[cc] + k * PHI, 1 - r @ r
                        memo[key] = shell(lb, c, left) if left > 1e-9 else ([np.zeros(7)] if len(shell(lb, c, 0.0)) else [])
                    for q in memo[key]:
                        if near(p @ s - q @ PHI - r @ V - k * lev / 2):
                            if k == 0 and cc == zero and near(p @ s) and np.abs(r[1:] - r[1]).max() < 1e-9:
                                continue  # gaugino
                            fields.append((k, p, r[1:] + 0.5, q))
        out.append(fields)
    bas = np.array([[float(Fr(x)) for x in r] for r in d["charge basis"]]) @ root
    return np.array(gauge), out, bas


def main(defs, table):
    d = json.loads(Path(defs).read_text())
    gauge, spec, bas = spectrum(d)
    raw = Path(table).read_bytes()
    t = json.loads(gzip.decompress(raw) if table.endswith("gz") else raw)
    old = Counter((tuple(int(6 * Fr(x)) for x in f["q"]), f["t"], tuple(int(6 * Fr(x)) for x in f["h"])) for f in t["fields"])
    key = lambda x: (tuple(np.round(bas @ x[1] * 6).astype(int)), x[0], tuple(np.round(x[2] * 6).astype(int)))
    same = [Counter(map(key, f)) == old for f in spec]
    print("roots", len(gauge), len(t["roots"]), "| fields for the 12 glue maps", [len(f) for f in spec], "| same list as the census engine", same)
    res = []
    gi = np.array([[float(Fr(x)) for x in r] for r in t["gi"]])
    toleft = lambda q: np.array([float(Fr(x)) for x in q]) @ gi @ bas
    e = [toleft(z) for z in t["colour and weak"]] + [toleft(t["Y"])]
    for fields, ok in zip(spec, same, strict=True):
        if not ok:
            continue
        P = np.array([x[1] for x in fields])
        lab = [tuple(np.round([p @ z for z in e], 4)) for p in P]
        hw = Counter(x for x in lab if min(x[:3]) >= 0)
        net = {x: n - hw.get((x[1], x[0], x[2], -x[3]), 0) for x, n in hw.items()}
        pick = lambda *y: [i for i, x in enumerate(lab) if x == y]
        qs = [i for i, x in enumerate(lab) if x[2] == 1 and x[3] == 0.1667 and x[:2] == (1, 0)]
        tr = []
        for i, j, k in itertools.product(qs, pick(-1, 0, 0, -0.6667), pick(0, 0, -1, 0.5)):
            if np.abs(P[i] + P[j] + P[k]).max() < 1e-6:
                tr.append((tuple(np.round(fields[i][2] + fields[j][2] + fields[k][2], 6)), float(np.abs(fields[i][3] + fields[j][3] + fields[k][3]).max())))
        res.append({"sectors": dict(sorted(Counter(x[0] for x in fields).items())), "T": float(np.abs(P.sum(0)).max()), "sum qqq": float(np.abs(np.einsum("ai,aj,ak->ijk", P, P, P)).max()),
                    "k_Y": round(float(2 * e[3] @ e[3]), 9), "net": {k: v for k, v in net.items() if v > 0}, "top": len(tr), "H sums": Counter(x[0] for x in tr), "max right momentum": max(x[1] for x in tr)})
    for r in res[:1]:
        print(json.dumps({k: str(v) for k, v in r.items()}, indent=1))
    print("glue maps that agree:", len(res), "| zero right momentum in the top triples for:", sum(r["max right momentum"] < 1e-9 for r in res))
    return res


if __name__ == "__main__":
    main(*sys.argv[1:])
