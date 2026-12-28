# ruff: noqa: B007, E501, E741
r"""One-loop masses of all the scalars of the strings found by origin24_third.py  (task origin-24).

Run: python FILE LIST.pkl ... OUT.json     |     python FILE show FILE.json
"""
import hashlib
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
from origin22_half import factors
from origin24_mass import LEV, Masses, Tables
from origin24_string import Class, String, gravity


def neutral(S):
    """Massless neutral states besides the graviton multiplet: cosets of w = 0 in the sectors other than the untwisted one."""
    C = S.C
    return sum(len([1 for nr, k in C.cont[i] if abs(nr - 1) < 1e-5]) for a in np.ndindex(*C.ord) for _, w, i in S.vectors(a, 1e-6) if i != C.zero and i >= 0)


def every(X):
    """[(sector, mass^2, number of real scalars, massless tail, tree cubic)] by multiplet, and the worst misfits."""
    val, num, err = {}, {}, [0., 0.]
    for j, ks in X.scalars().items():
        m = np.round(np.abs(X.vec @ X.vec[j]), 3)
        lab = X.C.col[X.lab]                                           # physical type of the coset
        o = np.lexsort((m, lab))
        key = lab[j], hashlib.md5(np.c_[lab[o], np.round(1000 * m[o])].astype(int).tobytes()).hexdigest()
        num[key] = num.get(key, 0) + 2 * len(ks)
        if key not in val:
            r = [X.mass(j, k) for k in ks]
            assert np.ptp([x[0] for x in r]) < 1e-3
            val[key] = r[0]
            err = [max(err[0], X.errors[1], X.errors[2]), max(err[1], r[0][2])]
    return [(X.C.lab[X.C.first[k[0]]][1].tolist(), *(round(float(val[k][i]), 3) for i in (0,)), num[k], round(float(val[k][1]), 1), round(float(val[k][3]), 1)) for k in val], err


def run(name, L, v, d, tab, C):
    S = String(C, L, [v, d])
    sp = S.spectrum()
    V = np.array([w for w, _, k, _ in sp[0, 0] if k == "V"])
    X = Masses(S, tab)
    rows, err = every(X)
    n = {}
    for a, x in sp.items():
        for _, nr, k, m in x:
            key = f"{a}{k if nr > .999 else 'tachyon'}"
            n[key] = n.get(key, 0) + m
    ms = {}
    for a, m, k, t, c in rows:
        key = str(a), round(m, 1)
        ms[key] = ms.get(key, 0) + k
    return {"class": name, "lattice": L.name, "T": L.T.round(9).tolist(), "v": np.round(3 * np.linalg.solve(L.G, L.L @ v)).astype(int).tolist(), "d": np.round(2 * np.linalg.solve(L.G, L.L @ d)).astype(int).tolist(),
            "L": L.L.round(9).tolist(), "group": "+".join(x for x, _ in factors(V)) if len(V) else "", "states": n, "neutral": neutral(S), "anomaly": gravity(sp),
            "masses": sorted([a, m, k] for (a, m), k in ms.items()), "cubic": max(abs(x[4]) for x in rows), "errors": err}


if __name__ == "__main__":
    if sys.argv[1] == "show":
        for r in json.loads(Path(sys.argv[2]).read_text()):
            print(r["lattice"], r["group"], "neutral", r["neutral"], "anomaly", r["anomaly"], [(a, m, k) for a, m, k in r["masses"]], "cubic", r["cubic"])
        sys.exit()
    name, out = "1/3,1/3 A2^2", []
    C, tab = Class(name), Tables(*LEV["1/3,1/3 A2^2"])
    path = Path(sys.argv[-1])
    if path.exists():
        out = json.loads(path.read_text())
    for p in sys.argv[1:-1]:
        with open(p, "rb") as f:
            for L, v, d, _ in pickle.load(f):
                t = time.time()
                r = run(name, L, v, d, tab, C)
                if any(r["masses"] == x["masses"] and r["group"] == x["group"] for x in out):
                    continue
                out.append(r)
                path.write_text(json.dumps(out))
                print(r["lattice"], r["group"], "neutral", r["neutral"], "anomaly", r["anomaly"], r["masses"], "cubic", r["cubic"], r["errors"], round(time.time() - t), flush=True)
