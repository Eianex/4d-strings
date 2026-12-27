# ruff: noqa: E501, E741
"""Forces of S1 with the masses of W and of K together (task t3-proton): one chosen number, the K mass, for every pair with opposite classes.

t3_proton_split.py gave a K mass only to the pairs that W leaves massless.  But most pairs that W makes heavy with ten vevs are also allowed in K, so they never weigh less than K.
Mass matrix of each kind = W (largest product of the actual vevs, modulus one, random phases) + K (1 for opposite classes: assumption; random phases) times the K mass.
Vevs: points of t3_proton_light.py (exact cubic signs).  D of SU(2): antisymmetric matrix.  One pair of Higgs doublets stays light;
one pair u and one pair e are eaten by gauge bosons of string-scale mass (gold of k_masses.Vacuum), left out.  Two loops, no string thresholds, partners at MS.
Run: python FILE LIGHT.json OUT.json NAME
"""

import json
import sys
from collections import Counter
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_proton_dim5 import MSTRING
from t3_proton_light import Rules
from t3_proton_size import Size
from t3_small_forces import forces, low

KINDS = {"d": ((0, 1, 0, 2), "uu"), "u": ((0, 1, 0, -4), "uu"), "f": ((0, 0, 0, 3), "ee"), "e": ((0, 0, 0, 6), "ee"), "t": ((1, 0, 0, 1), "uu"), "L": ((0, 0, 1, -3), "LL"), "n": ((0, 0, 1, 0), "LL")}
DRAWS = 24


def matrices(m, S, z):
    g, r, out = Size(m, S, z), Rules(m, S), {}
    at = lambda x: [i for i, l in enumerate(m.lab) if (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) == x]  # noqa: E731
    for k, (x, op) in KINDS.items():
        y = (x[1], x[0], x[2], -x[3])  # highest weight of the partner
        w = np.array([[g(op, *((j, i) if k == "t" else (i, j))) for j in at(y)] for i in at(x)])
        kk = np.array([[r(i, j)[1] and not (k == "n" and i == j) for j in at(y)] for i in at(x)], float)
        out[k] = w, kk
    return out


def masses(mats, mk, rng, mt=None):
    """{kind: masses in GeV, heaviest first}: median of random phases."""
    out = {}
    for k, (w, kk) in mats.items():
        s = []
        for _ in range(DRAWS):
            a, b = (x * np.exp(2j * np.pi * rng.random(x.shape)) for x in (w * MSTRING, kk * (mk if mt is None or k != "t" else mt)))
            a = a + b
            if k == "n":
                a = np.triu(a, 1) - np.triu(a, 1).T
            s.append(np.linalg.svd(a, compute_uv=False)[: min(w.shape)])
        s = np.median(s, axis=0)
        out[k] = s[::2] if k == "n" else s[:-1] if k in "Lue" else s  # light Higgs pair; eaten pairs
    return out


def row(mats, lk, lt, ms, st, rng):
    a, w = masses(mats, 10.0**lk, rng, None if lt is None else 10.0**lt), Counter()
    for k, v in a.items():
        for y in v:
            if y < 1e17:
                w[float(f"{max(y, ms):.1e}"), k] += 1
    f = forces([(s, {k: n}) for (s, k), n in w.items()], steps=5, ms=ms, start=st)
    return {"partners": ms, "log10 K mass": float(lk), "log10 K mass of t": lt, "miss": f and round(f[0], 2), "string scale": f and float(f"{f[2]:.1e}"), "lightest": {k: float(f"{v[-1]:.1e}") for k, v in a.items() if len(v)}}


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    r, out, rng = json.loads(Path(sys.argv[1]).read_text())[sys.argv[3]], [], np.random.default_rng(0)
    starts = {ms: low(ms) for ms in (3e3, 1e6, 1e9)}
    for p in r["points"]:
        z = dict(zip(r["S"], (complex(*x) for x in p["z"]), strict=True))
        mats = matrices(m, r["S"], z)
        print("size", p["size"], {k: (a.shape, "entries of W", int((a > 0).sum()), "of K", int(b.sum())) for k, (a, b) in mats.items()}, flush=True)
        x = {"size": p["size"], "K mass 0": {k: [float(f"{y:.1e}") for y in v] for k, v in masses(mats, 0, rng).items()}, "forces": []}
        print("  ", x["K mass 0"], flush=True)
        for ms, st in starts.items():
            for lk in np.arange(np.ceil(2 * np.log10(ms)) / 2, 16.6, 0.5):
                x["forces"].append(row(mats, lk, None, ms, st, rng))
            q = [(y["miss"], y["log10 K mass"]) for y in x["forces"] if y["partners"] == ms and y["miss"] is not None]
            print("   partners", ms, "best (miss, log10 K)", sorted(q)[:3], "all", [(b, a) for a, b in q], flush=True)
        two = [row(mats, a, b, 3e3, starts[3e3], rng) for a in range(4, 17) for b in range(4, 17)]
        x["triplets at their own K mass"] = sorted([y for y in two if y["miss"] is not None], key=lambda y: y["miss"])[:5]
        print("   two K masses", [(y["miss"], y["log10 K mass"], y["log10 K mass of t"]) for y in x["triplets at their own K mass"]], flush=True)
        out.append(x)
        Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
