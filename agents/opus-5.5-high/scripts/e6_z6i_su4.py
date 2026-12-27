"""Tachyon-free Z6-I models without supersymmetry, one by one (task z6i-su4): spectrum in the exact
engine, roots and frames, stored for the later steps.

ROW = "3": row 3 of data/e6_z6i_class.json (SU(4)_2 x SU(2)_2 x SU(3)_1); "Y169": entry 169 of
data/e6_z6i_yukawa_orders.json (a lattice with an extra even shift, h, delta, torsion).
`build ROW`   states of the 12 sectors theta^a h^al (engine e6_no_susy.Split), massless and below,
              in /tmp/z6i-su4/spec{ROW}.pkl; roots, frames with three families and the anomaly
              check in /tmp/z6i-su4/q{ROW}.pkl.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE build ROW
"""

import json
import pickle
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import e6_no_susy as en
import e6_z6i_models as mo
import e6_z6i_scan as sc
import numpy as np

DATA = Path(__file__).parents[1] / "data"
TMP = Path("/tmp/z6i-su4")
KEY = "(-1)^F e(p.delta), three families without tachyon"


def row_of(i):
    if str(i)[0] == "Y":
        row = json.loads((DATA / "e6_z6i_yukawa_orders.json").read_text())["models"][int(i[1:])]
        return {**row, "216 h": [round(x) for x in row["216 h"]]}
    return json.loads((DATA / "e6_z6i_class.json").read_text())[KEY][int(i)]


def even_shift(row):
    """(216 x extra even shift, its order) of the parent lattice."""
    even = [round(x) for x in row.get("216 even", [0] * 24)]
    return even, row.get("m", 1) if any(even) else 1


def split_of(row):
    """(Split, inverse Gram of I, ambient basis of I, d)."""
    even, m = even_shift(row)
    orb = mo.orbifold({**row, "p": m, "216 delta": even})
    base = np.array(orb.base.tolist(), float)[:, :24]
    gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))
    d = 2 * (np.array(row["216 delta"]) / 216) @ sc.G24 @ base.T @ gi
    assert np.abs(d - np.round(d)).max() < 1e-6
    d = np.round(d).astype(int)
    return en.Split(orb, d, 1 - 2 * row["eps"]), gi, base, d


def frames(row, roots, q, n):
    """Frames outside SU(5) with three equal net families, the sign of the families positive."""
    even, m = even_shift(row)
    sp = sc.space(row["case"])
    lat = sc.Lattice(sp, np.round(m * np.array(even) / 216 @ sp.co).astype(int), m)
    amb, eu = lat.f_vectors()
    on = np.ones(len(amb), bool)
    for k in ("216 h", "216 delta"):
        t = amb @ sc.G24 @ (np.array(row[k]) / 216)
        on &= np.abs(t - np.round(t)) < 1e-4
    fr = sc.frames(roots, eu[on])
    fr = [w for w, k in zip(fr, sc.roots_in_span(roots, fr), strict=True) if k == 8]
    out = []
    for w in fr:
        net, only = sc.is_exact(sc.reading(q, n, w))
        if only and len(set(net)) == 1 and net[0] == 3:
            out.append(w)
    return out


def anomaly(q, n, base):
    """(Tr q, largest entry of Tr qqq - (Tr q)_(i P_jk) / 12): zero for one anomalous direction."""
    T, b = n @ q, sc.euclid(sc.proj(base))
    P = np.linalg.pinv(b) @ b
    x = np.einsum("i,jk->ijk", T, P)
    x = x + x.transpose(1, 0, 2) + x.transpose(2, 1, 0)
    return T, np.abs(np.einsum("n,ni,nj,nk->ijk", n, q, q, q) - x / 12).max()


def build(i):
    row = row_of(i)
    split, gi, base, d = split_of(row)
    out = {"row": row, "gi": gi, "base": base, "d": d, "orb": split.orb, "states": {}, "below": {}}
    q, n, roots, neutral, tach = [], [], [], 0, 0
    for a in range(6):
        for k in (0, 1):
            out["states"][a, k] = en.sector(split, a, k)
            out["below"][a, k] = en.sector(split, a, k, below=True)
            split.vecs.clear()
            s = out["states"][a, k]
            c = Counter()
            for (x, _, r), m in s.items():
                x = sc.euclid(sc.proj(np.array([float(t) for t in x]) @ gi @ base))[0]
                c["fermions"] += m * (r[0].denominator == 2)
                c["vectors"] += m * (abs(r[0]) == 1)
                c["scalars"] += m * (r[0] == 0)
                if r[0] == -Fraction(1, 2):
                    q.append(x)
                    n.append(m)
                if r[0] == 1:
                    neutral += m * (np.abs(x).max() < 1e-6)
                    roots += [x] * int(np.abs(x).max() > 1e-6)
            tach += sum(out["below"][a, k].values())
            print(a, k, dict(c), "below", sum(out["below"][a, k].values()), flush=True)
    split.orb._z.clear()
    with open(TMP / f"spec{i}.pkl", "wb") as fo:
        pickle.dump(out, fo)
    q, n, roots = np.array(q), np.array(n, float), np.array(roots)
    T, bad = anomaly(q, n, base)
    fr = frames(row, roots, q, n)
    print("Weyl fermions", n.sum(), "neutral vectors", neutral, "roots", len(roots), "tachyons",
          tach, "|Tr q|", np.linalg.norm(T).round(4), "Green-Schwarz defect", bad,
          "frames", len(fr))
    for a, b, w, f in fr:
        y = f - (4 * a + 2 * b) / 3 - w
        print("   Y^2", (y @ y).round(4), "Tr Y", (y @ T).round(5))
    with open(TMP / f"q{i}.pkl", "wb") as fo:
        pickle.dump({"roots": roots, "frames": fr, "T": T}, fo)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2])
