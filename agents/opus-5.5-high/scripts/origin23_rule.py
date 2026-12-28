# ruff: noqa: E501, E741
r"""Which number separates the strings whose scalars are all stable?  Exact linear dependence of the one-loop mass on the charges of the massless states  (task origin-23).

For a scalar (w, k0) of the h sector:  S_X = sum over the massless states X of (w.p)^2, X = gauge bosons (left currents), scalars, untwisted / h / twisted fermions.
Run: python FILE collect OUT.pkl | python FILE fit OUT.pkl
"""
import json
import pickle
import sys
from pathlib import Path

import numpy as np
from origin22_half import summary
from origin22_mass import Mass, orbits, scalars
from origin22_scan import load

DATA = Path(__file__).parents[1] / "data"


def charges(M):
    """[(type of the scalar, dimension, w, {X: sum (w.p)^2}, {X: number})] by gauge multiplet; fermions left-handed only, scalars and currents real components."""
    s = summary(M)
    vec = np.unique(np.round(np.array([w for _, w in s["vec"]]), 6), axis=0)
    sc = np.array([w for _, w in s["scalars"]])
    ferm = {b: np.array([w for a, w in s["fermions"] if (a[0] == 0, a[0] == 2, a[0] % 2 == 1)[b]]).reshape(-1, vec.shape[1]) for b in range(3)}
    u = np.unique(np.round(sc, 6), axis=0)
    out = []
    for o in orbits(vec, u):
        w = u[o[0]]
        q = {"vec": ((vec @ w)**2).sum(), "sca": ((sc @ w)**2).sum(), **{f"f{b}": ((ferm[b] @ w)**2).sum() for b in range(3)}}
        out.append((len(o), w, q))
    return out, {"vec": len(vec), "sca": len(sc), **{f"f{b}": len(ferm[b]) for b in range(3)}}


def collect(path):
    out = []
    for i, r in enumerate(json.loads((DATA / "origin22_half.json").read_text())["strings"]):
        if not r["net"] or r["neutral"] != [0, 0] or not r["scalars"]:
            continue
        M = load(r)
        m = Mass(M)
        ch, n = charges(M)
        for dim, w, q in ch:
            j = np.flatnonzero((np.abs(m.vec - w).max(1) < 1e-4) & (np.array([x[0] for x in m.W]) == 1))[0]
            t = "E" if m.gs[j] == 1 else "O"
            out.append({"string": i, "group": r["group"], "type": t, "dim": dim, "q": q, "n": n, "Nb-Nf": r["Nb-Nf"]})
        rows = sorted((x[0], x[1], float(x[2])) for x in scalars(M, m))
        mine = sorted(range(len(ch)), key=lambda k: (out[len(out) - len(ch) + k]["type"], out[len(out) - len(ch) + k]["dim"]))
        # the masses are matched through type, dimension and, when several are left, the fit coefficients: recomputed one by one below
        for k in mine:
            e = out[len(out) - len(ch) + k]
            e["cand"] = [x[2] for x in rows if x[:2] == (e["type"], e["dim"])]
        print(i, r["group"], [(e["type"], e["dim"], sorted({round(c, 2) for c in e["cand"]})) for e in out[len(out) - len(ch):]], flush=True)
        Path(path).write_bytes(pickle.dumps(out))


def fit(path):
    D = pickle.loads(Path(path).read_bytes())
    E = [e for e in D if max(e["cand"]) - min(e["cand"]) < .02]
    keys = ["vec", "sca", "f0", "f1", "f2"]
    X = np.array([[1, *[e["q"][k] for k in keys], e["n"]["vec"], e["n"]["sca"], e["n"]["f0"], e["n"]["f1"], e["n"]["f2"]] for e in E], float)
    y = np.array([e["cand"][0] for e in E])
    print("rows", len(E), "of", len(D), "rank of the integers", np.linalg.matrix_rank(X, tol=1e-6))
    for name, cols in (("charges only", range(6)), ("charges and numbers", range(11)), ("vec, sca", (0, 1, 2)), ("bosons - fermions", None)):
        A = X[:, list(cols)] if cols is not None else np.c_[X[:, 0], X[:, 1] + X[:, 2] / 2 - X[:, 3:6].sum(1)]
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        print(name, "largest misfit", round(np.abs(A @ c - y).max(), 3), "coefficients", c.round(4))


if __name__ == "__main__":
    {"collect": collect, "fit": fit}[sys.argv[1]](sys.argv[2])
