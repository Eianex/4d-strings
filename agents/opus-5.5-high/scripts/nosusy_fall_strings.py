# ruff: noqa: E501
r"""The seven strings of nosusy-confine: directions that are flat to all orders at tree level, with their one-loop slope  (task nosusy-fall).

Right side of a massless scalar = a line of three letters among nine (affine plane of order 3: 12 lines in 4 parallel classes; class 0 untwisted, 1 to 3 twisted).
A term of W needs every letter 1 mod 3 times (each letter is a Z3 charge of the right side).  Fields on one line, or on two lines of different classes, cover at most 5 letters, one more field at most 8: no term of W, no force from one.
So a direction with D = 0 on them is flat to all orders.  One line of class 0: a boost of the lattice, slope computed exactly.  Two lines: slope from the integrated masses.
Run: python FILE [OUT.json]
"""
import itertools
import json
import sys
from pathlib import Path

import nosusy_fall_lattice as nf
import numpy as np
from nosusy_e6_engine import vec
from nosusy_e6_masses import M6, fi, fields, right_full
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from nosusy_z3_vacuum import orbit
from scipy.optimize import linprog

DATA = Path(__file__).parents[1] / "data"


def lines():
    """{right vector: (letters, class)} of the massless scalars, class 0 = no turn, 1 + j = turned, right class j."""
    out = {}
    for (k, a), base in (((0, 0), 0), ((1, 0), 1)):
        for j, z in right_full()[k, a, False]:
            if abs(z[0]) < .1 and z[1:4].sum() > 0:
                x = np.repeat(z[1:4], 3) / np.sqrt(3) + z[4:13]
                out[tuple(np.round(z, 4))] = frozenset(np.flatnonzero(np.abs(x) > 1e-6).tolist()), base + j
    return out


def slope(mass, W):
    r = linprog(mass, A_eq=np.vstack([W.T, np.ones(len(W))]), b_eq=np.r_[np.zeros(W.shape[1]), 1.], method="highs")
    return None if r.status else r


def seven():
    return {tuple(x["V"]): x for x in json.loads((DATA / "nosusy_confine_survivors.json").read_text()) if x["x"]}


def setup(V, x):
    fl, st = fields(M6(nf.L6, V))
    al, k, ln = algebra(st["roots"]), st["fe"][2][:, 0] > 0, lines()
    a = al[x["w"]][1]
    c, _ = orient(st["fe"][1][k], al[x["c"]][1], a)
    H = np.vstack([al[f][1] for f in x["H"]])
    W = [orbit(f[1], st["roots"]) for f in fl]
    F, W = np.repeat(np.arange(len(fl)), [len(w) for w in W]), np.vstack(W)
    sm = (np.abs(W @ np.vstack([c, a]).T).max(1) < .5) & (np.abs(W @ np.array(x["Y"])) < 1e-3)
    return {"W": W, "F": F, "class": np.array([ln[tuple(np.round(f[2], 4))][1] for f in fl]), "sm": sm, "neutral": sm & (np.abs(W @ H.T).max(1) < .5), "roots": st["roots"], "pole": np.array([f[1] for f in fl]) @ fi(st)}


def masses(V, n):
    """Integrated masses, or None for the fields without them."""
    m, e = np.full(n, np.nan), np.zeros(n)
    for r in json.loads((DATA / "nosusy_confine_masses.json").read_text()) + json.loads((DATA / "nosusy_fall_masses.json").read_text()):
        if tuple(int(t) for t in r["V"].split(",")) == V:
            for i, y in enumerate(r["rows"]):
                i = y.get("i", i)
                m[i], e[i] = y["smooth"] + y["pole"], y["error"]
    return m, e


def triples(s):
    """Three weights of class 0 that add up to zero, one for each set of fields; neutral ones preferred."""
    k = np.flatnonzero(s["class"][s["F"]] == 0)
    X = np.round(s["W"][k] * 3).astype(int)
    pos, out = {tuple(x): i for i, x in zip(k, X, strict=True)}, {}
    for a, b in itertools.combinations_with_replacement(range(len(k)), 2):
        c = pos.get(tuple(-X[a] - X[b]))
        if c is not None:
            t = [k[a], k[b], c]
            key, good = tuple(sorted(s["F"][t].tolist())), (bool(s["neutral"][t].all()), bool(s["sm"][t].all()))
            if key not in out or good > out[key][1:]:
                out[key] = s["W"][t], *good
    return out


def exact(f):
    """Slope along the boost at the start."""
    return -f.second(nf.eight(12.)) / 8 / np.pi**2


if __name__ == "__main__":
    out = []
    for V, x in seven().items():
        s = setup(V, x)
        print("\nV", V, x["algebra"])
        row = {"V": V, "one line": [], "two lines": []}
        for k, (t, neu, sm) in triples(s).items():
            v = exact(nf.Fall(V, t))
            row["one line"].append({"fields": k, "neutral": neu, "neutral under the SM": sm, "slope": round(float(v), 2)})
            print("   one line", row["one line"][-1], flush=True)
        m, e = masses(V, len(s["class"]))
        have = ~np.isnan(m)[s["F"]]
        rt = {tuple(r) for r in np.round(3 * s["roots"]).astype(int)}
        for c, name in itertools.product(itertools.combinations(range(4), 2), ("neutral", "all")):   # classes
            k = have & np.isin(s["class"][s["F"]], c) & (s["neutral"] if name == "neutral" else True)
            r = slope(m[s["F"]][k], s["W"][k]) if k.any() else None
            if r is None or r.fun > 0:
                continue
            on = np.flatnonzero(k)[r.x > 1e-8]
            pairs = [(a, b) for a, b in itertools.combinations(on, 2) if s["F"][a] == s["F"][b] and tuple(np.round(3 * (s["W"][a] - s["W"][b])).astype(int)) in rt]
            row["two lines"].append({"classes": c, "fields": s["F"][on].tolist(), "neutral": name == "neutral", "slope": round(float(r.fun), 1), "error": round(float(e[s["F"]][k] @ r.x), 1), "off-diagonal D-terms": len(pairs)})
            print("   two lines", row["two lines"][-1], flush=True)
        out.append(row)
        assert len(vec(nf.L6, V)) == 33
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text("[\n" + ",\n".join(json.dumps(r, default=int) for r in out) + "\n]\n")
