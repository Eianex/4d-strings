# ruff: noqa: E501
r"""Two checks of integration 57 on the stored sets of M41 to M44

R10640  Free scales: number of values against the rank of their charges.  The relation of mass_relation.py needs them equal.
R10641  The first value of a mass term.  A term with n values has the coefficient g (0.317 g)^(n - 1) and |v| = 1.94e17 g sqrt(X) GeV (m32_physics.py, colour24_test.py), so
            mass = 1.94e17 g^2 sqrt(X_1) x product over the OTHER values of 0.317 g sqrt(X_i).
        m33_masses.py, low_ky_orders.py, low_ky2_*.py and guarded_build_*.py put 0.317 g on the first one too: every mass 1 / (0.317 g) = 4.4 times too small.  Here the forces again with the stored sizes, before and after.
Run: python first_value.py OUT.json [WINDOW.json]      (WINDOW.json, the output of guarded_build_window.py: also choose the sizes of M43 and M44 again with the right masses, some minutes)
"""
import json
import sys

import guarded_build_sizes as G
import low_ky2_masses as LM
import numpy as np
from b_plus_l_search import load
from low_ky2_m39 import UNIT
from low_ky2_split import bare, miss
from sixth_lattices_tests import model
from sixth_susy_parity import parities

DATA, FIRST = "../data/", 1 / (.317 * G.G0)
NAME = {(10, 0, 108, 24, 162, 1): "M41", (15, 0, 175, 112, 102, 6): "M42", (18, 0, 52, 34, 51, 2): "M43", (17, 0, 43, 23, 72, 3): "M44"}

M43, M44 = (18, 0, 52, 34, 51, 2), (17, 0, 43, 23, 72, 3)


def scales(P):
    return {"values": len(P), "different charges": len(np.unique(P.round(6), axis=0)), "rank": int(np.linalg.matrix_rank(P, tol=1e-6))}


if __name__ == "__main__":
    out = {"factor on every mass": round(FIRST, 2), "strings": []}
    hits = json.load(open(DATA + "low_ky2_hits.json"))
    for d, b in zip(hits, json.load(open(DATA + "low_ky2_best.json")), strict=True):
        M, m = model("a4", d | {"y": np.array(d["y"]), "V": tuple(d["V"])}), b["models"][-1]
        old = {k: (k.split()[0], float(k.split()[1]), n) for k, n in m["exponents of the pairs"].items()}
        s = np.log(FIRST) / np.log(.56)                                 # masses are powers of .56 there
        N = {k: (a, y, [n + s for n in v]) for k, (a, y, v) in old.items()}
        r = {"name": NAME[tuple(d["V"])]} | scales(M.P[[int(i) for i in m["set"]]])
        r["miss factor 10, 3 at m_S, m_f: before, after"] = {f"{ms:.0e}, {mf:.0e}": [[miss(d["kY"], o, ms, mf, f)[0] for f in (10., 3.)] for o in (old, N)] for ms, mf in ((1e9, 1e9), (1e9, 3e3), (1e10, 3e3), (1e10, 1e6))}
        z = LM.couplings(M, (parities(M)[1] @ np.array(m["z"]) % 2).astype(bool), {int(k): v for k, v in m["set"].items()})
        LM.UNIT = UNIT * FIRST
        r["with the right masses, medians"] = {k: v[0] for k, v in LM.numbers(z).items() if k in ("neutrino masses (eV)", "least m_S^2 / m_f (GeV), QQQL")}
        LM.UNIT = UNIT
        out["strings"].append(r)
        print(r, flush=True)
    rows = {tuple(o["V"]): o for o in json.load(open(DATA + "guarded_build_lists.json"))["rows"]}
    for b in json.load(open(DATA + "guarded_build_results.json"))["best sets, with proton"]:
        V = tuple(b["V"])
        M, on = load(rows[V]), sorted(int(i) for i in b["X"])
        odd = (parities(M)[1] @ np.array(b["z"]) % 2).astype(bool)
        K = G.Masses(M, odd, on, b["light H_u"], 5)
        sp = K.at(np.clip(np.array([b["X"][str(i)] for i in on]), G.LO, 6))   # X is stored with three figures: the small ones are lost
        r = {"name": NAME[V], "seed": b["seed"], "m_S": f"{10**b['log10 m_S']:.0e}"} | scales(M.P[on]) | {"stored error, free 1, 3, 10": [t[0] for t in b["error (free 1, 3, 10)"]]}
        for nm, u in (("before", 1.), ("after", FIRST)):
            G.UNIT = 1.94e17 * u
            r["error with the stored figures, free 1, 3, 10, " + nm] = [round(G.error(sp, rows[V]["kY"], 10**b["log10 m_S"], f, 5)[0], 2) for f in (1., 3., 10.)]
        out["strings"].append(r)
        print(r, flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=0)
    if len(sys.argv) > 2:                                               # sizes chosen again
        old = G.ascend
        G.UNIT, G.ascend, W = 1.94e17 * FIRST, lambda *x: old(*x, free=10., steps=200), {tuple(x["V"]): x for x in json.load(open(sys.argv[2]))}
        plain, z = G.bare, []
        out["sizes chosen again with the right masses"] = z
        for V, p, ms, mf in [(M43, 0, *t) for t in ((9., None), (10., None), (10.5, None), (9., 3e3), (10., 3e3))] + [(M44, 1, 9., None), (M44, 1, 10., None), (M44, 1, 10., 3e3)]:
            G.bare = plain if mf is None else lambda x, m, mf=mf: bare(x, m, mf)   # gauginos and higgsinos at mf
            for o in G.study(rows[V], W[V]["passes"][p], ms, 2, 5):
                z.append({"name": NAME[V], "m_S": f"{10**ms:.0e}", "gauginos": "at m_S" if mf is None else f"{mf:.0e}", "seed": o["seed"], "values": o["on"], "error, free 1, 3, 10": [t[0] for t in o["error (free 1, 3, 10)"]]})
                print(z[-1], flush=True)
                json.dump(out, open(sys.argv[1], "w"), indent=0)
