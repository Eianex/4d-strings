# ruff: noqa: E501, E741
r"""One-loop masses of every charged scalar of the stored spectra at the right points D4 + A1^2 and A1^6 (origin22_points.json)  (task origin-23).

Only the stored spectra; nothing is drawn.   Run: python FILE OUT.json [three]     (three: only strings with net three families of SU(5))
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from origin21_quarter import niemeier
from origin22_half import Left
from origin22_points import model
from origin23_torus import Integrator, Torus, pairs, physical, pieces, scalar_masses

DATA = Path(__file__).parents[1] / "data"


def strings():
    return json.loads((DATA / "origin22_points.json").read_text())


def snap(L, x, n):
    """The stored shifts have 9 digits: back to the exact vector of L / n."""
    c = np.linalg.solve(L.G, L.L @ x) * n
    assert np.abs(c - np.round(c)).max() < 1e-4
    return np.round(c) @ L.L / n


def build(r):
    L = Left(niemeier(r["lattice"])[0], np.array(r["frame"]))
    return model(L, snap(L, np.array(r["v"]), 4), [snap(L, np.array(x), 2) for x in r["T"]])


if __name__ == "__main__":
    path, I = Path(sys.argv[1]), Integrator()
    done = json.loads(path.read_text()) if path.exists() else {}
    todo = [(i, r) for i, r in enumerate(strings()) if len(sys.argv) < 3 or 3 in r["families"].get("SU(5)", [])]
    for i, r in todo:
        if str(i) in done:
            continue
        t0 = time.time()
        M = build(r)
        T = Torus(M)
        rows, T = scalar_masses(M, I, T, verbose=len(sys.argv) > 2)
        V, n0 = I.energy(T)
        n = sum(x[2] for x in rows)
        assert n == r["scalars"], (n, r["scalars"])
        ph = [physical(np.array(x[1]), pieces(np.array(x[1]), pairs(M)), x[3]) for x in rows]
        done[str(i)] = {"lattice": r["lattice"], "group": r["group"], "T": len(r["T"]), "families": r["families"], "lowest": round(float(min(x[0] for x in ph)), 3), "V": float(V), "tail": float(n0),
                        "masses": sorted([list(x[0]), x[1], x[2], [round(float(z), 3) for z in x[3]], [round(float(z), 2) for z in x[4]]] for x in rows),
                        "errors": [float(max(x[j] for x in rows)) for j in (5, 6, 7)]}
        path.write_text(json.dumps(done))
        lo = done[str(i)]["lowest"]
        print(i, r["lattice"], r["group"], r["families"].get("SU(5)"), "scalars", n, "lowest", round(float(lo), 2), "highest", round(float(max(x[1] for x in ph)), 2), "V", round(float(V), 4),
              "errors", done[str(i)]["errors"], round(time.time() - t0), "s", flush=True)
