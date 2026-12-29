# ruff: noqa: E501, E741, E402, I001
"""The string with k_Y = 7/5 of sixth-lattices, V = (32, 2, 55, 44, 3) on N(A5^4 D4) minus A2, in the engine of m33_engine.py  (task low-ky, step 4)

Matter parities, D = 0, extra U(1)s, pairs without a mass, Majorana masses, for two choices of the hidden groups kept whole:
  'three':  SU(3) x SU(3) x SU(5);      'diagonal': SU(3) of the two SU(3), with the (3,3) of charge 0 on along the unit matrix, x SU(5).
Run: python low_ky_confined.py OUT.json
"""
import json
import sys
from collections import Counter
from pathlib import Path

import m33_engine as ME
import numpy as np

VC = (32, 2, 55, 44, 3)
ME.SHIFT["K75"], ME.NAME["K75"], ME.TAG["K75"] = VC, "A5^4", "a5"
ME.CACHE = Path("/tmp/low-ky")
CONF = ["A2:2", "A2:3", "A4:4"]


def entry(name="K75"):
    o = next(o for o in json.loads((ME.DATA / "low_ky_points.json").read_text()) if tuple(o["V"]) == VC)
    o = dict(o, y=[round(x * 60) / 60 for x in o["y"]])
    return o | {"confining": CONF, "z": o.get("z") or [0] * 40}


ME.entry = entry
from sixth_lattices_tests import model
from sixth_lattices_parity import neutral_doublets
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, higgs, pairs, parities
from sixth_susy_signs import Cocycle


def string():
    r = entry()
    return model("a5", r | {"y": np.array(r["y"]), "V": VC})


def unit(M):
    """The three components (w, w') of the neutral (3,3) with w' = -w under a fixed identification of the two SU(3) (Weyl images are equivalent)."""
    N, P = M.at["N"], M.P
    s, t = M.al[2][1], M.al[3][1]
    b = [int(i) for i in N if np.abs(P[i] @ s.T).max() > .1 and np.abs(P[i] @ t.T).max() > .1]
    a = {tuple(np.round(np.r_[P[i] @ s.T, P[i] @ t.T]).astype(int)): i for i in b}
    assert len(a) == len(b) == 9
    left, right = sorted({k[:2] for k in a}), sorted({k[2:] for k in a})
    return b, [a[x + y] for x, y in zip(left, right, strict=True)]


def neutral(M, kind):
    """Neutral fields that may be on."""
    S = np.vstack([M.al[i][1] for i in (2, 3, 4)])
    N = [int(i) for i in M.at["N"] if np.abs(M.P[i] @ S.T).max() < 1e-6]
    return N + (unit(M)[1] if kind == "diagonal" else [])


def proj(M):
    S = np.vstack([M.c, M.w])
    return np.eye(M.P.shape[1]) - np.linalg.pinv(S) @ S


def vac(M, odd, kind):
    at = M.at["N"]
    M.at["N"] = np.array([i for i in neutral(M, kind) if not odd[i]])
    try:
        v = Even(M, odd, [])
    finally:
        M.at["N"] = at
    return v


def left(v, kind):
    """U(1)s left besides Y.  Too low when a hidden group is broken: all roots are taken out; the right count is low_ky_pass.left (used for the results)."""
    M = v.M
    H = [M.al[4][1]] + ([M.al[2][1], M.al[3][1]] if kind == "three" else [M.P[unit(M)[1]]])
    r = int(np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], v.p[v.i], *H]), tol=1e-6))
    return (22 if kind == "three" else 20) - r


if __name__ == "__main__":
    M = string()
    E, X, Z = parities(M)
    b, d = unit(M)
    C = Cocycle(M)
    print("fields", len(M.P), "parities", len(Z), "neutral", len(M.at["N"]))
    seen, out = set(), []
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = tuple(odd.tolist())
        if k in seen:
            continue
        seen.add(k)
        for kind in ("three", "diagonal"):
            if kind == "diagonal" and odd[d[0]]:
                continue
            v = vac(M, odd, kind)
            r = {"z": z.tolist(), "kept": kind, "D = 0": bool(len(v.p) and v.solvable())}
            if r["D = 0"]:
                v.prepare()
                p = pairs(v, odd) + neutral_doublets(v, odd)
                c = cubic_ranks(M, odd, C)
                L, H = M.at["L-"][odd[M.at["L-"]]], M.at["Hu-"][~odd[M.at["Hu-"]]]
                nu = max(int(v.match(np.array([[v.ok((M.P[x] + M.P[y] + 2 * M.P[h]) @ proj(M)) for y in L] for x in L]))) for h in H) if len(H) else 0
                r |= {"even neutral": int((~odd[M.at["N"]]).sum()), "on": len(v.i), "without mass": [q for q in p if q[3]], "U(1) left": left(v, kind), "even doublets": higgs(v, odd), "Majorana": nu, "cubic": {a: [int(i) for i in y] for a, y in c.items()}}
            out.append(r)
    json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"))
    c = Counter((r["kept"], r["D = 0"], str(r.get("without mass")), r.get("U(1) left"), str(r.get("even doublets")), r.get("Majorana"), str(r.get("cubic"))) for r in out)
    for k, n in sorted(c.items(), key=str):
        print(n, k)
