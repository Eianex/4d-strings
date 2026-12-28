# ruff: noqa: E501, E731, E741
r"""The models that pass order6hyper_judge.py, one row each: extra pairs, forces at one loop, places of the families, count of F = 0 (task order6-hyper).
F = 0 at every degree: each neutral state of class 2 gives one equation, the neutral states of class 0 are the unknowns, less one for each broken generator; the three plane moduli are added at the end.
Run: python FILE OUT.json JUDGED.pkl [JUDGED.pkl ...]
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import order6_class as cl
import order6_close as K
import order6_full as f
import order6_residual as R
import order6hyper_class as solver
import order6hyper_forces as Fo
from order6_z33_top import spec
from order6_z36_end import prep

T = K.T


def row(rep, Y):
    P, _ = spec(*rep)
    a, b, e = rep[2:]
    return {"id": list(rep), **numbers(P, *((-a, -b) if e else (a, b)), Y)}


def numbers(P, a, b, Y):
    w, J, c, S, _, den = R.model(P, a, b, ["0"] * 16)
    v = w @ Y
    den = next(q for q in range(1, 2000) if np.abs(v * q - np.rint(v * q)).max() < 1e-7)
    roots = f.gauge_roots(S)
    key = lambda x: (*np.rint(T @ x).astype(int).tolist(), round(6 * float(x @ Y) * den) / den)
    C, E = Counter(), Counter()
    for x, m in zip(w / 6, J[:, 6].tolist(), strict=True):
        C[key(x)] += m
    for x in roots:
        E[key(x)] += 1
    n = {k: int(min(C[q], C[q[1], q[0], q[2], -q[3]]) - E[q]) for q, k in cl.KIND.items()}
    n["L"] -= 1
    other = {str(q): m - E[q] for q, m in C.items() if min(q[:3]) >= 0 and q not in cl.KIND and (q[1], q[0], q[2], -q[3]) not in cl.KIND and q != (0, 0, 0, 0) and (q[3] > 0 or (q[3] == 0 and q[0] >= q[1]))}
    d, y = np.rint(w @ T.T / 6).astype(int), w @ Y
    where = {}
    for q, k in cl.KIND.items():
        s = ((d == q[:3]).all(1) & (abs(y - q[3]) < 1e-6)).astype(int) - ((d == (q[1], q[0], q[2])).all(1) & (abs(y + q[3]) < 1e-6))
        z = Counter()
        for sec, m in zip(J[:, 0].tolist(), (s * J[:, 6]).tolist(), strict=True):
            z["points" if sec in (1, 2) else "planes" if sec == 0 else "other"] += m
        where[k] = {p: m for p, m in z.items() if m}
    rows, sing, base = prep(w, J, c, S, Y * den, den)
    so, _ = solver.solve(rows, sing, base)
    G, Ks = so["G"], so["Ks"]
    while G.shape[1] < Ks.shape[1]:
        G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
    k = np.array([q[1] for q in sing])
    m = J[[q[2] for q in sing], 6]
    V = (k + G @ Ks.T) % 4
    broken = 16 + len(roots) - 12
    n0, n2 = ((V == 0) * m).sum(1), ((V == 2) * m).sum(1)
    j = int(np.argmax(n0 - n2))
    return {"group": f.group(S), "k_Y": str(Fr(2 * float(Y @ Y)).limit_denominator(1000)), "Y": [str(Fr(float(q)).limit_denominator(1000)) for q in Y], "pairs": n, "other charges": other, "families": where, "class 0, class 2, broken": [int(n0[j]), int(n2[j]), broken], "F count": int(n0[j] - n2[j] - broken + 3)}


if __name__ == "__main__":
    out, seen = [], set()
    for fn in sys.argv[2:]:
        with open(fn, "rb") as fh:
            L = [r for r in __import__("pickle").load(fh) if r[5][0] == "LIVE"]
        for _, rep, _, Y, _, _r in L:
            e = row(rep, Y)
            h = json.dumps([e[q] for q in ("group", "k_Y", "pairs", "other charges", "families", "class 0, class 2, broken")], sort_keys=True)
            if h in seen:
                continue
            seen.add(h)
            for ms in (1e3, 3e3, 1e5):
                e[f"miss {ms:g} GeV"] = round(Fo.miss(Fr(e["k_Y"]), e["pairs"], ms)[0], 3)
            out.append(e)
            print(e["id"], e["group"], "k", e["k_Y"], e["pairs"], e["other charges"], "miss", e["miss 3000 GeV"], "F", e["F count"], e["families"], flush=True)
    print(len(out), "models different in these numbers;", len({tuple(e["id"]) for e in out}), "spectra")
    with open(sys.argv[1], "w") as fh:
        fh.write(json.dumps(out, separators=(",", ":")) + "\n")
