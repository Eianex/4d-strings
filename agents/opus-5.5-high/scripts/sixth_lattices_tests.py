# ruff: noqa: E501, E741
r"""Charge tests of the strings found by sixth_lattices_scan.cpp  (task sixth-lattices, step 3)

read(): rows of the scan;  model(): the Model of sixth_susy_yukawa.py on the new lattices;  study(): charges whole or confinable, D = 0, extra pairs massive to all orders, one-loop forces with free masses, matter parities.
Run: python FILE a2|d4 SCAN.sol OUT.json [k_Y maximum] [one]
"""
import json
import sys
import time

import numpy as np
import sixth_lattices_engine as Q
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, higgs, pairs, parities
from sixth_susy_vacuum import Vac, centre, forces
from sixth_susy_yukawa import Model

E = Q.E
NAMES = ("Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "lep1", "frac", "loose", "chirals", "anom")


def read(path):
    out = []
    for l in open(path):
        f = [x.split() for x in l.split("|")]
        if len(f) != 10:
            continue
        r = {"V": tuple(map(int, f[0])), "c": tuple(map(int, f[1])), "w": tuple(map(int, f[2])), "kY": float(f[4][0]), "y": np.array(f[9], float)}
        out.append(r | dict(zip(NAMES, map(int, f[5] + f[6] + f[7] + f[8]), strict=True)))
    return out


def model(tag, r):
    L = Q.E.Left(Q.SCAN.NAME[tag])
    Y, k = np.zeros(L.off[-1]), 0
    for i, t in enumerate(L.types):
        s = E.comp(t)[1]
        Y[L.off[i]:L.off[i + 1]] = r["y"][k:k + len(s)] @ s
        k += len(s)
    M = object.__new__(Model)
    from nosusy_e6_scan import orient
    from nosusy_z3_class import algebra
    from sixth_susy_engine import chirals, gauge
    M.L, M.V, M.g = L, r["V"], gauge(L, r["V"])
    M.al = algebra(M.g)
    M.ch = chirals(L, r["V"])
    M.P, M.K = np.array([x[1] for x in M.ch]), np.array([x[0] for x in M.ch])
    M.k, M.h = np.array([x[2] for x in M.ch]), np.array([x[3] for x in M.ch])

    def factor(c, f):
        """Index in M.al of factor f of component c, in the order of the tables."""
        t = L.types[c]
        q = E.comp(t)[0] @ E.comp(t)[4][r["V"][c]][1]
        x = algebra(E.comp(t)[0][np.abs(q - np.round(q)) < 1e-6])[f][1]
        x = np.pad(x, ((0, 0), (L.off[c], L.off[-1] - L.off[c + 1])))
        z = [i for i, (_, s) in enumerate(M.al) if len(s) == len(x) and np.abs(x @ np.linalg.pinv(s) @ s - x).max() < 1e-6]
        assert len(z) == 1
        return z[0]
    M.ic, M.iw = factor(*r["c"]), factor(*r["w"])
    M.c, M.nQ = orient(M.P, M.al[M.ic][1], M.al[M.iw][1])
    M.w = M.al[M.iw][1]
    M.X = np.c_[M.P, M.k, M.h]
    M.set(Y)
    a = M.at
    assert M.nQ == 3 and abs(2 * Y @ Y - r["kY"]) < 1e-4 and len(a["Q+"]) - len(a["~Q-"]) == 3 and all(len(a[x]) - len(a["~" + x]) == 3 for x in "ude") and len(a["L+"]) - len(a["Hu+"]) == 3
    return M


def hidden(M):
    return "+".join(sorted(n for i, (n, _) in enumerate(M.al) if i not in (M.ic, M.iw)))


def study(tag, r, most=60):
    M = model(tag, r)
    out = {k: r[k] for k in ("V", "c", "w", "kY", *NAMES)} | {"y": r["y"].tolist(), "hidden": hidden(M), "u1": 22 - sum(len(s) for _, s in M.al)}
    C = centre(M)
    out["charges"] = "whole" if C and not C[0][0] else "confinable" if C else "loose"
    if not C:
        return M, out
    for names, _ in C[:12]:
        v = Vac(M, names)
        if len(v.p) and v.solvable():
            break
    else:
        out["D = 0"] = False
        return M, out
    out |= {"D = 0": True, "confining": names}
    v.prepare()
    out["pairs"] = v.pairs()
    out["never massive"] = float(sum(x[3] for x in out["pairs"]))
    out["up, down massive"] = v.quarks()
    out["forces"] = forces(r["kY"], out["pairs"], grid=np.arange(1, 30, .5))
    return M, out


if __name__ == "__main__":
    tag, rows = sys.argv[1], read(sys.argv[2])
    kmax = float(sys.argv[4]) if len(sys.argv) > 4 else 3.7
    rows = [r for r in rows if r["kY"] < kmax and not r["loose"]]
    if len(sys.argv) > 5:                                                # one heavy up at first order, at most one down and one lepton
        rows = [r for r in rows if r["up"] == 1 and r["down"] < 2 and r["lep"] < 2]
    t0, res = time.time(), []
    for n, r in enumerate(rows):
        _, o = study(tag, r)
        res.append(o)
        if n % 25 == 0 or n == len(rows) - 1:
            print(n, len(rows), round(time.time() - t0), "s", flush=True)
            json.dump(res, open(sys.argv[3], "w"))
