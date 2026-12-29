# ruff: noqa: E501
r"""CORE-15: can the two copies of colour and of the weak force be joined with D = 0 for the WHOLE gauge group, and with F = 0 at cubic order?  (R10980-R10999)

For every reading of core_level2_scan: total |v|^2 of the neutral fields that join colour = 1, the same for the weak force; the smallest violation found, without F and with F.
A clear non-zero minimum reached from every start is a numerical "no", not a proof.      python core_level2_vacuum.py SCAN.pkl OUT.pkl [string ...]
"""
import pickle
import sys
import time

import numpy as np
from core_families import group, name
from core_families_states import sm_labels
from core_level2_orders import load
from core_level2_scan import light
from core_level2_signs import Signed
from sixth_susy_engine import cubics


def joiners(M, zero, A, B):
    one = [[i for i in zero if np.abs(M.P[i] @ x).max() > .5] for x in (A[0].T, B[0][:, None])]
    return one


def adjoints(Z, lab, z, S, A, B, W):
    """{name: (fields, mass rank from W, eaten by broken gauge bosons, left)} for colour octets and weak triplets, one weight each, at the point z."""
    out = {}
    R = S.roots()
    Rl = sm_labels(R, A, B, W)
    for nm, y in (("8", (1, 1, 0, 1)), ("3w", (0, 0, 2, 1))):
        m = tuple(-a for a in y)
        up, dn = ([i for i, w in enumerate(lab) if w == q] for q in (y, m))
        X = np.zeros((len(up), len(dn)), complex)
        pu, pd = ({x: k for k, x in enumerate(q)} for q in (up, dn))
        for t, s in zip(Z.cu.tolist(), Z.sign, strict=True):
            for a, b, c in ((0, 1, 2), (1, 0, 2), (0, 2, 1), (2, 0, 1), (1, 2, 0), (2, 1, 0)):
                if t[a] in pu and t[b] in pd:
                    X[pu[t[a]], pd[t[b]]] += s * z[t[c]]
        G = np.zeros((sum(w == y for w in Rl), len(up)), complex)
        for k, q in enumerate(i for i, w in enumerate(Rl) if w == y):
            for i, j, s in Z.move[q]:
                if j in pu:
                    G[k, pu[j]] += s * z[i]
        a, b = (int(np.linalg.matrix_rank(q, tol=1e-7)) if q.size else 0 for q in (X, G))
        out[nm] = len(up), a, b, len(up) - a - b
    return out


if __name__ == "__main__":
    D = pickle.load(open(sys.argv[1], "rb"))
    want = set(map(int, sys.argv[3:]))
    out = []
    for d in D:
        K = [o for o in d["kinds"] if o["exact"]]
        if not K or want and d["n"] not in want:
            continue
        S, ch, M = load(d)
        Z = Signed(S, M, cubics(ch))
        assert Z.check() < 1e-9
        T = M.P.sum(0)
        print("string", d["n"], d["h"], d["t"], group(S.roots()), d["vac"], "readings", len(K), "| anomalous U(1):", np.abs(T).max() > 1e-6, flush=True)
        for r, o in enumerate(K):
            t0 = time.time()
            A, B, W, g = o["read"]
            lab = sm_labels(M.P, A, B, W)
            zero = [i for i, z in enumerate(lab) if z == (0, 0, 0, 0)]
            b = Z.singlets(A, B, zero)
            fx = joiners(M, zero, A, B)
            rec = {"n": d["n"], "r": r, "singlets": b.shape[1]}
            for nm, cub in (("D", False), ("D and F", True)):
                if nm == "D and F" and rec["D"][0] > 1e-12:
                    break
                z, V = Z.solve(zero, b, fx, tries=4 if nm == "D" else 10, T=T, cubic=cub)
                rec[nm] = V, Z.broken(z), z
            if rec.get("D and F", (1,))[0] < 1e-12:
                z = rec["D and F"][2]
                rec["light"] = light(ch, Z.cu, lab, g, coef=Z.sign, v=z)
                rec["adjoints"] = adjoints(Z, lab, z, S, A, B, W)
                rec["whole"] = [name(f) + f"#{i}" for i, f in enumerate(S.fac) if not any(abs(z[i2]) > 1e-6 and np.abs(f @ M.P[i2]).max() > .5 for i2 in zero)]
            out.append(rec)
            print("   ", r, o["key"][:3], {k: v for k, v in o["fields"].items() if k in ("Q", "Qb", "u", "ub", "d", "db")}, "| V:", {k: f"{rec[k][0]:.1e}" for k in ("D", "D and F") if k in rec}, "broken, left", rec.get("D and F", rec["D"])[1], "| pairs (fields, mirrors, heavy), up, down:", rec.get("light"), "| adjoints (fields, mass, eaten, left):", rec.get("adjoints"), "| factors no value touches:", rec.get("whole"), f"| {time.time() - t0:.0f} s", flush=True)
            pickle.dump(out, open(sys.argv[2], "wb"))
