# ruff: noqa: E501
r"""Integration 58: the part of D = 0 that belongs to the roots of the hidden groups, on stored sets of values  (checks R10642 and R10644 with code of its own)

D = 0 has one condition per generator.  The Cartan ones use only |v|^2 and the charges.  The one of a root a is the sum of conj(v_i) v_j over components i, j of the same field with p_j - p_i = a.
If such a pair is on, that sum is not zero by itself: it needs a cancellation that no report had asked for.
1  M41 and M42: charges, under the U(1)s that every even value neutral under the hidden groups leaves, of the even values that are NOT neutral under them; and of L H_u L H_u.
2  Stored sets of M41 to M44: pairs of values that differ by a hidden root and have the same right movers.
Run: python root_d_term.py OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from b_plus_l_search import load
from first_value import NAME
from sixth_lattices_tests import model
from sixth_susy_parity import parities

DATA = "../data/"


def null(A):
    _, s, v = np.linalg.svd(np.atleast_2d(A))
    return v[int((s > 1e-7).sum()):]


def visible(M):
    return np.vstack([M.c, M.w, M.Y[None]])


def pairs(M, on):
    """[(i, j)] of the set, same right movers, p_j - p_i a root of the gauge group."""
    R = np.round(np.c_[M.k, M.h], 5)
    return [(i, j) for a, i in enumerate(on) for j in on[a + 1:]
            if np.abs(R[i] - R[j]).max() < 1e-4 and (np.abs(M.g - (M.P[j] - M.P[i])).max(1) < 1e-6).any()]


def leftover(M, odd):
    """For every hidden factor s: the U(1)s orthogonal to Y, colour, weak, s and every even value neutral under s (Cartan parts of the other hidden groups allowed); charges of the even values that feel s."""
    even = np.flatnonzero((np.abs(M.P @ visible(M).T) < 1e-6).all(1) & ~odd)
    H, L = ([int(f) for f in M.at[k] if odd[f] == o] for k, o in (("Hu+", False), ("L+", True)))
    R, out = np.round(np.c_[M.k, M.h], 4) + 0., {"even values": len(even)}
    quiet = [s for i, (_, s) in enumerate(M.al) if np.abs(M.P[even] @ s.T).max() < 1e-6]        # hidden groups no even value feels: whole
    for i, (_, s) in enumerate(M.al):
        if i in (M.ic, M.iw):
            continue
        feel = np.abs(M.P[even] @ s.T).max(1) > 1e-6
        U = null(np.vstack([visible(M), s, *quiet, M.P[even[~feel]], null(M.P)]))    # null(M.P): directions outside the lattice
        r = {"rank": int(np.linalg.matrix_rank(s, tol=1e-6)), "roots": 2 * len(s), "even values that feel it": int(feel.sum()), "U(1)s left by the values neutral under it": len(U)}
        if len(U) == 1 and feel.any():
            q, off = M.P @ U[0], np.eye(M.P.shape[1]) - np.linalg.pinv(s) @ s
            q = q / np.abs(q[even[feel]]).max()
            g = {}
            for f in even[feel]:
                g.setdefault((tuple(np.round(M.P[f] @ off, 4) + 0.), tuple(R[f])), []).append(f)
            r["multiplets (charge, components on the list): how many"] = {str(k): v for k, v in Counter((round(float(q[f[0]]), 3), len(f)) for f in g.values()).items()}
            r["charges of L"], r["charges of H_u"] = (sorted({round(float(q[j]), 3) for j in x}) for x in (L, H))
        out[f"hidden factor {i}"] = r
    return out


if __name__ == "__main__":
    out = {"leftover": [], "stored sets": []}
    for d, b in zip(json.load(open(DATA + "low_ky2_hits.json")), json.load(open(DATA + "low_ky2_best.json")), strict=True):
        M, X, seen = model("a4", d | {"y": np.array(d["y"]), "V": tuple(d["V"])}), None, []
        X = parities(M)[1]
        for m in b["models"]:
            on = sorted(int(i) for i in m["set"])
            out["stored sets"].append({"name": NAME[tuple(d["V"])], "values": len(on), "pairs along a root": len(pairs(M, on))})
            if m["z"] in seen:
                continue
            seen.append(m["z"])
            out["leftover"].append({"name": NAME[tuple(d["V"])]} | leftover(M, (X @ np.array(m["z"]) % 2).astype(bool)))
    rows = {tuple(o["V"]): o for o in json.load(open(DATA + "guarded_build_lists.json"))["rows"]}
    for b in json.load(open(DATA + "guarded_build_results.json"))["best sets, with proton"]:
        V = tuple(b["V"])
        M, on = load(rows[V]), sorted(int(i) for i in b["X"])
        out["stored sets"].append({"name": NAME.get(V, str(V)), "values": len(on), "pairs along a root": len(pairs(M, on))})
        if NAME.get(V) == "M43":
            K = M
    for k, r in json.load(open(DATA + "m43_proton.json"))["runs"].items():
        on = sorted(int(i) for i in r["X"])
        p = pairs(K, on)
        o = {"name": "M43", "run": k, "values": len(on), "pairs along a root": len(p)}
        if k == "c3_10_s1":                                             # the final set: product X_i X_j of every pair, by root
            g = {}
            for i, j in p:
                a = K.P[j] - K.P[i]
                g.setdefault(str(np.flatnonzero(np.minimum(np.abs(K.g - a).max(1), np.abs(K.g + a).max(1)) < 1e-6).tolist()), []).append([i, j, round(r["X"][str(i)] * r["X"][str(j)], 2)])
            o["by root"] = list(g.values())
        out["stored sets"].append(o)
    for x in [*out["leftover"], *out["stored sets"]]:
        print(x)
    json.dump(out, open(sys.argv[1], "w"), indent=0)
