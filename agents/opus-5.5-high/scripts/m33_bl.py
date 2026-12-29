# ruff: noqa: E501, E741
"""Is there in M33 a U(1) like B + L that only one or two neutral values break?  (task m33-base, test asked after m34-base)

A product F of matter fields needs one of the values of a set A at every order when its charge is not in the span of the charges of the other values.  Exact linear algebra; every set A of one or two charges is tried.
Run: python m33_bl.py PARITIES.json [OUT.json]
"""
import itertools
import json
import sys

import numpy as np
from m33_orders import Setting


def study(S, z, whole):
    o = np.zeros(S.n, bool)
    o[S.perm] = (S.Xp @ np.array(z) % 2).astype(bool)
    s, K = S.s, np.vstack(list(S.conf.values()))
    E = [i for i in S.fields("N") if not o[i] and (not whole or np.abs(K @ s.P[i]).max() < 1e-6)]
    p = np.unique(np.round(s.P[E], 6), axis=0)
    kinds = {tuple(x): [i for i in E if np.abs(s.P[i] - x).max() < 1e-5] for x in p}
    P = np.array(list(kinds))
    out = s.P @ S.out
    f = {k: [i for i in S.fields(k) if o[i]] for k in ("Q", "u", "d", "e", "L")}
    ops = {"uude": ("u", "u", "d", "e"), "QQQL": ("Q", "Q", "Q", "L")}
    C = {k: np.unique(np.round([sum(out[i] for i in t) for t in itertools.product(*(f[x] for x in w))], 6), axis=0) for k, w in ops.items()}

    def free(A):
        """Operators that keep some combination allowed by linear algebra without the values A."""
        R = np.delete(P, list(A), 0)
        u, w, v = np.linalg.svd(R, full_matrices=False)
        B = v[w > 1e-6]
        return [k for k, c in C.items() if (np.abs(c - c @ B.T @ B).max(1) < 1e-4).any()]
    hits = {k: [] for k in ops}
    for n in (0, 1, 2):
        for A in itertools.combinations(range(len(P)), n):
            left = free(A)
            for k in ops:
                if k not in left and not any(set(b) <= set(A) for b in hits[k]):
                    hits[k].append(A)
    lab = list(kinds.values())
    return {"charges": len(P), **{k: [[lab[i] for i in A] for A in v] for k, v in hits.items()}}


if __name__ == "__main__":
    S, res = Setting("M33"), {}
    rows = {(tuple(r["z"]), r["SU(2)^4 whole"]): r for r in json.load(open(sys.argv[1]))["rows"]}
    pick = {"stored parity, SU(2)^4 whole": (S.s.r["z"], True), "stored parity, SU(2)^4 free": (S.s.r["z"], False)}
    n = 0
    for (z, w), r in rows.items():
        a = r.get("top light")
        if a and not a["U(1) left"] and a["Majorana"] > 1 and not a["pairs without mass"] and not w:
            pick[f"top light, SU(2)^4 free, {n}, Majorana {a['Majorana']}"] = (z, w)
            n += 1
    sel = [k for k in pick if k.startswith("stored")] + [k for k in pick if k.startswith("top")][::max(1, n // 12)]
    for k in sel:
        res[k] = {"z": list(map(int, pick[k][0])), **study(S, *pick[k])}
        print(k, {x: v for x, v in res[k].items() if x != "z"}, flush=True)
    if len(sys.argv) > 2:
        json.dump(res, open(sys.argv[2], "w"), separators=(",", ":"))
