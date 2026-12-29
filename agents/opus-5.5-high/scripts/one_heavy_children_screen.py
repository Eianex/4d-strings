# ruff: noqa: E501, E741
r"""Screen of the children of one parent (output of one_heavy_child.cpp) with the rules of one_heavy_screen.py  (task one-heavy-lowky, step 2)

One child for every (k_Y, chirals, gauge bosons, number of massless fields of every kind, hidden algebra): at most PER rows of every signature (k_Y, free directions, chirals, gauge) are built.  Rows with the signature of the parent are left out.
Majorana is counted only when no U(1) is left on the known matter (then B - L is broken; with it unbroken the count can be an odd doublet pair).
Run: python one_heavy_children_screen.py PARENTS.json INDEX OUT.json META.json PER CHILD.out [CHILD.out ...]
"""
import json
import os
import sys
import time

import numpy as np
from low_ky2_best import anomaly
from low_ky_pass import fractional
from nosusy_z3_class import algebra
from one_heavy_children import read
from one_heavy_screen import study
from one_heavy_shifts import Child
from sixth_lattices_tests import hidden, model
from sixth_susy_scan import numbers
from sixth_susy_yukawa import Model


def build(L, V, l, k, c, w, Y):
    """Model of a child; c, w: simple roots of colour and weak of the parent."""
    M, S = object.__new__(Model), Child(L, V, np.array(l) / 3, 3, k)
    M.L, M.V, M.g, M.ch = L, V, S.gauge(), S.chirals()
    M.al = algebra(M.g)
    M.P, M.K = np.array([x[1] for x in M.ch]), np.array([x[0] for x in M.ch])
    M.k, M.h = np.array([x[2] for x in M.ch]), np.array([x[3] for x in M.ch])
    near = lambda s: next(i for i, (_, t) in enumerate(M.al) if len(t) == len(s) and np.linalg.norm(s - s @ np.linalg.pinv(t) @ t) < 1e-5)   # noqa: E731
    M.ic, M.iw = near(c), near(w)
    a, b = np.round(M.P @ c.T).astype(int), np.round(M.P @ w[0]).astype(int)
    q = int(((a == (1, 0)).all(1) & (b == 1)).sum() - ((a == (0, 1)).all(1) & (b == 1)).sum())
    assert abs(q) == 3
    M.c, M.w, M.nQ = c if q > 0 else c[::-1], w, 3
    M.X = np.c_[M.P, M.k, M.h]
    B = np.linalg.svd(M.g, full_matrices=False)
    B = B[2][B[1] > 1e-6]
    M.set(Y - Y @ B.T @ B)                                              # Y of the file has seven decimals
    return M


if __name__ == "__main__":
    o, per, t0 = json.load(open(sys.argv[1]))[int(sys.argv[2])], int(sys.argv[5]), time.time()
    P = model(o["tag"], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    parent, meta, res, sig, seen, n0 = (len(P.ch), len(P.g)), json.load(open(sys.argv[4])), [], {}, set(), 0
    for path in sys.argv[6:]:
        f = [x.split("|") for x in open(path)]
        rows = list(read(path, meta))
        assert len(rows) >= len(f) - 1
        for r, x in zip(rows, f, strict=False):
            n0 += 1
            g = int(x[3].split()[1])
            s = (round(r["kY"], 4), r["free"], r["chirals"], g)
            if (r["chirals"], g) == parent or sig.get(s, 0) >= per:
                continue
            sig[s] = sig.get(s, 0) + 1
            M = build(P.L, tuple(o["V"]), r["l"], r["k"], P.c, P.w, r["Y"])
            N = numbers(M.P, M.c, M.w, M.Y)
            k = json.dumps([*s[:1], *s[2:], hidden(M), sorted((str(a), b) for a, b in N.items())])
            if k in seen:
                continue
            seen.add(k)
            assert len(M.ch) == r["chirals"] and np.abs(M.g @ M.Y).max() < 1e-5
            e = {"l": np.round(r["l"], 6).tolist(), "k": r["k"], "kY": r["kY"], "free": r["free"], "hidden": hidden(M), "Y": M.Y.tolist(), "anomaly": anomaly(M), "fractional": int(fractional(M).sum()),
                 "extra Q u d e, Hu": [int(N[x]) for x in (("~Q", -1.), ("3", 4.), ("3", -2.), ("1", -6.), ("2", 3.))]}
            try:
                e |= study(M, 60)
            except (MemoryError, AssertionError) as q:
                e["models"] = repr(q)
            res.append(e)
            good = [m for m in e["models"] if not m["U(1) on known matter"]] if isinstance(e["models"], list) else e["models"]
            if good:
                print(len(res), round(e["kY"], 4), e["hidden"], e["extra Q u d e, Hu"], "frac", e["fractional"], "k", e["k"], "parities", e.get("parities"), e.get("with D = 0"), flush=True)
                for m in good[:4] if isinstance(good, list) else ():
                    print("     Majorana", m["Majorana"], "never", m["never massive"], {n: [x[:2] for x in v.values()] for n, v in m["families"].items()}, m["one heavy"], flush=True)
            if len(res) % 25 == 0:
                json.dump(res, open(sys.argv[3] + ".tmp", "w"), separators=(",", ":"))
                os.replace(sys.argv[3] + ".tmp", sys.argv[3])
    json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
    L = [e for e in res if isinstance(e["models"], list)]
    ok = lambda e: [m for m in e["models"] if not m["U(1) on known matter"]]   # noqa: E731
    print("rows", n0, "signatures", len(sig), "contents", len(res), "failed", len(res) - len(L), "worst anomaly", max((e["anomaly"] for e in res), default=0), "D = 0", sum(e["with D = 0"] > 0 for e in L), "Majorana, B - L broken", sum(bool(ok(e)) for e in L),
          "one heavy up", sum(any(m["one heavy"]["up"] for m in ok(e)) for e in L), round(time.time() - t0), "s")
