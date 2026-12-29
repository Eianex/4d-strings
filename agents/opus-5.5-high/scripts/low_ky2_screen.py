# ruff: noqa: E501, E741
r"""Screen of a scan with low k_Y: D = 0, then a way for B - L to break without fast proton decay  (task low-ky-2, step 2)

(a) baryon triality (low_ky2_triality.py);  (b) matter parity with Majorana masses, that is with an even neutral field of |B - L| = 2.  In both, D = 0 with invariant fields only.
Reported for each string: least number of pairs without a mass for (a) and for (b), ranks of (L H_u)^2, cubic ranks.
At most 40 parities for each string, those with more even neutral fields first.
Run: python low_ky2_screen.py TAG SCAN OUT.json [KMAX] [KMIN]
"""
import json
import sys
import time

import low_ky2_triality as T
import numpy as np
from low_ky_bl import BL
from low_ky_pass import left
from low_ky_points import read
from sixth_lattices_parity import neutral_doublets, neutrinos
from sixth_lattices_tests import NAMES, hidden, model
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, pairs, parities
from sixth_susy_vacuum import Vac, key


def shortest(M, odd):
    """Square length of the shortest vector b with b.p = B - L + a Y on Q, u, d, e, L (a free).  A massless p has p^2 = 2, so |b.p| <= sqrt(2 b^2): a neutral field with |B - L| = 2 needs b^2 >= 2."""
    a = M.at
    I = np.concatenate([a[n][odd[a[n]]] for n in BL])
    q = np.concatenate([np.full(int(odd[a[n]].sum()), x) for n, x in BL.items()])
    i = np.linalg.pinv(M.P[I], 1e-9)
    b0, b1 = i @ q, i @ (M.P[I] @ M.Y)
    b = b0 - (b0 @ b1) / (b1 @ b1) * b1
    y = M.P[I] @ M.Y
    assert np.abs(M.P[I] @ b - q - y * ((M.P[I] @ b - q) @ y) / (y @ y)).max() < 1e-5
    return round(float(b @ b), 4)


def dirac(v, odd):
    """Largest rank of L N H_u allowed by charges, odd N."""
    M, P = v.M, v.M.P
    S = np.vstack([M.c, M.w])
    o = np.eye(P.shape[1]) - np.linalg.pinv(S) @ S
    L, N, H = M.at["L-"], M.at["N"], M.at["Hu-"]
    L, N, H = L[odd[L]], N[odd[N]], H[~odd[H]]
    N = list({key(P[i]): i for i in N}.values())
    return max([v.match(np.array([[v.ok((P[x] + P[y] + P[h]) @ o) for y in N] for x in L])) for h in {key(P[i] @ o): i for i in H}.values()], default=0) if len(N) else 0


def parity(M, most=40):
    """[(Majorana rank, pairs without mass, U(1)s on known matter, cubic ranks, z, b^2, Dirac rank)] of the parities with D = 0; the last two for the first two only."""
    _, X, Z = parities(M)
    N, seen, todo, out = M.at["N"], set(), [], []
    known = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = (tuple(odd[N].tolist()), tuple(odd[known].tolist()))
        if k not in seen:
            seen.add(k)
            todo.append((int((~odd[N]).sum()), odd, z))
    todo.sort(key=lambda t: -t[0])
    memo = {}
    for _, odd, z in todo[:most]:
        k = tuple(odd[N].tolist())
        if k not in memo:
            v = Even(M, odd, [])
            memo[k] = v.prepare() if len(v.p) and v.solvable() else None
        v = memo[k]
        if v is None:
            continue
        n = neutrinos(v, odd)
        lost = float(sum(x[3] for x in pairs(v, odd) + neutral_doublets(v, odd))) if n else None
        more = (shortest(M, odd), dirac(v, odd)) if n or len(out) < 2 else (None, None)
        out.append((n, lost, left(v)[1] if n else None, {a: [int(i) for i in c[:2]] for a, c in cubic_ranks(M, odd).items()} if n else None, z.tolist(), *more))
    return len(todo), sorted(out, key=lambda x: (-min(x[0], 2), x[1] if x[1] is not None else 1e9))


if __name__ == "__main__":
    kmax, kmin = float(sys.argv[4]) if len(sys.argv) > 4 else 1.665, float(sys.argv[5]) if len(sys.argv) > 5 else 0.
    res, seen, copies, t0, n0 = [], set(), {}, time.time(), 0
    for r in sorted((r for r in read(sys.argv[2]) if kmin < r["kY"] <= kmax), key=lambda r: r["kY"]):
        k = (r["V"], r["c"], r["w"], tuple(np.round(r["y"], 5)))
        if k in seen:
            continue
        seen.add(k)
        M = model(sys.argv[1], r)
        k = (round(r["kY"], 4), hidden(M), len(r["F"]), *[r[x] for x in NAMES])   # same content: taken as the same string written twice, the first one is studied
        copies[k] = copies.get(k, 0) + 1
        if copies[k] > 1:
            continue
        o = {x: r[x] for x in ("V", "c", "w", "kY", *NAMES)} | {"y": r["y"].tolist(), "free": len(r["F"]), "hidden": hidden(M)}
        v = Vac(M, [])
        o["D = 0"] = bool(len(v.p) and v.solvable())
        n0 += 1
        if o["D = 0"]:
            v.prepare()
            o["never massive"], o["quarks massive"] = float(sum(x[3] for x in v.pairs())), v.quarks()
            try:
                g = T.study(sys.argv[1], o)[2]
                g["models"].sort(key=lambda m: (m["without mass"], -m["Majorana"]))
                o["triality"] = {k: g[k] for k in ("trialities", "different", "no D = 0")} | {"best": g["models"][:3]}
            except MemoryError:
                o["triality"] = "too many"
            try:
                n, p = parity(M)
                o["parity"] = {"different": n, "with D = 0": len(p), "with Majorana": sum(x[0] > 0 for x in p), "best": p[:2] if p and p[0][0] else [], "b^2, Dirac rank": sorted({x[5:] for x in p if x[5] is not None})}
            except MemoryError:
                o["parity"] = "too many"
            b = o["triality"]["best"] if isinstance(o["triality"], dict) else o["triality"]
            print(round(o["kY"], 4), o["V"], o["w"], "free", o["free"], o["hidden"], [o[x] for x in ("Qb", "xu", "xd", "xe", "Hu", "up", "down", "lep", "loose")], "never", o["never massive"], o["quarks massive"], "| B3", [(m["without mass"], m["Majorana"], m["on known matter"], [c[0] for c in m["cubic"].values()]) for m in b[:1]] if isinstance(b, list) else b, "| parity", {k: x for k, x in o["parity"].items() if k != "best"} if isinstance(o["parity"], dict) else o["parity"], [x[:4] for x in o["parity"]["best"][:1]] if isinstance(o["parity"], dict) else "", flush=True)
        res.append(o)
        json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
    print("rows", len(seen), "different contents", n0, "with D = 0", sum(o["D = 0"] for o in res), round(time.time() - t0), "s")
