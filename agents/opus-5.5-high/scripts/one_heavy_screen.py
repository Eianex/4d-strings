# ruff: noqa: E501, E741
r"""One heavy family and Majorana neutrinos, string by string  (task one-heavy-lowky, step 2)

Every row of a scan (no grouping by content) and every matter parity with D = 0 on even neutral fields (at most MOST, those with more even fields first).
Kept: rank of (L H_u)^2 by charges at least two.  Then: pairs that never get a mass, U(1)s left on the known matter, and the family rule:
  e = (e1, e2, e3): least total number of values for one, two, three masses, as successive differences (best assignment), one H component at a time, every even neutral field that D = 0 lets on is on.  e1 = e2: two equally heavy families.
  `copies`: the two entries of the best pair are the same term up to the copy (equal products of left momenta and equal right charges): equal for every size of the values.
Run: python one_heavy_screen.py TAG SCAN OUT.json [KMAX] [MOST]
"""
import json
import sys
import time

import numpy as np
from low_ky2_masses import equal_families
from low_ky_orders import Light
from low_ky_pass import left
from low_ky_points import read
from m33_orders import Terms
from scipy.optimize import linear_sum_assignment
from sixth_lattices_parity import neutral_doublets, neutrinos
from sixth_lattices_tests import NAMES, hidden, model
from sixth_susy_parity import Even, pairs, parities

NONE = 9
MATTER = {"up": ("Q+", "u", "Hu-"), "down": ("Q-", "d", "L+"), "lepton": ("L-", "e", "L+")}


def exponents(T):
    """Successive differences of the least cost of 1, 2, 3 entries in different rows and columns."""
    n, m = T.shape
    out, last = [], 0
    for k in range(1, 4):
        if min(n, m) < k:
            break
        A = np.zeros((n + m - k, n + m - k))                            # n - k dummy columns and m - k dummy rows
        A[:n, :m] = T
        A[n:, m:] = 1e6
        i, j = linear_sum_assignment(A)
        c = A[i, j].sum()
        out.append(int(round(c - last)))
        last = c
    return out


def families(M, odd, on, top=3):
    """{up, down, lepton: {H: (exponents, copies, fields of the two best terms)}}."""
    a, T, out = M.at, Terms(Light(M), on, top), {}
    for n, (A, B, H) in MATTER.items():
        A, B, H = (a[A][odd[a[A]]], a[B][odd[a[B]]], a[H][~odd[a[H]]])
        out[n] = {}
        for h in H:
            t = [[T.least((int(x), int(y), int(h)), lo=0) for y in B] for x in A]
            t = np.array([[NONE if z is None else z for z in r] for r in t])
            if t.min() == NONE:
                continue
            e, same = exponents(t), None
            i, j = np.nonzero(t == t.min())
            two = [(p, q) for p in range(len(i)) for q in range(p) if i[p] != i[q] and j[p] != j[q]]
            if e[1] == e[0]:
                x = [[(int(A[i[p]]), int(B[j[p]])) + m for m in T.coupled((int(A[i[p]]), int(B[j[p]]), int(h)), lo=0, top=int(t.min()))[int(t.min())]] for p in range(len(i))]
                same = any(equal_families(M, c, d) for p, q in two for c in x[p] for d in x[q])
            out[n][int(h)] = (e, same, int(t.min()), len(i))
    return out


def good(f):
    return {n: any(x[0][0] < x[0][1] for x in v.values()) for n, v in f.items()}


def study(M, most=200):
    _, X, Z = parities(M)
    known, N, seen, todo, out, memo = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")]), M.at["N"], set(), [], [], {}
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = (tuple(odd[N].tolist()), tuple(odd[known].tolist()))
        if k not in seen:
            seen.add(k)
            todo.append((int((~odd[N]).sum()), odd, z))
    todo.sort(key=lambda t: -t[0])
    flat = 0
    for _, odd, z in todo[:most]:
        k = tuple(odd[N].tolist())
        if k not in memo:
            v = Even(M, odd, [])
            memo[k] = v.prepare() if len(v.p) and v.solvable() else None
        v = memo[k]
        if v is None:
            continue
        flat += 1
        n = neutrinos(v, odd)
        if n < 2:
            continue
        on = [int(f) for q in v.i for f in v.kinds[q]]
        f = families(M, odd, on)
        out.append({"z": z.tolist(), "Majorana": n, "never massive": float(sum(x[3] for x in pairs(v, odd) + neutral_doublets(v, odd))), "U(1) on known matter": left(v)[1], "on": len(on), "families": f, "one heavy": good(f)})
    return {"parities": len(todo), "with D = 0": flat, "models": out}


if __name__ == "__main__":
    tag, kmax, most = sys.argv[1], float(sys.argv[4]) if len(sys.argv) > 4 else 1.665, int(sys.argv[5]) if len(sys.argv) > 5 else 200
    res, seen, t0 = [], set(), time.time()
    for r in sorted((r for r in read(sys.argv[2]) if r["kY"] <= kmax), key=lambda r: r["kY"]):
        k = (r["V"], r["c"], r["w"], tuple(np.round(r["y"], 5)))
        if k in seen:
            continue
        seen.add(k)
        M = model(tag, r)
        o = {x: r[x] for x in ("V", "c", "w", "kY", *NAMES)} | {"y": r["y"].tolist(), "free": len(r["F"]), "hidden": hidden(M)}
        try:
            o |= study(M, most)
        except MemoryError:
            o["models"] = "too many"
        res.append(o)
        if o["models"]:
            print(round(o["kY"], 4), o["V"], o["w"], "free", o["free"], o["hidden"], [o[x] for x in ("Qb", "xu", "xd", "xe", "Hu", "loose")], "parities", o.get("parities"), o.get("with D = 0"), flush=True)
            for m in o["models"][:6] if isinstance(o["models"], list) else ():
                print("     Majorana", m["Majorana"], "never", m["never massive"], "U(1)", m["U(1) on known matter"], {n: list(v.values()) for n, v in m["families"].items()}, m["one heavy"], flush=True)
        json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
    ok = [o for o in res if isinstance(o["models"], list)]
    print("rows", len(res), "parity", sum(o["parities"] > 0 for o in ok), "D = 0", sum(o["with D = 0"] > 0 for o in ok), "Majorana", sum(bool(o["models"]) for o in ok), "one heavy up", sum(any(m["one heavy"]["up"] for m in o["models"]) for o in ok),
          "and all pairs massive", sum(any(m["one heavy"]["up"] and not m["never massive"] for m in o["models"]) for o in ok), "too many", len(res) - len(ok), round(time.time() - t0), "s")
