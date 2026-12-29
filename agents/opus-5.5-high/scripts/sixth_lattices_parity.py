# ruff: noqa: E501, E741
r"""Matter parity and charge rules of one string of sixth_lattices_tests.py  (task sixth-lattices, step 3)

For every exact parity of order 2 with the right counts: D = 0 with even neutral fields, extra pairs massive to all orders, first-order ranks with exact signs, one-loop forces with free masses, and, by charges only (cone of the even fields that are on):
full mass matrices, mixing, (L H_u)^2, mu, u u d e and Q Q Q L.
Run: python FILE a2|d4 TESTS.json OUT.json [INDEX ...]   (no index: all with D = 0, all extra pairs massive and forces)
"""
import itertools
import json
import sys
import time

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from sixth_lattices_tests import model
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, higgs, pairs, parities
from sixth_susy_signs import Cocycle
from sixth_susy_vacuum import forces, key


def charge_rules(v, odd):
    M, a, P = v.M, v.M.at, v.M.P
    S = np.vstack([M.c, M.w])
    out = np.eye(P.shape[1]) - np.linalg.pinv(S) @ S                    # removes colour and weak components
    pick = lambda k, o=True: a[k][odd[a[k]] == o]                      # noqa: E731
    ok = lambda q: v.ok(q @ out)                                       # noqa: E731

    def kinds(I):
        return [i for _, i in sorted({key(P[i] @ out): int(i) for i in I}.items())]
    Qs, u, d, e, L = (pick(k) for k in ("Q+", "u", "d", "e", "L-"))
    r = {}

    def full(A, Ab, B, Bb, h):
        """Largest rank allowed of [[A B h, A Ab], [Bb B, 0]]."""
        T = np.zeros((len(A) + len(Bb), len(B) + len(Ab)), bool)
        for i, x in enumerate(A):
            T[i] = [ok(P[x] + P[y] + P[h]) for y in B] + [ok(P[x] + P[y]) for y in Ab]
        for i, x in enumerate(Bb):
            T[len(A) + i, :len(B)] = [ok(P[x] + P[y]) for y in B]
        return v.match(T), T
    Hu, Hd = kinds(pick("Hu-", False)), kinds(pick("L+", False))
    Qb, ub, db, eb, Lb = pick("~Q+"), pick("~u"), pick("~d"), pick("~e"), pick("Hu-")
    U = [full(Qs, Qb, u, ub, h) for h in Hu]
    D = [full(Qs, Qb, d, db, h) for h in Hd]
    E = [full(e, eb, L, Lb, h) for h in Hd]
    r["up"] = [f"{x[0]}/{len(Qs) + len(ub)}" for x in U]
    r["down"] = [f"{x[0]}/{len(Qs) + len(db)}" for x in D]
    r["lepton"] = [f"{x[0]}/{len(e) + len(Lb)}" for x in E]
    if U and D:
        T = np.c_[np.any([x[1][:len(Qs)] for x in U], 0), np.any([x[1][:len(Qs)] for x in D], 0)]
        A = np.block([[np.zeros((len(T), len(T))), T], [T.T, np.zeros((T.shape[1],) * 2)]])
        r["quark blocks"] = len(set(connected_components(csr_matrix(A))[1][:len(T)]))
    r["neutrino"] = [int(v.match(np.array([[ok(P[x] + P[y] + 2 * P[h]) for y in L] for x in L]))) for h in Hu]
    r["mu"] = [[int(ok(P[h] + P[g])) for g in Hd] for h in Hu]
    prod = lambda *K: list(itertools.product(*[kinds(k) for k in K]))   # noqa: E731
    for nm, K in {"uude": (u, u, d, e), "QQQL": (Qs, Qs, Qs, L)}.items():
        t = [ok(sum(P[i] for i in f)) for f in prod(*K)]
        r[nm] = [int(sum(t)), len(t)]
    return r


def neutral_doublets(v, odd):
    """Pairs (1,2)_0, parity by parity: they move the weak force alone, and carry fractional electric charge."""
    M = v.M
    P = M.P
    I = np.flatnonzero((np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.abs(P @ M.w[0]) > .5))
    n = m = 0.
    for q in (True, False):
        A, B = (I[(np.round(P[I] @ M.w[0]) == s) & (odd[I] == q)] for s in (1, -1))
        n, m = n + len(A) / 2, m + v.match(v.table(A, B)) / 2
    return [("(1,2)", 0., n, n - m)] if n else []


def leftover(v, names):
    """Unbroken U(1)s besides hypercharge: rank not reached by the fields that are on (colour, weak, Y and the confining factors taken out)."""
    M = v.M
    S = [M.c, M.w, M.Y[None], v.p[v.i], *[M.al[int(z.split(":")[1])][1] for z in names]]
    return 22 - int(np.linalg.matrix_rank(np.vstack(S), tol=1e-6))


def neutrinos(v, odd):
    M, P = v.M, v.M.P
    L, H = (M.at[k][odd[M.at[k]] == o] for k, o in (("L-", True), ("Hu-", False)))
    out = np.eye(P.shape[1]) - np.linalg.pinv(np.vstack([M.c, M.w])) @ np.vstack([M.c, M.w])
    return max([int(v.match(np.array([[v.ok((P[x] + P[y] + 2 * P[h]) @ out) for y in L] for x in L]))) for h in {key(P[i] @ out): i for i in H}.values()], default=0)


def study(tag, o, most=400, keep=3, fast=True):
    M = model(tag, o | {"y": np.array(o["y"])})
    t0 = time.time()
    E, X, Z = parities(M)
    N, seen, res = M.at["N"], set(), []
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = (tuple(odd[N].tolist()), tuple(odd[np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])].tolist()))
        if k not in seen:
            seen.add(k)
            res.append((int((~odd[N]).sum()), odd, z))
    res.sort(key=lambda t: -t[0])
    C = Cocycle(M)
    out = {"V": o["V"], "kY": o["kY"], "y": o["y"], "c": o["c"], "w": o["w"], "confining": o["confining"], "parities": len(Z), "different": len(res), "models": [], "tried": min(most, len(res))}
    print(o["V"], round(o["kY"], 3), "parities", len(Z), "different", len(res), round(time.time() - t0), "s", flush=True)
    cnt = [0, 0, 0]
    for n, odd, z in res[:most]:
        v = Even(M, odd, o["confining"])
        if not len(v.p) or not v.solvable():
            continue
        v.prepare()
        cnt[0] += 1
        lo, nu = leftover(v, o["confining"]), neutrinos(v, odd)
        cnt[1] += lo == 0
        cnt[2] += lo == 0 and nu > 1
        if fast and (lo or nu < 2):
            continue
        p = pairs(v, odd) + neutral_doublets(v, odd)
        c = cubic_ranks(M, odd, C)
        out["models"].append({"z": z.tolist(), "even neutral": n, "on": len(v.i), "never massive": float(sum(x[3] for x in p)), "pairs": p, "even doublets": higgs(v, odd), "leftover": lo, "neutrinos": nu, "cubic": {x: [int(i) for i in y] for x, y in c.items()}, "forces": forces(o["kY"], p, grid=np.arange(1, 30, 1.))})
    good = [m for m in out["models"] if not m["never massive"]]
    good.sort(key=lambda m: (not m["forces"]["range"], m["leftover"] > 0, m["neutrinos"] < 2, m["cubic"]["up"][0] != 1, m["cubic"]["down"][0] + m["cubic"]["lepton"][0], -m["on"]))
    for m in good[:keep]:
        v = Even(M, (X @ np.array(m["z"]) % 2).astype(bool), o["confining"]).prepare()
        m["rules"] = charge_rules(v, (X @ np.array(m["z"]) % 2).astype(bool))
        print("   ", *[v2[0] for v2 in m["cubic"].values()], "even doublets", m["even doublets"], "on", m["on"], "U(1) left", m["leftover"], m["forces"]["range"], *[f"{k}: {x}" for k, x in m["rules"].items()], round(time.time() - t0), "s", flush=True)
    out["counts"] = {"D = 0": cnt[0], "no U(1) left": cnt[1], "two neutrinos": cnt[2], "all pairs massive": len(good), "forces": sum(bool(m["forces"]["range"]) for m in good)}
    print("   ", out["counts"], round(time.time() - t0), "s", flush=True)
    return out


if __name__ == "__main__":
    D, res = json.load(open(sys.argv[2])), []
    todo = [int(i) for i in sys.argv[4:]] or [i for i, o in enumerate(D) if o.get("D = 0") and not o["never massive"] and o["forces"]["range"]]
    print(len(D), "strings, to do", len(todo))
    for i in todo:
        res.append(study(sys.argv[1], D[i]))
        json.dump(res, open(sys.argv[3], "w"))
