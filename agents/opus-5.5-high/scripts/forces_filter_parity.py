# ruff: noqa: E501, E741
r"""Second filter: a matter parity of order 2 with a cubic top whose even neutral fields break every extra U(1), B - L included  (task forces-filter, steps 2 and 3)

For every string of forces_filter_lists.py that passes the forces at 1e9 GeV and has a first-order up mass.  In this order, for every different parity:
  T  a first-order up mass odd x odd x even;   D  D = 0 with even neutral fields (confining groups whole);
  U  U(1)s left by those fields besides Y (0 wanted);   N  rank of (L H_u)^2 allowed by charges (at least 2);   M  extra pairs that never get a mass (0 wanted).
The one-line test behind U and N: a U(1) stays massless if and only if every even neutral field that D = 0 allows has charge 0 under it; with U = 0 the charge -2 p_N of a right neutrino is a sum of even neutral charges, so N N gets a mass.
Then the forces again with the pairs of that parity, and the first-order ranks inside it.
Run: python FILE OUT.json LISTS.json [m_S = 1e+09] [START:STOP]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from forces_filter_lists import test
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, higgs, pairs, parities
from sixth_susy_vacuum import Vac, centre, key

DUAL = {"A": lambda r: r + 1, "D": lambda r: 2 * r - 2, "E": {6: 12, 7: 18, 8: 30}.get}


def load(r):
    if r["list"] in ("S1", "S3"):
        from sixth_shifts_tests import model
        return model(r["list"], r, r)
    from sixth_lattices_tests import model
    return model(r["list"], r | {"y": np.array(r["y"]), "V": tuple(r["V"])})


def rank(x):
    return int(np.linalg.matrix_rank(np.vstack(x), tol=1e-6))


def left(v):
    """U(1)s besides Y that the fields on leave whole; hidden non-abelian groups that stay whole do not count."""
    M, on = v.M, v.p[v.i]
    whole = M.g[np.abs(M.g @ on.T).max(1) < 1e-6]                       # roots of the unbroken group, colour and weak among them
    return rank([M.P, M.g]) - rank([M.Y[None], whole, on])


def neutrinos(v, odd):
    M, P = v.M, v.M.P
    L, H = (M.at[k][odd[M.at[k]] == o] for k, o in (("L-", True), ("Hu-", False)))
    out = np.eye(P.shape[1]) - np.linalg.pinv(np.vstack([M.c, M.w])) @ np.vstack([M.c, M.w])
    return max([int(v.match(np.array([[v.ok((P[x] + P[y] + 2 * P[h]) @ out) for y in L] for x in L]))) for h in {key(P[i] @ out): i for i in H}.values()], default=0)


def zero_doublets(v, odd):
    """Pairs (1,2) of Y = 0 that never get a mass."""
    M, P = v.M, v.M.P
    I = np.flatnonzero((np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.abs(P @ M.w[0]) > .5))
    n = m = 0.
    for q in (True, False):
        A, B = (I[(np.round(P[I] @ M.w[0]) == s) & (odd[I] == q)] for s in (1, -1))
        n, m = n + len(A) / 2, m + v.match(v.table(A, B)) / 2
    return [("(1,2)", 0., n, n - m)] if n else []


def factors(M):
    """Hidden simple factors [(name:index, C, T, b)]."""
    K, out = np.vstack([M.c, M.w]), []
    for i, (n, s) in enumerate(M.al):
        if np.abs(s @ K.T).max() < 1e-6:
            T, C = float(((M.P @ s[0])**2).sum() / 4), DUAL[n[0]](int(n[1:]))
            out.append([f"{n}:{i}", C, round(T, 2), round(T - 3 * C, 2)])
    return out


def study(r, most=400, keep=6):
    M = load(r)
    out = {"hidden factors": factors(M)}
    C = centre(M)
    if not C:
        return out | {"stop": "charges not confinable"}
    for names, _ in C[:12]:
        v = Vac(M, names)
        if len(v.p) and v.solvable():
            break
    else:
        return out | {"stop": "no D = 0 with the confining groups whole"}
    out["confining"] = names
    _, X, Z = parities(M)
    N, seen, res, c = M.at["N"], set(), [], Counter()
    fam = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = (odd[N].tobytes(), odd[fam].tobytes())
        if k not in seen:
            seen.add(k)
            res.append((int((~odd[N]).sum()), odd, z))
    res.sort(key=lambda t: -t[0])
    c["parities"], c["different"] = len(Z), len(res)
    top = {}
    good, best, solved, tries = [], Counter(), Counter(), Counter()
    res = [res[i] for i in np.random.default_rng(0).permutation(len(res))] if len(res) > 80 else res   # seed 0: no family of parities goes first
    for _, odd, z in res:
        k = odd[np.concatenate([M.at[k] for k in ("Q+", "u", "Hu-")])].tobytes()
        if k not in top:
            top[k] = cubic_ranks(M, odd)["up"][0]
        if not top[k]:                                                  # the up rank does not depend on the rest of the parity
            continue
        c["T"] += 1
        if c["T"] > most:
            c["cut"] = 1
            break
        v = Even(M, odd, names)
        if not len(v.p) or not v.solvable():
            continue
        c["T D"] += 1
        v.prepare()
        u = left(v)
        best[u] += 1
        if u:
            continue
        c["T D U"] += 1
        n = neutrinos(v, odd)
        if n < 2:
            continue
        c["T D U N"] += 1
        q = json.dumps({x: [int(i) for i in y[:2]] for x, y in cubic_ranks(M, odd).items()})
        if solved[q] or tries[q] >= 80:                                  # one parity with every pair massive for each set of first-order ranks; at most 80 tries, spread over the list
            continue
        tries[q] += 1
        p = pairs(v, odd) + zero_doublets(v, odd)
        lost = float(sum(x[3] for x in p))
        good.append((lost, odd, z, n, p, v, json.loads(q)))
        solved[q] += lost == 0
        c["T D U N M"] += lost == 0
    out["counts"], out["U(1)s left"] = dict(c), {str(k): n for k, n in sorted(best.items())}
    good.sort(key=lambda t: t[0])
    done, out["models"] = set(), []
    for lost, odd, z, n, p, v, q in good:
        k = json.dumps(q)
        if k in done or len(done) >= keep:
            continue
        done.add(k)
        E = {(a, float(b)): m for a, b, m, _ in p if m > 0}
        out["models"].append({"z": z.tolist(), "never massive": lost, "which": [x for x in p if x[3]], "ranks": q, "neutrinos": n, "on": len(v.i), "even doublets": higgs(v, odd), "forces": test(E, r["kY"])})
    return out


if __name__ == "__main__":
    D, res, t0, c = json.load(open(sys.argv[2]))["rows"], [], time.time(), Counter()
    ms = sys.argv[3] if len(sys.argv) > 3 else "1e+09"
    D = [r for r in D if r["forces"][ms] and r["ranks"]["up"][0] > 0]
    a, b = (int(x) for x in sys.argv[4].split(":")) if len(sys.argv) > 4 else (0, len(D))
    for i, r in enumerate(D[a:b]):
        o = study(r)
        n = o.get("counts", {})
        c["strings"] += 1
        for k in ("T", "T D", "T D U", "T D U N", "T D U N M"):
            c[f"{r['list']} {k}"] += n.get(k, 0) > 0
        res.append(r | o)
        print(a + i, len(D), r["list"], r["kY"], r["extra [Q, u, d, H, e]"], r["fractional pairs"], r["forces"]["1e+09"], r["forces"]["1e+11"], o.get("stop", ""), n, o.get("U(1)s left"), [(m["never massive"], *[x[0] for x in m["ranks"].values()], m["neutrinos"]) for m in o.get("models", [])], round(time.time() - t0), flush=True)
        json.dump({"count": dict(c), "rows": res}, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
    print(dict(c))
