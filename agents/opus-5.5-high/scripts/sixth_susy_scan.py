# ruff: noqa: E501, E741
r"""Complete list of the supersymmetric strings of sixth_susy_engine.py on both left lattices: colour x weak with three net Q, hypercharges with exactly three net families, mirror Q, Higgs, charges  (task sixth-susy, step 1)

The U(1) basis is rotated before the search (turn_theorem_all.rotated): an aligned one loses solutions.
Run: python nosusy_e6_list.py scan LIST.json ; python FILE e8 OUT.json ; python FILE e6 OUT.json LIST.json ; python FILE test LIST.json
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_engine import comp
from nosusy_e6_scan import basis, fractional, orient, solve, species
from nosusy_z3_class import algebra
from sixth_susy_engine import chirals, gauge, left, shifts_e8
from turn_theorem_all import rotated

NAME = {"e8": "E8E8E6", "e6": "E6E6E6A2A2"}


def roots(L, V):
    from nosusy_e6_list import zeros
    return sum((zeros(t, int(i)) for t, i in zip(L.types, V, strict=True)), [])


def numbers(p, c, w, Y):
    """Counter {(species, 6Y): number} of highest weights of colour x weak (hidden multiplicity counted)."""
    a, b = np.round(p @ c.T).astype(int), np.round(p @ w[0]).astype(int)
    y = np.round(6 * p @ Y, 2) + 0.
    out = Counter()
    for nm, x, z in (("Q", (1, 0), 1), ("~Q", (0, 1), 1), ("3b", (0, 1), 0), ("3", (1, 0), 0), ("2", (0, 0), 1), ("1", (0, 0), 0)):
        for q in y[(a == x).all(1) & (b == z)]:
            out[nm, float(q)] += 1
    return out


def study(L, V):
    g = gauge(L, V)
    al = algebra(g)
    if not {"A2", "A1"} <= {n for n, _ in al}:
        return None
    ch = chirals(L, V)
    p, K = np.array([x[1] for x in ch]), np.array([x[0] for x in ch])
    B = basis(al, L)
    out = {"V": [int(i) for i in V], "algebra": "+".join(n for n, _ in al), "u1": len(B), "chirals": len(p), "sectors": dict(Counter(K.tolist())), "sm": []}
    for i, (n, c) in enumerate(al):
        for j, (m, w) in enumerate(al):
            if n != "A2" or m != "A1":
                continue
            c2, q = orient(p, c, w)
            r = {"c": i, "w": j, "nQ": q}
            if q == 3 and len(B):
                b = rotated(B)
                sol, r["cut"] = solve(species(p, c2, w, b), len(b), p.sum(0) @ b.T)
                r["sol"] = []
                for y, F in sol:
                    Y = y @ b
                    s = {"Y": Y.tolist(), "free": (F @ b).tolist(), "kY": round(float(2 * y @ y), 4)}
                    if not len(F):
                        N = numbers(p, c2, w, Y)
                        s |= {"mirror Q": int(N["~Q", -1.]), "Higgs": int(N["2", 3.]), "extra e": int(N["1", -6.]), "extra d": int(N["3", -2.]), "extra u": int(N["3", 4.]),
                              "fractional": int(fractional(p, c2, w, Y).sum()), "numbers": sorted((f"{k} {q:g}", v) for (k, q), v in N.items())}
                    r["sol"].append(s)
            out["sm"].append(r)
    return out


def run(L, S, path):
    c, rows, t0 = Counter(), [], time.time()
    for n, V in enumerate(S):
        c["consistent"] += 1
        o = study(L, V)
        if o is None:
            continue
        c["SU(3) and SU(2)"] += 1
        c["net three Q"] += any(r["nQ"] == 3 for r in o["sm"])
        s = [s for r in o["sm"] for s in r.get("sol", [])]
        c["cut searches"] += any(r.get("cut", False) for r in o["sm"])
        c["three families"] += bool(s)
        c["free directions"] += any(len(x["free"]) for x in s)
        for t in ("mirror Q", "Higgs"):
            c[t] += any(x.get(t, 0) for x in s)
        c["mirror Q and Higgs"] += any(x.get("mirror Q", 0) and x.get("Higgs", 0) for x in s)
        if any(r["nQ"] == 3 for r in o["sm"]):
            rows.append(o)
        if n % 1000 == 0 or n == len(S) - 1:
            print(n, len(S), dict(c), round(time.time() - t0), "s", flush=True)
            json.dump({"count": dict(c), "rows": rows}, open(path, "w"))


def test(S, n=200, seed=1):
    """Random admissible V on both lattices (any lattice vector / 6 with V^2 in Z/3): the Kac labels are in the list."""
    from nosusy_e6_list import alcove, group, moves
    out = {}
    for tag, L in (("e8", left("E8E8E6")), ("e6", left("E6E6E6A2A2"))):
        A = {tuple(int(i) for i in v) for v in S[tag]}
        rng, got, tot = np.random.default_rng(seed), 0, 0
        gr, rot, con = group(L), {t: moves(t)[0] if t != "E8" else None for t in L.types}, {t: moves(t)[1] if t != "E8" else range(10**4) for t in L.types}
        words = sorted(L.words)
        while tot < n:
            w = words[rng.integers(len(words))]
            x = []
            for t, g in zip(L.types, w, strict=True):
                y = rng.integers(-3, 4, len(comp(t)[1])) @ comp(t)[1]
                if g:
                    from nosusy_e6_engine import lattice
                    z = lattice(t, g)
                    y = y + z[(z * z).sum(1).argmin()]
                x.append(y / 6)
            v2 = 3 * sum(y @ y for y in x)
            if abs(v2 - round(v2)) > 1e-6:
                continue
            tot += 1
            a = [alcove(t, y) for t, y in zip(L.types, x, strict=True)]
            hit = False
            for p, s in gr:
                b = [a[p[i]] if s[i] == 1 else int(con[L.types[i]][a[p[i]]]) for i in range(len(a))]
                for w2, _ in L.star:
                    hit |= tuple(int(rot[t][w2[i]][b[i]]) if t != "E8" else b[i] for i, t in enumerate(L.types)) in A
            got += hit
        out[tag] = got, tot
    return out


if __name__ == "__main__":
    if sys.argv[1] == "test":
        print(test({"e8": shifts_e8(), "e6": json.load(open(sys.argv[2]))["all"]}))
    else:
        L = left(NAME[sys.argv[1]])
        run(L, shifts_e8() if sys.argv[1] == "e8" else json.load(open(sys.argv[3]))["sm"], sys.argv[2])
