# ruff: noqa: E501, E741
r"""Exact gauge symmetries of order 3 that forbid QQQL and uude, together with a matter parity: fast search and charge tests  (task guarded-build, step 3)

Same symmetries, patterns and joint count as sixth_susy_triality.py (its symmetries() walks 3^19 elements; here the space is cut first).  Necessary condition used to cut: three fields of each kind Q, u, e, L, d carry the charge of a family; every choice of three gives linear equations over F3; what is left is walked and counted in full.
Such a symmetry needs no extra coloured matter: the anomaly of baryon triality cancels for three families (hep-ph/9210211 type counting, checked here by the balanced count of all charged pairs).
Then, with every neutral field that is invariant under parity x order 3 on: D = 0, U(1)s left besides Y, pairs without a mass, three-field ranks, forces with free masses, cubic top.
Run: python FILE OUT.json ROWS.json [open | whole] [m_S key]
"""
import itertools
import json
import signal
import sys
import time
from collections import Counter

import numpy as np
from b_plus_l_search import left, load
from forces_filter_lists import test
from sixth_susy_parity import coordinates, parities, species
from sixth_susy_triality import PATTERNS, Invariant, charges, first, joint, pairs
from sixth_susy_vacuum import Vac, centre

DMAX, NODES, SECONDS = 11, 60000, 40


class Late(Exception):
    pass


def ring(*_):
    raise Late


def reduce3(A, row):
    """Add one equation (coefficients | right side) to a reduced system over F3; None: no solution."""
    row = row.copy() % 3
    for r, p in A:
        if row[p]:
            row = (row - row[p] * r) % 3
    k = np.flatnonzero(row[:-1])
    if not len(k):
        return None if row[-1] else A
    p = int(k[0])
    row = row * int(row[p]) % 3                                         # 1 and 2 are their own inverses
    return sorted([((r - r[p] * row) % 3, q) for r, q in A] + [(row, p)], key=lambda t: t[1])


def triples(X):
    """Smallest sets of different charge vectors that hold three fields."""
    u, n = np.unique(X, axis=0, return_counts=True)
    out = []
    for k in (1, 2, 3):
        for s in itertools.combinations(range(len(u)), k):
            if n[list(s)].sum() >= 3 and not any(set(o) <= set(s) for o in out) and (k == 1 or n[list(s)].sum() >= 3):
                out.append(s)
    return [u[list(s)] for s in out]


def solutions(A, n):
    """All solutions of the reduced system."""
    piv = [p for _, p in A]
    free = [i for i in range(n) if i not in piv]
    m = np.arange(3**len(free))
    Z = np.zeros((len(m), n), int)
    for j, c in enumerate(free):
        Z[:, c] = m // 3**j % 3
    for r, p in A:
        Z[:, p] = (r[-1] - Z[:, free] @ r[free]) % 3
    return Z


def good(Z, X, S, pat):
    """The count of sixth_susy_triality.symmetries for the elements Z."""
    a, b, l = pat
    ok = np.ones(len(Z), bool)
    for nm, y, I, J in S:
        i = np.flatnonzero(ok)
        if not len(i):
            break
        p, q = Z[i] @ X[I].T % 3, Z[i] @ X[J].T % 3
        c = np.stack([(p == t).sum(1) - (q == -t % 3).sum(1) for t in range(3)], 1)
        w = np.zeros(3, int)
        k = (nm, y)
        if k == ("(3,2)", 1.):
            w[0] = 3
        elif k == ("(3,1)", 4.):
            w[-a % 3] = -3
        elif k == ("(3,1)", -2.):
            w[-b % 3] = -3
        elif k == ("(1,1)", 6.):
            w[(b - l) % 3] = 3
        elif k == ("(1,2)", 3.):
            w[-l % 3] = -3
            if (a + b) % 3:
                w[-a % 3] += 1
                w[b] -= 1
        g = (c == w).all(1)
        if k == ("(1,2)", 3.):
            g &= (p == -a % 3).any(1) & ((q == -b % 3).sum(1) > (3 if (l + b) % 3 == 0 else 0))
        ok[i[~g]] = False
    return Z[ok]


def symmetries(M):
    E, f = coordinates(M.P, np.vstack([M.c, M.w]))
    X, n, S = f(M.P) % 3, len(E), sorted(species(M), key=lambda s: s[0] != "(3,2)")
    base, at, cut, out = [], M.at, 0, []
    for r in f(np.vstack([M.c, M.w])):
        base = reduce3(base, np.r_[r, 0])
    T = {k: triples(X[at[k]]) for k in ("Q+", "u", "e", "L-", "d")}
    for pat in [p for p in PATTERNS if next(x for x in p if x) == 1]:     # z and -z are the same symmetry
        a, b, l = pat
        A0 = base
        for nm, y, I, J in S:                                          # the charges of a balanced kind add up to three times that of a family: 0 mod 3, plus the light Higgs pair
            A0 = None if A0 is None else reduce3(A0, np.r_[X[I].sum(0) + X[J].sum(0), -(a + b) if (nm, y) == ("(1,2)", 3.) else 0])
        if A0 is None:
            continue
        level = [A0]
        for k, q in sorted((("Q+", 0), ("u", a), ("e", (b - l) % 3), ("L-", l), ("d", b)), key=lambda t: (t[0] != "Q+", len(T[t[0]]))):
            new, big = {}, [A for A in level if n - len(A) > 8]
            keep = [A for A in level if n - len(A) <= 8]
            for A in big:
                for t in T[k]:
                    B = A
                    for x in t:
                        B = reduce3(B, np.r_[x, q])
                        if B is None:
                            break
                    if B is not None:
                        new[np.array([r for r, _ in B]).tobytes()] = B
                if len(new) > NODES:
                    cut += 1
                    break
            level = keep + list(new.values())
        seen = set()
        for A in level:
            if n - len(A) > DMAX:
                cut += 1
                continue
            for z in good(solutions(A, n), X, S, pat):
                if (k := z.tobytes()) not in seen:
                    seen.add(k)
                    out.append((pat, z))
    return E, X, out, cut


def study(r, setting="open", most=200):
    M = load(r)
    names = []
    if setting == "whole":
        C = centre(M)
        for names, _ in C[:12]:
            v = Vac(M, names)
            if len(v.p) and v.solvable():
                break
        else:
            return {"stop": "no D = 0 with the confining groups whole"}
    _, X3, S3, cut = symmetries(M)
    o = {"order 3": len(S3), "cut": cut, "patterns": dict(Counter(str(p) for p, _ in S3)), "models": []}
    if not S3:
        return o
    _, X2, Z2 = parities(M)
    J = joint(M, X2, Z2, X3, S3)
    o |= {"parities": len(Z2), "joint": len(J)}
    N, a, n = M.at["N"], M.at, Counter()
    tops = [(a["Q+"][i], a["u"][j], a["Hu-"][h]) for i, j, h in M.cubic(a["Q+"], a["u"], a["Hu-"])]
    J.sort(key=lambda t: -(t[3][N] == 0).sum())
    memo = {}
    for pat, z2, z3, ch in J:
        q = charges(pat)
        if not any(ch[i] == 3 and ch[j] == q["(3,1)", 4.] and ch[h] == q["Hu"] for i, j, h in tops):
            continue
        n["cubic top"] += 1
        k = (ch[N] == 0).tobytes()
        if k not in memo:
            v = Invariant(M, ch, names)
            memo[k] = (v.prepare(), left(v)) if len(v.p) and v.solvable() else None
        if memo[k] is None:
            continue
        v, lo = memo[k]
        n["D = 0"] += 1
        n["no U(1) left"] += not lo
        if len(o["models"]) >= most:
            continue
        p = pairs(v, ch, int((q["Hu"] + q["Hd"]) % 6 == 0))
        never = sum(x[3] for x in p)
        n["all pairs can be massive"] += not never
        n["both"] += not never and not lo
        o["models"].append({"pattern": pat, "U(1) left": lo, "never massive": never, "which": [x for x in p if x[3]], "ranks": first(M, ch, q, None), "neutral": int((ch[N] == 0).sum()), "on": len(v.i), "z2": z2.tolist(), "z3": z3.tolist()})
    o["counts"] = dict(n)
    o["models"].sort(key=lambda m: (m["U(1) left"] > 0, m["never massive"], m["U(1) left"]))
    o["models"] = o["models"][:8]
    return o


if __name__ == "__main__":
    D, res, t0, tot = json.load(open(sys.argv[2]))["rows"], [], time.time(), Counter()
    setting, ms = (sys.argv[3:] + ["open", "1e+09"][len(sys.argv) - 3:])[:2]
    D = [r for r in D if r["forces"][ms] and r["ranks"]["up"][0] > 0]
    for i, r in enumerate(D):
        signal.signal(signal.SIGALRM, ring)
        signal.alarm(SECONDS)
        try:
            o = study(r, setting)
        except Late:
            o = {"stop": f"more than {SECONDS} s", "cut": 1}
        signal.alarm(0)
        res.append({k: r[k] for k in r if k not in ("X",)} | o)
        c = o.get("counts", {})
        tot["strings"] += 1
        tot["cut"] += bool(o.get("cut"))
        tot["time"] += "stop" in o
        for k in ("order 3", "joint"):
            tot[k] += bool(o.get(k))
        for k in ("cubic top", "D = 0", "no U(1) left", "all pairs can be massive", "both"):
            tot[k] += bool(c.get(k))
        if o.get("order 3") or o.get("cut"):
            print(i, len(D), r["list"], r.get("V", r.get("l")), round(r["kY"], 3), r["extra [Q, u, d, H, e]"], sum(r["fractional pairs"].values()), "{:.0e}".format(r["forces"]["largest m_S"]), {k: o[k] for k in o if k != "models"}, [(m["pattern"], m["U(1) left"], m["never massive"], m["which"], [m["ranks"][k][0] for k in ("up", "down", "lepton")]) for m in o.get("models", [])[:2]], round(time.time() - t0), flush=True)
        json.dump({"count": dict(tot), "rows": res}, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
    print(dict(tot), round(time.time() - t0), "s", test.__name__)
