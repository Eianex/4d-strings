# ruff: noqa: E501, E741
r"""Families, Higgs doublet and exact fermion counts in the complete lists of turn-theorem  (task nosusy-sixth, step 3).

For every string with net three quark doublets (SU(3) x SU(2) factors) or net three 10 of SU(5):
  families : hypercharges with exactly three net families, in three random bases of the U(1)s (nosusy_e6_scan.solve can miss some in one basis)
  higgs    : a massless scalar (1, 2) with |Y| = 1/2
  halves   : net number of left-handed fermions in each half of h, by colour and electric charge; it is exact if no massless scalar is odd
  classes  : the same for ALL exact charges.  Let N be the lattice spanned by the weights of the massless scalars without colour and electric charge (and by the roots of the groups they break, which they generate).
             A mass term f1 f2 made with them needs w1 + w2 in N, so for u, d and e the numbers of left-handed w1 and w2 in opposite classes of the weight space modulo N must agree.  Necessary for masses that keep colour and electromagnetism.
Run: python FILE KIND LIST.json OUT.json      KIND = six, z6i, z9, e6four
"""
import json
import sys
from collections import Counter
from fractions import Fraction

import numpy as np
from nosusy_e6_scan import orient, solve, species
from origin22_half import factors
from turn_theorem_spectrum import LX, TOL

SM = {(3, 2, "1/6"): 3, (-3, 1, "-2/3"): 3, (-3, 1, "1/3"): 3, (1, 2, "-1/2"): 3, (1, 1, "1"): 3}


def load(kind, r):
    """fermions [(sector, half, p)], gauge weights, scalars [(sector, odd, p, K)], extra vectors J that are zero on every weight."""
    if kind == "six":
        from turn_theorem_sixh import Six
        M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
        fer, vec, sca = [], [], []
        for a in range(6):
            for b in range(2):
                for p, k, x, bos, en in M.states(a, b):
                    if not p.any() or abs(en) > TOL:
                        assert en > -TOL
                        continue
                    if bos and abs(x[0]) > .6:
                        vec.append(p)
                    elif bos:
                        sca.append((a, b, p, np.r_[k, x]))
                    elif x[0] > 0:
                        fer.append((a, b, p))
        J = np.zeros((2, 24))
        J[:, 16:] = np.linalg.svd(LX["E6"].S)[2][6:]
    elif kind in ("z6i", "z9"):
        from turn_theorem_spectrum import String
        s = String(kind, r["v"]).spectrum()
        odd = (lambda a: a % 2) if kind == "z6i" else (lambda a: int(a % 3 > 0))
        fer = [(a, odd(a), p) for a, p in s["fermions"]]
        vec, sca = s["vec"], [(a, odd(a), p, np.r_[k, x]) for a, p, k, x in s["scalar_states"]]
        J = np.zeros((2, 24))
        J[:, 16:] = np.linalg.svd(LX["E6"].S)[2][6:]
    else:
        from nosusy_e6_engine import Left
        from nosusy_e6_engine import vec as vv
        from turn_theorem_e6four import RIGHT, ST, sector
        L = load.L = getattr(load, "L", None) or Left("E6E6E6A2A2")
        V2 = float(vv(L, r["V"]) @ vv(L, r["V"])) - ST.x @ ST.x - ST.s @ ST.s
        fer, vec, sca = [], [], []
        for a in range(6):
            RIGHT[a], keep = [(c, k, np.r_[x, k], b, e, ph) for c, k, x, b, e, ph in RIGHT[a]], RIGHT[a]                # carry k along
            for p, x, bos, _e in sector(L, r["V"], V2, a, lambda b, r, e: abs(e) < TOL):
                x, k = x[:4], x[4:]
                if bos and abs(x[0]) > .6:
                    vec.append(p)
                elif bos:
                    sca.append((a, a % 2, p, np.r_[k, x]))
                elif x[0] > 0:
                    fer.append((a, a % 2, p))
            RIGHT[a] = keep
        J = np.zeros((11, 33))
        for k in range(11):
            J[k, 3 * k:3 * k + 3] = 1
    return fer, np.unique(np.round(np.array(vec), 6), axis=0), sca, J


def reduce_int(A):
    """Basis (rows, echelon) of the lattice spanned by integer rows."""
    A = [list(map(int, r)) for r in A if any(r)]
    out, n = [], len(A[0]) if A else 0
    for c in range(n):
        while True:
            z = [r for r in A if r[c]]
            if len(z) < 2:
                break
            p = min(z, key=lambda r: abs(r[c]))
            for r in z:
                if r is not p:
                    q = r[c] // p[c]
                    for i in range(c, n):
                        r[i] -= q * p[i]
            A = [r for r in A if any(r)]
        if z:
            out.append((c, z[0]))
            A.remove(z[0])
    return out


SC = 216


class Quotient:
    """Classes of weights modulo the lattice N."""

    def __init__(self, N):
        N = np.unique(np.round(SC * np.array(N)).astype(int), axis=0) if len(N) else np.zeros((0, 1), int)
        self.b = reduce_int(N.tolist()) if len(N) else []

    def __call__(self, w):
        x = np.round(SC * np.asarray(w)).astype(int).tolist()
        for c, r in self.b:
            q = x[c] // r[c]
            if q:
                x = [i - q * j for i, j in zip(x, r, strict=True)]
        return tuple(x)


def counts(fer, sca, c, a, Y):
    """(halves zero for quarks, for leptons), (classes zero for quarks, for leptons) and the numbers by half."""
    P = np.array([p for *_, p in fer])
    x, q = np.round(P @ c.T).astype(int), P @ (Y + a[0] / 2)
    half = Counter()
    s = [p for _, _, p, _ in sca if not np.round(c @ p).any() and abs(p @ (Y + a[0] / 2)) < 1e-4]
    Q = Quotient(s)
    cl = {"q": Counter(), "l": Counter()}
    for i, (_, b, p) in enumerate(fer):
        k = tuple(x[i].tolist())
        if k in ((1, 0), (-1, 0)):                                        # one colour component of the triplets and the opposite one
            g = k[0]
            h = round(g * q[i], 3)
            if h in (.667, -.333):
                half[b, "u" if h > 0 else "d"] += g
                cl["q"][(h, *Q(g * p))] += g
        if k == (0, 0) and abs(abs(q[i]) - 1) < 1e-3:
            g = 1 if q[i] > 0 else -1
            half[b, "e"] += g
            cl["l"][Q(g * p)] += g
    z = [not any(v for (b, n), v in half.items() if n in t) for t in ("ud", "e")]
    y = [not any(cl[t].values()) for t in "ql"]
    return z, y, {f"{b}{n}": v for (b, n), v in sorted(half.items()) if v}, len(s)


def content(P, c, w, Y):
    """True if the net content charged under the Standard Model is three families, whatever else is real; False also if other chiral charges remain."""
    n = Counter()
    for p in P:
        x, z = np.round(c @ p).astype(int), int(round(w[0] @ p))
        if min(*x, z) < 0 or x.sum() > 1 or z > 1:
            continue
        k = {(1, 0): 3, (0, 1): -3, (0, 0): 1}[tuple(x.tolist())]
        y = Fraction(float(Y @ p)).limit_denominator(72)
        n[k, z + 1, y] += 1
    d = {}
    for (k, z, y), v in n.items():
        u = v - n.get((k if k == 1 else -k, z, -y), 0)
        if u > 0:
            d[k, z, str(y)] = u
    return d == SM


def study(kind, r):
    fer, vec, sca, J = load(kind, r)
    fac = factors(vec)
    P = np.array([p for *_, p in fer])
    odd = sum(b for _, b, *_ in sca)
    B0 = np.linalg.svd(np.vstack([J, *[t for _, t in fac]]))[2]
    B0 = B0[np.linalg.matrix_rank(np.vstack([J, *[t for _, t in fac]]), tol=1e-6):]
    out = {"group": r["group"], "odd scalars": odd, "scalars": len(sca), "sols": [], "su5": []}
    S = np.array([p for _, _, p, _ in sca]).reshape(-1, P.shape[1])
    for i, (n, c0) in enumerate(fac):
        if n == "A4":
            d, e = np.round(P @ c0.T).astype(int), np.round(S @ c0.T).astype(int)
            k = lambda v, d=d: int((d == v).all(1).sum())                                                               # noqa: E731
            t, f = k([0, 1, 0, 0]) - k([0, 0, 1, 0]), k([1, 0, 0, 0]) - k([0, 0, 0, 1])
            if abs(t) == 3:
                out["su5"].append({"ten": t, "five": f, "higgs": int((e == [1, 0, 0, 0]).all(1).sum())})
        if n != "A2":
            continue
        for j, (m, w) in enumerate(fac):
            if m != "A1":
                continue
            c, q = orient(P, c0, w)
            if q != 3 or not len(B0):
                continue
            found = {}
            cut = False
            for seed in (7, 8, 9):
                B = np.linalg.qr(np.random.default_rng(seed).normal(size=(len(B0), len(B0))))[0] @ B0
                sol, x = solve(species(P, c, w, B), len(B), P.sum(0) @ B.T)
                cut |= bool(x)
                for y, F in sol:
                    Y, G = y @ B, F @ B
                    found.setdefault((*np.round(Y, 4) + 0., len(G)), (Y, G))
            plain = solve(species(P, c, w, B0), len(B0), P.sum(0) @ B0.T)[0]
            z = {"c": i, "w": j, "cut": cut, "plain": len(plain), "Y": []}
            for Y, G in found.values():
                if len(G):                                                                                             # a free direction: choose, if possible, the point where a scalar doublet has 1/2
                    ds = [p for p in S if not np.round(c @ p).any() and round(w[0] @ p) == 1 and np.linalg.norm(G @ p) > 1e-6]
                    if ds:
                        g = G @ ds[0]
                        Y = Y + (.5 - Y @ ds[0]) / (g @ g) * (g @ G)
                hig = sum(1 for p in S if not np.round(c @ p).any() and round(w[0] @ p) == 1 and abs(abs(Y @ p) - .5) < 1e-4)
                h, cl, num, ns = counts(fer, sca, c, w, Y)
                Qe = P @ w[0] / 2 + P @ Y - 2 * (P @ (c[0] + 2 * c[1])) / 3
                z["Y"].append({"kY": round(float(2 * Y @ Y), 4), "free": len(G), "content": content(P, c, w, Y), "higgs": hig, "halves": h, "classes": cl, "numbers": num, "neutral scalars": ns, "fractional": int((np.abs(Qe - np.round(Qe)) > 1e-3).sum()), "vector": np.round(Y, 6).tolist()})
            out["sols"].append(z)
    return out


if __name__ == "__main__":
    kind, rows = sys.argv[1], json.load(open(sys.argv[2]))["rows"]
    rows = [r for r in rows if any(x == 3 for y in r["families"].values() for x in y)]
    out, t = [], Counter()
    for n, r in enumerate(rows):
        s = study(kind, r)
        s["i"] = r.get("i", r.get("V"))
        out.append(s)
        Y = [(y, s) for z in s["sols"] for y in z["Y"]]
        t["net three"] += 1
        t["net three Q"] += bool(s["sols"])
        t["SU(5) net three 10"] += bool(s["su5"])
        t["SU(5) with 5 scalars"] += any(x["higgs"] for x in s["su5"])
        t["found by the old basis"] += any(z["plain"] for z in s["sols"])
        t["search cut"] += any(z["cut"] for z in s["sols"])
        chain = [("three families", lambda y: y["content"]), ("Higgs", lambda y: y["higgs"] > 0), ("counts zero", lambda y: (s["odd scalars"] or all(y["halves"])) and all(y["classes"])), ("no odd scalar", lambda y: not s["odd scalars"])]       # noqa: B023
        ok = [y for y, _ in Y]
        for name, f in chain:
            t["alone: " + name] += any(f(y) for y, _ in Y)
            ok = [y for y in ok if f(y)]
            t["chain: " + name] += bool(ok)
        t["halves zero"] += any(all(y["halves"]) for y, _ in Y)
        t["classes zero, quarks"] += any(y["classes"][0] for y, _ in Y)
        t["classes zero, leptons"] += any(y["classes"][1] for y, _ in Y)
        if n % 100 == 0 or n == len(rows) - 1:
            print(n, "of", len(rows), dict(t), flush=True)
            json.dump({"count": dict(t), "rows": out}, open(sys.argv[3], "w"), default=lambda v: v.item())
