# ruff: noqa: E501, E741
r"""Full content of the candidate, tree Yukawa couplings and the slopes left once the Higgs is set aside  (task nosusy-sixth, step 4).

Yukawa at tree level: fermion (p1, K1) x fermion (p2, K2) x scalar (p3, K3), pictures -1/2, -1/2, -1: allowed if p1 + p2 + p3 = 0 and K1 + K2 + K3 = 0, where K = (k; r1, r2, r3): the helicity r0 = 1/2 of two left-handed fermions is contracted, not summed.  No supercurrent enters, so the couplings do not vanish.
Run: python FILE LIST.json CENSUS.json MASSES.json I J M TORSION
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np
from nosusy_e6_scan import orient
from nosusy_sixth_census import load
from nosusy_sixth_masses import chiral, flat, multiplets
from nosusy_sixth_torus import scalars
from origin22_half import factors
from turn_theorem_sixh import Six
from turn_theorem_spectrum import TOL


def candidate(argv):
    i = [int(x) for x in argv[4:]]
    r = next(x for x in json.load(open(argv[1]))["rows"] if x["i"] == i)
    cen = next(x for x in json.load(open(argv[2]))["rows"] if x["i"] == i)
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
    fer, R, sca, _ = load("six", r)
    fac = factors(R)
    z = cen["sols"][0]
    wk, Y = fac[z["w"]][1], np.array(z["Y"][0]["vector"])
    c, _ = orient(np.array([p for *_, p in fer]), fac[z["c"]][1], wk)
    return r, M, fer, R, sca, fac, c, wk[0], Y


def fields(argv, r, M, R):
    rows = json.load(open(argv[3]))["rows"]
    S = [((a, b), w) for (a, b, *_), (w, _) in scalars(M).items()]
    at = {(*s, *np.round(w, 3) + 0.): k for k, (s, w) in enumerate(S)}
    mu = multiplets(S, np.unique(np.round(R, 6), axis=0))
    for z in rows:
        k = at[(*z["sector"], *np.round(z["w"], 3) + 0.)]
        z["index"] = next(m for s, m in mu if s == tuple(z["sector"]) and k in m)
    return chiral(M, rows, S, r)


def name(p, fac, Y, only=None):
    d = [np.round(t @ p).astype(int) for k, (_, t) in enumerate(fac) if only is None or k in only]
    return d, Fraction(float(Y @ p)).limit_denominator(72)


def table(S, fac, Y):
    """Highest weights with sector and hypercharge."""
    n = Counter()
    for a, b, p in S:
        d, y = name(p, fac, Y)
        if min(min(x) for x in d) >= 0:
            n[a, b, " ".join("".join(map(str, x)) for x in d), str(y)] += 1
    return n


def fermion_states(M):
    out = []
    for a in range(M.order):
        for b in range(2):
            for p, k, x, bos, en in M.states(a, b):
                if p.any() and not bos and abs(en) < TOL and x[0] > 0:
                    out.append((a, b, p, np.r_[k, x[1:]]))
    return out


if __name__ == "__main__":
    r, M, fer, R, sca, fac, c, wk, Y = candidate(sys.argv)
    q = Y + wk / 2
    print("factors", [n for n, _ in fac], "order 7+3+3+2+1+1")
    print("left-handed fermions  (sector, half, highest weight, Y): number")
    for k, v in sorted(table(fer, fac, Y).items(), key=lambda z: (z[0][2], z[0][3])):
        print("  ", k, v)
    w, K, a, m2, F = fields(sys.argv, r, M, R)
    print("scalars (one orientation)  highest weight, Y: number, one-loop m2")
    n = defaultdict(Counter)
    for p, x, m in zip(w, a, m2, strict=True):
        d, y = name(p, fac, Y)
        if min(min(z) for z in d) >= 0:
            n[int(x), " ".join("".join(map(str, z)) for z in d), str(y)][round(float(m), 2)] += 1
    for k, v in sorted(n.items()):
        print("  ", k, dict(v))
    f = fermion_states(M)
    P, KF = np.array([z[2] for z in f]), np.array([z[3] for z in f])
    ix = defaultdict(list)
    for k, z in enumerate(f):
        ix[(*np.round(z[2], 3) + 0., *np.round(z[3], 3) + 0.)].append(k)
    hd = np.flatnonzero((np.abs(w @ c.T).max(1) < 1e-6) & (np.abs(np.abs(w @ wk) - 1) < 1e-6) & (np.abs(np.abs(w @ Y) - .5) < 1e-4) & (np.abs(w @ q) < 1e-4))
    K3 = np.c_[K[:, :8], K[:, 9:]]

    def couplings(h):
        return [(k, j) for s in (1, -1) for k in range(len(f)) for j in ix.get((*np.round(-P[k] - s * w[h], 3) + 0., *np.round(-KF[k] - s * K3[h], 3) + 0.), []) if k < j]

    def label(k):
        return f"power {f[k][0]} half {f[k][1]} " + " ".join("".join(map(str, z)) for z in name(P[k], fac, Y)[0]) + f" Y {name(P[k], fac, Y)[1]}"
    print("control: scalars with at least one tree Yukawa coupling, by sector", dict(Counter(int(a[h]) for h in range(len(w)) if couplings(h))), "of", dict(Counter(a.tolist())))
    print("tree Yukawa couplings of each neutral Higgs component  (field: sector, m2, sign of Y)")
    for h in hd:
        print("  ", int(h), int(a[h]), round(float(m2[h]), 2), "+" if w[h] @ Y > 0 else "-", " ".join("".join(map(str, z)) for z in name(w[h], fac, Y)[0]))
        for k, j in couplings(h):
            print("       charge", round(abs(float(q @ P[k])), 3), "|", label(k), "x", label(j))
    col, em = np.abs(w @ c.T).max(1) < 1e-6, np.abs(w @ q) < 1e-4
    dou = (np.abs(np.abs(w @ wk) - 1) < 1e-6) & col
    for t, keep in (("no weak doublets without colour", ~dou), ("only fields with colour", ~col), ("no colour, charged, no doublets", col & ~em & ~dou), ("doublets without colour", dou)):
        s = flat(w, m2, F, keep, cap=20000)
        print("least slope,", t, int(keep.sum()), s[0], "complete", s[4], None if s[1] is None else [(int(a[k]), " ".join("".join(map(str, z)) for z in name(w[k], fac, Y)[0]), str(name(w[k], fac, Y)[1]), round(float(m2[k]), 1), round(float(x), 3)) for k, x in zip(s[1], s[2], strict=True)])
    # tree masses along the least direction and with every neutral doublet on: greatest number of pairs, by random coefficients on the allowed entries
    s = flat(w, m2, F, dou, cap=20000)
    s_em = flat(w, m2, F, dou & em, cap=20000)
    for t, on in (("least direction, charge kept", s_em[1]), ("all the neutral doublets", hd)):
        rng, A = np.random.default_rng(1), np.zeros((len(f), len(f)))
        for h in on:
            for k, j in couplings(h):
                A[k, j] = A[j, k] = rng.normal()
        out, used = {}, Counter()
        cl = [(int(any(np.round(c @ p).astype(int))), round(abs(float(q @ p)), 3)) for p in P]
        for g in sorted(set(cl)):
            i = [k for k in range(len(f)) if cl[k] == g]
            out[g] = (len(i) // (6 if g[0] else 2), np.linalg.matrix_rank(A[np.ix_(i, i)], tol=1e-9) // (6 if g[0] else 2))
        print("tree masses,", t, "| (colour, |charge|): (Dirac fermions, massive)", {k: v for k, v in out.items() if k[1]})
    # with a pair of neutral doublets on, t = 1/2 each: tree mass of the other scalars = sum F t (the D part cancels); which ones with negative one-loop m2 receive none?
    print("scalars with negative one-loop m2 and no tree mass from a neutral Higgs pair")
    nh = [h for h in hd]
    for x in nh:
        for y in nh:
            if x < y and np.abs(w[x] + w[y]).max() < 1e-6 and F[x, y] < 1e-3:
                left = Counter()
                for k in range(len(w)):
                    if m2[k] < 0 and F[k, x] + F[k, y] < 1e-3 and k not in (x, y):
                        left["colour" if not col[k] else "no colour", round(abs(float(w[k] @ q)), 3), int(a[k]), round(float(m2[k]), 1)] += 1
                neg = (m2 < 0) & ~(col & em)
                print("  pair", (int(x), int(y)), round(float(m2[x] + m2[y]) / 2, 1), "| charged or coloured with m2 < 0:", int(neg.sum()), "still without tree mass:", dict(left))
