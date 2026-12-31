"""core-exists: do stored strings without supersymmetry meet the conditions of the law at ONE point?

Reads the stored list data/core_m50.json only (no new strings).  For each reading whose coloured
fermions Q, u, d all lie in the sectors 0 and 3 it rebuilds the massless spectrum and asks:
  mirror    is there a left antiquark doublet (it feels the W) at the free point?
  line      an exact flat line: scalars of sector 0 with one right-moving state and charges
            a1 + a2 + a3 = 0 (|a|^2 = 2, a_i.a_j = -1), no colour, no electric charge, equal sizes.
            A = v (E1 + E2 + E3) commutes with its conjugate: no tree-level potential, for any v.
            Lines with mutually orthogonal charges can be on together.
  massive   coloured left-handed states with p.a != 0 for some line that is on (mass ~ v).
Usage: python core_exists.py [list|bound|one [section] [row]]      (about 10 s, one process)
"""
import itertools
import json
import os
import sys
from collections import Counter

import core_m50 as M
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data", "core_m50.json")
TOL = 1e-6


def study(r, em=True):
    # em=False: the lines may carry electric charge (upper bound for every choice of it)
    A = np.array(r["A"])
    As = [A / 3] if A.ndim == 2 else list(A / 3)
    vec, fer, sca = M.split(M.spectrum(As))
    c1, c2, t, y = [np.array(x) / 6 for x in r["best"]["frame"]]
    sign = M.families(fer, c1, c2, t, y)[1]
    q = (0, 1) if sign == 1 else (1, 0)
    three = {(1, 0), (-1, 1), (0, -1)} if q == (1, 0) else {(0, 1), (1, -1), (-1, 0)}

    def lab(p):
        return tuple(round(float(p @ z)) for z in (c1, c2, t, 6 * y))

    col = [(k, p, m, lab(p)) for k, _, p, m in fer if any(lab(p)[:2])]
    P, L = np.array([c[1] for c in col]), [c[3] for c in col]
    m = np.array([int(c[2]) for c in col])
    quark = np.array([z[:2] in three for z in L])
    dbl = np.array([abs(z[2]) == 1 for z in L])
    planes = {}
    for k, rr, p, _ in sca:
        neutral = not any(lab(p)[:2]) and (not em or abs(p @ t / 2 + p @ y) < TOL)
        if k == 0 and max(rr) < 0.5 and neutral:
            planes.setdefault(tuple(np.round(rr, 3)), []).append(p)
    lines = []
    for S in planes.values():
        for a in itertools.combinations(S, 3):
            a = np.array(a)
            if np.abs(a.sum(0)).max() < TOL and not any(same(a, b) for b in lines):
                lines.append(a)
    odd = [z for z in L if max(map(abs, z[:2])) > 1 or z[:2] in ((1, 1), (-1, -1))]
    return dict(fer=fer, y=y, t=t, P=P, L=L, m=m, quark=quark, dbl=dbl, lines=lines, odd=odd)


def same(a, b):
    return {tuple(np.round(x, 3)) for x in a} == {tuple(np.round(x, 3)) for x in b}


def best(s):
    """Most coloured states made massive by lines that commute: (mass, chosen lines)."""
    hit = [(np.abs(s["P"] @ a.T) > TOL).any(1) for a in s["lines"]]
    out = [(0, [], np.zeros(len(s["P"]), bool))]

    def go(cur, h, j0):
        n = int(s["m"][h].sum())
        if n > out[0][0]:
            out[0] = (n, cur, h)
        for j in range(j0, len(hit)):
            if all(np.abs(s["lines"][j] @ s["lines"][i].T).max() < TOL for i in cur):
                go(cur + [j], h | hit[j], j + 1)

    go([], out[0][2], 0)
    return out[0]


def rows():
    data = json.load(open(DATA))
    for sec in ("one line", "two lines"):
        for i, r in enumerate(data[sec]):
            if {int(k) for q in "Qud" for k in r["best"]["fields"][q]} <= {0, 3}:
                yield sec, i, r


def kinds(s, keep):
    """Triplets (weights / 3) by (weak doublet?, 6Y, quark?) among the chosen states."""
    out = Counter()
    for z, q, m, x in zip(s["L"], s["quark"], s["m"], keep, strict=True):
        if x:
            out[abs(z[2]), z[3], bool(q)] += int(m)
    return {k: v // 3 for k, v in sorted(out.items())}


def listing():
    data = json.load(open(DATA))
    Q = [r["best"]["fields"]["Q"].values() for sec in ("one line", "two lines") for r in data[sec]]
    clean = sum([sum(v[0] for v in q), sum(v[1] for v in q)] == [3, 0] for q in Q)
    print("stored readings:", len(Q), "; 3 quark doublets and no mirror doublet:", clean)
    T, ex = Counter(), {}
    for sec, i, r in rows():
        s = study(r)
        n, _, h = best(s)
        good, mir = (int(s["m"][s["dbl"] & z].sum()) // 6 for z in (s["quark"], ~s["quark"]))
        b = int(s["m"][s["quark"]].sum() - s["m"][~s["quark"]].sum())
        left = kinds(s, ~h)
        dl = sum(v for k, v in left.items() if k[0])
        ky = round(6 * float(s["y"] @ s["y"]))
        k = (mir, good, b, len(s["odd"]), n, int(s["m"].sum()), dl, sum(left.values()) - dl, ky)
        k += (sec,)
        T[k] += 1
        ex.setdefault(k, []).append(i)
    print("readings with all of Q, u, d in sectors 0 and 3:", sum(T.values()))
    print("mirror doublets | Q | b | colour not 3, 3bar | massive/coloured | massless in doublets"
          " | massless singlets | 3 k_Y | list | readings | first rows")
    for k in sorted(T, key=lambda k: (k[0], k[4] / k[5], k)):
        print(*k[:4], f"{k[4]}/{k[5]}", *k[6:], T[k], ex[k][:4], sep=" | ")
    free = [k for k in T if k[0] == k[2] == k[3] == 0]
    print("no mirror doublet, b = 0, only 3 and 3bar:", sum(T[k] for k in free))
    print("... and every doublet quark massive on one line:", sum(T[k] for k in free if not k[6]))
    print("... and every coloured fermion massive:", sum(T[k] for k in free if k[4] == k[5]))


def bound():
    """No mirror doublet: is every coloured fermion massive if the lines may carry any charge?"""
    out = Counter()
    for sec, _, r in rows():
        s = study(r, em=False)
        if not s["m"][s["dbl"] & ~s["quark"]].sum():
            out[f"{best(s)[0]}/{int(s['m'].sum())} {sec}"] += 1
    print("no mirror doublet, lines with any electric charge, massive/coloured:")
    print(" ", sorted(out.items()))


def photon(s, r, cur):
    """Smallest e with the quark charges, blind to colour and to the lines, without loop mass."""
    c1, c2 = [np.array(x) / 6 for x in r["best"]["frame"][:2]]
    T = sum(m * p for *_, p, m in s["fer"])
    up = [p for p, z in zip(s["P"], s["L"], strict=True) if z[2] == 1]
    dn = [p for p, z in zip(s["P"], s["L"], strict=True) if z[2] == -1]
    zero = [*np.vstack([s["lines"][j] for j in cur]), c1, c2, T / 36]
    R = np.array([*zero, *up, *dn])
    rhs = np.r_[np.zeros(len(zero)), np.full(len(up), 2 / 3), np.full(len(dn), -1 / 3)]
    e = np.linalg.lstsq(R, rhs, rcond=None)[0]
    print("photon: error of the linear system", f"{np.abs(R @ e - rhs).max():.0e}", "; e.e =",
          round(float(e @ e), 4))
    q = Counter()
    for x, z, quark, m in zip(s["P"] @ e, s["L"], s["quark"], s["m"], strict=True):
        if not z[2]:
            q["quark" if quark else "antiquark", round(float(x), 4)] += int(m)
    print("  charges of the coloured singlets", {k: v // 3 for k, v in sorted(q.items())})
    net = Counter()
    for _, _, x, m in s["fer"]:
        net[round(float(x @ e), 3)] += int(m)
    print("  charges with more left than right states:", {k: v for k, v in net.items()
                                                          if v != net[-k] and k} or "none")
    return e


def weights():
    """All SO(8) weights (scalar, vector and both spinor classes) near the origin."""
    x = np.array(list(itertools.product(range(-3, 4), repeat=4)), float)
    return np.vstack([x, x + 0.5])


def one(sec="one line", i="26"):
    r = json.load(open(DATA))[sec][int(i)]
    s = study(r, em=False)
    print(sec, i, r["forces"], "; left Weyl fermions", int(sum(m for *_, m in s["fer"])))
    print("line 3A =", r["A"])
    a = r["tachyon_norm"]
    ell = (2**0.5 + (2 - 2 * (a - 1)) ** 0.5) / 2
    print("lowest left energy of the turned sectors", r["floor"] + 0.0,
          "; lightest wound scalar |P|^2 =", a)
    print("no tachyon from windings for any B when L^2 >", round(ell**2, 4), "(SU(3) point = 1)")
    low = min(((w + k * M.TW) ** 2).sum() for k in (1, 2, 4, 5) for w in weights()) / 2 - 1 / 6
    print("lowest right energy of the turned sectors, every class of weights:", round(low, 6) + 0)
    res, k, tr = M.anomaly(s["fer"])
    print("sums of three charges: not factorised", f"{res:.0e}", "; paid by the two-index field",
          round(k, 4), "; largest sum of one charge", round(tr, 3))
    print("colour other than 3, 3bar:", len(s["odd"]), "; triplets as (weak doublet, 6Y, quark?)")
    print("  all", kinds(s, np.ones(len(s["m"]), bool)))
    n, cur, h = best(s)
    cur = [j for j in cur if (np.abs(s["P"] @ s["lines"][j].T) > TOL).any()]
    print("flat lines", len(s["lines"]), "; on together", cur, "; coloured states massive", n,
          "of", int(s["m"].sum()), "; massless", kinds(s, ~h))
    for j in cur:
        x = s["lines"][j]
        print("  line", j, "Gram", (x @ x.T).round(3).tolist(), "weak",
              [round(float(p @ s["t"])) for p in x])
        print("    gives mass to", kinds(s, (np.abs(s["P"] @ x.T) > TOL).any(1)))
    photon(s, r, cur)


if __name__ == "__main__":
    a = sys.argv[1:] or ["list"]
    {"list": listing, "one": one, "bound": bound}[a[0]](*a[1:])
