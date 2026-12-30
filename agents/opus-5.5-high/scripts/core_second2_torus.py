# ruff: noqa: E501, E741
r"""CORE-68: the order-3 turn on the torus A2 + A2 + A2 has single copies: first-order up masses of the stored string A222-3_2_10 (report core-second2.md)

Right turn (1,1,1)/3, nothing of order 2 on the right.  The left lattice is the one that a left-only half shift makes from E8 x E8 x A2^3 (core_four_more.py).
A cubic term needs zero total left charge, zero total right momentum in the shift picture and total H-momentum (1,1,1).
Run: python FILE            the stored string
     python FILE I SECONDS   string I of the 20 with every half shift
"""
import itertools
import json
import subprocess
import sys
import time
from collections import Counter, defaultdict

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
import core_four as cf  # noqa: E402
import core_short as cs  # noqa: E402
from core_check import S8, components, spinors  # noqa: E402
from core_four_more import Two, orbits  # noqa: E402

D = json.loads(subprocess.run(["git", "show", "HEAD:agents/opus-5.5-high/data/core_four.json"], capture_output=True, text=True, check=True).stdout)["one more left shift"]["A222-3_2_10"]
fix = lambda x: np.round(np.array(x) * 12) / 12                      # noqa: E731


def study(T, case, m, cache, say):
    """Readings with three families and colour and weak force in different factors: copies and ranks at first order."""
    roots, chir = T.spectrum(cache, True)
    name = " x ".join(components(roots))
    say and print("forces", " x ".join(components(roots)), "rank", np.linalg.matrix_rank(roots))
    # right states of the left-handed fields: power k -> (class, phase) -> [(shift momentum, H-momentum of the fermion)]
    M, R = 24 * case.n, {}
    for k in range(case.n):
        R[k] = defaultdict(list)
        y, yn, yc = case.D.near(k * case.u, 1.0)
        for r in spinors(k * case.v):
            if r[0] > 0:
                continue
            for i in np.where(abs(yn + r @ r - 1) < 1e-6)[0]:
                R[k][yc[i], round(M * (y[i] @ case.u + r @ case.v)) % M].append((y[i], r))
    F = []                                                                 # fields: left charge, power, right momentum, H-momentum
    for k in range(case.n):
        for l in range(m):
            for p, c, f in T.vectors(k, l, 2, {c for c, _ in R[k]}, cache):
                q = np.round(M * f).astype(int) % M
                for (cc, qq), st in R[k].items():
                    if cc == c:
                        F += [(x, k, y, r) for x in p[q == qq] for y, r in st]
    say and print("left-handed fields by power", dict(sorted(Counter(k for _, k, _, _ in F).items())), "of", sum(int(v[0]) for v in chir.values()))
    P = np.array([x for x, _, _, _ in F])
    K = np.array([k for _, k, _, _ in F])
    A = np.array([np.r_[y, r] for _, _, y, r in F])
    key = lambda x: tuple(np.round(x, 4) + 0.)                              # noqa: E731
    num = Counter(map(key, P))
    say and print("copies of one left charge, by power", {k: sorted(Counter(num[key(p)] for p in P[K == k]).items()) for k in sorted(set(K))})
    isroot = {key(x) for x in roots}
    neutral_gaugino = np.array([key(p) in isroot for p in P])
    P, K, A = P[~neutral_gaugino], K[~neutral_gaugino], A[~neutral_gaugino]


    def flat(*i):
        """Right side of a cubic term: shift momentum zero, H-momentum equal in the three planes."""
        r = A[list(i)].sum(0)
        return abs(r[:-4]).max() < 1e-4 and abs(r[-3:] - r[-3]).max() < 1e-4


    at, terms, by = defaultdict(list), Counter(), Counter()                 # control: every cubic term of the string
    for i, p in enumerate(P):
        at[key(p)].append(i)
    for i in range(0, len(P) if say else 0, 7):
        for j in range(len(P)):
            for n in at.get(key(-P[i] - P[j]), ()):
                k3 = tuple(sorted(int(K[z]) for z in (i, j, n)))
                terms[k3] += 1
                by[k3] += flat(i, j, n)
    say and print("cubic terms from one field in seven: charges add to zero", dict(terms), "right side too", dict(by))
    net = {p: a - b for p, (a, b) in chir.items() if a != b}
    N, nn = np.array(list(net)), np.array(list(net.values()))
    L4 = T.pure4(cache)
    tot = Counter()
    for a, b, c, f3, f2, same in cf.pairs(roots):
        if same:
            continue
        W = L4[(abs(L4 @ a - 1) < 1e-6) & (abs(L4 @ b) < 1e-6) & (abs(L4 @ c - 1) < 1e-6)]
        fam, good = cf.read(N, nn, W, a, b, c) if len(W) else (np.zeros(0), np.zeros(0, bool))
        for w, f in zip(W[good & (abs(fam) == 3)], fam[good & (abs(fam) == 3)], strict=True):
            s = int(np.sign(f))                                            # read() counts anti-triplets (0,1) as Q; s = -1: all charges reversed
            Y = w - (2 * a + b) / 3 - c / 2
            x = np.c_[np.round(P @ np.array([a, b, c]).T).astype(int), np.round(6 * P @ Y).astype(int)]
            want = {"Q": ((0, 1, 1), 1), "Qb": ((1, 0, 1), -1), "u": ((1, 0, 0), -4), "ub": ((0, 1, 0), 4), "H": ((0, 0, 1), 3), "d": ((1, 0, 0), 2), "db": ((0, 1, 0), -2), "L": ((0, 0, 1), -3)}
            if s < 0:
                want = {n: ((z[1], z[0], z[2]), -y) for n, (z, y) in want.items()}
            I = {n: np.where((x[:, :3] == z).all(1) & (x[:, 3] == y))[0] for n, (z, y) in want.items()}
            if len(I["Q"]) - len(I["Qb"]) != 3 or len(I["u"]) - len(I["ub"]) != 3:
                continue
            low = (a + b, c)                                               # highest weights of 3bar or 3, doublet and its partner: lower u and H
            ranks = []
            for right, higgs in (("u", "H"), ("d", "L")):
                t = np.zeros((len(I["Q"]), len(I[right]), len(I[higgs])), int)
                for i, q in enumerate(I["Q"]):
                    for j, u in enumerate(I[right]):
                        for n, h in enumerate(I[higgs]):
                            z = P[q] + P[u] - low[0] + P[h] - low[1]
                            t[i, j, n] = abs(z).max() < 1e-4 and flat(q, u, h)
                ranks.append(tuple(sorted(Counter(int(np.linalg.matrix_rank(t[:, :, n] * np.random.default_rng(3).normal(size=t.shape[:2]))) for n in range(t.shape[2])).items())))
            dist = len({key(P[q]) for q in I["Q"]})
            r = (f3, f2, len(I["Q"]), len(I["Qb"]), dist, len(I["u"]), len(I["ub"]), len(I["H"]), len(I["d"]), len(I["L"]), *ranks)
            tot[r] += 1
    return name, tot


def show(tot, only=None):
    for r, n in sorted(tot.items(), key=lambda z: -z[1]):
        f, r = r[:2], r[2:]
        print("  ", n, "readings, colour in", f[0], "weak in", f[1], ": Q", r[0], "mirror Q", r[1], "different charges among Q", r[2], "u", r[3], "mirror u", r[4], "Hu", r[5], "d", r[6], "L or Hd", r[7], "| rank of the first-order matrix: number of single Higgs fields; up", dict(r[8]), "down", dict(r[9]), flush=True)


def stored():
    case, m, row = cf.Case(D["case"]), D["m"], D["rows"][-1]
    V = (cs.element(D["base"][0])[0], cs.element(D["base"][1])[0], fix(D["base"][2]))
    cache = {}
    T = Two(case, V, tuple(fix(x) for x in row["h"]), m, row["t"])
    assert T.ok()
    show(study(T, case, m, cache, True)[1])


def scan(i, limit):
    """String number i of the list A222-3 with every left-only shift of order two, one string per content; stops after limit seconds."""
    case, t0, done, S = cf.Case("A222-3"), time.time(), set(), Counter()
    s1, s2, V3, _ = list(case.strings())[i]
    V, cache = (cs.element(s1)[0], cs.element(s2)[0], V3), {}
    O = [orbits(S8, V[0], 2), orbits(S8, V[1], 2), orbits(case.S, V[2], 2)]
    print("base", s1, s2, "classes of the half shift", [len(x) for x in O], flush=True)
    for h in itertools.product(*O):
        if not any(x.any() for x in h):
            continue
        if time.time() - t0 > limit:
            S["cut by time"] = 1
            break
        T = Two(case, V, h, 2, 0)
        if not T.ok():
            continue
        roots, net = T.spectrum(cache)
        S["strings"] += 1
        if not net or not len(roots):
            continue
        sig = (tuple(components(roots)), sum(map(abs, net.values())), len(net))
        if sig in done:
            continue
        done.add(sig)
        S["contents"] += 1
        name, tot = study(T, case, 2, cache, False)
        if tot:
            S["with three families"] += 1
            up = {q for r in tot for q, _ in r[10]}
            S["first-order up ranks " + str(sorted(up))] += 1
            print(name, "h", [np.round(x, 3).tolist() for x in h], flush=True)
            show(tot)
        if len(cache) > 600:
            cache.clear()
    print("end", dict(S), round(time.time() - t0), "s")


if __name__ == "__main__":
    stored() if not ARGS else scan(int(ARGS[0]), float(ARGS[1]))
