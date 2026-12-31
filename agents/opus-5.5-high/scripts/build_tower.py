# ruff: noqa: E501, E741
"""build-tower: which steps of the mass ladder vanish, and the general term for repeated values.

Right turn (1/6, 1/6, 1/3) at the E6 point.  The right state of a field is one of a short list:
  U1 U2 U3      sector 0, H along plane 1, 2, 3
  Aj            sector 1, class j of E6*/E6
  Bj            sector 2, single;   Dj   sector 2, pair of copies (joined by a root of degree 0)
  C+ C-         sector 3
"""

import itertools
import sys
from collections import Counter, defaultdict

import build_ladder as bl
import m30_engine as eng
import numpy as np

S6, W6, RHO = eng.e6_right()
ZERO = [r for r in eng.short(S6, np.zeros(6), 2.01) if r @ r > 1 and abs(r @ RHO / 6 - round(r @ RHO / 6)) < 1e-6]


def cplus():
    """The two right states of sector 3; C+ is the one of the three-field term A0 B0 C+."""
    q3 = [q for q in eng.right(3, 0, .5 + 1e-7) if abs(q @ q - .5) < 1e-6]
    q1 = [q for q in eng.right(1, 0, .5 + 1e-7) if abs(q @ q - .5) < 1e-6]
    q2 = [q for q in eng.right(2, 0, 2 / 3 + 1e-7) if abs(q @ q - 2 / 3) < 1e-6]
    good = [q for q in q3 if any(np.abs(q + a + b).max() < 1e-6 for a in q1 for b in q2)]
    assert len(q3) == 2 and len(good) == 1 and len(q1) == 1
    return good[0]


def types(s):
    """Name of the right state of every field."""
    plus, seen = cplus(), defaultdict(set)
    for i in range(len(s.P)):
        seen[int(s.k[i])].add(bl.key(s.q[i]))
    inv, memo = np.linalg.inv(S6), {}
    for i in range(len(s.P)):
        k, q, h = int(s.k[i]), s.q[i], s.H[i]
        t = k, bl.key(q), bl.key(h)
        if t in memo:
            continue
        if k == 0:
            memo[t] = f"U{1 + int(np.argmax(h))}"
        elif k == 3:
            memo[t] = "C+" if np.abs(q - plus).max() < 1e-6 else "C-"
        else:
            x = q - k * RHO / 6
            j = next(n for n in range(3) if np.abs((x - W6[n]) @ inv - np.round((x - W6[n]) @ inv)).max() < 1e-5)
            pair = any(bl.key(q + r) in seen[k] for r in ZERO)
            memo[t] = ("A" if k == 1 else "D" if pair else "B") + str(j)
    return [memo[int(s.k[i]), bl.key(s.q[i]), bl.key(s.H[i])] for i in range(len(s.P))]


def rule(ts, G=None):
    """'' if the term may exist, otherwise the first reason why it is zero.

    ts: right states of its fields; G: their left products P_i.P_j (optional, only for the last reason)."""
    c = Counter(t[0] for t in ts)
    n = Counter(ts)
    if sum(int(t[1]) for t in ts if t[0] in "ABD") % 3:
        return "class"
    d = c["D"] + n["U1"] + n["U2"]
    if d % 2:
        return "odd number of doublets"
    if d == 0 and n["C+"] % 3 != 1:
        return "no doublet, C+ not 1 mod 3"
    if d == 2 and n["C+"] % 3:
        return "two doublets, C+ not 0 mod 3"
    if d == 2 and 2 in (n["U1"], n["U2"]):
        return "two doublets of the same plane"
    if G is not None:
        for a, b in itertools.combinations(range(len(ts)), 2):
            if ts[a] == ts[b] and ts[a][0] in "ABC" and round(G[a, b]) % 2 and all(abs(G[a, x] - G[b, x]) < 1e-6 for x in range(len(ts)) if x not in (a, b)):
                return "two equal fields, odd product"
    return ""


def group():
    """The symmetry behind the rule: elements of the Weyl group of E6 that commute with the turn."""
    c = eng.short(S6, np.zeros(6), 2.01)
    R = c[(c * c).sum(1) > 1]
    refl = [np.eye(6) - np.outer(r, r) for r in S6]
    w = np.eye(6)
    for m in refl:
        w = w @ m
    w = w @ w                                                            # square of a Coxeter element: angles 1/6, 1/6, 1/3
    # centraliser: images of the simple roots, by a search that keeps x w^n . y w^n for all n (short: 6 steps)
    P = [np.linalg.matrix_power(w, n) for n in range(6)]
    sim = S6
    gram = [[sim[i] @ P[n] @ sim[j] for n in range(6)] for i in range(6) for j in range(6)]
    gram = np.array(gram).reshape(6, 6, 6)
    out = []

    def go(im):
        k = len(im)
        if k == 6:
            g = np.linalg.solve(sim, np.array(im))
            if np.abs(g @ w - w @ g).max() < 1e-6:
                out.append(g)
            return
        for r in R:
            if all(np.abs([r @ P[n] @ im[j] - gram[k, j, n] for n in range(6)]).max() < 1e-6 and np.abs([im[j] @ P[n] @ r - gram[j, k, n] for n in range(6)]).max() < 1e-6 for j in range(k)) and np.abs([r @ P[n] @ r - gram[k, k, n] for n in range(6)]).max() < 1e-6:
                go([*im, r])
    go([])
    val, vec = np.linalg.eig(w.T)
    e = np.exp(2j * np.pi / 6)
    V = vec[:, np.abs(val - e) < 1e-6]
    V, _ = np.linalg.qr(V)
    u = vec[:, np.abs(val - e.conjugate() ** 2) < 1e-6]
    u, _ = np.linalg.qr(u)
    M = [(V.conj().T @ g.T @ V, (u.conj().T @ g.T @ u)[0, 0]) for g in out]
    ph = lambda z: round(float(np.angle(z) / 2 / np.pi) % 1, 4) % 1        # noqa: E731
    print("elements that commute with the turn:", len(out), "; plane 3 phases", dict(Counter(ph(z) for _, z in M)), "; determinant on planes 1, 2", dict(Counter(ph(np.linalg.det(m)) for m, _ in M)))
    print("  (determinant, phase of plane 3):", dict(Counter((ph(np.linalg.det(m)), ph(z)) for m, z in M)))
    one = [m for m, _ in M if abs(np.linalg.det(m) - 1) < 1e-6]
    od = Counter(next(n for n in range(1, 13) if np.abs(np.linalg.matrix_power(m, n) - np.eye(2)).max() < 1e-6) for m in one)
    print("  part with determinant 1:", len(one), "elements, orders", dict(sorted(od.items())), "(binary tetrahedral group: 1, 1, 8, 6, 8 of orders 1, 2, 3, 4, 6)")
    print("  sum of |trace|^2 / order:", round(sum(abs(np.trace(m)) ** 2 for m, _ in M) / len(M), 6), "(one: planes 1 and 2 cannot be separated)")


def test(names="S1,S2,S4", kinds="ude"):
    """Rule against the exact numbers, every quark and lepton term of four and five fields; copies of one field are joined."""
    tot = Counter()
    for nm in names.split(","):
        s = bl.load(nm)
        F, ty = bl.Five(s, 0).prepare(), types(s)
        G = s.P @ s.P.T
        cl = [(bl.key(s.P[i]), bl.key(s.H[i]), ty[i]) for i in range(len(s.P))]
        assert all(rule([ty[i] for i in t]) == "" for t in s.triples)
        for w in kinds:
            r, c, h, _ = s.yukawa(w)
            sets = bl.find(s, r, c, h, bl.neutrals(s))
            val, _ = bl.values(F, sets)
            for n in (4, 5):
                C, why, wrong, best = Counter(), Counter(), Counter(), defaultdict(float)
                for f in sets[n]:
                    k = tuple(cl[i] for i in f)
                    best[k] = max(best[k], abs(val[n].get(f, 0)))
                for f in sets[n]:
                    x, y = rule([ty[i] for i in f], G[np.ix_(f, f)]), best[tuple(cl[i] for i in f)] > 1e-5
                    C["allowed" if not x else "zero by rule", "not zero" if y else "zero"] += 1
                    if x:
                        why[x] += 1
                    if (not x) != y:
                        wrong[" ".join(ty[i] for i in f)] += 1
                tot.update({(n, *k): v for k, v in C.items()})
                print(nm, w, n, "fields:", {" / ".join(k): v for k, v in C.items()}, "| reasons", dict(why), "| rule wrong:", dict(wrong))
    print("total", dict(tot))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
