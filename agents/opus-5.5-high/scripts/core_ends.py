# ruff: noqa: E501, E741
r"""core-ends: which family of M56 lives where on the segment opened by the pair 289 + 297, and what its size does to the couplings  (report core-ends.md, R12620 to R12639)

place : every field along the segment or at one of its ends; the test 'each end field has exactly one twin'; our families charge by charge; the exact three-field terms by place
steps : the size factors, by hand formulas: spread fields, stretched string between the two ends
walk  : up masses of the 28-value point while the pair grows (drawn coefficients of core_check70.py, valid only up to X x 3)
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_ends.py place | steps | walk
"""
import itertools
import sys
from collections import Counter, defaultdict

import numpy as np

PAIR = (289, 297)
KIND = {(1, 0, 1, 1): "Q", (-1, 0, 0, -4): "u", (-1, 0, 0, 2): "d", (1, 0, 0, -2): "mirror d", (0, 0, 1, -3): "L or H_d", (0, 0, 1, 3): "H_u", (0, 0, 0, 6): "e"}


def place():
    from core_hidden56 import m56
    from sixth_shifts_right import FINE, ints
    M = m56()
    P, X, K = M.P, np.c_[M.k, M.h], np.round(M.K).astype(int) % 6
    q, r = np.round(P @ P[PAIR[0]], 4) + 0., np.round(X @ X[PAIR[0]], 4) + 0.
    end = np.abs(q) == .5
    key = [tuple(v) for v in np.round(72 * P).astype(int).tolist()]
    n = Counter(key)
    print("1. fields along the segment", int((~end).sum()), ", at the ends", int(end.sum()))
    print("   how many fields share all 22 left charges: ends", dict(Counter(n[k] for k, e in zip(key, end, strict=True) if e)), "| along", dict(Counter(n[k] for k, e in zip(key, end, strict=True) if not e)))
    print("2. charge under the turn of the open plane (right side), by |charge along p|:", dict(sorted(Counter(zip(np.abs(q).tolist(), r.tolist(), strict=True)).items())))
    Q = np.round(np.c_[P @ M.c.T, P @ M.w.T, 6 * P @ M.Y], 3)
    C = M.c @ M.c.T
    if C[0, 1] < 0:                                                        # simple roots: (1, 0) and (0, 1) are the highest components
        KIND.update({(0, 1, 0, -4): KIND.pop((-1, 0, 0, -4)), (0, 1, 0, 2): KIND.pop((-1, 0, 0, 2))})
    name = [KIND.get(tuple(v), "") for v in Q.tolist()]
    print("3. our charges, one component each: (field, class of the turn)")
    for k in KIND.values():
        at = [i for i in range(len(P)) if name[i] == k]
        print("  ", k, "| along", [(i, int(K[i])) for i in at if q[i] == 0], "| heavy with the pair", [(i, int(K[i])) for i in at if abs(q[i]) == 1], "| twins, one at each end", sorted({tuple(j for j in at if key[j] == key[i]) for i in at if end[i]}))
    where = defaultdict(list)
    for i, k in enumerate(key):
        where[k].append(i)
    T = [(i, j, k) for i, j in itertools.combinations(range(len(P)), 2) for k in where[tuple(-a - b for a, b in zip(key[i], key[j], strict=True))] if k > j and FINE.ok(ints(M.k[[i, j, k]].sum(0)), ints(M.h[[i, j, k]].sum(0)))]
    say = {(0, 0): "along", (0, 1): "force-like", (.5, .5): "end", (1, 0): "wound", (1, 1): "wound force-like", (2, 1): "pair"}
    print("4. the", len(T), "exact three-field terms by place:")
    for c, m in Counter(tuple(sorted(say[abs(q[i]), r[i]] for i in t)) for t in T).most_common():
        print("     ", m, "x", " . ".join(c))
    adj, colour, bad = defaultdict(list), {}, 0
    for t in T:
        e = [i for i in t if end[i]]
        if e:
            s = int(any(abs(q[i]) == 1 for i in t))
            adj[e[0]].append((e[1], s))
            adj[e[1]].append((e[0], s))
    twins = 0
    for s in np.flatnonzero(end):
        if s not in colour:
            colour[s], todo = 0, [s]
            seen = {s}
            while todo:
                a = todo.pop()
                for b, z in adj[a]:
                    if b not in colour:
                        colour[b] = colour[a] ^ z
                        seen.add(b)
                        todo.append(b)
                    bad += colour[b] != colour[a] ^ z
            twins += sum(len(set(where[key[i]]) & seen) > 1 for i in seen)
    print("   same end if the third field is spread, opposite ends if it is wound: contradictions", bad, "| twins joined by a chain of such terms", twins)
    print("5. three-field terms with only ordinary fields, one line per term with the upper Q or e:")
    for t in T:
        k = [name[i] for i in t]
        if "e" in k or "Q" in k:
            print("     ", " . ".join(f"{name[i] or 'partner'} {i} ({say[abs(q[i]), r[i]]})" for i in t))


def steps():
    print("fields at the ends of a term (always even) -> size factor with our forces fixed, L in units of the starting size")
    for n in (2, 4, 6):
        print("  ", n, "at the ends: L^", n // 2 - 1, "| L = 1, 2, 4, 100:", [L**(n // 2 - 1) for L in (1, 2, 4, 100)])
    # chiral half: G = -ln[(sqrt z - sqrt z')/(sqrt z + sqrt z')], so <end| e^{ipX}(1) |end> = 4^(-p^2/2)
    print("check at the symmetric size: 4^(-1/4) =", 4**-.25, "= 1/sqrt 2, the overlap of a spin 1/2 on two perpendicular axes:", 2**-.5)
    print("wound field between the two ends: 2^(-s^2), s = (G - 1/G)/2")
    for G in (1, 1.2, 1.5, 2, 3, 4, 5, 6):
        s = (G - 1 / G) / 2
        print("   G", G, "s^2", round(s * s, 3), "factor", float(f"{2**-(s * s):.2g}"))


def walk():
    import core_check70 as c
    U = c.Up()
    print("light H_u: weight of the spread one (100) and of the two at the ends (182, 183); up masses; charm / top; medians of 24 (8 draws x 3 tuned entries)")
    for t in (.25, .5, 1, 2, 3):
        w, bad, X = c.move(t, PAIR)
        o = []
        for sd, tune in itertools.product(range(8), ((212, 60), (292, 60), (17, 60))):
            h, m = U(w, sd, tune)
            s = np.linalg.svd(m)[1]
            o.append([abs(h[1])**2, abs(h[2])**2 + abs(h[3])**2, *s, s[1] / s[0]])
        o = np.array(o)
        print("   X of the pair x", t, f"| D, F {bad:.0e} | X of 110", round(X[110], 2), "|", np.round(np.median(o, 0), 3).tolist(), "| charm / top from", round(o[:, -1].min(), 2), "to", round(o[:, -1].max(), 2))


if __name__ == "__main__":
    globals()[sys.argv[1]]()
