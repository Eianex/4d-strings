# ruff: noqa: E501, E741
r"""All size relations among the terms of W with Standard Model fields  (task mass-relation, step 3)

Fields: Q, u, d, L, e (three families), Hu, Hd: 17 charges.  Terms: Yu, Yd, Ye (9 each), (L Hu)^2 (6), mu, QQQL (21), uude (27), and the four that a matter parity forbids: udd (9), Q L d (27), L L e (9), L Hu (3).
A relation = integer combination of terms whose charges cancel: with sizes exp(-lambda) it is a product of sizes equal to 1 whatever lambda is, and no extra pair and no force enters.
1. rank of the charges and number of independent relations;
2. the short list TYPES generates EVERY relation with whole coefficients: elimination with pivots +1 or -1 only, so the lattice they span has no missing fractions;
3. what the two force relations add, in the same variables, and which part of the 17 charges stays free.
Run: python FILE OUT.json
"""
import itertools
import json
import sys

import numpy as np

F = [f"{a}{i}" for a in "QudLe" for i in "123"] + ["Hu", "Hd"]
AT = {f: i for i, f in enumerate(F)}


def term(*f):
    v = np.zeros(17, int)
    for x in f:
        v[AT[x]] += 1
    return v


def terms():
    T, I = {}, "123"
    for i, j in itertools.product(I, I):
        T["Yu", i, j] = term("Q" + i, "u" + j, "Hu")
        T["Yd", i, j] = term("Q" + i, "d" + j, "Hd")
        T["Ye", i, j] = term("L" + i, "e" + j, "Hd")
    for i, j in itertools.combinations_with_replacement(I, 2):
        T["LHLH", i, j] = term("L" + i, "L" + j, "Hu", "Hu")
    T["mu",] = term("Hu", "Hd")
    for q in itertools.combinations_with_replacement(I, 3):
        if len(set(q)) > 1:                                              # three equal Q vanish
            for l in I:
                T["QQQL", *q, l] = term(*("Q" + x for x in q), "L" + l)
    for (a, b), c, d in itertools.product(itertools.combinations(I, 2), I, I):
        T["uude", a, b, c, d] = term("u" + a, "u" + b, "d" + c, "e" + d)
    for a, (b, c) in itertools.product(I, itertools.combinations(I, 2)):
        T["udd", a, b, c] = term("u" + a, "d" + b, "d" + c)
    for i, j, k in itertools.product(I, I, I):
        T["QLd", i, j, k] = term("Q" + i, "L" + j, "d" + k)
    for (i, j), k in itertools.product(itertools.combinations(I, 2), I):
        T["LLe", i, j, k] = term("L" + i, "L" + j, "e" + k)
    for i in I:
        T["LH", i] = term("L" + i, "Hu")
    return T


def types(T):
    """{type: [relation as {term: power}]}, every member of the type."""
    I, out = "123", {}
    two = list(itertools.combinations(I, 2))
    out["1 same matrix, 2 x 2: Y_ij Y_kl = Y_il Y_kj"] = [{(n, i, j): 1, (n, k, l): 1, (n, i, l): -1, (n, k, j): -1} for n in ("Yu", "Yd", "Ye") for i, k in two for j, l in two]
    out["2 up and down share Q: Yu_ia Yd_jb = Yu_ja Yd_ib"] = [{("Yu", i, a): 1, ("Yd", j, b): 1, ("Yu", j, a): -1, ("Yd", i, b): -1} for i, j in two for a in I for b in I]
    s = lambda i, j: ("LHLH", *sorted((i, j)))                             # noqa: E731
    r = []
    for i, k in two:
        for j in I:
            for a in I:
                r.append({s(i, j): 1, ("Ye", k, a): 1, s(k, j): -1, ("Ye", i, a): -1})
    out["3 neutrinos and leptons share L: (LH)(LH)_ij Ye_ka = (LH)(LH)_kj Ye_ia"] = r
    r = []
    for q in (t for t in T if t[0] == "QQQL"):
        for u in (t for t in T if t[0] == "uude"):
            z = {q: 1, u: 1, ("mu",): 2}
            for t in (("Yu", q[1], u[1]), ("Yu", q[2], u[2]), ("Yd", q[3], u[3]), ("Ye", q[4], u[4])):
                z[t] = z.get(t, 0) - 1
            r.append(z)
    out["4 QQQL x uude x mu^2 = Yu Yu Yd Ye"] = r
    r = []
    for q in (t for t in T if t[0] == "QQQL"):
        for l in I:
            if l != q[4]:
                r.append({q: 1, ("Ye", l, "1"): 1, (*q[:4], l): -1, ("Ye", q[4], "1"): -1})
        for n in range(3):
            for m in I:
                p = tuple(sorted((*q[1:1 + n], m, *q[2 + n:4])))
                if m != q[1 + n] and len(set(p)) > 1:
                    r.append({q: 1, ("Yu", m, "1"): 1, ("QQQL", *p, q[4]): -1, ("Yu", q[1 + n], "1"): -1})
    out["5 families of QQQL follow the mass matrices"] = r
    out["6 (LH)_i (LH)_j = (LH LH)_ij"] = [{("LH", i): 1, ("LH", j): 1, s(i, j): -1} if i != j else {("LH", i): 2, s(i, j): -1} for i in I for j in I if i <= j]
    out["7 QLd x mu = Yd x LH"] = [{("QLd", i, j, k): 1, ("mu",): 1, ("Yd", i, k): -1, ("LH", j): -1} for i, j, k in itertools.product(I, I, I)]
    out["8 LLe x mu = Ye x LH"] = [{("LLe", i, j, k): 1, ("mu",): 1, ("Ye", i, k): -1, ("LH", j): -1} for i, j in two for k in I]
    r = []
    for q in (t for t in T if t[0] == "QQQL"):
        for u in (t for t in T if t[0] == "udd"):
            z = {q: 1, u: 1, ("mu",): 2}
            for t in (("Yu", q[1], u[1]), ("Yd", q[2], u[2]), ("Yd", q[3], u[3]), ("LH", q[4])):
                z[t] = z.get(t, 0) - 1
            r.append(z)
    out["9 udd x QQQL x mu^2 = Yu Yd Yd LH"] = r
    return out


def unit_rank(R):
    """Rank reached with pivots +-1 only (Python integers), and whether nothing is left."""
    R, n = [list(map(int, r)) for r in np.unique(R, axis=0)], 0
    while True:
        p = next(((i, j) for i, r in sorted(enumerate(R), key=lambda t: sum(map(abs, t[1]))) for j, v in enumerate(r) if abs(v) == 1), None)
        if p is None:
            return n, not any(any(r) for r in R)
        i, j = p
        a = R.pop(i)
        n += 1
        R = [[x - r[j] * a[j] * y for x, y in zip(r, a, strict=True)] if r[j] else r for r in R]
        R = [list(t) for t in {tuple(r) for r in R if any(r)}]


if __name__ == "__main__":
    T = terms()
    K, N = list(T), len(T)
    C = np.array([T[k] for k in K])
    ix, res = {k: i for i, k in enumerate(K)}, {}
    parity = [i for i, k in enumerate(K) if k[0] not in ("udd", "QLd", "LLe", "LH")]
    rows, used = [], []
    for nm, l in types(T).items():
        R = np.zeros((len(l), N), int)
        for i, z in enumerate(l):
            for k, v in z.items():
                R[i, ix[k]] += v
        assert not (R @ C).any(), nm
        rows.append(R)
        used.append(nm)
        n, whole = unit_rank(np.vstack(rows))
        res[nm] = {"members": len(l), "independent relations up to here": n, "only unit pivots": whole}
        print(nm, res[nm], flush=True)
    rk = int(np.linalg.matrix_rank(C))
    res["all"] = {"terms": N, "rank of the charges": rk, "independent relations": N - rk, "with a matter parity": [len(parity), int(np.linalg.matrix_rank(C[parity]))]}
    # measured or measurable at low energy: masses, both mixings, neutrino matrix, mu;  the only other direction is baryon number
    low = [i for i, k in enumerate(K) if k[0] in ("Yu", "Yd", "Ye", "LHLH", "mu")]
    one = lambda s: np.array([1 if f[0] in s and f[0] != "H" else 0 for f in F])   # noqa: E731
    Q, u, d, L, e = (one(c) for c in "QudLe")
    H = term("Hu") + term("Hd")
    k = 7 / 5
    B = 2 * one("Q") * 1. - 2 * u - 2 * d                                     # Q +1, u and d -1, times 2
    F1, F2 = 3 * Q + L + H - (2 * Q + u + d), 10 * Q / 3 + 8 * u / 3 + 2 * d / 3 + 2 * L + 2 * e + 2 * H - (1 + k) * (2 * Q + u + d)
    X = C[low]
    r0 = int(np.linalg.matrix_rank(X))
    null = np.linalg.svd(X)[2][r0:]
    res["low energy"] = {"rank of masses, mixings, neutrinos, mu": r0, "free directions": len(null), "baryon number is free there": bool(np.abs(X @ B).max() < 1e-9), "F1 along baryon number": float(F1 @ B), "F2 along baryon number": float(F2 @ B),
                         "F2 is a combination of the masses and mu": int(np.linalg.matrix_rank(np.vstack([X, F2]))) == r0, "F1 is not": int(np.linalg.matrix_rank(np.vstack([X, F1]))) == r0 + 1,
                         }
    # is the neutrino scale fixed by the rest?
    A = np.vstack([C[[ix[k] for k in K if k[0] in ("Yu", "Yd", "Ye")]], F1, F2])
    res["neutrino scale from masses, forces, without mu and proton"] = int(np.linalg.matrix_rank(np.vstack([A, T["LHLH", "3", "3"]])) - np.linalg.matrix_rank(A)) == 0
    A = np.vstack([A, T["mu",], C[[ix[k] for k in K if k[0] in ("QQQL", "uude")]]])
    res["neutrino scale from everything that keeps a matter parity"] = int(np.linalg.matrix_rank(np.vstack([A, T["LHLH", "3", "3"]])) - np.linalg.matrix_rank(A)) == 0
    for k_, v in list(res.items())[-3:]:
        print(k_, v)
    json.dump(res, open(sys.argv[1], "w"), indent=0)
