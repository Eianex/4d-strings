# ruff: noqa: E501, E731, E741, N803, N806
r"""build-m73: the two heavy up quarks of M73, N(D4^6) - A2, V = (17,0,65,98,41,1), k_Y = 5/3 (report build-m73.md)

copies SOL       : the right states of the third-of-a-turn sector: which triples close (copies A, B of the pair, C the lone one), left class by left class
rule221 SOL      : all first-order triples by sector and number of copies
ups SOL          : every reading with an up mass at first order: copies of Q, u, H and singular values of the matrix
exact SOL [n]    : M73 (M72 too): exact coefficients of Q u H and of Q u H (U)^3 with the rule of build-rule6, frame by frame of the copies
"""
import collections
import itertools
import math
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")
C = collections.Counter
M73, M72 = ((17, 0, 65, 98, 41, 1), 5 / 3, (0, 3, 0)), ((17, 0, 78, 54, 95, 1), 13 / 6, (1, 4, 0))
key = lambda v: tuple(np.round(np.atleast_1d(v) * 720).astype(int).tolist())


def load(path, which):
    import sixth_lattices_tests as T
    r = next(r for r in T.read(path) if r["V"] == which[0] and abs(r["kY"] - which[1]) < 1e-3 and (r["xu"], r["xd"], r["xe"]) == which[2] and r["up"])
    return T.model("d4", r)


def name(M, i):
    """(sector, number of right copies with the same left charges, right state)"""
    same = [j for j in range(len(M.P)) if M.K[j] == M.K[i] and np.abs(M.P[j] - M.P[i]).max() < 1e-6 and np.abs(M.h[j] - M.h[i]).max() < 1e-6]
    return int(M.K[i]), len(same), key(M.k[i])


def copies(path):
    M = load(path, M73)
    I = np.flatnonzero(M.K == 2)
    st = {}
    for i in I:
        st.setdefault(key(M.P[i]), set()).add(key(M.k[i]))
    sets = C(tuple(sorted(s)) for s in st.values())
    print("sets of right states carried by one left charge, and how many left charges:")
    lab = {}
    for n, (s, m) in enumerate(sorted(sets.items(), key=lambda t: (-len(t[0]), t[0]))):
        print("  ", n, len(s), "copies,", m, "charges")
        for j, x in enumerate(s):
            lab[x] = (n, "ABC"[j] if len(s) == 2 else "C")
    print("right states", len(lab))
    T = C()
    for t in itertools.combinations_with_replacement(sorted(lab), 3):
        if not np.abs(np.sum(t, 0)).any():
            T["".join(sorted("2" if lab[x][1] != "C" else "1" for x in t))] += 1
            print("   closes:", [lab[x] for x in t])
    print("copies of the three fields in the triples that close:", dict(T))


def rule221(path):
    """every first-order triple of M73 and M72, all fields: sectors and number of copies of each field (copies = same left charges, same sector; planes 1 and 2 count as copies)"""
    from sixth_susy_engine import cubics
    for nm, w in (("M73", M73), ("M72", M72)):
        M = load(path, w)
        grp = collections.defaultdict(list)
        for i in range(len(M.P)):
            grp[int(M.K[i]), key(M.P[i])].append(i)
        size = {i: len(g) for g in grp.values() for i in g}
        gid = {i: n for n, g in enumerate(grp.values()) for i in g}
        T = cubics(M.ch)
        fam = C(tuple(sorted(gid[i] for i in t)) for t in T)
        out = C()
        for t in {tuple(sorted(gid[i] for i in t)): t for t in T}.values():
            f = tuple(sorted((int(M.K[i]), size[i]) for i in t))
            out[f, fam[tuple(sorted(gid[i] for i in t))]] += 1
        print(nm, "copies of one left charge by sector:", {k: dict(C(len(g) for (s, _), g in grp.items() if s == k)) for k in range(4)})
        for (f, n), m in sorted(out.items()):
            print("   (sector, copies)", f, "terms per charge triple", n, "| charge triples", m)


def ups(path):
    import sixth_lattices_tests as T
    for r in T.read(path):
        if not r["up"]:
            continue
        M = T.model("d4", r)
        a = M.at
        t = M.cubic(a["Q+"], a["u"], a["Hu-"])
        by = {}
        for i, j, h in t:
            by.setdefault(int(h), np.zeros((len(a["Q+"]), len(a["u"]))))[i, j] = 1
        sv = {h: np.linalg.svd(m)[1][:3].round(3).tolist() for h, m in by.items()}
        print(r["V"], round(r["kY"], 3), "extra Q u", r["Qb"], r["xu"], "| copies of Q, u, H:", sorted({tuple(name(M, a[k][x])[:2] for k, x in zip(("Q+", "u", "Hu-"), q, strict=True)) for q in t}), "| singular values by Higgs", sv, flush=True)


def string(M, I):
    """fields I of M in the form that m30_quartic and build_rule6 use: right momenta in the frame of m30_engine"""
    import m30_engine as eng
    from build_rule6 import String
    from m30_quartic import Quartic
    from sixth_susy_engine import ST
    S = np.array([k for k in E6(ST) if abs(k @ ST.x * 6 - 1) < 1e-6])
    assert len(S) == 6
    G, G0 = S @ S.T, eng.S6 @ eng.S6.T
    p = next(p for p in itertools.permutations(range(6)) if np.abs(G[np.ix_(p, p)] - G0).max() < 1e-6)
    q = M.k[I] @ S[list(p)].T @ np.linalg.inv(G0) @ eng.S6
    assert np.abs((q**2).sum(1) - (M.k[I]**2).sum(1)).max() < 1e-6
    # left momenta in 22 orthonormal numbers
    B = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)[2][:22]

    class S_:
        P, H, gauge = M.P[I] @ B.T, M.h[I], M.g @ B.T
    S_.q = q
    return [String(Quartic(S_, seed), M.K[I], "x") for seed in (0, 1)]


def E6(ST):
    R = [k for k in ST.Lx.near(np.zeros(8), 2.) if abs(k @ k - 2) < 1e-6]
    assert len(R) == 72, len(R)
    return R


def exact(path, most="3"):
    from build_rule6 import rule
    for nm, w in (("M73", M73), ("M72", M72)):
        M = load(path, w)
        a = M.at
        N = [int(i) for i in a["N"] if M.K[i] == 0]
        I = [*map(int, a["Q+"]), *map(int, a["u"]), *map(int, a["Hu-"]), *N]
        at = {i: n for n, i in enumerate(I)}
        for seed, s in enumerate(string(M, I)):
            print(nm, "frame of the copies", seed)
            for h in a["Hu-"]:
                m = np.array([[rule(s, (at[i], at[j], at[h]))["nu"] if M.K[i] == M.K[j] == M.K[h] == 2 else 0 for j in a["u"]] for i in a["Q+"]])
                if np.abs(m).max() > 1e-9:
                    print("  Higgs", int(h), "matrix (g)", np.round(m, 6).tolist(), "singular values", np.linalg.svd(m)[1].round(6).tolist())
                    for n in range(1, int(most) + 1):
                        for t in itertools.combinations_with_replacement(N, n):
                            if np.abs(M.P[list(t)].sum(0)).max() > 1e-6:
                                continue
                            c = np.array([[rule(s, (at[i], at[j], at[h], *[at[x] for x in t]))["nu"] / math.prod(math.factorial(v) for v in C(t).values()) if M.K[i] == M.K[j] == 2 else 0 for j in a["u"]] for i in a["Q+"]])
                            if np.abs(c).max() > 1e-9:
                                print("     with", t, "planes", [int(M.h[x].argmax()) + 1 for x in t], np.round(c, 3).tolist())


if __name__ == "__main__":
    print("==", *sys.argv[1:2])
    dict(copies=copies, rule221=rule221, ups=ups, exact=exact)[sys.argv[1]](*sys.argv[2:])
