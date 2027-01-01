# ruff: noqa: B023, E501, E731, E741, N803, N806
"""build-onehalf: parity of the division and hand of the Higgs in the masses (report build-onehalf.md)

Needs build_noright.py and the programs that it needs.
hand K:NUM ...   : first-order products by half of the fermions and hand of the Higgs; every ordinary H_u with a top: what its conjugate gives to downs and leptons
orders K:NUM ... : orders of all pairs and Higgs products, by halves
families K:NUM WHICH CLOCK : the 3 x 3 matrices of the light families in powers of y and x (WHICH = all or neg; STEP in the environment = log y / log x)
neutral K:NUM ...: neutral scalars of the division: multiplets, one-loop mass^2 by the sign rule, whether they also carry our charges in other members, pairs of each kind that they join
"""
import collections
import os
import sys

import numpy as np
from build_noright import where

C = collections.Counter


def setup(nm):
    import build_topgap as T
    s, p = where(nm)
    H8 = np.vstack([r for _, r, w in s.G if w == 2])
    bl = np.abs(p.f @ H8.T).max(1) < 1e-6
    F = {q: [i for i in v if bl[i]] for q, v in p.F.items()}
    hu, hd = (np.flatnonzero((p.lb == 2 * w).all(1)) for w in (T.UP, T.DOWN))
    r = next(r for r in s.roots if (np.round(2 * p.g * r @ p.S.T).astype(int) == (0, 0, -2, 4)).all())
    return s, p, H8, F, hu, hd, r, s.out["f"][2][:, 2], p.br[:, 6:].sum(1) // 6


def hand(*names):
    for nm in names:
        s, p, H8, F, hu, hd, r, sf, h = setup(nm)
        T = {"up": p.terms(F["Q"], F["u"], hu), "down": p.terms(F["Q"], F["d"], hd), "lepton": p.terms(F["L"], F["e"], hd)}
        print(nm, {q: dict(C((f"halves {sf[i]}{sf[j]}", f"hand {int(h[l]):+d}") for i, j, l in t)) for q, t in T.items()})
        rows = C()
        for a in sorted({l for i, j, l in T["up"] if h[l]}):
            own = next(b for b in hd if np.abs(p.b[a] + p.b[b] + r).max() < 1e-6 and (p.br[a] == -p.br[b]).all())
            rows["top in half", str(sorted({int(sf[i]) for i, _, l in T["up"] if l == a})), "H_u*: downs in", str(sorted(int(sf[i]) for i, _, l in T["down"] if l == own)), "leptons in", str(sorted(int(sf[i]) for i, _, l in T["lepton"] if l == own))] += 1
        for q, v in rows.items():
            print("   ", v, *q, flush=True)


STEP = float(os.environ.get("STEP", "2.9137"))                                    # one y costs as much as STEP powers of x (2.9137: x = 0.3, y = 0.03)


def read(c):
    """cost -> powers of y and x"""
    if c < -50:
        return "?"
    if c > 50:
        return "0"
    a = next(a for a in (*range(20), *range(-1, -9, -1)) if abs((c - a * STEP) - round(c - a * STEP)) < 1e-6)
    b = round(c - a * STEP)
    return ("y" + (str(a) if a != 1 else "") if a else "") + ("x" + (str(b) if b != 1 else "") if b else "") or "1"


def light(A, B, MA, MB, Y):
    """three light fields on each side and the order of every entry between them.  MA: A x mirrors of A, MB: B x mirrors of B, Y: A x B with the Higgs (costs)"""
    from scipy.optimize import linear_sum_assignment as lsa

    def split(M):
        r, c = lsa(M.T)
        return sorted(c.tolist()), float(M.T[r, c].sum())
    ha, hb = split(MA)[0], split(MB)[0]
    la, lb = [i for i in range(len(MA)) if i not in ha], [j for j in range(len(MB)) if j not in hb]
    na, nb = MA.shape[1], MB.shape[1]

    def full(ra, rb):
        X = np.full((len(ra) + nb, len(rb) + na), 1e3)
        X[:len(ra), :len(rb)] = Y[np.ix_(ra, rb)]
        X[:len(ra), len(rb):] = MA[ra]
        X[len(ra):, :len(rb)] = MB[rb].T
        r, c = lsa(X)
        return X[r, c].sum()
    zero = full(ha, hb)
    return la, lb, np.array([[full([*ha, i], [*hb, j]) - zero for j in lb] for i in la]), zero


def families(nm, which="all", clock="30"):
    """orders of the 3 x 3 matrices of the light families, in y (one neutral division scalar) and x (ordinary neutrals)"""
    X = prepare(nm, float(clock))
    s, p, F, hu, hd, r, sf, h, table, dark, neg = X
    dv = dark if which == "all" else dark[neg]
    cost = lambda A, B, H: np.array([[v[1] + (STEP if v[0] == "y" else 0) if v[1] < 9 else 1e3 for v in row] for row in [[table([i], [j], H, dv)[i, j] for j in B] for i in A]])
    M = {q: cost(F[q], F["~" + q], None) if F["~" + q] else np.zeros((len(F[q]), 0)) for q in "QudLe"}
    seen = {}
    for a in sorted({l for i, j, l in p.terms(F["Q"], F["u"], hu) if h[l]}):
        own = next(b for b in hd if np.abs(p.b[a] + p.b[b] + r).max() < 1e-6 and (p.br[a] == -p.br[b]).all())
        out = []
        for q, A, B, H in (("up", "Q", "u", a), ("down", "Q", "d", own), ("lepton", "L", "e", own)):
            la, lb, e, z = light(F[A], F[B], M[A], M[B], cost(F[A], F[B], H))
            out.append(f"      {q}: rows {A} halves {[int(sf[F[A][i]]) for i in la]}, columns {B} halves {[int(sf[F[B][j]]) for j in lb]}: " + " / ".join(" ".join(read(c) for c in row) for row in e) + ("" if z < 900 else "  (a mirror stays light)"))
        seen.setdefault(tuple(out), []).append(int(a))
    for k, v in seen.items():
        print("  ", which, "division neutrals | H_u", v)
        print("\n".join(k), flush=True)


def prepare(nm, clock=30.):
    """largest D = F = 0 set, neutral division scalars without our charges, and the table of orders"""
    import build_topgap as T
    from build_choose import Rule
    from build_loop20_forces import Hol
    from scipy.sparse.csgraph import connected_components
    s, p, H8, F, hu, hd, r, sf, h = setup(nm)
    x = T.Ladder(s, p)
    x.r = r
    on = T.vacuum(x, clock, must=0)
    vis = s.roots[np.abs(s.roots @ H8.T).max(1) < 1e-6]
    keep = vis[np.abs(vis @ p.b[on].T).max(1) < 1e-6]
    Q = Rule(s)
    ch = np.round(2 * Q.p @ p.S.T).astype(int)
    comp = connected_components(Q.root)[1]
    dark = np.flatnonzero((ch == 0).all(1) & (np.abs(Q.p @ H8.T).max(1) < 1e-6) & (Q.hand == 0))
    dark = np.array([i for i in dark if not ch[comp == comp[i]].any()])
    m = {c: Q.mass(np.flatnonzero(comp == c)[0])[0] for c in {comp[i] for i in dark}}
    neg = np.array([m[comp[i]] < 0 for i in dark])
    print(nm, "| on", len(on), "| roots left: ours", int((np.round(2 * keep @ p.S.T) != 0).any(1).sum()), "(8 = ours alone), hidden", int((np.round(2 * keep @ p.S.T) == 0).all(1).sum()), "| division neutrals without our charges", len(dark), "with negative mass^2", int(neg.sum()))
    O = Hol(p.b[on], p.br[on], 4)
    w = np.random.default_rng(5).integers(1, 2**50, 33, dtype=np.int64)
    hs = lambda P: np.round(72 * np.atleast_2d(P)).astype(np.int64) @ w
    o1 = np.unique(np.r_[hs(p.b[on]), -hs(p.b[on])])
    o2 = np.unique(o1[:, None] + o1[None])

    def cross(P, dv):
        """least number of ordinary neutrals next to one of the division"""
        k = (-hs(P)[:, None] - hs(p.b[dv])[None]).ravel()
        return 0 if (k == 0).any() else 1 if np.isin(k, o1).any() else 2 if np.isin(k, o2).any() else 9

    def table(A, B, H, dv):
        """H None: pair of mirrors; else the field that plays the Higgs (its own hand)"""
        t = {}
        for i in A:
            for j in B:
                u, q = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
                if sf[i] != sf[j]:
                    t[i, j] = ("y", cross(u if H is None else u + p.b[H], dv))
                    continue
                k = q[6:].sum()
                if H is None:
                    v = O.least(-u, -q) if k == -6 else O.least(u, q) if k == 6 else 9
                else:
                    g = -np.sign(k)
                    v = O.after(-g * (u + p.b[H]), -g * (q + p.br[H]), 1) if p.br[H, 6:].sum() == 6 * g else 9
                t[i, j] = ("1", int(v))
        return t
    return s, p, F, hu, hd, r, sf, h, table, dark, neg


def orders(*names):
    """orders of the masses for every ordinary H_u with a top.  Same half: products of the mother string with the fields of the largest D = F = 0 set (right labels asked).  Different halves: one neutral scalar of the division without our charges in its multiplet, and ordinary neutrals of the set as themselves or conjugates (left charges only)"""
    for nm in names:
        s, p, F, hu, hd, r, sf, h, table, dark, neg = prepare(nm)
        show = lambda t: dict(sorted(C((f"{sf[i]}{sf[j]}", "x^" + str(v[1]) if v[1] < 9 else "none") for (i, j), v in t.items()).items()))
        for what, dv in (("all division neutrals", dark), ("only the negative ones", dark[neg])):
            if not len(dv):
                continue
            print("  with", what, "(halves, order): number of entries; entries 01 and 10 carry one y")
            for q in "QudLe":
                print("     pairs", q, show(table(F[q], F["~" + q], None, dv)))
            seen = C()
            for a in sorted({l for i, j, l in p.terms(F["Q"], F["u"], hu) if h[l]}):
                own = next(b for b in hd if np.abs(p.b[a] + p.b[b] + r).max() < 1e-6 and (p.br[a] == -p.br[b]).all())
                seen[tuple((q, str(show(t))) for q, t in (("up", table(F["Q"], F["u"], a, dv)), ("down", table(F["Q"], F["d"], own, dv)), ("lepton", table(F["L"], F["e"], own, dv))))] += 1
            for k, v in seen.items():
                print("    ", v, "H_u:", *[f"\n        {q} {z}" for q, z in k], flush=True)


def neutral(*names):
    from build_choose import Rule
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        s, p, H8, F, hu, hd, r, sf, h = setup(nm)
        Q = Rule(s)                                                          # same order of the scalars as p.b, sign turned
        ch = np.round(2 * Q.p @ p.S.T).astype(int)
        ok = (ch == 0).all(1) & (np.abs(Q.p @ H8.T).max(1) < 1e-6) & (Q.hand == 0)
        comp, out = connected_components(Q.root)[1], C()
        m = {c: Q.mass(np.flatnonzero(comp == c)[0])[0] for c in {comp[i] for i in np.flatnonzero(ok)}}
        for c, v in m.items():
            x = ch[comp == c]
            k = "colour" if x[:, :2].any() else "weak" if x[:, 3].any() else "charge" if x[:, 2].any() else "nothing of ours"
            out["also in the multiplet: " + k, int(Q.sec[np.flatnonzero(comp == c)[0], 0]), round(float(v), 4) + 0., int((comp == c).sum())] += 1
        print(nm, "neutral division scalars", int(ok.sum()), "| (rest of the multiplet, turns, mass^2, size): multiplets, conjugates counted", sorted(out.items(), key=str))
        N = np.flatnonzero(ok)
        pure = np.array([not ch[comp == comp[i]].any() for i in N])
        for q in "QudLe":
            t = p.terms(F[q], F["~" + q], N)
            low = {i for i, e in zip(N, pure, strict=True) if e}
            print("    pairs", q, dict(C((f"{q} half {sf[i]}", f"mirror half {sf[j]}", "pure neutral" if l in low else "in a charged multiplet", round(float(m[comp[l]]), 4)) for i, j, l in t)), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
