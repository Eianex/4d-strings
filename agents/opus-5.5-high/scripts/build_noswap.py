# ruff: noqa: E501, E731, E741, N803, N806
"""build-noswap: the strings of order twelve where no power of the turn swaps colour with the weak force, and which field goes first in them (report build-noswap.md)

Needs build_exact73.py and what it needs; list as local/onetest/twelve_strings.txt
mirror            : every place of the list: factor of colour, factor of weak, force of the mother t^2 that holds both, mirror of t^7, lock, right-handed force
order NAME...     : by the counting rule: lowest neutral group N, lowest group X with charge; X - N
exact NAME GRID   : exact masses, one multiplet for each set of equal invariants
verdict NAME FILE : N, X and the verdict with the exact masses of FILE
"""
import ast
import collections
import contextlib
import io
import sys
import time

import build_exact73 as E
import build_onetest12 as T12
import numpy as np
from scipy.sparse.csgraph import connected_components

C = collections.Counter
T = T12.T


def places():
    return [r for r in open("local/onetest/twelve_strings.txt") if r[0] != "#"]


def holder(G, r):
    """factor that holds the root r"""
    return next(i for i, (_, x, _) in enumerate(G) if np.abs(r - r @ np.linalg.pinv(x) @ x).max() < 1e-6)


def string(name):
    """build_onetest12.string for any lock: factors of our block 1, those of the lock 2, the rest 3"""
    line = next(r for r in places() if r.startswith(name + " |"))
    V = np.array(ast.literal_eval(line.split("| V72 ")[1].strip())) / 72
    s = T12.W.Gen([V[:12], V[12:24], V[24:]], 12, T12.W.engine("twelve")).spectrum()
    s.sel = np.array(ast.literal_eval(line.split("| place36 ")[1].split(" | V72")[0])) / 36
    s.raw, own = list(s.G), T.where(s.sel[:1])
    lock = ast.literal_eval("[" + line.split("| lock [")[1].split("]")[0] + "]")
    on, left = lock[0][0] if lock else 0, C(lock[0][1].split("+")) if lock else C()
    s.G = []
    for a, r, w in s.raw:
        hit = w == on and left[a] > 0
        left[a] -= hit
        s.G.append((a, r, 1 if w == own else 2 if hit else 3))
    assert s.extra == 0
    return s


T12.string = string                                                      # the exact program reads the same string


def mirror():
    memo, tab, rows, weak_to = {}, C(), [], C()
    for line in places():
        name = line.split(" |")[0]
        V = np.array(ast.literal_eval(line.split("| V72 ")[1].strip())) / 72
        a, b, x, c = np.array(ast.literal_eval(line.split("| place36 ")[1].split(" | V72")[0])) / 36
        k = tuple(V)
        if k not in memo:
            memo[k] = T.Turn(vb=[V[:12], V[12:24], V[24:]]).G, T.Turn(vb=[2 * V[:12], 2 * V[12:24], 2 * V[24:]]).G
        G, M = memo[k]
        i, j, f = holder(G, a), holder(G, c), holder(M, x)
        assert f == holder(M, a) == holder(M, c)
        B = T.where(a[None]) - 1
        o = slice(T.OFF[B], T.OFF[B + 1])
        R = T.ROOT[B][:, o]
        (p, A), (q, D) = E.alcove(R, V[o]), E.alcove(R, 7 * V[o])
        same, hit = np.abs(p - q).max() < 1e-6, None
        if same:
            g = G[i][1][:, o] @ (D @ A.T)
            hit = next((n for n, (_, r, w) in enumerate(G) if w == B + 1 and np.abs(r[:, o] - r[:, o] @ np.linalg.pinv(g) @ g).max() < 1e-6), None)
        to = None
        if same:
            g = G[j][1][:, o] @ (D @ A.T)
            n = next((n for n, (_, r, w) in enumerate(G) if w == B + 1 and np.abs(r[:, o] - r[:, o] @ np.linalg.pinv(g) @ g).max() < 1e-6), None)
            to = "itself" if n == j else "colour" if n == i else "another " + G[n][0]
        weak_to[M[f][0], G[i][0], G[j][0], "V ~ 7V" if same else "V not 7V", to] += 1
        z = dict(name=name, colour=G[i][0], weak=G[j][0], mother=M[f][0], own_mirror=bool(same), swap=hit == j and i != j, colour_fixed=hit == i, lock="| lock yes" in line, right="no right-handed force no" in line, only="D = 0 leaves only SU(3)xSU(2) yes" in line, one="one heavy up quark per Higgs yes" in line)
        rows.append(z)
        tab[z["mother"], z["colour"], z["weak"], "V ~ 7V" if same else "V not 7V", "SWAP" if z["swap"] else "no swap"] += 1
    print("places", len(rows), "strings", len({r["name"].split(":")[0] for r in rows}))
    for k, v in sorted(tab.items()):
        print("   ", v, k)
    print("where the mirror sends the weak force:")
    for k, v in sorted(weak_to.items(), key=str):
        print("   ", v, k)
    print("without swap:", sum(not r["swap"] for r in rows), "places of", len({r["name"].split(":")[0] for r in rows if not r["swap"]}), "strings")
    for k, v in sorted(C((r["swap"], "lock" if r["lock"] else "no lock", "right-handed force" if r["right"] else "no right-handed force", "D=0 to SU(3)xSU(2)" if r["only"] else "-", "one heavy" if r["one"] else "-") for r in rows).items()):
        print("   ", v, ("swap" if k[0] else "no swap", *k[1:]))
    good = [r for r in rows if not r["swap"] and r["lock"] and not r["right"]]
    first = sorted((r for r in rows if not r["swap"]), key=lambda r: (r["right"], not r["lock"], not r["only"], not r["one"]))
    print("ORDER", " ".join(r["name"] for r in first))
    print("no swap, lock, no right-handed force:", [(r["name"], r["mother"], r["colour"], r["weak"], "one heavy" if r["one"] else "", "D=0" if r["only"] else "") for r in good])


def image(s):
    """the place (a, b, x, c) seen from the other side of the mirror t -> t^7; None if there is no mirror"""
    B = T.where(s.sel[:1]) - 1
    o = slice(T.OFF[B], T.OFF[B + 1])
    V, R = s.v, T.ROOT[B][:, o]
    for i in range(3):
        q = slice(T.OFF[i], T.OFF[i + 1])
        if np.abs(E.alcove(T.ROOT[i][:, q], V[q])[0] - E.alcove(T.ROOT[i][:, q], 7 * V[q])[0]).max() > 1e-6:
            return None
    (_, A), (_, D) = E.alcove(R, V[o]), E.alcove(R, 7 * V[o])
    out = np.zeros_like(s.sel)
    out[:, o] = s.sel[:, o] @ (D @ A.T)
    return out


def steepest(V, bad, mu, allow, needs=(), share=.2, most=80):
    """build_whofirst.steepest with at least SHARE in each set of NEEDS"""
    from scipy.optimize import linprog
    best, todo, seen = None, [np.flatnonzero(allow)], 0
    while todo and seen < most:
        a = todo.pop()
        seen += 1
        if not len(a):
            continue
        kw = dict(A_ub=-np.array([n[a] for n in needs], float), b_ub=[-share] * len(needs)) if len(needs) else {}
        r = linprog(mu[a], A_eq=np.vstack([V.P[a].T, np.ones(len(a))]), b_eq=np.r_[np.zeros(33), 1], method="highs", **kw)
        if r.x is None or (best is not None and r.fun >= best[0] - 1e-7):
            continue
        on = a[r.x > 1e-9]
        b = np.argwhere(bad[np.ix_(on, on)])
        if not len(b):
            best = r.fun, on, r.x[r.x > 1e-9]
            continue
        i, j = on[b[0]]
        todo += [a[a != j], a[a != i]]
    return best, bool(todo)


def charged(P, sel):
    """colour, weak, electric only"""
    a, b, x, c = sel
    col, weak = (np.abs(P @ np.array([a, b]).T) > 1e-6).any(1), np.abs(P @ c) > 1e-6
    y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
    return col, weak, ~col & ~weak & (np.abs(P @ y) > 1e-6)


def scene(s, Q, m, most=80):
    """N, X and their fields; with a mirror, a rival must be charged for both readings (the image of N is N with other names)"""
    V = T12.O.Small(s, Q, m, 12)
    g, ok = Q.conj[V.F], np.ones(len(V.F), bool)
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    col, weak, el = charged(V.P, s.sel)
    im = image(s)
    two = () if im is None else (np.any(charged(V.P, im), 0),)
    free, out = np.zeros_like(bad), {}
    tag = lambda i: ("colour " if col[i] else "") + ("weak " if weak[i] else "") + ("electric " if el[i] else "") + ("hidden " if V.hid[i] else "")
    for nm, al, needs, no in (("N", V.neutral & ~el, (), bad), ("N bound", V.neutral & ~el, (), free), ("any", ok, (), bad), ("X", ok, (col | weak | el, *two), bad), ("X no colour", ~col, (weak | el, *two), bad), ("X colour", ok, (col, *two), bad)):
        r, cut = steepest(V, no, V.mu, al, needs, most=most)
        out[nm] = None if r is None else (round(float(r[0]), 4), "cut" if cut else "", [f"{tag(i)}{g[i]}:{V.mu[i]:+.3f}:{w:.2f}" for i, w in zip(r[1], r[2], strict=True)])
    return out


def order(*names):
    for nm in names:
        t0 = time.time()
        s = string(nm)
        Q = T12.Rule12(s)
        m, comp = T12.O.rule_masses(s, Q)
        z = scene(s, Q, m, 30)
        v = {k: None if x is None else x[0] for k, x in z.items()}
        print(nm, "+".join(f"{a}@{w}" for a, _, w in s.raw), "| scalars", len(m), "multiplets", len(set(comp)) // 2, "| rule", v, "| X - N", None if None in (v["X"], v["N"]) else round(v["X"] - v["N"], 4), "| odd", sorted({round(float(m[i]), 3) for i in np.flatnonzero(Q.hand == 0)}), round(time.time() - t0), "s", flush=True)


def classes(Q):
    """multiplets with equal invariants: box, size, parts of the rule, trace, products"""
    _, comp = connected_components(Q.root)
    tr, out = Q.s.out["f"][0].sum(0), collections.defaultdict(list)
    for c in sorted(set(comp)):
        i = int(np.flatnonzero(comp == c)[0])
        if c <= comp[Q.conj[i]]:
            o, z = E.parts(Q, i)
            b = int(Q.sec[i][0])
            sg = np.sign(Q.hand[i]) or 1
            out[min(b, 12 - b), int((comp == c).sum()), round(o, 2), round(z, 2), round(float(sg * Q.p[i] @ tr), 2), int(Q.C[i]), int(Q.F[i]), int(Q.N[i].sum())].append(i)
    return list(out.values())


def exact(name, *grid):
    Q = T12.Rule12(string(name))
    L = classes(Q)
    print(name, "multiplets", sum(map(len, L)), "classes", len(L), "CLASSES", L, flush=True)
    E.exact(name, ",".join(str(v[0]) for v in L), *(grid or "6 12 5 3 8 6".split()))


def masses(name, Q, path):
    _, comp = connected_components(Q.root)
    rows = [r for r in open(path) if r.startswith(name + " ")]
    L = ast.literal_eval(next(r for r in rows if "CLASSES" in r).split("CLASSES ")[1])
    val = {int(r.split()[1]): float(r.split("| exact")[1].split()[0]) for r in rows if "| exact" in r}
    m = np.full(len(comp), np.nan)
    for v in L:
        for i in v:
            m[(comp == comp[i]) | (comp == comp[Q.conj[i]])] = val.get(v[0], np.nan)
    return m


def verdict(name, path, most="120"):
    s = string(name)
    Q = T12.Rule12(s)
    m = masses(name, Q, path)
    with contextlib.redirect_stdout(io.StringIO()):
        r, _ = T12.O.rule_masses(s, Q)
    assert not np.isnan(m).any(), "masses missing"
    z = scene(s, Q, m, int(most))
    N, X = (9. if z[k] is None else z[k][0] for k in "NX")
    what = "neutral first" if N < 0 and N < X - .003 else "undecided" if abs(X - N) <= .003 else "first: " + " + ".join(w for w in ("colour", "weak", "electric") if any(w in f for f in z["X"][2]))
    odd = m[Q.hand == 0]
    print(name, "VERDICT", what, "| exact - rule rms", round(float(np.sqrt(((m - r)**2).mean())), 4), "| odd scalars", len(odd), "from", round(float(odd.min()), 4) if len(odd) else None, "to", round(float(odd.max()), 4) if len(odd) else None)
    for k, v in z.items():
        print("   ", k, v, flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
