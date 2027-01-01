# ruff: noqa: E501, E731, E741, N803, N806
"""build-stopfall: the one-loop potential along a neutral D = F = 0 direction of a string without superpartners, from its massless states (report build-stopfall.md)

Needs build_onetest12.py and its relations on the path (branches build-nosusytop and build-excess) and the list local/onetest/twelve_strings.txt

line NAME IDS [SIZES] [MASS] : tree masses kappa g^2 phi^2 of every state that the fields IDS of string NAME give mass to, traces, and V(phi); MASS = exact mean mass^2 at the origin in g^2 M_s^2
    NAME = T70:0 (the 115), K:NUM (order six), N24 (list of build-freeweak)
neutral NAME : its steepest neutral group by the rule
"""
import ast
import collections
import contextlib
import io
import sys

import numpy as np
from scipy.sparse.csgraph import connected_components

PI, C = np.pi, collections.Counter
U = 1 / (48 * PI**2)

# tau2 points of the fundamental domain, tau1 integrated
_y, _w = np.polynomial.legendre.leggauss(60)
_a = np.sqrt(3) / 2
_t = (_y + 1) / 2 * np.arccos(_a)                                          # tau2 = cos t near 1: smooth width
Y = np.r_[np.cos(_t), 1 / ((_y + 1) / 2)]
W = np.r_[_w / 2 * np.arccos(_a) * np.sin(_t) * (1 - 2 * np.sin(_t)), _w / 2 * Y[60:]**2]


def J(x, n=3):
    """integral over F of tau2^-n exp(-x tau2); n = 3: energy, n = 2: push"""
    x = np.atleast_1d(np.asarray(x, float))
    return (np.exp(-x[:, None] * Y) * Y**-n) @ W


def load(name):
    sys.path.append("local/onetest/other")
    if name[0] == "N":                                                       # other lattice: build_onetest12 first (it puts E8 + E8 + E6), then back
        import build_freeweak as FW
        import build_onetest12 as T12
        FW.rule12()
        import build_vac24 as V24
        FW.rule12()
        s, o = V24.load(int(name[1:]))[:2]
        if o is not None:
            FW.relabel(s, o)
        return s, T12.Rule12(s), 12
    if name[0] == "T":                                                       # list of the 115
        import build_noswap as N
        import build_onetest12 as T12
        s = N.string(name[1:])
        return s, T12.Rule12(s), 12
    import build_choose as H
    s = H.string(*name.split(":"))
    return s, H.Rule(s), 6


def neutral(name, most="60"):
    """steepest neutral group of a string of order twelve, by the rule"""
    import build_onetest12 as T12
    from build_whofirst import steepest
    s, Q, _ = load(name)
    m, _ = T12.O.rule_masses(s, Q)
    V_ = T12.O.Small(s, Q, m, 12)
    g = Q.conj[V_.F]
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    b, cut = steepest(V_, bad, V_.mu, V_.neutral, None, most=int(most))
    print(name, "neutral group", round(float(b[0]), 4), "cut" if cut else "", ",".join(str(int(g[i])) for i in b[1]), ",".join(str(round(float(y), 4)) for y in b[2]), flush=True)


def spectrum(s, Q, n, ids, x, rng=None):
    """{'+': (kappa, real bosons), '-': (kappa, real fermions), 'odd': ...} ; kappa = mass^2 / g^2 phi^2, phi^2 = sum |phi_a|^2"""
    one = n * np.r_[np.zeros(6, int), 1, 1, 1]
    sg = lambda: 1. if rng is None else rng.choice([-1., 1.])
    key = lambda w, r: tuple(w.tolist()) + tuple(r.tolist())
    f = np.sqrt(np.array(x) / sum(x))
    # fermions of the string: a pair of left-handed ones whose labels add up to a field (or its opposite) gets mass g |phi|
    pf, rf, sf = s.out["f"]
    wf = np.round(72 * pf).astype(int)
    at = collections.defaultdict(list)
    for i in range(len(wf)):
        at[key(wf[i], rf[i])].append(i)
    A = np.zeros((len(wf), len(wf)))
    for a, fa in zip(ids, f, strict=True):
        for g in (a, Q.conj[a]):
            for i in range(len(wf)):
                for j in at.get(key(Q.w[g] - wf[i], Q.r[g] - rf[i]), ()):
                    if i < j:
                        A[i, j] = A[j, i] = A[i, j] + sg() * fa
    boxes = C()
    e = np.linalg.eigvalsh(A @ A)
    _, comp = connected_components(np.abs(A) > 1e-9)
    for c in set(comp):
        v = np.flatnonzero(comp == c)
        if len(v) > 1:
            for k in np.linalg.eigvalsh((A @ A)[np.ix_(v, v)]):
                boxes[round(float(k), 3), tuple(sorted(set(int(b) for b in sf[v][:, 0] % 2)))] += 2
    out = {"-": e}
    # supermultiplets whose bosons survive: chiral ones (ordinary scalars of hand +), roots, and the 22 Cartan directions
    R = np.round(72 * s.roots).astype(int)
    ch = np.flatnonzero(Q.hand == 6)
    n1, n2 = len(ch), len(R)
    pos, rt = {int(j): i for i, j in enumerate(ch)}, {tuple(r.tolist()): i for i, r in enumerate(R)}
    u, sv, vt = np.linalg.svd(np.vstack([s.roots, Q.p]), full_matrices=False)
    H = vt[sv > 1e-8]                                                       # left directions in use
    B = np.zeros((n1 + n2 + len(H),) * 2)
    for a, fa in zip(ids, f, strict=True):
        g = a if Q.hand[a] == 6 else Q.conj[a]
        for i in ch:
            j = Q.at.get(key(-Q.w[g] - Q.w[i], one - Q.r[g] - Q.r[i]))      # W = phi_g chi_i chi_j
            if j is not None and j in pos and pos[int(i)] <= pos[j]:
                B[pos[int(i)], pos[j]] = B[pos[j], pos[int(i)]] = B[pos[int(i)], pos[j]] + sg() * fa
            d = tuple((Q.w[g] - Q.w[i]).tolist())
            if d in rt and (Q.r[g] == Q.r[i]).all():                        # force partner
                k = n1 + rt[d]
                B[pos[int(i)], k] = B[k, pos[int(i)]] = B[k, pos[int(i)]] + sg() * fa
        k = n1 + n2 + np.arange(len(H))
        B[pos[int(g)], k] += H @ Q.p[g] * fa
        B[k, pos[int(g)]] = B[pos[int(g)], k]
    out["+"] = np.linalg.eigvalsh(B @ B)
    z = [j for j in np.flatnonzero(Q.hand == 0) if j < Q.conj[j]]
    out["odd"] = np.array([Q.contact(j, ids) @ f**2 for j in z]) if z else np.zeros(0)
    out["zid"], out["boxes"] = z, boxes
    return out


def rule(Q, ids, x):
    x = np.array(x) / sum(x)
    with contextlib.redirect_stdout(io.StringIO()):
        return sum(y * Q.mass(a)[0] for a, y in zip(ids, x, strict=True))


def table(L):
    """kappa, real degrees of freedom with sign"""
    k = np.r_[L["+"], L["-"], L["odd"]]
    n = np.r_[2 * np.ones(len(L["+"])), -2 * np.ones(len(L["-"])), 2 * np.ones(len(L["odd"]))]
    b = np.abs(k) > 1e-7
    return k[b], n[b]


def V(k, n, t, extra=0.):
    """V / M_s^4 at t = g^2 phi^2 / M_s^2, minus V(0), from the light states; a state with kappa < 0 keeps its push at the origin; extra = exact minus rule, in units g^2 M_s^2"""
    x = PI * k * t
    return -(n * np.where(x >= 0, J(np.maximum(x, 0)) - J(0.), -x * J(0., 2))).sum() / (32 * PI**4) + extra * t


def report(name, k, n, rl, ex, odd=(), m0=None):
    s1, s2 = (n * k).sum(), (n * k**2).sum()
    print(name, "| STr kappa", round(s1, 3), "-> mean mass^2 by traces", round(U * s1 / 2, 4), "by the rule", round(rl, 4), "exact", ex, "| STr kappa^2", round(s2, 3), "| bosons", round((n * k**2)[n > 0].sum(), 2), "fermions", round((n * k**2)[n < 0].sum(), 2))
    c = collections.defaultdict(lambda: [0, 0])
    for a, b in zip(k, n, strict=True):
        c[round(float(a), 2)][int(b < 0)] += abs(int(b))
    print("    kappa: [real bosons, real fermions]", dict(sorted((a, tuple(b)) for a, b in c.items())))
    T = np.r_[np.arange(.0025, .1, .0025), np.arange(.1, 3., .02)]
    for what, e in (("rule", 0.), ("with the exact mass at the origin", 0. if ex is None else ex - rl)):
        v = np.array([V(k, n, t, e) for t in T])
        i = int(v.argmin())
        print("   ", what, "| V/M_s^4 at t = g^2 phi^2 = .02 .05 .1 .2 .4 .8 1.6:", [float(f"{V(k, n, t, e):.3g}") for t in (.02, .05, .1, .2, .4, .8, 1.6)], "| lowest at t", round(float(T[i]), 4) if 0 < i < len(T) - 1 else "edge" if i else "origin")


def even(P):
    """sizes with charge zero, the smallest as large as possible"""
    from scipy.optimize import linprog
    k = len(P)
    r = linprog(np.r_[np.zeros(k), -1], A_ub=np.c_[-np.eye(k), np.ones(k)], b_ub=np.zeros(k), A_eq=np.r_[np.c_[P.T, np.zeros(P.shape[1])], [np.r_[np.ones(k), 0]]], b_eq=np.r_[np.zeros(P.shape[1]), 1.], bounds=[(0, None)] * (k + 1))
    assert r.status == 0, "no sizes with charge zero"
    return r.x[:k]


def line(name, ids, sizes="", mass="", *_):
    s, Q, n = load(name)
    ids = [int(i) for i in ids.split(",")]
    x = even(Q.p[ids]) if not sizes or sizes == "-" else np.array(ast.literal_eval(f"[{sizes}]"), float)
    print(name, "fields", [(i, int(Q.sec[i][0])) for i in ids], "sum p x", round(float(np.abs(x @ Q.p[ids]).max()), 9), "products among them", int(Q.N[np.ix_(ids, ids)].sum()), "rank", np.linalg.matrix_rank(Q.p[ids]), "sizes", np.round(x / x.sum(), 4).tolist(), "| fermions by box", dict(sorted(C(s.out["f"][2][:, 0].tolist()).items())), "scalars", dict(sorted(C(Q.sec[:, 0].tolist()).items())), flush=True)
    L = spectrum(s, Q, n, ids, x)
    k, m = table(L)
    report(name, k, m, rule(Q, ids, x), float(mass) if mass else None)
    for seed in (1, 2):
        M = spectrum(s, Q, n, ids, x, np.random.default_rng(seed))
        a, b = table(M)
        print("    signs of the couplings at random: STr kappa^2", round(float((b * a**2).sum()), 3), "STr kappa^3", round(float((b * a**3).sum()), 3), "against", round(float((m * k**3).sum()), 3))
    o = L["odd"]
    print("    odd scalars, kappa: complex ones", dict(sorted(C(np.round(o, 3).tolist()).items())))
    print("    fermions by parity of their box", dict(sorted(L["boxes"].items())), flush=True)


def vac(name, ids):
    """a direction in the numbering of build_vac24.Str -> the numbering used here"""
    s, Q, _ = load(name)
    import build_nolock as B
    b = B.Place(s, s.sel)
    up = np.flatnonzero(b.br[:, 6:].sum(1) == 12)
    at = {tuple(np.round(72 * p).astype(int).tolist()) + tuple(r.tolist()): i for i, (p, r) in enumerate(zip(Q.p, Q.r, strict=True))}
    k = [at[tuple(np.round(72 * b.b[up[int(i)]]).astype(int).tolist()) + tuple(b.br[up[int(i)]].tolist())] for i in ids.split(",")]
    line(name, ",".join(map(str, k)))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
