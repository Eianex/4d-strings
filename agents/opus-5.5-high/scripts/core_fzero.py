# ruff: noqa: E501, E741
r"""CORE-59: why F = 0 keeps an extra force in M50 with four weak copies, and what F = 0 does to M57  (report core-fzero.md, R11860 to R11879)

  charges   M50, reading of core_diag.json: neutral even fields of the first E8, the five places they join, the charge K that needs the second copy of place y; K on the net families, anomalies of K, anomalous direction
  zero      a zero of D (whole group) and of dW with the coefficients 1 (equal fixed points), eps (different): how many forces stay, and which
  parent    the same equations in the supersymmetric string of thirds, odd fields allowed: an exact zero where K is broken (matrices, no string data)
  m57       M57: cubic terms among the 18 neutral fields; the 15 flat ones: zero of D and dW, forces left
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_fzero.py charges | zero | parent | m57
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np

DATA = "agents/opus-5.5-high/data/"
TOL = 1e-6


def six(x):
    return np.round(6 * np.asarray(x)).astype(int)


class Model:
    """neutral chiral scalars of a daughter of M50 (even under the sign), generators of the whole group on them, cubic W"""

    def __init__(s, As, col, weak, y):
        import core_diag as Q
        s.F, s.col, s.weak, s.y = Q.Fields(As), np.array(col), np.array(weak), np.array(y)
        s.chi = {}
        for q, mod in s.F.sca.items():
            r = np.array(q[1])
            if ((r + 3)**2).sum() == (r**2).sum():
                V = s.F.space(s.F.diag(s.col, s.weak, s.y, mod), mod)
                if len(V):
                    s.chi[q] = V
        s.keys = list(s.chi)
        off = np.cumsum([0] + [len(s.chi[q]) for q in s.keys])
        s.sl, s.dim = [slice(a, b) for a, b in itertools.pairwise(off)], off[-1]
        s.pos = [r for r in s.F.roots if next(c for c in r if abs(c) > TOL) > 0]
        s.full = [np.einsum("aij,kj->aik", s.comp(s.F.sca[q]), s.chi[q]) for q in s.keys]
        s.n = s.full[0].shape[0]
        G = np.zeros((s.n, s.dim, s.dim), complex)
        for q, t, A in zip(s.keys, s.sl, s.full, strict=True):
            G[:, t, t] = np.einsum("li,aik->alk", s.chi[q], A)
        s.G = G[np.abs(G).max((1, 2)) > 1e-9]

    def comp(s, mod):
        """generators of the compact group on a module: two per positive root, then sixteen commuting ones"""
        o = []
        for r in s.pos:
            e = s.F.E(r, mod)
            o += [e + e.T, 1j * (e - e.T)]
        return np.array(o + [np.diag(mod[1] @ h) for h in np.eye(16)], complex)

    def cubic(s, eps, lam=None):
        """W: 1 when the three fixed points agree in a plane, eps when all differ, 0 otherwise; one number per kind of term (lam: function of the kind, default 1).  Signs as in core_diag.Fields.mass"""
        F, W = s.F, np.zeros((s.dim,) * 3, complex)
        for i, j, l in itertools.combinations_with_replacement(range(len(s.keys)), 3):
            a, b, c = s.keys[i], s.keys[j], s.keys[l]
            if (a[0] + b[0] + c[0]) % 6 or any(x + z + w != -6 for x, z, w in zip(a[1][1:], b[1][1:], c[1][1:], strict=True)):
                continue
            f = [x[2] for x in (a, b, c) if x[2] is not None]
            if len(f) == 3 and any(sum(t) % 3 for t in zip(*f, strict=True)):
                continue
            z = np.prod([1. if f[0][t] == f[1][t] else eps for t in range(3)]) if len(f) == 3 else 1.
            (Ba, Pa, ca), (Bb, Pb, cb), (Bc, Pc, _) = F.sca[a], F.sca[b], F.sca[c]
            hit = np.abs(Pa[:, None, None] + Pb[None, :, None] + Pc[None, None]).max(3) < TOL
            if not hit.any():
                continue
            de = np.round((Bc + Ba + Bb) @ F.inv).astype(int)[None]
            T = F.eps(ca, cb) * np.exp(1j * np.pi * ((cb @ F.S16) @ Ba))[None] * F.eps((ca[:, None] + cb[None]).reshape(-1, 16), de).reshape(len(ca), len(cb))
            t = np.einsum("ab,abc,ia,jb,lc->ijl", T, hit.astype(float), s.chi[a], s.chi[b], s.chi[c]) * z * (lam((a, b, c)) if lam else 1.)
            if np.abs(t).max() < 1e-9:
                continue
            for p in itertools.permutations(range(3)):
                ix = [(i, j, l)[x] for x in p]
                W[s.sl[ix[0]], s.sl[ix[1]], s.sl[ix[2]]] = np.transpose(t, p)     # t is already symmetric when the three modules are one
        return W

    def weights(s, i):
        """6 x weight of a neutral field that is a single weight (or None)"""
        for q, t in zip(s.keys, s.sl, strict=True):
            if t.start <= i < t.stop:
                v = s.chi[q][i - t.start]
                k = np.flatnonzero(np.abs(v) > 1e-6)
                return q, (six(s.F.sca[q][1][k[0]]) if len(k) == 1 else None)

    def solve(s, W, v, on, size, steps=300, fix=()):
        """damped Newton steps for D = 0 (whole group) and dW = 0 on the fields `on`; every dW counts.  size: |v|^2 kept; fix: fields kept at their value"""
        k = np.array([i for i in on if i not in set(fix)])

        def ev(v):
            g = np.einsum("aij,j->ai", s.G, v)
            w = W @ v
            f = np.concatenate([(g @ v.conj()).real, (3 * w @ v).real, (3 * w @ v).imag, [(v @ v.conj()).real - size]])
            J = np.concatenate([2 * np.c_[g.real, g.imag][:, np.r_[k, k + s.dim]], np.c_[6 * w, 6j * w].real[:, np.r_[k, k + s.dim]], np.c_[6 * w, 6j * w].imag[:, np.r_[k, k + s.dim]], 2 * np.r_[v.real, v.imag][None][:, np.r_[k, k + s.dim]]])
            return f, J
        mu, (f, J) = 1., ev(v)
        for _ in range(steps):
            d = np.linalg.solve(J.T @ J + mu * np.eye(2 * len(k)), -J.T @ f)
            z = v.copy()
            z[k] += d[:len(k)] + 1j * d[len(k):]
            f2, J2 = ev(z)
            if f2 @ f2 < f @ f:
                v, f, J, mu = z, f2, J2, max(mu / 5, 1e-14)
            else:
                mu *= 4
            if f @ f < 1e-28 or mu > 1e9:
                break
        return v, float(f @ f)

    def left(s, v, cut=1e-9):
        """generators of the whole group that the values v leave unbroken, as rows over the generators of `comp`; next mass squared"""
        B = np.concatenate([A @ v[t] for A, t in zip(s.full, s.sl, strict=True)], 1)
        w, u = np.linalg.eigh((B @ B.conj().T).real)
        k = int((w < cut).sum())
        return u[:, :k].T, (w[k] if k < len(w) else None)

    def on_matter(s, K, sign):
        """charge K of the net copies of the known matter"""
        H, out = np.array([s.col[:, 0].sum(0), s.col[:, 1].sum(0), s.weak.sum(0), 6 * s.y]), {}
        for nm, a in {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}.items():
            a, c = np.array(a if sign == 1 else (a[1], a[0], a[2], -a[3])), Counter()
            for m in s.F.fer.values():
                lab = np.round(m[1] @ H.T).astype(int)
                for e in (1, -1):
                    for p in m[1][(lab == e * a).all(1)]:
                        c[round(float(e * p @ K), 3) + 0.] += e
            # weights with the labels of the highest state also occur inside larger multiplets of the four weak copies: the net number is right because those come in pairs
            out[nm] = {z: n for z, n in c.items() if n}
        return out


def m50():
    k = next(x for x in json.load(open(DATA + "core_diag.json")) if x["string"][0] == "M50")
    return Model([], k["colour"], k["weak"], np.array(k["6Y"]) / 6), k["sign"]


KVEC = np.r_[3, 1, 1, 1, 0, 0, 0, 0, np.zeros(8)]                               # the charge of the second copy of y, up to a multiple of Y


def charges():
    s, sign = m50()
    print("== charges: neutral even complex fields", s.dim, Counter("unturned" if q[2] is None else "turned" for q, t in zip(s.keys, s.sl, strict=True) for _ in range(t.start, t.stop)))
    q0 = next(q for q in s.keys if q[2] is None)
    U = [i for i in range(s.dim) if s.weights(i)[0] == q0 and s.weights(i)[1] is not None and np.abs(s.weights(i)[1][:8]).max() > 0]
    P = np.array([s.weights(i)[1][:8] for i in U])
    print("first E8, one plane, 6 x weight:")
    for i, p in enumerate(P):
        print("  ", i + 1, p.tolist(), "; K =", int(p @ KVEC[:8]) // 6)
    T = [s.weights(i) for i in range(s.dim)]
    T = np.unique([w for q, w in T if q[2] is not None], axis=0)
    print("turned fields, one fixed point, 6 x weight (first E8 | second E8), and K:")
    for t in T:
        print("  ", t[:8].tolist(), "|", t[8:].tolist(), round(float(t @ KVEC) / 6, 6) + 0.)
    tr = [t for t in itertools.combinations(range(len(P)), 3) if not P[list(t)].sum(0).any()]
    print("closed triples of the first E8:", [tuple(i + 1 for i in t) for t in tr])
    F, W = s.F, s.cubic(.3)
    un = [i for i in range(s.dim) if s.weights(i)[0][2] is None]
    z = np.abs(W[np.ix_(un, un, un)])
    print("sizes of the cubic terms of the unturned fields (1 and 1/sqrt 2 are group factors of one number)", sorted(set(np.round(z[z > 1e-9], 4).tolist())))
    from core_m50 import names
    on = np.concatenate([F.sca[q][1][np.abs(s.chi[q]).max(0) > TOL] for q in s.keys])
    on = on[np.abs(on @ KVEC) < TOL]
    stay = F.roots[np.abs(F.roots @ on.T).max(1) < TOL]
    print("fields with K = 0:", len(on), "states; roots that none of them feels:", names(stay), [six(r)[:8].tolist() for r in stay if np.abs(r[8:]).max() < TOL and r @ KVEC > TOL])
    print("K on the net families", s.on_matter(KVEC, sign))
    f = np.concatenate([m[1] for m in F.fer.values()])
    w = np.concatenate([np.full(len(m[1]), 1.) for m in F.fer.values()])
    an = w @ f
    print("fermions", len(f), "; anomalous direction (sum of the charges)", np.round(an, 6).tolist())
    c1, t1, y = s.col[:, 0].sum(0), s.weak.sum(0), s.y
    print("K: sum", round(float(an @ KVEC), 6) + 0., "; K^3", round(float(((f @ KVEC)**3).sum()), 6) + 0., "; K x colour^2", round(float((f @ KVEC) @ (f @ c1)**2), 6) + 0., "; K x weak^2", round(float((f @ KVEC) @ (f @ t1)**2), 6) + 0., "; K Y^2", round(float((f @ KVEC) @ (f @ y)**2), 6) + 0., "; K^2 Y", round(float((f @ KVEC)**2 @ (f @ y)), 6) + 0.)


def pattern(s, eps):
    """zero by hand.  Turned fields, three fixed points of the first plane: a = (0, 1, -1), b = (1, eps, eps) x one weight.  First E8: ONE loop, in the first plane only, with two directions of place x.  Second E8: one loop per plane, P_i and S_ii"""
    v, W6 = np.zeros(s.dim, complex), []
    for i in range(s.dim):
        q = next(q for q, t in zip(s.keys, s.sl, strict=True) if t.start <= i < t.stop)
        t = s.sl[s.keys.index(q)]
        W6.append((q, [six(p) for p in s.F.sca[q][1][np.abs(s.chi[q][i - t.start]) > 1e-6]]))
    on = []
    for i, (q, w) in enumerate(W6):
        if q[2] is None or q[2][1:] != (0, 0):
            continue
        t, w = q[2][0], w[0]
        on.append(i)
        if w[6] == w[14] == -3:
            v[i] = (0, 1, -1)[t] / 2                                           # total 1/2
        elif w[6] == w[14] == 0:
            v[i] = (1, eps, eps)[t] / (1 + 2 * eps**2)**.5                       # total 1
    c, z = (1 + 2**-.5)**.5, (1 - 2**-.5)**.5                                  # c^2 + z^2 = 2, c z = 1 / sqrt(2)
    first = {(0, 0, 0, 0, 0, -6, 0, 6): c, (-3, 3, 3, 3, 3, -3, 3, 3): z, (-3, 3, 3, 3, -3, 3, -3, -3): c, (0, 0, 0, 0, -6, 0, -6, 0): z, (3, -3, -3, -3, 3, 3, 3, -3): 2**.5}
    un = [i for i, (q, _) in enumerate(W6) if q[2] is None]
    planes = sorted({W6[i][0][1] for i in un})
    sing = {}                                                                  # S_ii: the single weights of the second E8
    for i in un:
        q, w = W6[i]
        if np.abs(w[0][:8]).max():
            v[i] = first.get(tuple(w[0][:8].tolist()), 0) if q[1] == planes[0] else 0
        elif len(w) == 1:
            sing.setdefault(tuple(w[0]), len(sing))
    root = np.array([3, -3, -3, -3, -3, -3, -3, 3])                             # second E8, SU(2) that the turned fields feel (6 x weight)
    for i in un:
        q, w = W6[i]
        if np.abs(w[0][:8]).max():
            continue
        for S, k in sing.items():
            if q[1] != planes[k]:
                continue
            if len(w) == 1 and tuple(w[0]) == S:
                v[i] = .5
            if len(w) == 2 and all(x @ root < 0 for x in 1 * np.array(w)[:, 8:]) and any(((x + S) @ (x + S)) == 72 and x @ np.array(S) == -36 for x in w):
                v[i] = .5
    return v, un, on


def pi_(x):
    return [round(float(z), 2) for z in x]


def zero():
    import core_audit as A
    s, sign = m50()
    for eps in (.3, .05):
        W = s.cubic(eps)
        for nm in ("by hand", "all fields moved at random by .1"):
            v, un, on = pattern(s, eps)
            if nm != "by hand":
                rng = np.random.default_rng(1)
                v = v + .1 * (rng.normal(size=s.dim) + 1j * rng.normal(size=s.dim))
            print("eps", eps, nm, "; fields on", int((np.abs(v) > 1e-9).sum()), "; dW", f"{np.abs(3 * (W @ v) @ v).max():.0e}", "; D", f"{np.abs(np.einsum('i,aij,j->a', v.conj(), s.G, v)).max():.0e}", end="")
            v, e = s.solve(W, v, range(s.dim), float((v @ v.conj()).real)) if nm != "by hand" else s.solve(W, v, un + on, float((v @ v.conj()).real))
            L, nxt = s.left(v)
            print("; after Newton, violation", f"{e:.0e}", "; forces left", len(L), "; next mass^2", f"{nxt:.1e}", "; sizes turned / first E8 / second", pi_((np.abs(v[i])**2).sum() for i in parts(s)))
            A.touch(s.F, L, s.comp, s.col[0], s.weak.sum(0), s.y, sign, len(s.pos))


def parts(s):
    a, b, c = [], [], []
    for q, t in zip(s.keys, s.sl, strict=True):
        for i in range(t.start, t.stop):
            w = s.F.sca[q][1][np.abs(s.chi[q][i - t.start]) > 1e-6]
            (a if q[2] is not None else b if np.abs(w[:, :8]).max() > TOL else c).append(i)
    return a, b, c


def parent():
    """first E8 of the supersymmetric string: SO(10) that commutes with colour and Y, 45 fields = 3 planes x [alpha (3), v (3, 4)] of SU(3) x SO(4); T = 3bar x 3bar' at the fixed points.  K = one generator of SO(4)"""
    print("== parent")
    e3 = np.zeros((3, 3, 3))
    for p in itertools.permutations(range(3)):
        e3[p] = np.linalg.det(np.eye(3)[list(p)])

    def cross(x, y):
        return np.einsum("ijk,abc,jb,kc->ia", e3, e3, x, y)
    sg = np.zeros((3, 3, 3), complex)
    sg[0, 0, 1] = sg[0, 1, 0] = 1
    sg[1, 0, 1], sg[1, 1, 0] = -1j, 1j
    sg[2, 0, 0], sg[2, 1, 1] = 1, -1
    v = np.zeros((4, 3, 3), complex)                                            # SO(4) label, plane, colour a of SU(3)
    v[:3] = sg * np.exp(2j * np.pi * np.arange(3) / 6)[:, None, None]
    al = np.diag([1.5**.5] * 2 + [0]).astype(complex)
    print("  dW:", max(np.abs(cross(al, x)).max() for x in v), np.abs(sum(cross(x, x) for x in v)).max().round(12))
    so4 = np.einsum("mia,nia->mn", v.conj(), v)
    print("  D of SO(4), largest:", np.abs(so4.imag).max(), "; D of the U(1), |v|^2 - 2 |alpha|^2 =", round((abs(v)**2).sum() - 2 * (abs(al)**2).sum(), 12))
    m = np.einsum("mia,mib->ab", v.conj(), v) + np.einsum("ia,ib->ab", al.conj(), al)
    eps = .3
    n1, n2 = np.array([1, eps, eps]) / (1 + 2 * eps**2)**.5, np.array([0, 1, -1]) / 2**.5
    N = 4.5
    T = N**.5 * (np.einsum("f,a,b->fab", n1, *[np.eye(3)[0]] * 2) + np.einsum("f,a,b->fab", n2, *[np.eye(3)[1]] * 2))
    lam = np.zeros((3, 3, 3))
    for f in itertools.product(range(3), repeat=3):
        lam[f] = 0 if sum(f) % 3 else 1 if len(set(f)) == 1 else eps
    print("  dW of the turned fields:", np.abs(np.einsum("fgh,abc,def,gbe,hcf->fad", lam, e3, e3, T, T)).max().round(12))
    d = m - np.einsum("fab,fcb->ac", T.conj(), T)
    print("  D of SU(3) without trace:", np.abs(d - np.trace(d) / 3 * np.eye(3)).max().round(12))
    # stabiliser inside SU(3) x U(1) x SO(4) (turned fields left out: they can only break more)
    gens = []
    for i, j in itertools.combinations(range(4), 2):
        g = np.zeros((4, 4))
        g[i, j], g[j, i] = 1, -1
        gens.append((np.zeros((3, 3)), 0., g))
    for i, j in itertools.product(range(3), repeat=2):
        g = np.zeros((3, 3), complex)
        if i < j:
            g[i, j], g[j, i] = 1, -1
        elif i > j:
            g[i, j] = g[j, i] = 1j
        elif i < 2:
            g[i, i], g[i + 1, i + 1] = 1j, -1j
        else:
            continue
        gens.append((g, 0., np.zeros((4, 4))))
    gens.append((np.zeros((3, 3)), 1j, np.zeros((4, 4))))
    R = []
    for g, u, o in gens:
        z = np.r_[(np.einsum("ab,mib->mia", g, v) + u * v + np.einsum("mn,nia->mia", o, v)).ravel(), (np.einsum("ab,ib->ia", g, al) - 2 * u * al).ravel()]
        R.append(np.r_[z.real, z.imag])
    print("  forces of SU(3) x U(1) x SO(4) left:", len(gens) - np.linalg.matrix_rank(np.array(R), tol=1e-9), "of", len(gens))


Y57 = np.array([-1.5, 1.5, -1.5, -1.5, -1.5, -1.5, -1.5, 1.5, 0, 0, -2, -2, -2, 0, 0, 0]) / 6


def m57(seeds=4):
    """M57 = class 2 of the one-line daughters of M50, reading of core_triple.py"""
    import core_audit as A
    import core_m50 as M
    line = np.array(json.load(open(DATA + "core_audit.json"))["classes"]["2"]["3A"]) / 3
    col = np.array([[0.] * 11 + [-1, 1, 0, 0, 0], [0.] * 10 + [1, 0, -1, 0, 0, 0]])
    weak = np.array([0.] * 8 + [1, 0, 0, 0, 0, 1, 0, 0])
    fr = np.array([*col, weak, Y57])
    vec, fer, _ = M.split(M.spectrum([line]))
    nf, sign, _ = M.families(fer, *fr)
    s = Model([line], col[None], weak[None], Y57)
    an = sum(m * p for *_, p, m in fer)
    w = [tuple(s.weights(i)[1].tolist()) for i in range(s.dim)]
    P = np.array(sorted(set(w)))
    W = s.cubic(.3)
    print("== m57: families", nf, "; neutral complex fields", s.dim, "of", len(P), "weights; anomalous direction", pi_(an))
    loops = sorted({tuple(sorted((w[i], w[j], w[l]))) for i, j, l in np.argwhere(np.abs(W) > 1e-9) if s.weights(i)[0][2] is None})
    hub = set(loops[0]) & set(loops[1])
    assert len(loops) == 2 and len(hub) == 1
    hub = next(iter(hub))
    print("cubic terms of unturned fields:", loops, "; shared field C:", hub)
    second = [set(x) - {hub} for x in loops]
    d = [np.array(a) - b for a in second[0] for b in second[1] if (np.array(a) - b) @ (np.array(a) - b) == 72]
    print("their other fields are two doublets of one SU(2), roots", [x.tolist() for x in d], "; product with every other neutral weight:", {int(abs(p @ d[0])) for p in P if tuple(p) not in second[0] | second[1]})

    def left(Q):
        """commuting charges besides ours, the anomalous one and those of hidden SU(n) that stay; their values on the net matter"""
        R = np.array([a for a in vec if max(np.abs(Q @ a).max(), np.abs(fr @ a).max()) < TOL]).reshape(-1, 16)
        _, sv, V = np.linalg.svd(np.r_[Q / 6, fr, an[None] / 36, R])
        K = V[(sv > 1e-8).sum():]
        o = {}
        for nm, a in {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}.items():
            a, c = np.array(a if sign == 1 else M.CJ(a)), Counter()
            for *_, p, m in fer:
                for e in (1, -1):
                    if np.abs(np.r_[fr[:3] @ p, 6 * Y57 @ p] - e * a).max() < TOL:
                        c[tuple(pi_(e * K @ p))] += e * m
            o[nm] = {k: v for k, v in c.items() if v}
        return len(K), "hidden " + (M.names(R) if len(R) else "none"), o if len(K) else ""

    two = np.array([tuple(p) in second[0] for p in P])
    free = A.can_be_on(P / 6., None)
    paid = A.can_be_on(P / 6., an) | A.can_be_on(P / 6., -an)
    hubless = P[[tuple(p) != hub for p in P]]
    print("weights with D = 0:", int(free.sum()), "; with the anomalous force also:", int((free | paid).sum()), "; without C:", int(A.can_be_on(hubless / 6., None).sum()), "of them, on the loops:", sum(tuple(p) in second[0] | second[1] for p in hubless[A.can_be_on(hubless / 6., None)]))
    print("left, all 18 on:", left(P))
    print("left, the 15 of D = 0:", left(P[free | paid]))
    print("left, the 15 and F = 0 (one loop):", left(P[(free | paid) & ~two]))
    print("left, all 18 (triplet included) and F = 0 with C on:", left(P[~two]))
    print("left, all but C:", left(hubless))
    good = {tuple(p) for p in P[free | paid]}
    on = [i for i in range(s.dim) if w[i] in good]
    loop = [i for i in on if w[i] in loops[0] and s.weights(i)[0][1][1] == -6]
    assert len(loop) == 3
    turned = [i for i in on if s.weights(i)[0][2] is not None]
    for seed in range(int(seeds)):
        for nm, X in (("D = 0", 0 * W), ("D = 0 and F = 0", W), ("D = 0 and F = 0 from one loop", W)):
            rng = np.random.default_rng(seed)
            v = np.zeros(s.dim, complex)
            v[on] = .3 * (rng.normal(size=len(on)) + 1j * rng.normal(size=len(on)))
            if "loop" in nm:
                v[[i for i in on if i not in turned]] = 0
                v[loop] = 2
            v, e = s.solve(X, v, on, float((v @ v.conj()).real), steps=600)
            L, nx = s.left(v, 1e-8)
            size = Counter()
            for i in range(s.dim):
                size[w[i]] += float(abs(v[i])**2)
            print("  start", seed, nm, "; violation", f"{e:.0e}", "; forces left", len(L), "of", s.n, "; next mass^2", f"{nx:.1e}", "; weights on", sum(x > 1e-6 for x in size.values()), "(turned", sum(size[x] > 1e-6 for x in {w[i] for i in turned}), "of", len({w[i] for i in turned}), "); |C|^2", round(size[hub], 3), "; with every breaking charge", left(P[[size[tuple(p)] > 1e-6 for p in P]])[:2], flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
