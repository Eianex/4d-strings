# ruff: noqa: E501, E741
r"""One string of nosusy-confine rebuilt from its shift vector alone, with new code for lattice, projections and forces  (task nosusy-fall).

Input: V (coordinates), hypercharge, one weight orbit choice for colour, weak and hidden factors.  Nothing of the old engine is used except the coordinates of V.
Lattice: E6^3 + A2^2 with its 9 words, joined with the right E6 (three planes); vectors of each coset by a lattice search; the phases follow from modular invariance:
state p in L*_j + m V, R in (so(8) weights + E6*_j) + (k r1 + a r2), m = 4 k + 3 a, kept if p.4V - R.r1 - (k g11 + a g21)/2 and p.3V - R.r2 - (k g12 + a g22)/2 are integers.
Run: python FILE V DATA.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from nosusy_fall_lattice import lll, short
from scipy.optimize import linprog

A2 = np.array([[1., -1, 0], [0, 1, -1]])
W = np.array([2., -1, -1]) / 3
ROT = np.array([[1., 1, -2], [-2, 1, 1]]) / np.sqrt(3)                  # A2 turned by 30 degrees (right planes)
WR = (2 * ROT[0] + ROT[1]) / 3


def coset(basis, s, cap):
    """Vectors of s + lattice with norm <= cap: a lattice search in one more dimension."""
    n, d = basis.shape
    q = np.linalg.qr(basis.T)[0]
    b, s1 = basis @ q, s @ q
    out_part = s - q @ s1
    assert np.abs(out_part).max() < 1e-6
    big = 3.
    x = short(lll(np.vstack([np.hstack([b, np.zeros((n, 1))]), np.r_[s1, big]])), cap + big**2)
    x = x[np.abs(x[:, -1] - big) < 1e-6]
    return x[:, :-1] @ q.T


def e6(g):
    """(root lattice of E6 as three planes, shift of class g)."""
    p = [np.concatenate([a if i == k else np.zeros(3) for i in range(3)]) for k in range(3) for a in A2]
    p[1] = np.concatenate([W, W, W])                                   # (1, 1, 1) and five roots: check the determinant
    B = np.array(p)
    assert abs(np.linalg.det(B @ B.T) - 3) < 1e-6
    return B, np.concatenate([0 * W, g * W, 2 * g * W])


TETRA = [t for t in itertools.product(range(3), repeat=4) if (t[0] + t[1] + t[2]) % 3 == 0 and (t[1] + 2 * t[2] + t[3]) % 3 == 0]


def left(V, m, j, cap=2.):
    """p in L*_j + m V with p^2 = cap."""
    out = []
    for t in TETRA:
        parts = []
        for i in range(3):
            B, s = e6(t[i])
            parts.append(coset(B, s + m * V[9 * i:9 * i + 9], cap))
        for i, g in ((0, t[3] + j), (1, 2 * t[3] + j)):
            parts.append(coset(A2, g * W + m * V[27 + 3 * i:30 + 3 * i], cap))
        x = np.zeros((1, 0))
        for y in parts:
            a, b = np.nonzero((x * x).sum(1)[:, None] + (y * y).sum(1)[None] < cap + 1e-6)
            x = np.hstack([x[a], y[b]])
        out.append(x[np.abs((x * x).sum(1) - cap) < 1e-6])
    return np.vstack(out)


def right(k, a, j, spinor):
    """R in so(8) weights + E6*_j + k r1 + a r2 with R^2 = 1."""
    r = k * np.array([0, 1 / 3, 1 / 3, -2 / 3]) + a * np.array([1., 0, 0, 0])
    s = -k * (ROT[0] + ROT[1]) / 3
    D4 = np.array([[1., -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
    x = coset(D4, r + (np.full(4, .5) if spinor else np.array([1., 0, 0, 0])), 1.)
    B = np.array([np.concatenate([t if i == q else np.zeros(3) for i in range(3)]) for q in range(3) for t in ROT])
    B[1] = np.concatenate([WR, WR, WR])
    y = coset(B, np.concatenate([0 * WR, j * WR, 2 * j * WR]) + np.tile(s, 3), 1.)
    a_, b_ = np.nonzero(np.abs((x * x).sum(1)[:, None] + (y * y).sum(1)[None] - 1) < 1e-6)
    return np.hstack([x[a_], y[b_]])


def spectrum(V):
    v = np.array([4 * V, 3 * V])
    r = np.zeros((2, 13))
    r[0, :4], r[0, 4:] = [0, 1 / 3, 1 / 3, -2 / 3], np.tile(-(ROT[0] + ROT[1]) / 3, 3)
    r[1, 0] = 1
    g = v @ v.T - r @ r.T
    assert abs(3 * g[0, 0] / 2 % 1) < 1e-6 or abs(3 * g[0, 0] / 2 % 1 - 1) < 1e-6
    out = {"boson": [], "fermion": []}
    for k, a, j, f in itertools.product(range(3), range(2), range(3), (False, True)):
        R = right(k, a, j, f)
        if not len(R):
            continue
        p = left(V, 4 * k + 3 * a, j)
        if not len(p):
            continue
        ok = np.ones((len(p), len(R)), bool)
        for i in range(2):
            t = (p @ v[i])[:, None] - (R @ r[i])[None] - (k * g[0, i] + a * g[1, i]) / 2
            ok &= np.abs(t - np.round(t)) < 1e-5
        x, y = np.nonzero(ok)
        out["fermion" if f else "boson"].append(np.hstack([p[x], R[y], np.tile((k, a), (len(x), 1))]))
    return {k: np.vstack(x) for k, x in out.items()}


def algebra(roots):
    """Simple factors as lists of roots (connected by non-zero products)."""
    todo, out = set(range(len(roots))), []
    M = np.abs(roots @ roots.T) > .5
    while todo:
        new = {todo.pop()}
        c = set(new)
        while new:
            new = {j for i in new for j in np.flatnonzero(M[i])} & todo
            todo -= new
            c |= new
        out.append(roots[sorted(c)])
    return out


NAME = {(1, 2): "SU(2)", (2, 6): "SU(3)", (3, 12): "SU(4)", (4, 20): "SU(5)", (5, 30): "SU(6)", (5, 40): "SO(10)"}

def classes(roots):
    """One minimal vector of every class dual / roots of a simple factor."""
    f = roots @ np.random.default_rng(1).normal(size=roots.shape[1])
    pos = roots[f > 0]
    sums = {tuple(np.round(x + y, 5)) for x in pos for y in pos}
    simple = np.array([x for x in pos if tuple(np.round(x, 5)) not in sums])
    co = np.linalg.pinv(simple).T
    top = pos[(pos @ simple.T > -1e-6).all(1)][0]
    marks = np.round(np.linalg.lstsq(simple.T, top, rcond=None)[0]).astype(int)
    return [np.zeros(roots.shape[1])] + [c for c, m in zip(co, marks, strict=True) if m == 1]


def forces(p, tri, a, Y, fac, nm, i, k, H, net):
    """Linear programme with one mass for every Dirac multiplet type; prints free masses against conditions."""
    MZ, A, SM = 91.19, np.array([8.47, 29.59, 98.38]), np.array([-7, -19 / 6, 41 / 6])
    dim = {"SU(2)": 2, "SU(3)": 3, "SU(4)": 4, "SU(5)": 5, "SU(6)": 6, "SO(10)": 8}
    names = [nm[next(q for q in range(len(fac)) if fac[q] is z)] for z in H]
    kY = 2 * Y @ Y
    wk = np.abs(p @ a) > .5
    feel = np.array([np.abs(p @ z.T).max(1) > .5 for z in H]).T
    # weights beyond the three families, by type; a Dirac multiplet = left-handed multiplet + mirror
    col = tri > 0
    sign = np.round(np.where(tri == 2, -(p @ Y), np.where(tri == 1, p @ Y, np.abs(p @ Y))), 3)
    types, n = {}, 0
    for c, w, s, *h in sorted(set(zip(col.tolist(), wk.tolist(), sign.tolist(), *feel.T.tolist(), strict=True))):
        m = (col == c) & (wk == w) & (sign == s) & (feel == np.array(h)).all(1)
        cnt = float(m.sum())
        if not any(h):
            cnt -= {(True, True, .167): 18, (True, False, -.333): 9, (True, False, .667): 9, (False, True, .5): 6, (False, False, 1.): 3}.get((c, w, round(s, 3)), 0)
        if cnt < .5 or (not c and not w and s == 0 and not any(h)):
            continue
        d = (3 if c else 1) * (2 if w else 1)
        r = 2 / 3 * cnt / (3 if c else 1) / (2 if w else 1)                  # per Weyl multiplet
        T = [2 / 3 * float(((p[m] @ z[0])**2).sum()) / 4 for z in H]
        types[c, w, s, tuple(h)] = [r * (w + 1) / 2 if c else 0, r * (3 if c else 1) / 2 if w else 0, r * d * s * s], T, cnt / 2 / d
        n += cnt / 2 / d if not any(h) else 0
    K, B, T = list(types), np.array([t[0] for t in types.values()]), np.array([t[1] for t in types.values()])
    good = []
    for x in np.arange(2, 48, 1.):
        Ms = 5.27e17 * np.sqrt(4 * np.pi / x)
        need = A - SM / 2 / np.pi * np.log(Ms / MZ) - np.array([1, 1, kY]) * x
        N, F = len(K), len(H)
        eq = np.zeros((F, N + F + 1))
        for f in range(F):
            eq[f, :N] = -T[:, f]
            eq[f, N + f] = 11 / 3 * dim[names[f]]
        ub = [np.r_[np.where(np.arange(N) == q, 1., 0), [-1. * (g == f) for g in range(F)], 0] for q in range(N) for f in range(F) if K[q][3][f]]
        M = np.hstack([B.T / 2 / np.pi, np.zeros((3, F))])
        r = linprog(np.r_[np.zeros(N + F), 1], A_ub=np.vstack([np.c_[M, -np.ones(3)], np.c_[-M, -np.ones(3)], *ub]), b_ub=np.r_[need, -need, np.zeros(len(ub))], A_eq=eq, b_eq=np.full(F, 2 * np.pi * x), bounds=[(0, np.log(Ms / 1e3))] * (N + F) + [(0, None)])
        if not r.status:
            good.append((round(r.fun, 3), x))
    print("   forces: 1/alpha at M_s with rest < 0.4:", [x for g, x in good if g < .4], "| smallest rest", min(good, default=None), "| Dirac multiplets neutral under H", n, "of", sum(not any(q[3]) for q in K), "types, charged types", sum(any(q[3]) for q in K), "| conditions: 3 forces - 1 (alpha at M_s) = 2")


if __name__ == "__main__":
    lab = [int(x) for x in sys.argv[1].split(",")]
    from nosusy_e6_engine import Left, comp
    V = np.concatenate([comp(t)[4][i][1] for t, i in zip(Left("E6E6E6A2A2").types, lab, strict=True)])
    J = np.kron(np.eye(11), np.ones(3))
    S = spectrum(V)
    b, f = S["boson"], S["fermion"]
    gauge = np.unique(np.round(b[np.abs(b[:, 33]) > .5][:, :33], 6), axis=0)
    sc = b[np.abs(b[:, 33]) < .5]
    F = f[f[:, 33] > 0]
    fac = algebra(gauge)
    nm = [NAME.get((np.linalg.matrix_rank(x, tol=1e-5), len(x)), "?") for x in fac]
    print("group", Counter(nm), "rank of the U(1)s", 22 - sum(np.linalg.matrix_rank(x, tol=1e-5) for x in fac), "scalars", len(sc), "fermions of one helicity", len(F))
    p = F[:, :33]
    # anomalies: cubic form over all charges must factorise (Green-Schwarz at level 1): sum (p.x)^3 = 3 (T.x)(x.x) and sum p.x = 24 T.x / ... with one vector T
    rng, X = np.random.default_rng(0), np.linalg.svd(J)[2][11:]
    x = rng.normal(size=(400, 22)) @ X
    c3 = ((p @ x.T)**3).sum(0)
    T = np.linalg.lstsq(x * (x * x).sum(1)[:, None], c3, rcond=None)[0]
    print("anomalies: rest of sum q^3 after one vector T", float(np.abs(c3 - (x @ T) * (x * x).sum(1)).max()), "of", float(np.abs(c3).max()), "| sum q / T:", round(float(p.sum(0) @ T / max(T @ T, 1e-9)), 4), "rest", float(np.abs(p.sum(0) - T * (p.sum(0) @ T) / max(T @ T, 1e-9)).max()), "| |T|", float(np.linalg.norm(T)))
    d = next(z for z in json.loads(open(sys.argv[2]).read()) if z["V"] == lab and z["x"])
    Y = np.array(d["Y"])
    Y = Y - J.T @ (J @ Y) / 3
    # colour: the SU(3) with quark doublets of Y = 1/6; weak: the SU(2)
    ok = []
    for i, k in itertools.product(range(len(fac)), repeat=2):
        if nm[i] == "SU(3)" and nm[k] == "SU(2)" and np.abs(fac[i] @ Y).max() < 1e-3 and np.abs(fac[k] @ Y).max() < 1e-3:
            q = (np.abs(p @ fac[i].T).max(1) > .5) & (np.abs(p @ fac[k].T).max(1) > .5)
            s = [np.round(np.abs(p[q] @ Y), 3)]
            if q.any() and (s[0] == .167).any():
                ok.append((i, k))
    print("colour, weak candidates", ok)
    for i, k in ok:
        c, a = fac[i], fac[k][0]
        r1 = c[0]
        r2 = c[np.abs(c @ r1 + 1) < 1e-6][0]
        cw = (2 * r1 + r2) / 3                                         # weight of the 3 or 3bar
        tri = np.round(3 * p @ cw).astype(int) % 3
        qd = (tri > 0) & (np.abs(p @ a) > .5) & (np.abs(np.abs(p @ Y) - 1 / 6) < 1e-3)
        flip = 1 if (np.round((p @ Y)[qd & (tri == 1)], 3) == .167).sum() + (np.round((p @ Y)[qd & (tri == 2)], 3) == -.167).sum() > qd.sum() / 2 else -1
        tri = (flip * tri) % 3
        hidden = [z for q, z in enumerate(fac) if q not in (i, k)]
        table = Counter()
        Q = p @ (Y + a / 2)
        frac = np.abs((Q - 2 * tri / 3) - np.round(Q - 2 * tri / 3)) > 1e-3                 # charge that does not fit the colour (2/3 for a 3)
        feels = np.array([np.abs(p @ z.T).max(1) > .5 for z in hidden]).T
        bindable = [q for q in range(len(hidden)) if (frac & feels[:, q]).any()]
        need = [set(z) for z in itertools.chain(*[itertools.combinations(range(len(hidden)), n) for n in range(1, 5)]) if not (frac & ~feels[:, list(z)].any(1)).any()]
        small = [z for z in need if not any(y < z for y in need)]
        print("factor", i, k, "fractional weights", int(frac.sum()), "of", len(p), "| smallest hidden products that bind all:", [[nm[[q for q in range(len(fac)) if q not in (i, k)][t]] for t in z] for z in small[:6]], len(small))
        for H in small:
            Hs = np.vstack([hidden[q] for q in H])
            neu = np.abs(p @ Hs.T).max(1) < .5
            t = Counter()
            for x_, w_, y_, n_ in zip(tri, np.abs(p @ a) > .5, np.round(p @ Y, 3), neu, strict=True):
                if n_:
                    t[["1", "3", "3b"][x_], int(w_) + 1, float(y_) + 0.] += 1
            dim = {"1": 1, "3": 3, "3b": 3}
            net = {}
            for (c_, w_, y_), n_ in t.items():
                o = ({"1": "1", "3": "3b", "3b": "3"}[c_], w_, -y_ + 0.)
                m = (n_ - t.get(o, 0)) / dim[c_] / w_
                if m > 0:
                    net[c_, w_, y_] = m
            print("   H", [nm[[q for q in range(len(fac)) if q not in (i, k)][z]] for z in H], "net:", net)
            # every mass: Y + a/2 + colour weight + z integral on L* and V, z in the dual of the roots of H
            gen = np.vstack([left(np.zeros(33), 0, 1, 4 / 3), left(np.zeros(33), 0, 0, 2.), V])
            best = 0
            for cs in (1, -1):
                for zs in itertools.product(*[classes(hidden[q]) for q in H]):
                    w = Y + a / 2 + cs * cw + sum(zs)
                    t = gen @ w
                    if np.abs(t - np.round(t)).max() < 1e-3:
                        best = round(float(w @ w), 3), round(float(sum(z @ z for z in zs)), 3)
            print("   whole charges at every mass: (norm of the shifted charge vector, z^2) =", best)
            forces(p, tri, a, Y, fac, nm, i, k, [hidden[q] for q in H], net)
    print("k_Y", 2 * Y @ Y)
