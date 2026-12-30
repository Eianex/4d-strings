# ruff: noqa: E501, E741
r"""CORE-68: what is lost if the order 2 x 3 turn (1,1,2)/6 of version B is replaced by its order-3 part (1,1,1)/3 ?  (report core-second2.md, R12040 to R12059)

Left lattice L = N minus an A2, right lattice E6, right turn (1, 1, 1)/3, one left shift V with 3V in L and 3 V^2 even.
Massless chiral fields: roots of L with V.p = 1/3 (three planes) and vectors of L* + V with p^2 = 2 (three fixed points).  Each comes three times.

hand            : right lattices of the third turn, by gluing and by hand-checkable numbers; mass tables
list TAG OUT    : all shifts up to symmetry; colour = an SU(3) factor, weak = an SU(2) factor; one net quark doublet class; hypercharges with k_Y <= 5/3
m56             : g^2 alone on the lattice of M56, and the phases of g^3
control OUT     : M21 again
Components, labels and glue codes of core_direct.py.
"""
import collections
import itertools
import json
import subprocess
import sys

import core_direct as D
import numpy as np
from nosusy_z3_class import algebra


# ---------------------------------------------------------------- list
def labels(t):
    """Labels of order 3 of a component: (vector, class of 3V, norm)."""
    c, out = D.comp(t), []
    for l, _ in c.labels():
        x = c.lift(l)
        for h in range(c.ng):
            y = 3 * x - (c.rep(h) if t[0] == "E" else c.off(h))
            if c.inlat(y) if t[0] == "E" else (y % c.D == 0).all() and c.ok(3 * x, h):
                out.append((l, h, D.Q(int((x * x) @ c.w), c.D**2)))
                break
    return out


def shifts(L, la, orbits=True):
    """One label tuple of each orbit under translations by L* and automorphisms (orbits=False: all of them)."""
    raw = []
    for w in {w for w, j in L.star if j == 0}:
        ks = [[k for k, (_, h, _) in enumerate(la[t]) if h == g] for t, g in zip(L.T, w, strict=True)]
        parts = [(np.zeros((1, 0), int), np.zeros(1, int))]
        den = 3 * 16 * 9 * 5 * 7 * 11 * 13
        for t, k in zip(L.T, ks, strict=True):
            X, q = parts[-1]
            v = np.array([int(3 * la[t][i][2] * den / 3) % (2 * den // 3 * 1) for i in k], int)
            a, b = np.repeat(np.arange(len(X)), len(k)), np.tile(np.arange(len(k)), len(X))
            parts.append((np.c_[X[a], np.array(k, int)[b]], (q[a] + v[b]) % (2 * den // 3)))
        X, q = parts[-1]
        raw.append(X[q == 0])
    X = np.vstack(raw)
    if not orbits:
        return len(X), X
    base = np.cumprod([1] + [len(la[t]) for t in L.T[:0:-1]])[::-1]
    code = X @ base
    best, num = code.copy(), {t: {l: k for k, (l, _, _) in enumerate(la[t])} for t in la}
    memo = {}
    for p, f in L.group():
        im = np.zeros(len(X), int)
        for i in range(X.shape[1]):
            c, q = L.C[i], p[i]
            pts = [c.lift(l) for l, _, _ in la[L.T[q]]]
            sig = (L.T[i], tuple(c.canon(f[i](x)) for x in pts))
            if sig not in memo:
                memo[sig] = np.array([num[L.T[i]][z] for z in sig[1]])
            im += memo[sig][X[:, q]] * base[i]
        best = np.minimum(best, im)
    return len(X), X[best == code]


class Near:
    """Vectors of L* + V of norm 2, with tables of the components."""

    def __init__(self, L, la):
        self.L, self.la, self.m, self.g = L, la, {}, {}

    def near(self, t, k, g):
        if (t, k, g) not in self.m:
            y = D.flat(t, D.vectors(t, D.comp(t).lift(self.la[t][k][0]), g, 2.00001))
            self.m[t, k, g] = y, (y * y).sum(1)
        return self.m[t, k, g]

    def points(self, v):
        out, cls = [], []
        for w, j in self.L.star:
            ls = [self.near(t, int(k), g) for t, k, g in zip(self.L.T, v, w, strict=True)]
            if any(len(l[1]) == 0 for l in ls):
                continue
            rest = np.cumsum([l[1].min() for l in ls][::-1])[::-1]
            if rest[0] > 2.00001:
                continue
            P, n = np.zeros((1, 0)), np.zeros(1)
            for i, (y, m) in enumerate(ls):
                a, b = np.nonzero(n[:, None] + m[None] < 2.00001 - (rest[i + 1] if i + 1 < len(ls) else 0))
                P, n = np.c_[P[a], y[b]], n[a] + m[b]
            P = P[np.abs(n - 2) < 1e-5]
            out.append(P)
            cls += [j] * len(P)
        n = sum(D.frame(t)[0].shape[1] for t in self.L.T)
        return (np.vstack(out) if out else np.zeros((0, n))), np.array(cls, int)


KINDS = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}


def table(P, c, w, Y):
    return np.c_[np.round(P @ c.T).astype(int), np.round(P @ w).astype(int), np.round(6 * P @ Y, 3) + 0.]


def study(P, kind, al, ic, iw, c, w, Y):
    """Families, extra pairs, first-order up masses for one hypercharge; None unless exactly three net families and nothing else net."""
    x = table(P, c, w, Y)
    keep = (x[:, 0] >= 0) & (x[:, 1] >= 0) & (x[:, 2] >= 0) & (x[:, 0] + x[:, 1] < 2)
    n = collections.Counter(map(tuple, x[keep]))
    nets, pairs = {}, []
    for k in n | collections.Counter({(b, a, z, -y + 0.): 1 for a, b, z, y in n}):
        o = (k[1], k[0], k[2], -k[3] + 0.)
        if k > o:
            nets[k] = n[k] - n[o]
            m = min(n[k], n[o]) * 3
            if m and k[:2] == (0, 0) and k[2] == 0:
                pairs.append(("(1,1)", abs(k[3]), m, 0))
            elif m:
                pairs.append(("(3,2)" if k[2] and k[0] + k[1] else "(3,1)" if k[0] + k[1] else "(1,2)", abs(k[3]), m, 0))
        elif k == o and k[2] and n[k]:
            pairs.append(("(3,2)" if k[0] + k[1] else "(1,2)", 0., 1.5 * n[k], 0))
    want = {}
    for a, b, z, y in KINDS.values():
        o = (b, a, z, -y + 0.)
        want[max((a, b, z, y + 0.), o)] = 1 if (a, b, z, y) > o else -1
    if any(nets.get(k, 0) != want.get(k, 0) for k in set(nets) | set(want)):
        return None
    pairs = [(a, b, m - 1 if a == "(1,2)" and b == 3 else m, 0) for a, b, m, _ in pairs]
    pick = lambda k: np.flatnonzero((np.abs(x - np.array(k)) < .01).all(1))          # noqa: E731
    Q, u, h = pick(KINDS["Q"]), pick(KINDS["u"]), pick((0, 0, 1, 3))
    # the highest weight of a doublet times the lowest one of the other
    terms = collections.Counter()
    for i, j, k in itertools.product(Q, u, h):
        # P[i]: colour (1,0); P[j]: (0,1) highest: lower both by roots so that the sum may vanish
        s = P[i] + P[j] - (c[0] + c[1]) + P[k] - w
        if np.abs(s).max() < 1e-5:
            t = {int(kind[z]) for z in (i, j, k)}
            terms["planes" if t == {9} else "one class" if len(t) == 1 else "three classes (zero)" if 9 not in t else "mixed"] += 1
    three = np.vstack([P] * 3)
    r = {"Q classes": len(Q), "u classes": len(u), "Hu classes": len(h), "Q from": "planes" if all(kind[i] == 9 for i in Q) else "points" if all(kind[i] != 9 for i in Q) else "both",
         "up terms": dict(terms), "pairs": pairs, "extra": D.extra(three, al, ic, iw, Y), "D = 0": D.extra(three, al, ic, iw, Y, True)}
    return r


def stored_m21():
    """Roots of each component of N(A5^4 D4) minus an A2 with phase 0, and with phases 1/3 and 2/3, for the stored shift of M21."""
    m = json.loads(subprocess.run(["git", "show", "HEAD:agents/opus-5.5-high/data/asym_planes.json"], capture_output=True, text=True, check=True).stdout)["model k_Y 5/3, vacuum of the rule"]
    V, r = [np.array(v) / 3 for v in m["x"]], []
    for c, v in enumerate(V):
        if len(v) == 4:
            R = [(i, j, s, z) for i, j in itertools.combinations(range(4), 2) for s in (1, -1) for z in (1, -1)]
            ph = [round(3 * s * (v[i] + z * v[j])) % 3 for i, j, s, z in R]
        else:
            ph = [round(3 * (v[i] - v[j])) % 3 for i, j in itertools.permutations(range(3 if c == 1 else 0, 6), 2)]
        n = np.bincount(ph, minlength=3).tolist()
        r.append(("D4" if len(v) == 4 else "A5" if c != 1 else "A5-", (n[0], *sorted(n[1:]))))
    return sorted(r)


def run(tag, out, only=None):
    from asym_planes_scan import hypercharges
    from sixth_lattices_forces import largest
    L = D.Lattice(tag)
    la = {t: labels(t) for t in set(L.T)}
    raw, V = shifts(L, la, only is None)
    print(tag, "h", L.h, "raw", raw, "up to symmetry", len(V), flush=True)
    N, S, res, meet = Near(L, la), collections.Counter(), [], {}
    al3 = {t: [collections.Counter(n for n, _ in algebra(r[np.abs(r @ x - np.round(r @ x)) < 1e-6])) for x in [D.flat(t, D.comp(t).lift(l))[0] for l, _, _ in la[t]] for r in [D.frame(t)[0]]] for t in la}
    if only:                                                            # control: one tuple of each choice of labels up to order, with this group and the root phases of the stored M21 in every component
        cnt = {t: [tuple(np.bincount(np.round(3 * D.frame(t)[0] @ D.flat(t, D.comp(t).lift(k[0]))[0]).astype(int) % 3, minlength=3)) for k in la[t]] for t in la}
        cnt = {t: [(n[0], *sorted(n[1:])) for n in c] for t, c in cnt.items()}
        want = stored_m21()
        print("  root phases of the stored M21, component by component", want)
        V = [v for v in V if sorted((t, cnt[t][k]) for t, k in zip(L.T, v, strict=True)) == want]
        V = list({tuple(sorted(map(int, v))): v for v in V if sum((al3[t][k] for t, k in zip(L.T, v, strict=True)), collections.Counter()) == only}.values())
        print("  with the group of the control", len(V), flush=True)
    for v in V:
        S["shifts"] += 1
        g = sum((al3[t][k] for t, k in zip(L.T, v, strict=True)), collections.Counter())
        if not (g["A2"] and g["A1"]):
            continue
        S["SU(3) and SU(2) factors"] += 1
        x = np.concatenate([D.flat(t, D.comp(t).lift(la[t][k][0]))[0] for t, k in zip(L.T, v, strict=True)])
        R, k = [], 0
        for t in L.T:
            r = D.frame(t)[0]
            R.append(np.pad(r, ((0, 0), (k, len(x) - k - r.shape[1]))))
            k += r.shape[1]
        R = np.vstack(R)
        ph = np.round(3 * R @ x).astype(int)
        assert np.abs(3 * R @ x - ph).max() < 1e-5
        if only and (ph % 3 == 1).sum() != 39:                            # control: M21 has 39 planes
            continue
        T, cl = N.points(v)
        if only and len(T) != 99:                                           # and 99 points
            continue
        P, kind = np.vstack([R[ph % 3 == 1], T]), np.r_[np.full((ph % 3 == 1).sum(), 9), cl]
        al = algebra(R[ph % 3 == 0])
        G = np.random.default_rng(1).normal(size=len(x)) @ np.linalg.pinv(P, 1e-9) @ P
        t = 3 * P.sum(0)
        assert abs(3 * float(((P @ G)**3).sum()) - G @ G * (t @ G) / 4) < 1e-5 * float(np.abs(P @ G).max()**3 * 3 * len(P)), "anomaly"
        S["anomalies checked"] += 1
        found, nq = [], set()
        for ic, iw in itertools.product(range(len(al)), repeat=2):
            if al[ic][0] != "A2" or al[iw][0] != "A1":
                continue
            c, w = al[ic][1], al[iw][1][0]
            a, b = D.net(P, c, w[None])
            nq.add(3 * abs(a - b))
            if abs(a - b) != 1:
                continue
            c = c if a > b else c[::-1]
            hid = [s for i, (_, s) in enumerate(al) if i not in (ic, iw)]
            seen = set()
            for frac in (2, 3):
                for y in hypercharges(P, c, w, hid, 2., frac):
                    ky = round(float(2 * y @ y - 7 / 3), 4)
                    Y = y - (c[0] + 2 * c[1]) / 3 - w / 2
                    if (key := tuple(np.round(Y, 5))) in seen:
                        continue
                    seen.add(key)
                    s = study(P, kind, al, ic, iw, c, w, Y)
                    if s:
                        q = str((ky, sorted(s["pairs"])))
                        if q not in meet:
                            meet[q] = largest(ky, s["pairs"])
                        found.append({"kY": ky, "unit": frac, **s, "meet": meet[q]})
        S["three net quark doublets"] += 3 in nq
        S["net Q " + str(sorted(nq))] += 1
        if found:
            S["three families"] += 1
            res.append({"v": [int(k) for k in v], "V": [la[t][k][0] for t, k in zip(L.T, v, strict=True)], "group": "+".join(n for n, _ in al), "forces": 22 + int((ph % 3 == 0).sum()), "planes, points": [int((kind == 9).sum()), int((kind != 9).sum())], "sol": found})
    json.dump({"lattice": tag, "raw": raw, "count": dict(S), "list": res}, open(out, "w"))
    print(" ", {k: n for k, n in S.items() if not k.startswith("net")}, flush=True)
    print("   k_Y of the readings with three families", dict(collections.Counter(s["kY"] for r in res for s in r["sol"])))
    for r in res:
        for s in r["sol"]:
            print("  ", r["v"], r["forces"], r["planes, points"], r["group"], {k: z for k, z in s.items() if k != "extra"}, flush=True)


def hand():
    """Right lattices that admit a right-only third turn of the three planes, copies, and first-order mass tables."""
    w = np.exp(2j * np.pi / 3)
    print("det(1 - turn) on six directions:", round(abs(1 - w)**6), " so the index of the right lattice in its dual is 3^k, k <= 3")
    for k in range(4):                                                  # every quadratic form on (Z3)^k with values in 2/3 Z mod 2 is a sum of +-2/3 x^2
        sig = set()
        for e in itertools.product((1, 2), repeat=k):
            z = sum(np.exp(2j * np.pi * sum(a * x * x for a, x in zip(e, y, strict=True)) / 3) for y in itertools.product(range(3), repeat=k)) / 3**(k / 2)
            sig.add(round(np.angle(z) / (np.pi / 4)) % 8)
        print("  k =", k, "rank mod 8 allowed", sorted(sig), "-> rank 6", 6 in sig, "| copies of a fixed-point state sqrt(27 / 3^k) =", round(27 / 3**k)**.5)
    eps = np.zeros((3, 3, 3))
    for i, j, k in itertools.permutations(range(3)):
        eps[i, j, k] = (j - i) * (k - j) * (k - i) / 2
    r = np.random.default_rng(4)
    h = r.normal(size=(5, 3)) + 1j * r.normal(size=(5, 3))
    s = np.array([np.linalg.svd(np.tensordot(eps, x, 1), compute_uv=False) / np.linalg.norm(x) for x in h])
    print("third turn, any direction of the Higgs: masses / (coupling x length) =", np.round(s, 12).tolist()[0], "largest spread", float(np.ptp(s, 0).max()))


# ---------------------------------------------------------------- M56 without its order-2 part
def m56():
    """The same left lattice as M56 with g^2 alone: forces, where colour and weak force go, and the fate of the 2 + 1 copies."""
    import core_check56 as K
    M = K.M56()
    S, U = M.S, np.linalg.cholesky(np.array(K.CI, float)) / 36           # products x 36 -> orthonormal
    W2 = 2 * S.W
    (p, dp, no, dn), = S.near([0 * S.g], 2)
    r = np.array([K.ints(x, dp) for x in p[no == 2 * dn]], float)
    ph = 3 * r @ np.array(W2, float) / 36
    assert np.abs(ph - np.round(ph)).max() < 1e-6
    ph = np.round(ph).astype(int) % 3
    T = np.array([K.ints(x, dq) for (q, dq, nq, dm) in S.near([W2 + c * S.g for c in range(3)], 2) for x in q[nq == 2 * dm]], float)
    R0, P = r[ph == 0] @ U, np.vstack([r[ph == 1], T]) @ U
    al = algebra(R0)
    G = np.random.default_rng(1).normal(size=22) @ np.linalg.pinv(P, 1e-9) @ P
    t = 3 * P.sum(0)
    assert abs(3 * float(((P @ G)**3).sum()) - G @ G * (t @ G) / 4) < 1e-5 * float(np.abs(P @ G).max()**3 * 3 * len(P)), "anomaly"
    print("g^2 alone on the lattice of M56: forces", "+".join(n for n, _ in al), 22 + len(R0), "| fields: planes 3 x", int((ph == 1).sum()), "points 3 x", len(T), "| anomalies fine")
    e = lambda x: np.array(x, float) @ U                                 # noqa: E731
    for nm, v in (("colour", M.col[0]), ("weak", M.w)):
        x = e(np.array(v, dtype=object) * 36)
        print("  ", nm, "root, norm", round(float(x @ x), 6), "inside", [n for n, s in al if np.linalg.norm(s @ x) > 1e-6])
    c, w, Y = np.array([e(np.array(v, dtype=object) * 36) for v in M.col]), e(np.array(M.w, dtype=object) * 36), e(np.array(M.Y, dtype=object) * 36)
    for lab, X in (("matter of g^2 alone", P), ("forces of g^2 alone", R0)):
        x = table(X, c, w, Y)
        n = collections.Counter(map(tuple, x[(x[:, 0] >= 0) & (x[:, 1] >= 0) & (x[:, 2] >= 0)]))
        print("  ", lab, "seen by colour, weak force and Y of M56:", {k: 3 * int(sum((np.abs(np.array(q) - np.array(v)) < .01).all() * m for q, m in n.items())) for k, v in KINDS.items()}, "opposite", {k: 3 * int(sum((np.abs(np.array(q) - np.array((v[1], v[0], v[2], -v[3]))) < .01).all() * m for q, m in n.items())) for k, v in KINDS.items()})
    print("   roots of the forces charged under colour or Y and not in SU(3) x SU(2):", collections.Counter((int(a), int(b), int(z), float(y)) for a, b, z, y in table(R0, c, w, Y) if a >= 0 and b >= 0 and z >= 0 and abs(y) > .01))
    x = table(R0, c, w, Y)
    k = [np.flatnonzero((np.abs(x - np.array(z)) < .01).all(1))[0] for z in ((1, 0, 0, 4.), (0, 0, 0, 6.))]
    f = [next(i for i, (_, s) in enumerate(al) if np.linalg.norm(s @ R0[j]) > 1e-6) for j in k]
    q = np.vstack([al[i][1] for i in f])
    y = np.linalg.pinv(q) @ q @ Y
    print("   those roots lie in", [al[i][0] for i in f], "; part of Y inside these two factors: 2 Y^2 =", round(2 * float(y @ y), 6), "of k_Y =", round(2 * float(Y @ Y), 6))
    print("M56: phase of g^3 on the left charge (3 W.p mod 1) by kind and power")
    seen = collections.defaultdict(collections.Counter)
    for a, p, n in M.P:
        col, wk, y = M.ours(p)
        k = {((1, 0), 1, D.Q(1, 6)): "Q", ((0, 1), 0, D.Q(-2, 3)): "u", ((0, 1), 0, D.Q(1, 3)): "d", ((0, 0), 0, D.Q(1)): "e"}.get((col, wk, y))
        if k:
            seen[k, a][str(D.Q(3 * M.pW(p)) % 1), n] += 1
    for k, z in sorted(seen.items()):
        print("  ", k, "(phase, copies): number", dict(z))


if __name__ == "__main__":
    if sys.argv[1] == "list":
        run(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == "control":                                        # M21: SU(3) x SU(2)^6 x SU(4)^2 on N(A5^4 D4) minus an A2 of an A5, 42 roots, 39 planes, 99 points
        run("A5^4 D4-A5", sys.argv[2], collections.Counter({"A2": 1, "A1": 6, "D3": 2}))
    elif sys.argv[1] == "hand":
        hand()
    elif sys.argv[1] == "m56":
        m56()
