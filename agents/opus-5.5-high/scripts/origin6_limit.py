# ruff: noqa: E501, E741, E731
r"""The D = 6 limits of T3 and its fixed points (task origin-6), from the lattice of origin6_lattice.py only.

1. Right side.  The free fermion exp(i x.H) has the partner dX = G_{-1/2} exp(i x.H), a sum of vertex operators E_w.  The supercurrent G is written with the cyclic
   element of the Coxeter twist (A2 + D4).  For the neutral class the w are +-w1, +-w2, +-w3, mutually orthogonal, so after an SU(2)^3 rotation the
   plane of dX is the plane orthogonal to w1 + w2 + w3 inside span(w1, w2, w3).
2. Left side.  Neutral fields p_i, -p_i with the same x: after an SU(2)^6 rotation the currents E_p + E_-p are the Cartan directions p_i.
   The quotient that gives T3 back acts as theta = -1 on span(p_i) + span(w_j) times a shift.
3. Limits.  Null planes Z of I = Parent cut with (span(p_i) + plane): boosts in SO(6, 2) shrink Z to zero mass.  D = 6 string: Gamma_6 = Z^perp / Z, signature (20, 6) once
   the free fermion is split off.  Vectors p^2 = 2, k^2 = 0: gauge bosons; p^2 = 2, k^2 = 1: hypermultiplets (4 states each).
4. Fixed points.  The growing plane is T^2 / Z2, four points f; at f the local twist is theta times a shift sigma_f.  Local group, local matter, bulk parities.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [number of seeds]
The free part of origin5_grow.py is not used; the only shared input is the definition of T3.
"""

import gzip
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from itertools import permutations, product

import networkx as nx
import numpy as np
import origin6_lattice as la
from origin6_lattice import SIG, from_pari, integral, pari, to_pari
from t2_vacuum_check import PHI, V, lll, shell
from t3_vacuum_check import lattice

key = lambda v: tuple(np.round(np.asarray(v) * 1e4).astype(int) + 0)
gram = lambda B: integral((B * SIG) @ B.T)


def sm_vectors(q):
    """Colour a, b, weak w and hypercharge of T3 in the frame of the left space (definitions of the stored table)."""
    d = la.load()
    t = json.loads(gzip.decompress((la.DATA / "t3_vacuum_table.json.gz").read_bytes()))
    six = lambda z: np.array([float(Fr(x)) for x in z])
    root, _ = lattice(six(d["u"]), six(d["w"]))
    num = lambda m: np.array([[float(Fr(x)) for x in r] for r in m])
    return num([*t["colour and weak"], t["Y"]]) @ num(t["gi"]) @ num(d["charge basis"]) @ root @ q


def supercurrent():
    """Vectors (r, h) of the vertex operators in the world-sheet supercurrent."""
    a2 = np.array([[1, -1, 0] / np.sqrt(2), [1, 1, -2] / np.sqrt(6)])
    roots = [np.r_[np.array(v, float) @ a2.T, np.zeros(4)] for v in permutations([1, -1, 0])]
    e = np.eye(4)
    roots += [np.r_[0, 0, s * e[i] + u * e[j]] for i in range(4) for j in range(i) for s in (1, -1) for u in (1, -1)]
    phi = np.r_[PHI[:3] @ a2.T, PHI[3:]]
    out = []
    for i in range(3):
        for s in (1, -1):
            for al in roots:
                z = al @ phi + s * V[1 + i]
                if (np.abs(al[:2]).max() > 1e-9) == (i == 1) and abs(z - round(z)) < 1e-9:
                    out.append(np.r_[al, s * np.eye(3)[i]])
    return np.array(out)


def rational_kernel(m):
    """Basis (integer rows a) of {a : a.m = 0} for a real matrix m whose column space is rational."""
    a = m.T.copy()
    p = 0
    for c in range(a.shape[1]):
        if p == len(a):
            break
        i = p + int(np.argmax(np.abs(a[p:, c])))
        if abs(a[i, c]) < 1e-7:
            continue
        a[[p, i]] = a[[i, p]]
        a[p] /= a[p, c]
        for j in range(len(a)):
            if j != p:
                a[j] -= a[j, c] * a[p]
        p += 1
    rows = []
    for r in a[:p]:
        f = [Fr(float(y)).limit_denominator(5000) for y in r]
        assert max(abs(float(z) - y) for z, y in zip(f, r, strict=True)) < 1e-6
        l = int(np.lcm.reduce([z.denominator for z in f]))
        rows.append([int(z * l) for z in f])
    return from_pari(pari.matkerint(to_pari(np.array(rows)))).T.astype(float)


def parent(b, x):
    """Basis (30 rows) of the parent lattice without its free fermion x."""
    xx = np.r_[np.zeros(22), x]
    a = la.kernel_mod(integral((b * SIG) @ xx * 2), 2)
    gen = np.vstack([a @ b, xx])
    z = integral(np.linalg.solve(b.T, gen.T) * 2)
    h = from_pari(pari.qflll(to_pari(z), 1))
    p = ((z.astype(object) @ h).T.astype(float) / 2) @ b
    p = p[np.abs(p).max(1) > 1e-9]
    la.unimodular(p, SIG)
    k = from_pari(pari.matkerint(to_pari(integral((p * SIG) @ xx).reshape(1, -1)))).T.astype(float) @ p
    assert abs(int(pari.matdet(to_pari(gram(k))))) == 1 and len(k) == 30
    return k


class Limit:
    """T3 (or another model with the same right side) with one class of twisted fields switched on."""

    def __init__(self, b, sm, x=None, neutral=True):
        self.b, self.sm = b, sm
        f, self.roots = la.massless(b)
        self.fields = f
        g = supercurrent()
        zero = np.c_[np.zeros((len(g), 22)), g]
        assert np.abs((zero * SIG) @ b.T - np.round((zero * SIG) @ b.T)).max() < 1e-6  # G is a local operator
        n = np.array([np.abs(v[:22] @ sm.T).max() < 1e-6 for v in f])
        best = None
        for c in la.classes(f[n]).values():
            c = np.array(c)
            p = commuting(c[:, :22])
            if best is None or len(p) > len(best[0]):
                best = p, c[0, 22:]
        self.P, self.x = np.array(best[0]), best[1]
        dx = np.array([self.x + w for w in g if abs(self.x @ w + 1) < 1e-6])
        m = np.round(dx @ dx.T).astype(int)
        self.dx = m
        assert set(m.ravel()) <= {2, 0, -2}
        w = []
        for v in dx:
            if not any(abs(abs(v @ u) - 2) < 1e-6 for u in w):
                w.append(v)
        self.W = np.array(w)
        assert len(w) == 3
        self.par = parent(b, self.x)
        k, r = len(self.P), 9
        plane = np.array([w[0] - w[1], w[1] - w[2]])
        self.Kf = np.linalg.svd(np.vstack([self.x, plane]))[2][3:]
        self.refl = np.vstack([np.c_[self.P, np.zeros((k, r))], np.c_[np.zeros((3, 22)), self.W]]) / np.sqrt(2)
        c = np.linalg.lstsq(self.par.T, self.theta(self.par).T, rcond=None)[0]
        integral(c)
        span = np.vstack([np.c_[self.P, np.zeros((k, r))], np.c_[np.zeros((2, 22)), plane]])
        null = np.linalg.svd(span)[2][k + 2 :]
        self.I = rational_kernel(self.par @ null.T) @ self.par
        self.gI = gram(self.I)
        loc = [v for v in f if abs((v[22:] @ self.x) % 1 - 0.5) < 1e-6]
        self.local = np.array(loc)
        self.sigma = self.fixed(loc[0])
        self.J = np.r_[np.zeros(28), np.ones(3)] * np.sign(round(self.x[6:].sum()) or 1)

    def theta(self, v):
        """-1 on span(p_i) + span(w_j), Euclidean reflection (left and right spaces are not mixed)."""
        return v - 2 * (v @ self.refl.T) @ self.refl

    def fixed(self, v):
        return (v + self.theta(v)) / 2 - np.r_[np.zeros(22), self.x] * ((v[..., 22:] @ self.x)[..., None] if v.ndim > 1 else v[22:] @ self.x)

    def null_planes(self, n, seed, box=1):
        """Random primitive null planes of I, as integer coordinates (2 x rank)."""
        rng = np.random.default_rng(seed)
        out = []
        while len(out) < n:
            a = rng.integers(-box, box + 1, size=(100000, len(self.gI)))
            a = a[(((a @ self.gI) * a).sum(1) == 0) & (np.abs(a).max(1) > 0)]
            m = a @ self.gI @ a.T
            for i in range(len(a)):
                for j in np.nonzero(m[i] == 0)[0]:
                    if j > i and np.linalg.matrix_rank(a[[i, j]]) == 2:
                        k = pari.matkerint(to_pari(a[[i, j]]))
                        out.append(from_pari(pari.matkerint(k.mattranspose())).T.astype(int))
                        break
                if len(out) >= n:
                    break
        return out

    def limit(self, z):
        """The D = 6 string at the end of the null plane z, and its four fixed points."""
        Z = z @ self.I
        a = from_pari(pari.matkerint(to_pari(integral((self.par * SIG) @ Z.T).T))).T.astype(float) @ self.par
        right = lambda v: v[:, 22:] @ self.Kf.T
        den = 360
        ker, im = pari.qflllgram(to_pari(integral((gram(a) + 2 * right(a) @ right(a).T) * den)), 4)
        assert int(pari.matsize(ker)[1]) == 2
        q = from_pari(im).T.astype(float) @ a
        gq, k = gram(q), right(q)
        assert abs(int(pari.matdet(to_pari(gq)))) == 1 and len(q) == 26
        eu = gq + 2 * k @ k.T
        c = from_pari(pari.qfminim(to_pari(integral(eu * den)), 3 * den, None, 0)[2]).T.astype(int)
        c = np.vstack([c, -c])
        kk = ((c @ k) ** 2).sum(1)
        l2 = ((c @ gq) * c).sum(1) + kk
        is_ = lambda a_, b_: (np.abs(l2 - a_) < 1e-6) & (np.abs(kk - b_) < 1e-6)
        ev, e = np.linalg.eigh(gq + k @ k.T)
        assert (ev > 1e-6).sum() == 20
        left = e[:, ev > 1e-6] * np.sqrt(ev[ev > 1e-6])
        T = integral(gram2(self.theta(q), q) @ np.linalg.inv(gq.astype(float)))
        out = {
            "Z": Z, "q": q, "gauge": c[is_(2, 0)], "hyper": c[is_(2, 1)], "left": left, "T": T,
            "tachyons": int((np.abs(l2 - kk - 1) < 1e-6)[kk < 1 - 1e-6].sum()), "free fermions": int(is_(0, 1).sum()),
        }
        out["group"] = ade(out["gauge"] @ left)
        out["n_V"], out["n_H"] = 20 + len(out["gauge"]), len(out["hyper"]) / 4
        return out

    def points(self, d):
        """Local data at the four fixed points: (shift, local gauge roots, bulk chiral multiplets that survive there, localised chiral multiplets)."""
        q, T, Z = d["q"], d["T"], d["Z"]
        n = len(q)
        fix = from_pari(pari.matkerint(to_pari((T - np.eye(n, dtype=int)).T))).T.astype(int)  # rows a with a T = a
        v = fix @ q
        zc = integral(np.linalg.lstsq(Z.T, (v - self.theta(v)).T, rcond=None)[0].T)
        assert np.abs(zc @ Z - (v - self.theta(v))).max() < 1e-6
        dual = self.fixed(q)  # projections of Gamma_6 generate the dual of the fixed lattice
        gf = (dual * np.abs(SIG)) @ dual.T
        im = from_pari(pari.qflllgram(to_pari(integral(gf * 5760)), 4)[1]).T.astype(float)
        dual = lll(im @ dual)
        fv = self.fixed(v)
        gv = gram2(fv, fv)
        disc = abs(int(pari.matdet(to_pari(integral(gv)))))
        anti = n - len(fix)
        deg = 2 ** ((anti - np.log2(disc)) / 2)
        pts = []
        k = len(self.P)  # k left bosons with a sign: zero point energy k / 16, and k oscillators of weight 1/2
        frame = np.linalg.svd(dual)[2][: len(dual)]
        for f in product((0, 1), repeat=2):
            t = np.linalg.solve(gv, (zc @ np.array(f)) / 2.0) @ fv  # t.v = f(z)/2 on the fixed lattice
            sig = self.sigma + t
            one = lambda c, sig=sig: phase(c, q, T, self.fixed, sig)
            even = one(d["gauge"])
            hy = d["hyper"]
            hy = hy[np.round((hy @ q) @ self.J).astype(int) == 1]
            rows = []
            for norm, mult in ((2 - k / 8 + 3 / 8, 1), (1 - k / 8 + 3 / 8, k)):
                u = shell(dual @ frame.T, frame @ sig, norm) @ frame
                ok = np.abs((u[:, 22:] ** 2).sum(1) - 3 / 8) < 1e-6
                rows += [w for w in u[ok & (np.abs(u @ self.J - 0.5) < 1e-6)] for _ in range(mult * round(deg))]
            pts.append({"sigma": sig, "gauge": even, "bulk": one(hy), "loc": np.array(rows), "degeneracy": deg})
        return pts

    def count(self, vs):
        """Multiplets of colour x weak x Y (highest weights) in a list of charge vectors."""
        if not len(vs):
            return Counter()
        l = np.round(np.asarray(vs)[:, :22] @ self.sm.T, 3) + 0.0
        return Counter(tuple(float(y) for y in r) for r in l if min(r[:3]) >= 0)


def gram2(a, b):
    return (a * SIG) @ b.T


def phase(c, q, T, fixed, sig):
    """States kept by theta e(v.sig): fixed vectors with phase 1, and one combination of every pair v, theta v (given by its invariant charges)."""
    img = c @ T
    same = (img == c).all(1)
    v = fixed(c @ q)
    ph = (v * SIG) @ sig
    keep = same & (np.abs(ph - np.round(ph)) < 1e-6)
    pair = ~same & np.array([tuple(a) < tuple(b) for a, b in zip(c, img, strict=True)], bool)
    return np.vstack([v[keep], v[pair]])


def commuting(v):
    """Largest set of mutually orthogonal p with p and -p in the list."""
    ks = {key(p) for p in v}
    h = [p for p in v if key(-p) in ks and key(p) > key(-p)]
    if not h:
        return []
    m = np.abs(np.array(h) @ np.array(h).T) < 1e-6
    g = nx.Graph()
    g.add_nodes_from(range(len(h)))
    g.add_edges_from((i, j) for i in range(len(h)) for j in range(i) if m[i, j])
    return [h[i] for i in max(nx.find_cliques(g), key=len)]


def ade(r):
    """Type of a simply laced root system given by Euclidean vectors."""
    if not len(r):
        return ""
    m = r @ r.T
    g = nx.Graph()
    g.add_nodes_from(range(len(r)))
    g.add_edges_from(zip(*np.nonzero(np.abs(m) > 0.5), strict=True))
    out = []
    for c in nx.connected_components(g):
        c = list(c)
        k, n = int(np.linalg.matrix_rank(r[c], tol=1e-6)), len(c)
        t = {(6, 72): "E", (7, 126): "E", (8, 240): "E"}.get((k, n)) or ("A" if n == k * (k + 1) else "D" if n == 2 * k * (k - 1) else "?")
        out.append((k, t))
    return " ".join(f"{t}{k}" for k, t in sorted(out, key=lambda s: (-s[0], s[1])))


def t3():
    b, q, _ = la.model(la.load())
    return Limit(b, sm_vectors(q))


def scan(m, seeds):
    seen = {}
    for sd in range(seeds):
        for z in m.null_planes(12, sd, 1 + sd % 3):
            d = m.limit(z)
            k = d["group"], d["n_V"], d["n_H"], d["tachyons"], d["free fermions"]
            if k not in seen:
                seen[k] = z
    return seen


if __name__ == "__main__":
    m = t3()
    print("fields", len(m.fields), "neutral commuting pairs", len(m.P), "I: rank", len(m.gI), "discriminant", pari.matsnf(to_pari(m.gI)))
    for k, z in scan(m, int(sys.argv[1]) if len(sys.argv) > 1 else 6).items():
        d = m.limit(z)
        pts = m.points(d)
        total = sum((m.count(p["loc"]) for p in pts), Counter())
        print("G6 =", k[0], "n_V, n_H =", k[1:3], "n_H - n_V =", k[2] - k[1], "tachyons, free fermions", k[3:], "localised at the four points", [len(p["loc"]) for p in pts],
              "= twisted fields of T3:", total == m.count([v for v in m.local if v @ m.J > 0]))
