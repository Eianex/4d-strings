# ruff: noqa: E501
r"""All symmetries gamma = g0 x (diagonal label group) of content 28 with W -> -W that can play the Z4^R of the MSSM.

Characters of the label group M that commute with SU(3) x SU(2), modulo hypercharge, with values of order N on the
neutral part. Y is then turned so that the H_u of the cubic top has phase 0. Conditions, in this order:
  equal: three Q equal, three u equal; free: generic up matrix of rank 3 with the H_u of the cubic top;
  index by phases, so that every extra pair can be massive: multiset(R) - multiset(1/2 - Rbar) = light fields only,
  for d/D: 3 fields, L/H (H without the top one): 3 L + H_d, e/E: 3 fields, sextet pair and weak triplet neutral masses;
  mu forbidden: H_u + H_d != 1/2.
Run: python FILE LAB.pkl N equal|free OUT.pkl
"""

import itertools
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_28_challenge_rules as cr
import numpy as np
from a2cubed_28_z4r_labels import smith


class Group:
    def __init__(self, path, sp=None):
        d = self.d = pickle.load(open(path, "rb"))
        self.sp = sp = sp or cr.Spectrum()
        n = len(sp.q)
        # M / (SM roots), exact: free 15 + Z6 + relations from the three roots
        nf, nt = d["free"].shape[1], len(d["mod"])
        rel = np.zeros((3 + nt, nf + nt), dtype=object)
        rel[:3, :nf], rel[:3, nf:] = d["root free"][:3], d["root tor"][:3]
        for k, m in enumerate(d["mod"]):
            rel[3 + k, nf + k] = m
        dd, v, _ = smith(rel)
        x = np.hstack([d["free"], d["tor"]]).astype(object) @ v
        r = len(dd)
        self.tm = [int(m) for m in dd if m > 1]
        self.tor = np.array([[int(row[k] % m) for k, m in enumerate(dd) if m > 1] for row in x], dtype=np.int64)
        f = x[:, r:].astype(np.int64)
        y = np.array([sp.y6(i) for i in range(n)] + [0])
        c = np.linalg.lstsq(f.astype(float), y.astype(float), rcond=None)[0]
        ci = np.round(c * 6).astype(np.int64)
        assert (f @ ci == 6 * y).all()
        g = np.gcd.reduce(ci)
        _, u, _ = smith((ci // g).reshape(1, -1))
        # coordinates in which Y is the first one
        ui = np.round(np.linalg.inv(u.astype(float))).astype(np.int64)
        z = f @ ui.T
        self.free, self.y = z, y
        assert (z[:, 0] * z[0:, 0] >= 0).all()
        k = [j for j in range(z.shape[1]) if np.linalg.matrix_rank(np.stack([z[:, j], y])) == 1]
        assert k == [0], k
        self.eta = np.array([int(e * 4) for e in d["eta"]] + [2])           # quarters
        assert all((e * 4).denominator == 1 for e in d["eta"])
        self.role = {}
        for m, x in enumerate(sp.fields):
            self.role.setdefault(x["role"], []).append(m)
        self.rep = np.array([x["rep"] for x in sp.fields])
        # fields per role: one component of the SM multiplet, every hidden component
        self.R = {k: [i for m in v for c, i in sp.fields[m]["comp"].items() if c[:3] == tuple(sp.fields[m]["top"][:3])]
                  for k, v in self.role.items()}
        self.neutral = np.array(cr.neutral(sp))
        t = [(m[0], m[1], m[2]) for m in itertools.product(self.role["Q"], self.role["u"], self.role["H"])
             if sp.allowed((sp.comp(m[0], 0, 1, 1), sp.comp(m[1], 0, -1, 0), sp.comp(m[2], 0, 0, -1)))]
        assert len(t) == 1
        self.top = t[0]
        assert all(sp.fields[m]["hid"] == 0 for m in self.top)

    def phases(self, xs, ts, n):
        """Integers mod D = lcm(4, n, torsion): rows = characters, columns = fields (last column W); Y not turned."""
        D = np.lcm.reduce([4, n, *self.tm])
        p = xs @ self.free[:, 1:].T * (D // n)
        for k, m in enumerate(self.tm):
            p = p + np.outer(ts[:, k], self.tor[:, k]) * (D // m)
        return (p + self.eta * (D // 4)) % D, D


def solve_mod(a, b, n):
    """All x mod n with a x = b mod n: (particular, generators, orders) or None."""
    a = np.array(a, dtype=object)
    m, k = a.shape
    d, v, _ = smith(a)
    # row operations are not stored: solve by enumeration of y with x = v y, a v = u^-1 diag
    av = a @ v
    r = len(d)
    # solve av[:, :r] y = b mod n by Gaussian elimination over integers on the diagonal of the Hermite form
    from sympy import Matrix
    from sympy.matrices.normalforms import smith_normal_decomp

    s, u, w = smith_normal_decomp(Matrix(a.tolist()))
    s, u, w = (np.array(z.tolist(), dtype=object) for z in (s, u, w))
    del av, v, r
    c = u @ np.array(b, dtype=object)
    part, gen, size = np.zeros(k, dtype=object), [], []
    for j in range(k):
        sj = s[j, j] if j < min(m, k) else 0
        g = int(np.gcd(int(sj), n))
        cj = int(c[j]) % n if j < m else 0
        if cj % g:
            return None
        if g < n:
            part[j] = cj // g * pow(int(sj) // g, -1, n // g) % (n // g)
        elif cj:
            return None
        e = np.zeros(k, dtype=object)
        e[j] = n // g
        gen.append(w @ e % n)
        size.append(g)
    for j in range(k, m):
        if int(c[j]) % n:
            return None
    return (w @ part % n).astype(np.int64), np.array(gen).astype(np.int64), size


def index(p, D, plus, minus, light):
    """Rows with multiset(plus) - multiset(1/2 - minus) >= 0 of size light; returns mask and the net counts."""
    n = len(p)
    c = np.zeros((n, D), np.int16)
    row = np.arange(n)
    for j in plus:
        c[row, p[:, j]] += 1
    for j in minus:
        c[row, (D // 2 - p[:, j]) % D] -= 1
    return c.min(1) >= 0, c


def rank3(xs, ys, h, D):
    """Is there a matching x_i + y_s(i) + h = 1/2 of three with three phases?"""
    return any(all((x + y + h - D // 2) % D == 0 for x, y in zip(xs, z, strict=True)) for z in itertools.permutations(ys))


def scan(G, n, out, mode="free", chunk=200000):
    """mode equal: three Q equal, three u equal; free: only an up matrix of generic rank 3 with the top H_u."""
    R, f = G.R, G.free[:, 1:]
    h = G.rep[G.top[2]]
    D = int(np.lcm.reduce([4, n, *G.tm]))
    found, count = {}, Counter()
    fixed = [((R["W3"][0], R["W3"][0]), 1), ((R["six"][0], R["sixb"][0]), 1)]
    if mode == "equal":
        systems = [[((R["Q"][0],), (R["Q"][1],)), ((R["Q"][0],), (R["Q"][2],)), ((R["u"][0],), (R["u"][1],)), ((R["u"][0],), (R["u"][2],))]]
    else:
        systems = [[((R["Q"][i], R["u"][s[i]], h), ()) for i in range(3)] for s in itertools.permutations(range(3))]
    systems = [[*s, *((a, ()) for a, _ in fixed)] for s in systems]
    for t in itertools.product(*(range(m) for m in G.tm)):
        t = np.array(t)
        for sy in systems:
            rows, rhs, ok = [], [], True
            for a, b in sy:                                   # sum a - sum b = 1/2 if b is empty, else 0
                v = sum(f[i] for i in a) - (sum(f[i] for i in b) if b else 0)
                c = sum(int(G.eta[i]) * (D // 4) + sum(int(G.tor[i, k] * t[k]) * (D // m) for k, m in enumerate(G.tm)) for i in a)
                c -= sum(int(G.eta[i]) * (D // 4) + sum(int(G.tor[i, k] * t[k]) * (D // m) for k, m in enumerate(G.tm)) for i in b)
                c = ((0 if b else D // 2) - c) % D
                ok &= c % (D // n) == 0
                rows.append(v)
                rhs.append(c // (D // n))
            s = solve_mod(rows, rhs, n) if ok else None
            if s is None:
                continue
            part, gen, size = s
            total = int(np.prod([int(z) for z in size]))
            count["up matrix, sextet and triplet"] += total
            for lo in range(0, total, chunk):
                k = np.arange(lo, min(total, lo + chunk))
                x = np.tile(part, (len(k), 1))
                for g, z in zip(gen, size, strict=True):
                    if z > 1:
                        x += np.outer(k % z, g)
                        k = k // z
                x %= n
                p, _ = G.phases(x, np.tile(t, (len(x), 1)), n)
                keep = p[:, -1] == D // 2                          # W -> -W exactly, not times a cube root
                p, x = p[keep], x[keep]
                count["W -> -W"] += len(p)
                nets = {}
                for a, b in (("d", "D"), ("e", "E")):               # opposite hypercharges cancel: no turn of Y needed
                    ok, c = index(p, D, R[a], R[b], 3)
                    p, x = p[ok], x[ok]
                    nets = {z: w[ok] for z, w in nets.items()} | {a: c[ok]}
                    count["index " + a] += len(p)
                ok, c = index(p, D, R["L"], [j for j in R["H"] if j != h], 4)
                p, x, c = p[ok], x[ok], c[ok]
                nets = {z: w[ok] for z, w in nets.items()}
                count["index L"] += len(p)
                for i, (pi, xi) in enumerate(zip(p, x, strict=True)):
                    key = (*xi.tolist(), *t.tolist())
                    if key in found:
                        continue
                    rest = np.repeat(np.arange(D), c[i]).tolist()
                    hu = int(pi[h])
                    if any((z + hu - D // 2) % D == 0 for z in rest):
                        count["H_u can pair with a leftover L: mu allowed"] += 1
                        continue
                    count["mu forbidden"] += 1
                    d3, e3 = (np.repeat(np.arange(D), nets[k][i]).tolist() for k in "de")
                    best = []
                    for hd in sorted(set(rest)):
                        ls = list(rest)
                        ls.remove(hd)
                        best.append((rank3(pi[R["Q"]].tolist(), d3, hd, D), rank3(ls, e3, hd, D), hd))
                    good = [b for b in best if b[0] and b[1]]
                    count["down rank 3"] += any(b[0] for b in best)
                    count["down and lepton rank 3"] += bool(good)
                    found[key] = (n, xi, t, pi, best)
    print(dict(count), flush=True)
    pickle.dump(list(found.values()), open(out, "wb"))
    return list(found.values())


def turned(G, p, D):
    """Phases as fractions with Y turned so that the top H_u has phase 0 (defined up to the centre of the SM group)."""
    h = G.rep[G.top[2]]
    a = Fr(int(p[h]), D)
    return [(Fr(int(z), D) - a * int(y) / 3) % 1 for z, y in zip(p, G.y, strict=True)]


def summary(G, p, D):
    q = turned(G, p, D)
    r = G.rep
    R = G.R
    net = {}
    half = Fr(1, 2)
    for a, b in (("Q", None), ("u", None), ("d", "D"), ("L", "H"), ("e", "E")):
        c = Counter(q[i] for i in R[a])
        if b:
            c.subtract(Counter((half - q[i]) % 1 for i in R[b] if i != r[G.top[2]]))
        net[a] = tuple(sorted((str(k), v) for k, v in c.items() if v))
    s = Counter(q[i] for i in G.neutral)
    return net, s, q


if __name__ == "__main__":
    G = Group(sys.argv[1])
    print("free", G.free.shape[1], "torsion", G.tm, "top (multiplets)", G.top, "fields", {k: len(v) for k, v in G.R.items()})
    n = int(sys.argv[2])
    F = scan(G, n, sys.argv[4], sys.argv[3])
    D = int(np.lcm.reduce([4, n, *G.tm]))
    nets = Counter()
    for f in F:
        nets[(*summary(G, f[3], D)[0].items(), "ranks", max(b[:2] for b in f[4]))] += 1
    for k, v in nets.most_common(12):
        print(v, k)
