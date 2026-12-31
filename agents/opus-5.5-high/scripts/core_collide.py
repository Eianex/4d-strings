"""Spin content of the four-graviton string formula, by exact fractions.

Closed residue = (left chiral residue) x (right chiral residue), summed over the
polarisations with two-particle states of total spin 0 or 2.  A side is
'b' (cost 1, bosonic) or 's' (cost 1/2, superstring).  Units: M^2 = 2n on each
chiral half, s = n, t = -n(1-x)/2.  D = N + 3, N = directions off the plane.
The strengths are polynomials in N and x: computed for few N, x and
interpolated, with one spare point of each as a check.
"""
import itertools
import sys
from fractions import Fraction as F
from math import factorial, lcm

import numpy as np

IN = ["aa;bb", "ab;ab", "ab;ba", "ij;aa", "aa;ij", "ia;aj", "aj;ia", "ai;aj", "ia;ja"]
OUT = ["cc;dd", "cd;cd", "cd;dc", "ij;cc", "cc;ij", "ic;cj", "cj;ic", "ci;cj", "ic;jc"]


def poch(t, j):
    r = F(1)
    for i in range(j):
        r *= t + i
    return r / factorial(j)


def dot(a, b):
    return np.tensordot(a, b, axes=(-1, 0))


def whole(a):
    """Integer array and common denominator: integers are much faster."""
    d = lcm(*(v.denominator for v in a.flat))
    return np.array([int(v * d) for v in a.flat], dtype=object).reshape(a.shape), d


def geometry(N, u):
    """n, n', projectors; spatial space of dimension N + 2 (plane first)."""
    d = N + 2
    x, y = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
    one = np.array([[F(int(i == j)) for j in range(d)] for i in range(d)], dtype=object)
    n = np.array([F(0), F(1)] + [F(0)] * N, dtype=object)
    m = np.array([y, x] + [F(0)] * N, dtype=object)
    return x, n, m, one - np.multiply.outer(n, n), one - np.multiply.outer(m, m)


def common(tensors):
    """The same common denominator for a dictionary of tensors."""
    w = {k: whole(v) for k, v in tensors.items()}
    d = lcm(*(v[1] for v in w.values()))
    return {k: v[0] * (d // v[1]) for k, v in w.items()}, d


def bosonic(n, x, P):
    """Chiral residue of four vectors, cost 1, index order (1, 2, 4, 3)."""
    lev, nn, mm, p, q = n, P[0], P[1], P[2], P[3]
    t = -F(lev) * (1 - x) / 2
    E2 = F(lev, 2)
    # k1 = (1; n), k2 = (1; -n), k4 = -(1; m), k3 = -(1; -m), all times E
    k = {1: nn, 2: -nn, 3: mm, 4: -mm}
    pr = {1: p, 2: p, 3: q, 4: q}
    ek = {(i, j): dot(pr[i], k[j]) for i in pr for j in k}
    ee = {(i, j): dot(pr[i], pr[j]) for i in pr for j in pr}
    # factors: (legs, tensor, number of momenta, {power of z: coeff}, power of 1/(1-z))
    ek, dk = common(ek)
    ee, de = common(ee)
    pair = [((1, 2), ee[1, 2], 0, -2, 0, 1), ((1, 3), ee[1, 3], 0, 0, 0, 1),
            ((2, 3), ee[2, 3], 0, 0, 2, 1)]
    for i in (1, 2, 3):
        pair.append(((i, 4), ee[i, 4], 0, 0, 0, 1))
    sing = [((1,), ek[1, 2], 1, -1, 0, -1), ((2,), ek[2, 1], 1, -1, 0, 1),
            ((1,), ek[1, 3], 1, 0, 0, -1), ((3,), ek[3, 1], 1, 0, 0, 1),
            ((2,), ek[2, 3], 1, 0, 1, -1), ((3,), ek[3, 2], 1, 0, 1, 1),
            ((4,), ek[4, 2], 1, 1, 0, 1), ((4,), ek[4, 3], 1, 0, 0, 1)]
    terms = pair + sing
    dim = len(nn)
    found = []
    for r in (2, 3, 4):
        for c in itertools.combinations(terms, r):
            legs = [i for f in c for i in f[0]]
            if sorted(legs) != [1, 2, 3, 4]:
                continue
            z, w = sum(f[3] for f in c), sum(f[4] for f in c)
            mom = sum(f[2] for f in c)
            j = lev - 1 - z  # z^(-s) z^z (1-z)^(-t-w): pole at s = lev
            if j < 0:
                continue
            co = poch(t + w, j) * E2 ** (mom // 2) / (dk ** mom * de ** (r - mom))
            for f in c:
                co *= f[5]
            if co == 0:
                continue
            ten = c[0][1]
            for f in c[1:]:
                ten = np.multiply.outer(ten, f[1])
            found.append((co, np.transpose(ten, [legs.index(i) for i in (1, 2, 4, 3)])))
    den = lcm(*(c.denominator for c, _ in found))
    tot = np.zeros((dim,) * 4, dtype=object)
    for co, ten in found:
        tot = tot + int(co * den) * ten
    return tot, den


def superst(n, x, P):
    """Chiral residue of four vectors, cost 1/2: t8 F^4 (t+1)...(t+n-1)/n!."""
    nn, mm, p, q = P
    t = -F(n) * (1 - x) / 2
    d = len(nn)
    k = {1: (1, nn), 2: (1, -nn), 3: (-1, mm), 4: (-1, -mm)}
    pr = {1: p, 2: p, 3: q, 4: q}
    Fm = {}
    for i in k:  # F[e, mu, nu], second index lowered; index 0 = time
        a = np.full((d, d + 1, d + 1), F(0), dtype=object)
        kk = np.array([F(k[i][0])] + list(k[i][1]), dtype=object)
        for e in range(d):
            v = np.array([F(0)] + list(pr[i][e]), dtype=object)
            a[e] = np.multiply.outer(kk, v) - np.multiply.outer(v, kk)
        a[:, :, 0] = -a[:, :, 0]
        Fm[i] = a

    Fm, dF = common(Fm)

    def two(i, j):
        return np.einsum("amn,bnm->ab", Fm[i], Fm[j])

    def four(i, j, k_, l_):
        a = np.einsum("amn,bnr->abmr", Fm[i], Fm[j])
        b = np.einsum("crs,dsm->cdrm", Fm[k_], Fm[l_])
        return np.einsum("abmr,cdrm->abcd", a, b)

    def put(ten, order):
        return np.transpose(ten, [order.index(i) for i in (1, 2, 4, 3)])

    K = np.zeros((d,) * 4, dtype=object)
    for o in ((1, 2, 3, 4), (1, 3, 2, 4), (1, 3, 4, 2)):
        K = K + 8 * put(four(*o), o)
    for o in ((1, 2, 3, 4), (1, 3, 2, 4), (1, 4, 2, 3)):
        K = K - 2 * put(np.multiply.outer(two(o[0], o[1]), two(o[2], o[3])), o)
    co = F(1, factorial(n)) * F(n, 2) ** 2
    for i in range(1, n):
        co *= t + i
    co /= dF ** 4
    return int(co.numerator) * K, co.denominator


SIDE = {"b": bosonic, "s": superst}


def samples(left, right, n, N, u):
    """(x, S0 3x3, full contraction 9x9, traces 9x9) at one point."""
    x, nv, mv, p, q = geometry(N, u)
    P = (nv, mv, p, q)
    L, dl = SIDE[left](n, x, P)
    R, dr = (L, dl) if left == right else SIDE[right](n, x, P)
    nv, d1 = whole(nv)
    mv, d2 = whole(mv)
    full = [[F(0)] * 9 for _ in range(9)]
    trace = [[F(0)] * 9 for _ in range(9)]
    for a in range(9):
        for b in range(a if N > 2 else 0, 9):  # full check of symmetry for N < 3
            i1, i2 = IN[a].split(";")
            o1, o2 = OUT[b].split(";")

            def con(i1, i2, o1, o2, vec=()):
                sub = [i1 + o1, i2 + o2] + [v[0] for v in vec]
                v = np.einsum(",".join(sub) + "->", L, R, *[v[1] for v in vec])
                for w in vec:
                    v = F(v) / (d1 if w[1] is nv else d2)
                return F(v) / (dl * dr)

            ti = [s.replace("j", "i") for s in (i1, i2)]
            to = [s.replace("i", "k").replace("j", "k") for s in (o1, o2)]
            trace[a][b] = con(*ti, *to)
            if a < 3 and b < 3:
                full[a][b] = x * x * trace[a][b]
            elif a < 3:
                full[a][b] = con(i1, i2, o1, o2, [("i", nv), ("j", nv)])
            elif b < 3:
                full[a][b] = con(i1, i2, o1, o2, [("i", mv), ("j", mv)])
            else:
                sw = str.maketrans("ij", "ji")
                full[a][b] = (con(i1, i2, o1, o2)
                              + con(i1, i2, o1.translate(sw), o2.translate(sw))) / 2
            if N > 2:
                full[b][a], trace[b][a] = full[a][b], trace[a][b]
            elif b < a:
                assert full[a][b] == full[b][a] and trace[a][b] == trace[b][a]
    # gravitons only, T_ijk = (h1 h2)_[ij] n_k: one number, up to a positive factor
    form = F(0)
    for a in range(3, 7):
        for b in range(3, 7):
            i1, i2 = IN[a].split(";")
            for flip in (0, 1):
                o = [c.translate(str.maketrans("ij", "ji")) if flip else c
                     for c in OUT[b].split(";")]
                sg = (-1) ** flip
                form += sg * x * con(i1, i2, *o)
                for back in (0, 1):  # n'_i A_ij A'_kj n_k
                    ii = [c.translate(str.maketrans("ij", "ji")) if back else c
                          for c in (i1, i2)]
                    oo = [c.replace("i", "k") for c in OUT[b].split(";")]
                    if flip:
                        oo = [c.translate(str.maketrans("kj", "jk")) for c in oo]
                    form -= sg * (-1) ** back * con(*ii, *oo, [("i", mv), ("k", nv)])
    full[0].append(form)
    return x, trace, full


def interp(xs, ys):
    """Coefficients of the polynomial through the points."""
    n = len(xs)
    c = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
    out = [F(0)] * n
    for i in range(n - 1, -1, -1):
        new = [F(0)] * n
        for k in range(n - 1):
            new[k + 1] += out[k]
        for k in range(n):
            new[k] -= xs[i] * out[k]
        new[0] += c[i]
        out = new
    return out


def moment(k, D):
    """Average of x^k over directions in D - 1 dimensions."""
    if k % 2:
        return F(0)
    r = F(1)
    for i in range(k // 2):
        r *= F(2 * i + 1, D - 1 + 2 * i)
    return r


class Kernel:
    def __init__(self, left, right, n, nN=6):
        self.N = list(range(nN))
        npts = 2 * n + 8
        data = []
        self.form = []
        for N in self.N:
            pts = [samples(left, right, n, N, F(j, npts + 1)) for j in range(1, npts + 1)]
            xs = [p[0] for p in pts]
            self.form.append(interp(xs, [p[2][0][9] for p in pts]))
            data.append([[[interp(xs, [p[w][a][b] for p in pts]) for b in range(9)]
                          for a in range(9)] for w in (1, 2)])
            assert all(data[-1][w][a][b][-1] == 0 for w in range(2)
                       for a in range(9) for b in range(9)), "degree in x"
        # the three-index channel, stored beside the spin 2 table
        form = [interp([F(v) for v in self.N], [v[k] for v in self.form]) for k in range(npts)]
        self.formpoly = form
        self.poly = [[[[interp([F(v) for v in self.N], [dd[w][a][b][k] for dd in data])
                        for k in range(npts)] for b in range(9)] for a in range(9)]
                     for w in range(2)]
        assert all(self.poly[w][a][b][k][-1] == 0 for w in range(2) for a in range(9)
                   for b in range(9) for k in range(npts)), "degree in N"

    def avg(self, w, a, b, D):
        return self.mean(self.poly[w][a][b], D)

    def mean(self, poly, D):
        s = F(0)
        for k, c in enumerate(poly):
            m = moment(k, D)
            if m:
                s += m * sum(ci * (D - 3) ** i for i, ci in enumerate(c))
        return s

    def spin0(self, D):
        return [[self.avg(0, a, b, D) for b in range(3)] for a in range(3)]

    def spin2(self, D):
        return [[self.avg(1, a, b, D) - self.avg(0, a, b, D) / (D - 1)
                 for b in range(9)] for a in range(9)]


def gravitons(D):
    """Combinations of the 3 and 9 structures made only of gravitons."""
    h = F(1, 2)
    r = F(1, D - 2)
    v0 = [h, -r, h]
    # sym-traceless M1, M2: tr M1M2 with nn; (M1 M2) symmetrised
    va = v0 + [F(0)] * 6
    vb = [F(0), -r * r, F(0)] + [F(1, 4)] * 4 + [-r, -r]
    # M -> (M+M^T)/2 - P tr M/(D-2), P = 1 - nn, and "1" drops out of spin 2
    return [v0], [va, vb]


def reduce(M, V):
    n = len(M)
    return [[sum(u[a] * M[a][b] * v[b] for a in range(n) for b in range(n)) for v in V]
            for u in V]


def signs(M):
    """(positive, zero, negative) of a symmetric matrix, exact congruence."""
    M = [row[:] for row in M]
    n = len(M)
    assert all(M[i][j] == M[j][i] for i in range(n) for j in range(n)), "symmetric"
    pos = neg = 0
    live = list(range(n))
    while live:
        piv = next((i for i in live if M[i][i] != 0), None)
        if piv is None:
            ij = next(((i, j) for i in live for j in live if M[i][j] != 0), None)
            if ij is None:
                break
            i, j = ij
            for k in range(n):
                M[i][k] += M[j][k]
            for k in range(n):
                M[k][i] += M[k][j]
            continue
        d = M[piv][piv]
        pos, neg = pos + (d > 0), neg + (d < 0)
        live.remove(piv)
        for i in live:
            f = M[i][piv] / d
            for k in live:
                M[i][k] -= f * M[piv][k]
    return pos, n - pos - neg, neg


def open_scalar(side, n, D):
    """Strength of the scalar in vector + vector on ONE side, state e1.e2."""
    ys = {}
    for N in range(4):
        xs, v = [], []
        for j in range(1, n + 6):
            x, nv, mv, p, q = geometry(N, F(j, n + 7))
            xs.append(x)
            ten, den = SIDE[side](n, x, (nv, mv, p, q))
            v.append(F(int(np.einsum("aacc->", ten)), den))
        ys[N] = interp(xs, v)
    s = F(0)
    for k in range(n + 5):
        c = interp([F(N) for N in ys], [ys[N][k] for N in ys])
        assert c[-1] == 0
        s += moment(k, D) * sum(ci * (D - 3) ** i for i, ci in enumerate(c))
    return s


def mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] += u * v
    return out


def bare(kind, n, D):
    """Spin strengths (up to positive factors) of closed formulas for scalars.

    kind 'vs': residue ((t+1)...(t+n-1))^2, massless scalars.
    kind 'tach': the four-tachyon formula of cost 1 + 1, residue ((t+2)...(t+n+2))^2.
    """
    if kind == "vs":
        fac = [[k - F(n, 2), F(n, 2)] for k in range(1, n)]
    else:
        fac = [[k - F(n + 4, 2), F(n + 4, 2)] for k in range(2, n + 3)]
    res = [F(1)]
    for f in fac:
        res = mul(mul(res, f), f)
    a = F(D - 3, 2)
    g = [[F(1)], [F(0), 2 * a]]  # Gegenbauer polynomials of index (D - 3) / 2
    for j in range(2, len(res)):
        hi = [2 * (j + a - 1) / j * c for c in [F(0)] + g[-1]]
        for i, c in enumerate(g[-2]):
            hi[i] -= (j + 2 * a - 2) / j * c
        g.append(hi)
    return [sum(c * moment(k, D) for k, c in enumerate(mul(res, q))) for q in g[: len(res)]]


def ceilings():
    """What decides without the big tables."""
    for D in range(4, 29):
        assert open_scalar("b", 1, D) == F((26 - D) * (D - 2) ** 2, 8 * (D - 1))
        assert open_scalar("s", 1, D) == F(4 * (10 - D) * (D - 2) ** 2, D - 1)
    print("one side, level 1, scalar in e1.e2, D = 4..28:")
    print("  cost 1:   (26 - D)(D - 2)^2 / (8(D - 1));  cost 1/2: 4(10 - D)(D - 2)^2 / (D - 1)")
    for kind, lo in (("vs", 1), ("tach", 0)):
        first = {}
        for n in range(lo, 9):
            bad = [(D, j) for D in range(4, 41) for j, v in enumerate(bare(kind, n, D)) if v < 0]
            first[n] = bad[0] if bad else None
        print(f"scalar formula {kind}: first (D, spin) with negative strength, D <= 40:", first)
    # control: |lambda_44|^2 = (23 - D)(D - 2)D / (18(D + 1)(D + 3)(D + 7)), arXiv:2412.13368
    for D in range(4, 41):
        v, w = bare("vs", 4, D)[4], F((23 - D) * (D - 2) * D, 18 * (D + 1) * (D + 3) * (D + 7))
        assert (v > 0) - (v < 0) == (w > 0) - (w < 0)
    # one direction e off the plane for the four vectors, cost 1, level 1
    for u in (F(1, 3), F(1, 2), F(2, 3)):
        x, nv, mv, p, q = geometry(1, u)
        ten, den = bosonic(1, x, (nv, mv, p, q))
        t = -(1 - x) / 2
        assert F(int(ten[2, 2, 2, 2]), den) == t * (t + 1) / 2 + 2
    print("cost 1, level 1, four equal polarisations off the plane: (t^2 + t + 4)/2, no real zero")


def main():
    names = {"bb": "cost 1 + 1", "ss": "cost 1/2 + 1/2", "bs": "cost 1 + 1/2"}
    if len(sys.argv) == 1 or sys.argv[1] == "open":
        ceilings()
        if len(sys.argv) > 1:
            return
    todo = [a.split(":") for a in sys.argv[1:]] or [["bb", "1"], ["ss", "1"], ["bs", "1"]]
    for lr, n in todo:
        K = Kernel(lr[0], lr[1], int(n))
        print(f"\n{names[lr]}, level {n}: (positive, zero, negative) strengths")
        print("  D | gravitons: spin 0 | spin 2 | 3-form | with partners: spin 0 | spin 2")
        for D in range(4, 29):
            v0, v2 = gravitons(D)
            m0, m2 = K.spin0(D), K.spin2(D)
            print(f" {D:2d} | {signs(reduce(m0, v0))} | {signs(reduce(m2, v2))}"
                  f" | {signs([[K.mean(K.formpoly, D)]])}"
                  f" | {signs(m0)} | {signs(m2)}", flush=True)


if __name__ == "__main__":
    main()
