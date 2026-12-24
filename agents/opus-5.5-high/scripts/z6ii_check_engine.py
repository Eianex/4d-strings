# ruff: noqa: E501
r"""Independent spectrum of the Z2 x Z6-II contents of z6ii-rest (task z6ii-check). Own method.

Input: data/z6ii_check_definitions.json, copied from branch local-z6ii-rest (definitions only: Gamma,
x, eta, shifts d and h, torsion k, four Standard Model weights). Its index and engine are not used.

Method. eta is a rotation w of the right E6, inside its Weyl group and without fixed vectors, so every
lift of it is conjugate in the group E6 to a shift V of the maximal torus (`right_shift` finds V). With
W = (h; V, phi), phi = (0, 1/6, 1/3, -1/2) on the bosonised right fermions (r in V + S of D4),
eta is a pure shift, and the only rotation left is the left involution x. Products are left minus right
and U = a d + b W is the shift of the sector x^a eta^b:
  a = 0: p in Gamma + b W;             eta: e(W.(p - U/2));
         x exchanges p and x p; on p = x p it is e(d.p - b d.h - b k / 2) times the oscillator sign;
  a = 1: p in (projection of Gamma on x = 1) + d + b W, D = sqrt(2^8 / det I) copies, vacuum
         energy +1/2; eta: e(W.(p - U/2) + t), t = d.h/2 + k/2; x eta^b = e(L0 - Lbar0) = 1.
The right momentum (P, r) is conserved exactly by couplings, because x does not touch the right side.
Short vectors: `short` of det192_check_spectrum.py; the rest is written for this twist.

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [CONTENT ...]   (default 3)
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp
from det192_check_spectrum import E6, short
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

DATA = Path(__file__).resolve().parents[1] / "data/z6ii_check_definitions.json"
PHI = np.array([0, 1 / 6, 1 / 3, -1 / 2])
EPS = 1e-6
ZERO = (0,) * 14
NAMES = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L",
         (0, 0, 0, 6): "e", (0, 0, 0, 0): "1", (1, 1, 0, 0): "octet", (0, 0, 2, 0): "triplet"}


def frac(m):
    return np.array([[Fr(x) for x in r] for r in m], dtype=object)


def is_int(x):
    x = np.asarray(x, float)
    return np.abs(x - np.round(x)) < EPS


def ints(x):
    x = np.asarray(x, float)
    assert is_int(x).all(), np.abs(x - np.round(x)).max()
    return np.round(x).astype(np.int64)


def conj(q):
    return tuple(-x for x in q)


def reduce_rows(a, w):
    """Integer row reduction on the first w columns: (pivot rows, rows left over)."""
    a, out = [list(map(int, r)) for r in a], []
    for c in range(w):
        while len(nz := [r for r in a if r[c]]) > 1:
            piv = min(nz, key=lambda r: abs(r[c]))
            for r in nz:
                if r is not piv:
                    k = r[c] // piv[c]
                    r[:] = [x - k * y for x, y in zip(r, piv, strict=True)]
        if nz:
            out.append(nz[0])
            a = [r for r in a if r is not nz[0]]
    return out, a


def kernel(m):
    """Integer basis (rows) of {z : z m = 0}."""
    w = len(m[0])
    a = [[*r, *(int(i == j) for j in range(len(m)))] for i, r in enumerate(m)]
    return np.array([r[w:] for r in reduce_rows(a, w)[1]], dtype=np.int64)


def lattice_basis(rows, den):
    """Reduced basis (exact LLL on the coordinates) of independent rows with entries in Z/den."""
    a = ints(np.array(rows, float) * den).tolist()
    m = DomainMatrix([[ZZ(x) for x in r] for r in a], (len(a), len(a[0])), ZZ)
    return np.array(m.lll().to_Matrix().tolist(), float) / den


def norms(x, form):
    return np.einsum("ni,ij,nj->n", x, form, x)


def coset(v, top):
    """Vectors of (E6 root lattice) + v with norm <= top; v in simple-root coordinates."""
    return short(np.eye(6), E6.astype(float), np.asarray(v, float), top)


def right_shift():
    """[(Kac labels, V, number of invariant roots)]: every torus element of order 6 of E6 whose sectors
    have the vacuum energies of a rotation by (1/6, 1/3, 1/2), of its square and of its cube."""
    inv = np.linalg.inv(E6)
    roots = coset(np.zeros(6), 2.)
    roots = roots[np.abs(norms(roots, E6) - 2) < EPS]
    assert len(roots) == 72
    marks = np.round(roots[np.argmax(roots.sum(1))]).astype(int)      # highest root
    assert sorted(marks) == [1, 1, 2, 2, 2, 3]
    want = [sum(x * (1 - x) for x in ((k * t) % 1 for t in (1 / 6, 1 / 3, 1 / 2)))
            for k in (1, 2, 3)]
    out = []
    for s in itertools.product(*(range(6 // m + 1) for m in marks)):
        s0 = 6 - int(marks @ s)
        if s0 < 0:
            continue
        v = inv @ np.array(s) / 6
        low = [min(norms(y, E6).min() if len(y := coset(k * v + c * inv[0], 1.4)) else 9
                   for c in range(3)) for k in (1, 2, 3)]
        if np.abs(np.array(low) - want).max() < EPS:
            out.append(((s0, *s), v, int(is_int(roots @ E6 @ v).sum())))
    return out


def fermions(b, spinor):
    n = np.stack(np.meshgrid(*[np.arange(-3, 4)] * 4, indexing="ij"), -1).reshape(-1, 4)
    n = n[n.sum(1) % 2 == (0 if spinor else 1)]
    r = n + spinor / 2 + b * PHI
    return r[(r * r).sum(1) < 1 + EPS]


class Model:
    def __init__(self, rec, form, shifts, torsion=None):
        self.rec = rec
        self.k = int(rec["torsion k"]) if torsion is None else torsion
        # ---- exact checks of the definition
        b, f = frac(rec["basis"]), frac(form)
        g = b @ f @ b.T
        assert all(x.denominator == 1 for x in g.ravel()) and all(x % 2 == 0 for x in np.diag(g))
        assert (g == frac(rec["gram"])).all() and abs(sp.Matrix(g.astype(int)).det()) == 1
        assert not f[:24, 24:].any() and (f[24:, 24:] == -E6).all()
        x, w = (frac(rec[n]).astype(int) for n in ("x", "eta"))
        gi, one = g.astype(int), np.eye(28, dtype=int)
        assert (x @ gi @ x.T == gi).all() and (w @ gi @ w.T == gi).all() and (x @ x == one).all()
        assert (np.linalg.matrix_power(w, 6) == one).all() and (x @ w == w @ x).all()
        assert not ((x - one) @ b)[:, 24:].any() and not ((w - one) @ b)[:, :24].any()
        assert not (np.diag(x @ gi) % 2).any(), "x doubles its order"
        assert (np.linalg.eigvalsh(gi.astype(float)) > 0).sum() == 22 and np.trace(x) == 28 - 16
        ev = np.angle(np.linalg.eigvals(w.astype(float))) * 3 / np.pi
        assert Counter(np.abs(np.round(ev)).astype(int).tolist()) == {0: 22, 1: 2, 2: 2, 3: 2}
        d, h = (frac([rec[n]])[0] @ b for n in ("shift x", "shift eta"))
        assert not d[24:].any() and not h[24:].any()
        d, h, fl = d[:24], h[:24], f[:24, :24]
        dd, dh, hh = d @ fl @ d, d @ fl @ h, h @ fl @ h
        self.conditions = {"d^2": str(dd), "d.h": str(dh), "h^2": str(hh)}
        assert dd.denominator == 1 and (6 * dh).denominator == 1 and (3 * hh).denominator == 1
        # ---- floats from here on, always compared with integers
        self.b, self.fl = b.astype(float), fl.astype(float)
        self.d, self.h, self.dh = d.astype(float), h.astype(float), float(dh)
        pinv = np.linalg.pinv(self.b)
        wr = (pinv @ w @ self.b)[24:, 24:]
        assert is_int(wr - np.eye(6)).all()                    # trivial on E6*/E6: Weyl element
        # Gamma = union over c of (L' + c g ; E6 + c omega)
        self.left = lattice_basis(kernel(ints(6 * self.b[:, 24:])) @ b[:, :24], 6)
        self.gleft = self.left @ self.fl @ self.left.T
        assert len(self.left) == 22 and abs(sp.Matrix(ints(self.gleft)).det()) == 3
        i = next(i for i in range(28) if not is_int(self.b[i, 24:]).all())
        self.gl, self.gr = self.b[i, :24], self.b[i, 24:]
        self.xa = (pinv @ x @ self.b)[:24, :24]
        self.v = None
        for s, v, _ in shifts:                                   # 6 W in Gamma, 3 W^2 integer
            if self.in_gamma(np.concatenate([6 * self.h, 6 * v])):
                self.v, self.kac, self.w2 = v, s, float(hh) - v @ E6 @ v - PHI @ PHI
                break
        assert self.v is not None and is_int(3 * self.w2), "level matching of eta"
        assert self.in_gamma(np.concatenate([2 * self.d, np.zeros(6)]))
        # x-fixed part
        xl = ints(self.coords(self.left @ self.xa))
        self.fix = lattice_basis(kernel(xl - np.eye(22, dtype=int)) @ self.left, 6)
        assert len(self.fix) == 14
        self.gfi = np.linalg.inv(self.fix @ self.fl @ self.fix.T)
        inv = kernel(x - one)
        self.deti = abs(sp.Matrix(inv @ gi @ inv.T).det())
        self.deg = int(ints((2.**8 / float(self.deti))**.5))
        self.pr = (np.eye(24) + self.xa) / 2
        z = ints(2 * self.left @ self.pr @ self.fl @ self.fix.T)
        z = lattice_basis(np.array(reduce_rows(z, 14)[0], float), 1)
        self.proj = lattice_basis(z / 2 @ self.gfi @ self.fix, 12)
        assert len(self.proj) == 14
        self.sm = frac(rec["charges"]).astype(float)
        self.wsm = self.gfi @ self.fix @ self.sm.T / 36

    def coords(self, y):
        return y @ self.fl @ np.linalg.solve(self.gleft, self.left).T

    def in_gamma(self, y):
        z = np.linalg.lstsq(self.b.T, y, rcond=None)[0]
        return bool(np.abs(z @ self.b - y).max() < EPS and is_int(z).all())

    def charge(self, p):
        """Integer charges 36 p.f_i, f_i the basis of the x-fixed part of L'."""
        return ints(36 * p @ self.fl @ self.fix.T)

    def right(self, b, c, top=1.):
        """Rows (P, r) with P^2 + r^2 <= top in class c, and their norms."""
        fer = np.vstack([fermions(b, 0), fermions(b, 1)])
        y = coset(c * self.gr + b * self.v, top)
        tot = norms(y, E6)[:, None] + (fer * fer).sum(1)[None]
        i, j = np.nonzero(tot < top + EPS)
        return np.hstack([y[i], fer[j]]), tot[i, j]

    def eta_phase(self, a, b, p, q):
        """Matrix (left momenta, right momenta) of the phase of eta."""
        return (p @ self.fl @ self.h)[:, None] - (q[:, :6] @ E6 @ self.v + q[:, 6:] @ PHI)[None] \
            - (a * self.dh + b * self.w2) / 2 + a * (self.dh + self.k) / 2

    def points(self, a, b, c, top):
        s = c * self.gl + b * self.h
        if a == 0:
            return short(self.left, self.fl, self.coords(s), top)
        s, m = (s + self.d) @ self.pr, self.proj
        return short(m, self.fl, s @ self.fl @ m.T @ np.linalg.inv(m @ self.fl @ m.T), top)

    def left_states(self, a, b, c):
        """(momenta, oscillator labels, numbers): massless on the left, x imposed when a = 0."""
        if a == 1:
            p = self.points(1, b, c, 1.)
            n = norms(p, self.fl)
            one, nul = p[np.abs(n - 1) < EPS], p[n < EPS]
            return (np.vstack([one, nul]), [""] * len(one) + ["twisted"] * len(nul),
                    [self.deg] * len(one) + [8 * self.deg] * len(nul))
        p = self.points(0, b, c, 2.)
        n, q = norms(p, self.fl), p @ self.xa
        eig = p @ self.fl @ self.d - b * self.dh - b * self.k / 2
        out, osc, num = [], [], []
        for i in np.flatnonzero(np.abs(n - 2) < EPS):
            df = np.flatnonzero(np.abs(p[i] - q[i]) > EPS)
            if len(df):
                take = p[i][df[0]] > q[i][df[0]]
            else:
                assert is_int(2 * eig[i])
                take = bool(is_int(eig[i]))
            if take:
                out, osc, num = [*out, p[i]], [*osc, ""], [*num, 1]
        for i in np.flatnonzero(n < EPS):
            plus = bool(is_int(eig[i]))
            out, osc, num = [*out, p[i]], [*osc, "Cartan"], [*num, 14 if plus else 8]
            if plus:
                out, osc, num = [*out, p[i]], [*osc, "spacetime"], [*num, 2]
        return np.array(out).reshape(-1, 24), osc, num

    def spectrum(self):
        """Rows (charge, a, b, right (P, r), oscillator, number, p_L) of all massless states; also
        the number of candidates for tachyons."""
        self.rows, self.tachyons, self.negative = [], 0, 0
        for b in range(6):
            for c in range(3):
                q, n = self.right(b, c)
                zero = np.abs(n - 1) < EPS
                for a in (0, 1):
                    p, osc, num = self.left_states(a, b, c)
                    if len(p) and zero.any():
                        ph = self.eta_phase(a, b, p, q[zero])
                        assert is_int(6 * ph).all(), "eta phase"
                        ch = self.charge(p)
                        for i, j in zip(*np.nonzero(is_int(ph)), strict=True):
                            self.rows.append((tuple(ch[i].tolist()), a, b, q[zero][j], osc[i],
                                              num[i], p[i]))
                    for t in np.unique(np.round(n[~zero], 6)):   # right energy (t - 1)/2 < 0
                        self.negative += 1
                        size = t + 1 - a                         # p_L^2 + 2 N
                        if size < -EPS:
                            continue
                        p2 = self.points(a, b, c, size)
                        lev = (size - norms(p2, self.fl)) / 2 * (1 + a)
                        p2 = p2[is_int(lev)]
                        if len(p2):
                            ph = self.eta_phase(a, b, p2, q[np.abs(n - t) < 1e-5])
                            self.tachyons += int(is_int(ph).sum())
        return self.rows

    def weights(self, q):
        """(t1, t2, t3, 6Y) of integer charges (rows)."""
        return ints(np.asarray(q, float) @ self.wsm)


def analyse(m):
    """Sorts the massless states; m.vec, m.chi, m.chiral (left-handed), m.scalars."""
    grav, vec, gau, chi, bos = Counter(), Counter(), Counter(), Counter(), Counter()
    m.chiral, m.scalars, sectors = [], [], Counter()
    rows = m.spectrum()
    for q, a, b, pr, osc, n, p in rows:
        r = np.round(pr[6:] * 6).astype(int)
        if osc == "spacetime":
            if abs(r[0]) == 3:
                grav[int(r[0]), a, b, tuple(r[1:].tolist())] += n
            continue
        if r[0] == 6:
            vec[q] += n
            sectors[a, b] += n
        elif r[0] == 3:
            if np.abs(pr[:6]).max() < EPS and r.tolist() == [3, 3, 3, 3]:
                gau[q] += n
            else:
                chi[q] += n
                m.chiral.append((q, a, b, pr, osc, n, p))
        elif r[0] == 0:
            bos[q] += n
            m.scalars.append((q, a, b, pr, osc, n, p))
    keys = set(chi) | {conj(q) for q in chi} | set(bos)
    m.vec, m.chi = vec, chi
    return {"tachyons": m.tachyons, "negative right levels": m.negative,
            "gravitini (6 r0, a, b, 6 r)": dict(grav),
            "bosons = fermions": all(bos[q] == chi[q] + chi[conj(q)] for q in keys) and vec == gau,
            "neutral vectors": vec[ZERO], "vectors": sum(vec.values()), "by sector": dict(sectors)}


def green_schwarz(m, chi):
    """(error of sum n p p p = sym(T g)/12, largest entry, |T|, error without one field)."""
    ch, g = np.linalg.cholesky(m.gfi), np.eye(14)
    x, n = np.array(list(chi), float) / 36 @ ch, np.array(list(chi.values()), float)

    def err(n):
        a, t = np.einsum("a,ai,aj,ak->ijk", n, x, x, x, optimize=True), n @ x
        s = sum(np.einsum(s, t, g) for s in ("i,jk->ijk", "j,ik->ijk", "k,ij->ijk"))
        return float(np.abs(a - s / 12).max()), float(np.abs(a).max()), float(np.linalg.norm(t))
    n1 = n.copy()
    n1[int(np.argmax((x * x).sum(1)))] -= 1
    return *err(n), err(n1)[0]


def algebra(m):
    """[(rank, number of roots, root norms, roots)] of the simple factors."""
    roots = [q for q in m.vec if any(q)]
    r = np.array(roots, float) / 36
    g = r @ m.gfi @ r.T
    todo, out = set(range(len(r))), []
    while todo:
        comp, new = set(), {min(todo)}
        while new:
            comp |= new
            new = {int(j) for i in new for j in np.flatnonzero(np.abs(g[i]) > EPS)} - comp
        todo -= comp
        i = sorted(comp)
        out.append((int(np.linalg.matrix_rank(r[i], tol=1e-6)), len(i),
                    sorted(set(np.round(np.diag(g)[i], 4).tolist())), [roots[j] for j in i]))
    return sorted(out, key=lambda t: t[:3])


def su3(l1, l2):
    """Weights (Dynkin labels) of the irreducible representation (l1, l2)."""
    lam, out = (l1 + l2, l2, 0), Counter()
    for a in range(lam[1], lam[0] + 1):
        for b in range(lam[2], lam[1] + 1):
            for c in range(b, a + 1):
                n = c, a + b - c, sum(lam) - a - b
                out[n[0] - n[1], n[1] - n[2]] += 1
    return out


def decompose(weights):
    """Counter of highest weights (t1, t2, t3, 6Y) of SU(3) x SU(2) x U(1)."""
    w, out = Counter(weights), Counter()
    for t in sorted(w, key=lambda t: (-t[0] - t[1], -t[2], t)):
        n = w[t]
        if n <= 0 or min(t[:3]) < 0:
            continue
        out[t] += n
        for (a, b), k in su3(t[0], t[1]).items():
            for j in range(-t[2], t[2] + 1, 2):
                w[a, b, j, t[3]] -= n * k
    assert not any(w.values()), {k: v for k, v in w.items() if v}
    return out


def bar(t):
    return t[1], t[0], t[2], -t[3]


def name(t):
    return NAMES.get(t) or (NAMES[bar(t)] + "~" if bar(t) in NAMES else str(t))


def content(m, chi):
    w = Counter()
    for t, n in zip(m.weights(list(chi)).tolist(), chi.values(), strict=True):
        w[tuple(t)] += n
    return decompose(w)


def integral(m):
    """Electric charge integer for colour singlets, and triality rule, on EVERY momentum of every sector:
    x-projected Gamma, d and h. Functional: Q + (t1 - t2)/3 with Q = t3/2 + Y."""
    f = lambda w: w[..., 2] / 2 + w[..., 3] / 6 + (w[..., 0] - w[..., 1]) / 3    # noqa: E731
    gen = np.vstack([m.b[:, :24], m.d, m.h]) @ m.pr
    w = gen @ m.sm.T
    return bool(is_int(f(w)).all() or is_int(w[:, 2] / 2 + w[:, 3] / 6
                                             - (w[:, 0] - w[:, 1]) / 3).all()), w


def report(rec, form, shifts, k):
    m = Model(rec, form, shifts, k)
    res = analyse(m)
    print("torsion", k, "| V", m.kac, "| W^2", Fr(m.w2).limit_denominator(1000), m.conditions,
          "| det I", m.deti, "copies", m.deg)
    print("  ", res)
    by = Counter()
    for _, a, b, _, _, n, _ in m.chiral:
        by[a, b] += n
    print("   left-handed states by sector", dict(sorted(by.items())), sum(by.values()))
    print("   algebra (rank, roots, norms)", [x[:3] for x in algebra(m)])
    print("   Green-Schwarz: error {:.1e}, largest {:.3f}, |T| {:.4f}, without one field {:.2f}".format(
        *green_schwarz(m, m.chi)))
    print("   integral charge for every momentum", integral(m)[0])
    vw = Counter()
    for q, n in m.vec.items():
        if any(q):
            vw[tuple(m.weights([q])[0].tolist())] += n
    print("   charged vectors by weight", dict(vw))
    c = content(m, m.chi)
    print("   content", dict(sorted((name(t), n) for t, n in c.items())))
    print("   net", {name(t): n - c[bar(t)] for t, n in c.items() if n > c[bar(t)]})
    return m


def main(which):
    data = json.loads(DATA.read_text(encoding="utf8"))
    shifts = right_shift()
    print("shifts V equivalent to eta (Kac labels, invariant roots):", [(s, n) for s, _, n in shifts])
    for rec in data["models"]:
        if rec["content"] in which:
            print("\n== content", rec["content"], rec["group"], "| pairs of z6ii-rest", rec["pairs"])
            report(rec, data["form"], shifts, int(rec["torsion k"]))


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1:]] or [3])
