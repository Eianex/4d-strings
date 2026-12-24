r"""Independent check of reading 0 of rank12-order2: definition, modular invariance, spectrum.

Input (data/rank12_check_model.json): Gram matrices of the left and right parts of Gamma, theta, the
shift h, the half roots and F. No index, engine or breaking script of that branch is used.

theta = shift h in I (rank 18, det 3, left), rotation of order 3 of the other four left directions,
phi = (1/6, 1/6, -1/3) on the right. L' = vectors of Gamma without right part, rank 22. For
gcd(k, n, 6) < 3 only I = L'^theta contributes, with classes I*/I = Z3:
    Z[k,n] = eta^-20 sum_c f_c[k,n] BL[k,n] conj(u_c[k,n] h[k,n] B[k,n]),
    f_c[k,n] = sum_{p in I + c g + k h} q^(p^2/2) e(n p.h - n k h^2/2),  BL: 2 left bosons.
u[0,n] = (1, 0, 0); the rest follows from S and T, all paths compared. The orbit (0,3), (3,0), (3,3)
has no left rotation; it lives on I_3 = Gamma^(theta^3), signature (22, 2): Z[3,0] is a sum over
I_3* + 3 h with coefficient D_3 = 4 / sqrt(det I_3). (det 192 had the right lattice E6, here it has
det 27, so plane_orbit of that check does not apply and is not used.)
From det192_check_spectrum.py (branch local-det192-check): short vectors and right movers.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE        (under 100 MB)
"""

import json
from collections import Counter
from fractions import Fraction as Fr
from math import lcm
from pathlib import Path

import det192_check_spectrum as d1
import numpy as np
from det192_check_spectrum import PHI, TT, back, boson, bosons, constant, e, eta, short

DATA = Path(__file__).resolve().parents[1] / "data/rank12_check_model.json"
HALF, THIRD = Fr(1, 2), Fr(1, 3)
P2 = sum(x * x for x in PHI)


def int_kernel(m):
    """Basis (rows) of the integer x with x m = 0, by integer row operations."""
    a = [[*map(int, r), *(int(i == j) for j in range(len(m)))] for i, r in enumerate(m)]
    w, top = len(m[0]), 0
    for c in range(w):
        while True:
            nz = [i for i in range(top, len(a)) if a[i][c]]
            if not nz:
                break
            i = min(nz, key=lambda j: abs(a[j][c]))
            a[top], a[i] = a[i], a[top]
            for j in range(top + 1, len(a)):
                q = a[j][c] // a[top][c]
                if q:
                    a[j] = [x - q * y for x, y in zip(a[j], a[top], strict=True)]
            if not any(a[j][c] for j in range(top + 1, len(a))):
                top += 1
                break
    return np.array([r[w:] for r in a[top:]], dtype=np.int64)


def left_osc(k, n, top=3):
    """{3 N: trace} of the two rotated complex left bosons, oscillators only."""
    a, b = Fr(k % 3, 3), n / 3
    out = np.zeros(top + 1, complex)
    out[0] = 1
    for _ in range(2):
        for m in range(top + 1):
            for x, s in ((m + a, 1), (m + 1 - a, -1)):
                j = int(3 * x)
                if 0 < j <= top:
                    for i in range(j, top + 1):
                        out[i] += e(s * b) * out[i - j]
    return out


def left_part(k, n, t):
    return (boson(Fr(k, 3), Fr(n, 3), t))**2 / eta(t)**20


def coefficients(v2, g2):
    """{(k, n): u} for gcd(k, n, 6) < 3, worst disagreement, closed paths. g2 = g^2 for I*/I."""
    s3 = np.array([[e(Fr(c * d) * g2) for d in range(3)] for c in range(3)]) / np.sqrt(3)
    t3 = np.array([e(-c * c * g2 / 2) for c in range(3)])
    u = {(0, n): np.array([1, 0, 0], complex) for n in (1, 2, 4, 5)}
    todo, worst, tests = list(u), 0., 0
    while todo:
        k, n = todo.pop()
        for step in "ST":
            if step == "S":
                k1, n1 = n, -k
                zr = constant([bosons(k, n, -1 / t) * (-1j * t)**3 for t in TT],
                              [bosons(k1, n1, t) for t in TT])
                zl = constant([left_part(k, n, -1 / t) * (-1j * t)**10 for t in TT],
                              [left_part(k1, n1, t) for t in TT])
                new = u[k, n] @ s3 * zr * np.conj(zl)
            else:
                k1, n1 = k, n + k
                zr = constant([bosons(k, n, t + 1) for t in TT], [bosons(k1, n1, t) for t in TT])
                zl = constant([left_part(k, n, t + 1) for t in TT],
                              [left_part(k1, n1, t) for t in TT])
                new = -u[k, n] * t3 * zr * np.conj(zl)
            new = new * back(k1, n1, P2) * np.conj(back(k1, n1, v2))
            at = k1 % 6, n1 % 6
            if at in u:
                worst, tests = max(worst, np.abs(u[at] - new).max()), tests + 1
            else:
                u[at] = new
                todo.append(at)
    assert len(u) == 32
    return u, worst, tests


class Model:
    def __init__(self):
        r = json.loads(DATA.read_text())
        gl, gr = (np.array([[Fr(x) for x in y] for y in r[k]], dtype=object)
                  for k in ("gram left", "gram right (positive)"))
        th = np.array(r["theta"], dtype=object)
        g = gl - gr
        # Gamma even unimodular of signature (22, 6), theta an isometry of each side, order 6
        assert all(x.denominator == 1 for x in g.ravel()) and all(x % 2 == 0 for x in np.diag(g))
        g = g.astype(int)
        self.g = g
        fl, fr = gl.astype(float), gr.astype(float)
        assert abs(abs(np.linalg.det(g.astype(float))) - 1) < 1e-6
        ev = np.linalg.eigvalsh(fl), np.linalg.eigvalsh(fr)
        assert [int((x > 1e-9).sum()) for x in ev] == [22, 6] and min(x.min() for x in ev) > -1e-9
        assert (th @ gl @ th.T == gl).all() and (th @ gr @ th.T == gr).all()
        t = th.astype(int)
        pw = [np.linalg.matrix_power(t, i) for i in range(7)]
        one = np.eye(28, dtype=int)
        self.order = next(i for i in range(1, 7) if (pw[i] == one).all())
        # no order doubling: x.theta^3 x even on Gamma
        self.doubling = bool((np.diag(pw[3] @ g) % 2).any())
        # L' = left vectors, R' = right vectors, I = invariant vectors
        dr, dl = (lcm(*[x.denominator for x in m.ravel()]) for m in (gr, gl))
        ker = int_kernel((gr * dr).astype(int))
        self.left = np.round(d1.lll(ker @ g @ ker.T)).astype(int) @ ker
        rgt = int_kernel((gl * dl).astype(int))
        self.gleft = self.left @ g @ self.left.T
        gright = -(rgt @ g @ rgt.T)
        inv = np.array(r["I"])
        ker = int_kernel(t - one)
        c = np.round(ker @ g @ inv.T @ np.linalg.inv((inv @ g @ inv.T).astype(float))).astype(int)
        assert (c @ inv == ker).all() and abs(round(np.linalg.det(c.astype(float)))) == 1
        assert not (inv.astype(object) @ gr != 0).any()
        self.i, self.gi = inv, inv @ g @ inv.T
        self.rank = len(inv)

        def angles(b):
            m = np.round(b @ t @ g @ b.T @ np.linalg.inv((b @ g @ b.T).astype(float)), 9)
            z = np.angle(np.linalg.eigvals(m)) * 3 / np.pi
            return dict(sorted(Counter(np.abs(np.round(z)).astype(int).tolist()).items()))
        self.frame = {"det L'": round(np.linalg.det(self.gleft)), "det right": round(
            np.linalg.det(gright)), "right roots": len(self.norm2(np.eye(6), gright)),
            "right angles / (1/6)": angles(rgt), "left angles / (1/6)": angles(self.left),
            "rank I": self.rank, "det I": round(np.linalg.det(self.gi)),
            "order": self.order, "order doubling": self.doubling}
        f = self.frame
        assert f["det I"] == 3 and f["det L'"] == f["det right"]
        assert f["right angles / (1/6)"] == {1: 4, 2: 2}
        assert f["left angles / (1/6)"] == {0: 18, 2: 4}
        assert self.order == 6 and not self.doubling
        self.h6 = np.array(r["6 h"])
        self.v2 = Fr(int(self.h6 @ self.gi @ self.h6), 36)
        gin, self.readings = np.linalg.inv(self.gi.astype(float)), {}
        for name, x in next(v for k, v in r.items() if k.startswith("readings")).items():
            c = np.array(x["halves"])
            assert np.abs(c - np.round(c)).max() == 0
            self.readings[int(name)] = np.array(x["F"]), c.astype(int)   # coordinates of I
        self.gin = gin
        self.gu, self.g2 = self.glue(self.gi)
        # M = vectors of I_3* without right part (rank 22), rows over den3 in coordinates of Gamma
        f3 = int_kernel(pw[3] - one)
        g3 = f3 @ g @ f3.T
        self.det3 = abs(round(np.linalg.det(g3.astype(float))))
        adj = np.round(self.det3 * np.linalg.inv(g3.astype(float))).astype(int)
        assert (adj @ g3 == self.det3 * np.eye(len(f3), dtype=int)).all()
        b3 = adj @ f3
        z = int_kernel(b3.astype(object) @ (gr * dr))
        m = z @ b3 / self.det3
        self.m3 = np.round(d1.lll(m @ g @ m.T)) @ m
        assert self.m3.shape == (22, 28)

    @staticmethod
    def norm2(b, form):
        x = short(b, form.astype(float), np.zeros(len(b)), 2.)
        return x[np.abs(np.einsum("ni,ij,nj->n", x, form, x) - 2) < 1e-6]

    @staticmethod
    def glue(gram):
        """(coordinates of a generator g of the dual modulo the lattice, g^2)."""
        gi = np.round(3 * np.linalg.inv(gram.astype(float))).astype(int)
        i = next(i for i in range(len(gram)) if (gi[i] % 3).any())
        return gi[i] / 3, Fr(int(gi[i, i]), 3) % 2

    def charge(self, x):
        """6 p.b_i for p in coordinates of I."""
        q = 6 * x @ self.gi
        assert np.abs(q - np.round(q)).max(initial=0) < 1e-4
        return np.round(q).astype(int)

    def points(self, k, top):
        """(charge, p^2, class) of the p in I* + k h with p^2 <= top."""
        x = short(self.gin, self.gi.astype(float), k * self.h6 / 6 @ self.gi, top)
        n = np.einsum("ni,ij,nj->n", x, self.gi, x)
        z = 3 * (x - k * self.h6 / 6) @ self.gi @ self.gu        # 3 c g^2 mod 3
        c = np.round(z).astype(int)
        assert np.abs(z - c).max(initial=0) < 1e-5
        return self.charge(x), n, c * pow(int(3 * self.g2), -1, 3) % 3

    def whole(self, k):
        """Charges of the p of norm 2 in L' (k = 0) or M + 3 h (k = 3), rank 22."""
        b = (self.left if k == 0 else self.m3).astype(float)
        form, h = b @ self.g @ b.T, k * self.h6 / 6 @ self.i
        s = h @ self.g @ b.T @ np.linalg.inv(form)
        x = short(np.eye(22), form, s, 2.)
        x = x[np.abs(np.einsum("ni,ij,nj->n", x, form, x) - 2) < 1e-6]
        return self.charge(x @ b @ self.g @ self.i.T @ self.gin)

    def orbit3(self):
        """(u[3,0], u[3,3], error of the closed path (3,0) -> (3,3) -> (3,6))."""
        z = constant([bosons(0, 3, -1 / t) * (-1j * t)**4 for t in TT],
                     [bosons(3, 0, t) for t in TT])
        d0 = z / np.sqrt(self.det3)
        z = constant([bosons(3, 0, t + 1) for t in TT], [bosons(3, 3, t) for t in TT])
        y = constant([bosons(3, 3, t + 1) for t in TT], [bosons(3, 6, t) for t in TT])
        again = d0 * z * y * back(3, 6, P2) * np.conj(back(3, 6, self.v2))
        return d0, -d0 * z, abs(again - d0)

    def spectrum(self):
        u, self.worst, self.tests = coefficients(self.v2, self.g2)
        *u3, self.again3 = self.orbit3()
        assert abs(u3[0] - round(u3[0].real)) < 1e-9
        self.u, self.d = u, {k: abs(u[k, 0]).round(9).tolist() for k in (1, 2)}
        self.d3 = u3[0].real
        v = self.h6
        states, neutral = [], []
        for k in range(6):
            tr = {}                                              # (charge) -> traces n = 0..5
            hq = lambda q: (q @ v) / 36                          # noqa: E731   p.h
            if k in (0, 3):
                q = self.whole(k)
                for m in (0, 3):
                    ph = e(m * hq(q) - m * k * float(self.v2) / 2)
                    ph = ph * (np.conj(u3[m // 3]) if k else 1)
                    for a, z in zip(q, ph, strict=True):
                        tr.setdefault(tuple(a.tolist()), np.zeros(6, complex))[m] += z
                rest, tops = (1, 2, 4, 5), 2.
            else:
                rest, tops = range(6), 14 / 9
            q, n, c = self.points(k, tops)
            for m in rest:
                osc = left_osc(k, m)
                lev = (tops - n) / 2 * 3
                j = np.round(lev).astype(int)
                ok = np.abs(lev - j) < 1e-6
                ph = e(m * hq(q) - m * k * float(self.v2) / 2) * np.conj(u[k, m][c])
                if k == 0:
                    ok &= j == 0
                for a, z in zip(q[ok], (ph[ok] * osc[j[ok]]), strict=True):
                    tr.setdefault(tuple(a.tolist()), np.zeros(6, complex))[m] += z
            keys = list(tr)
            mat = np.array([tr[x] for x in keys]).reshape(-1, 6)
            for r, fermion in d1.right_states(k):
                rp = sum(a * b for a, b in zip(r, PHI, strict=True))
                z = np.array([np.conj(e(m * rp - m * k * P2 / 2)) for m in range(6)])
                mult = mat @ z / 6
                good = np.round(mult.real).astype(int)
                assert np.abs(mult - good).max(initial=0) < 1e-7, "multiplicity"
                assert (good >= 0).all()
                states += [(keys[i], tuple(r), fermion, k, int(good[i]))
                           for i in np.flatnonzero(good) if any(keys[i])]
                assert not any(good[i] and not any(keys[i]) for i in range(len(keys)))
                if k == 0:
                    for name, ev in (("Cartan", [0] * self.rank), ("spacetime", [0, 0]),
                                     ("rotated", [1, 1, -1, -1])):
                        cnt = sum(e(m * a / 3) * z[m] for a in ev for m in range(6)).real / 6
                        assert abs(cnt - round(cnt)) < 1e-9
                        if round(cnt):
                            neutral.append((name, tuple(r), fermion, round(cnt)))
        # p = 0 in the sector 3 (rank 22) would be an extra gravitino or neutral vector
        x = 3 * self.h6 / 6 @ self.gi                            # 3 h not in I*
        assert np.abs(x - np.round(x)).max() > 1e-6
        self.states, self.neutral = states, neutral
        return states

    def summary(self):
        s = self.spectrum()
        self.gaugino = {r for name, r, f, _ in self.neutral
                        if name == "Cartan" and f and r[0] == HALF}
        assert len(self.gaugino) == 1
        gr = next(iter(self.gaugino))
        self.susy_r = gr
        self.roots = sorted({q for q, r, f, k, _ in s if not f and abs(r[0]) == 1})
        self.vectors = Counter()
        self.left_fields, bos, gau = [], Counter(), Counter()
        for q, r, f, k, n in s:
            if not f and r[0] == 1:
                self.vectors[q, k] += n
            if f and r[0] == HALF:
                if k == 0 and r == gr:
                    gau[q] += n
                else:
                    self.left_fields.append((q, r, k, n))
            if not f and r[0] == 0:
                bos[q] += n
        tot = Counter()
        for q, _, _, n in self.left_fields:
            tot[q] += n
        self.gravitini = sum(n for name, r, f, n in self.neutral
                             if name == "spacetime" and f and r[0] == HALF) / 2
        self.susy = all(bos[q] == tot[q] + tot[tuple(-x for x in q)] for q in {
            *tot, *bos, *(tuple(-x for x in q) for q in tot)}) and gau == Counter(self.roots)
        self.tot = tot
        return tot


def anomalies(m, tot):
    """Worst entry of sum n p p p - (T g + ...) / 12, largest entry, |T|, and the error when one
    charged field is left out."""
    ch = np.linalg.cholesky(np.linalg.inv(m.gi.astype(float)))
    x, n = np.array(list(tot), float) / 6 @ ch, np.array(list(tot.values()), float)
    g = np.eye(m.rank)

    def err(n):
        a, t = np.einsum("a,ai,aj,ak->ijk", n, x, x, x, optimize=True), n @ x
        b = sum(np.einsum(s, t, g) for s in ("i,jk->ijk", "j,ik->ijk", "k,ij->ijk")) / 12
        return float(np.abs(a - b).max()), float(np.abs(a).max()), float(np.linalg.norm(t))
    n1 = n.copy()
    n1[0] -= 1
    return *err(n), err(n1)[0]


def algebra(m):
    """Simple factors: (rank, roots, norm of the roots)."""
    r = np.array(m.roots, float) / 6
    ip = r @ m.gin @ r.T
    left, out = set(range(len(r))), []
    while left:
        comp, new = set(), {next(iter(left))}
        while new:
            comp |= new
            new = {int(j) for i in new for j in np.flatnonzero(np.abs(ip[i]) > 1e-6)} - comp
        left -= comp
        i = sorted(comp)
        out.append((int(np.linalg.matrix_rank(r[i], tol=1e-6)), len(i), round(ip[i[0], i[0]], 3)))
    return sorted(out)


def main():
    print("fermion identity, error", f"{d1.check_fermions():.1e}")
    m = Model()
    print("definition", m.frame, "| h^2", m.v2, "| glue norm of I*", m.g2)
    tot = m.summary()
    print(f"paths closed {m.tests}, worst {m.worst:.1e}; with h^2 + 1/9: "
          f"{coefficients(m.v2 + Fr(1, 9), m.g2)[1]:.2f}; plane orbit D_3 = {m.d3:.6f}, "
          f"error {m.again3:.1e}; |u[1,0]|, |u[2,0]| {m.d}")
    print("gravitini per helicity", m.gravitini, "| fermions = bosons", m.susy)
    print("neutral states", [(a, "fermion" if f else "boson", tuple(map(str, r)), n)
                             for a, r, f, n in m.neutral])
    print("charged vectors", len(m.vectors), "by sector", dict(Counter(k for _, k in m.vectors)),
          "multiplicities", set(m.vectors.values()), "factors (rank, roots, norm)", algebra(m))
    by = Counter()
    for _, _, k, n in m.left_fields:
        by[k] += n
    print("charged left-handed fields", sum(by.values()), "by sector", dict(sorted(by.items())))
    bad, size, t, one = anomalies(m, tot)
    print(f"cubic anomaly tensor: error {bad:.1e}, largest entry {size:.3f}, |T| {t:.4f}; "
          f"without one field {one:.3f}")


if __name__ == "__main__":
    main()
