# ruff: noqa: E501
"""Phases of the W -> -W isometry of 28:666 (M8) on its 310 fields.

Frame: right twist written as a shift, so every operator is V_P with P in one even lattice (p; P_R; r; q),
product p.p' - P_R.P_R' - r.r' + q q'. Scalars in picture -1: q = -1. The supercurrent is the sum of
t_b V_b over b = (0; a; -e_i; 1), a in the support of dX_i. The symmetry is V_P -> e(xi(P)) V_FP with
F = (g; s; 1; 1): g the stored left isometry, s the outer isometry of E6 that keeps the three supports.
xi is the general solution of the cocycle relations with the supercurrent invariant, in exact integers.
Run: PYTHONPATH=<repo>/src:. python FILE DUMP.pkl OUT.pkl
"""

import json
import pickle
import sys
from fractions import Fraction as Fr

import det192_filters_action as act
import det192_filters_fields as ff
import det192_tests_rules as ru
import numpy as np
from scipy.optimize import least_squares

C = np.round(ru.C).astype(int)
ENTRY = 129


class Lattice:
    """Basis of the lattice of all operators, Gram matrix, cocycle eps(P, Q) = (-1)^(P L Q)."""

    def __init__(self, f, lab, roots, supp):
        n = len(lab)
        z = np.zeros
        rows = [np.r_[x, -6] for x in lab] + [np.r_[x, z(9, int), 0] for x in roots]
        rows += [self.raw(sg * a, i, sg) for i in range(3) for a in supp[i] for sg in (1, -1)]
        rows = [[int(t) for t in r] for r in rows]
        self.b, self.co = ff.basis(rows)
        # metric in label coordinates: p = lab / 36 in the dual frame of b (L'), P_R from Dynkin labels / 6
        lift = ff.iy.Hit.lift
        bl = (lift.big @ lift.proj22) * ff.iy.FLAT
        gi = np.linalg.inv(bl @ bl.T) / 36**2
        m = np.zeros((32, 32))
        m[:22, :22], m[22:28, 22:28] = gi, -np.linalg.inv(ru.C) / 36
        m[28:31, 28:31], m[31, 31] = -np.eye(3) / 36, 1 / 36
        b = np.array(self.b, float)
        g = b @ m @ b.T
        self.g = np.round(g).astype(int)
        assert np.abs(g - self.g).max() < 1e-6 and (np.diag(self.g) % 2 == 0).all()
        self.low = np.tril(self.g, -1) % 2
        self.n = n
        self.x = np.array([self.co(r) for r in rows[:n]])
        self.root = np.array([self.co(r) for r in rows[n:n + len(roots)]])

    @staticmethod
    def raw(a, i, sign=1):
        """Supercurrent vector (0; a; -sign e_i; 1) in label coordinates, a in simple roots."""
        r = np.zeros(32, int)
        r[22:28] = 6 * np.asarray(a) @ C
        r[28 + i], r[31] = -6 * sign, 6
        return r

    def right(self, a, i, sign=1):
        return np.array(self.co(self.raw(a, i, sign)))


LOW = np.tril(C, -1) % 2


def currents(supp):
    """Coefficients c_a of three commuting currents dX_i with these supports, cocycle (-1)^(a LOW b)."""
    ro = np.round(ru.e6_roots()).astype(int)
    at = {tuple(x): i for i, x in enumerate(ro)}
    ep = 1 - 2 * ((ro @ LOW @ ro.T) % 2)
    ip = ro @ C @ ro.T

    def br(u, v):
        z = np.zeros(78, complex)
        for i in np.flatnonzero(np.abs(u[:72]) > 1e-14):
            for j in np.flatnonzero(np.abs(v[:72]) > 1e-14):
                if ip[i, j] == -1:
                    z[at[tuple(ro[i] + ro[j])]] += ep[i, j] * u[i] * v[j]
                elif ip[i, j] == -2:
                    z[72:] += ep[i, j] * u[i] * v[j] * ro[i]
        return z

    def dag(u):
        z = np.zeros(78, complex)
        for i in np.flatnonzero(np.abs(u[:72]) > 1e-14):
            j = at[tuple(-ro[i])]
            z[j] += ep[i, j] * np.conj(u[i])
        return z
    n = sum(map(len, supp))

    def mk(c):
        out, k = [], 0
        for s in supp:
            u = np.zeros(78, complex)
            for a in s:
                u[at[tuple(a)]] = c[k]
                k += 1
            out.append(u)
        return out

    def res(t):
        u, r = mk(t[:n] + 1j * t[n:]), []
        for i in range(3):
            for j in range(3):
                if j > i:
                    r.append(br(u[i], u[j]))
                r.append(br(u[i], dag(u[j])))
            r.append(np.array([np.vdot(u[i], u[i]) - 1]))
        r = np.concatenate(r)
        return np.r_[r.real, r.imag]
    for seed in range(20):
        z = least_squares(res, np.random.default_rng(seed).normal(size=2 * n) * .5, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        if z.cost < 1e-24:
            break
    assert z.cost < 1e-24
    c = z.x[:n] + 1j * z.x[n:]
    a = np.hstack([np.vstack(supp), np.repeat(np.eye(3, dtype=int), [len(s) for s in supp], 0)])
    # torus of E6 and one phase per plane (absorbed by psi_i): phases of an independent set to zero
    idx = []
    for i in range(n):
        if np.linalg.matrix_rank(a[idx + [i]]) > len(idx):
            idx.append(i)
    t = np.linalg.lstsq(a[idx].astype(float), np.angle(c[idx]) / (2 * np.pi), rcond=None)[0]
    ph = (np.angle(c) / (2 * np.pi) - a @ t) % 1
    d = [dag(u) for u in mk(np.abs(c) * np.exp(2j * np.pi * ph))]
    cd = [d[i][at[tuple(-x)]] for i, s in enumerate(supp) for x in s]
    return ph, (np.angle(cd) / (2 * np.pi)) % 1, z.cost


def supercurrent(lt, supp, ph, pd):
    """[{vector: phase t_b}] for the six pieces of the supercurrent, in the cocycle of the lattice.

    In the product lattice (a; f_i) the coefficient is c_a (-1)^(cocycle of a, f_i = 0). The two cocycles have the same
    commutator on the span of these vectors, so they differ by signs u(b), found as a quadratic form on a basis."""
    vec = []
    k0 = 0
    for i, s in enumerate(supp):
        for sg, phase in ((1, ph), (-1, pd)):
            vec.append([(lt.right(sg * a, i, sg), np.r_[sg * a, sg * np.eye(3, dtype=int)[i]], phase[k0 + q]) for q, a in enumerate(s)])
        k0 += len(s)
    # (0; a; -e_i; 1) and (0; -a; e_i; 1): e_i signs and picture kept apart
    al = [z for v in vec for z in v]
    small = np.array([z[1] for z in al])
    gr = np.zeros((10, 10), int)
    gr[:6, :6], gr[6:9, 6:9], gr[9, 9] = -C, -np.eye(3, dtype=int), 1
    ext = np.c_[small[:, :6], -small[:, 6:], np.ones(len(small), int)]
    full = np.array([z[0] for z in al])
    assert (ext @ gr @ ext.T == full @ lt.g @ full.T).all()
    b, co = ff.basis(ext.tolist())
    b = np.array(b)
    # cocycle of the product: E6 part LOW times the odd part (bosonised psi_i and e^phi anticommute; even total number)
    odd = np.tril(np.ones((4, 4), int), -1)
    l0 = np.zeros((10, 10), int)
    l0[:6, :6], l0[6:, 6:] = LOW, odd
    bf = np.array([sum(np.array(m) * k for m, k in zip(full, c, strict=True)) for c in combos(ext, b)])
    h = (b @ l0 @ b.T + bf @ lt.low @ bf.T) % 2
    assert (h == h.T).all(), "commutators differ"
    out = []
    for v in vec:
        d = {}
        for x, s, t in v:
            n = np.array(co(np.r_[s[:6], -s[6:], 1]))
            assert (n @ bf == x).all()
            assert abs(t * 72 - round(t * 72)) < 1e-5, t
            d[tuple(int(z) for z in x)] = Fr(int(round(72 * t)), 72) + Fr(quad(h, n), 2)
        out.append(d)
    return out


def combos(rows, b):
    """Integer combinations of the rows that give each b."""
    n = len(rows)
    m = [[*map(int, r), *(int(i == k) for k in range(n))] for i, r in enumerate(rows)]
    w, piv = len(rows[0]), []
    for j in range(w):
        while True:
            c = [r for r in m if r[j]]
            if len(c) < 2:
                break
            p = min(c, key=lambda r: abs(r[j]))
            for r in c:
                if r is not p:
                    k = r[j] // p[j]
                    r[:] = [s - k * t for s, t in zip(r, p, strict=True)]
        if c:
            piv.append((j, c[0]))
            m = [r for r in m if r is not c[0]]
    out = []
    for x in b:
        x, z = [int(t) for t in x], [0] * n
        for j, r in piv:
            q, e = divmod(x[j], r[j])
            assert e == 0
            x = [s - q * t for s, t in zip(x, r[:w], strict=True)]
            z = [s + q * t for s, t in zip(z, r[w:], strict=True)]
        assert not any(x)
        out.append(z)
    return out


def outer(supp, d):
    """Isometries of E6 that keep each support and the shift, not in the Weyl group."""
    al = np.vstack(supp)
    pl = [j for j in range(3) for _ in supp[j]]
    idx = []
    for i in range(len(al)):
        if np.linalg.matrix_rank(al[idx + [i]]) > len(idx):
            idx.append(i)
    out, w = [], np.linalg.inv(ru.C)

    def go(im):
        k = len(im)
        if k == 6:
            m = np.linalg.solve(al[idx].astype(float), np.array(im, float))
            if np.abs(m - m.round()).max() > 1e-6:
                return
            if all({tuple(np.round(a @ m).astype(int)) for a in s} == {tuple(a) for a in s} for s in supp):
                inner = np.abs((w @ m - w) - np.round(w @ m - w)).max() < 1e-6
                dd = (d @ m - d) @ ru.C
                assert np.abs(dd - dd.round()).max() < 1e-6
                if not inner:
                    out.append(m.round().astype(int))
            return
        for b in supp[pl[idx[k]]]:
            if all(b @ C @ x == al[idx[k]] @ C @ al[idx[q]] for q, x in enumerate(im)):
                go([*im, b])
    go([])
    return out


def quad(h, n):
    """Integer q(n) with q(m + n) - q(m) - q(n) = m h n mod 2 (h symmetric mod 2)."""
    n = np.asarray(n, dtype=object)
    u = np.triu(h, 1)
    return int(n @ u @ n + (np.diag(h) * n * (n - 1) // 2).sum()) % 2


def solve(rows, rhs, n):
    """x with rows x = rhs mod 1, exactly; (x, invariant factors, V)."""
    # Smith by columns: rows V = U^-1 diag; redo the row operations on the right-hand side
    aug = [[int(t) for t in r] for r in rows]
    den = 1
    for r in rhs:
        den = den * r.denominator // np.gcd(den, r.denominator)
    d, v = ff.smith(aug, n)
    a = np.array(aug, dtype=object) @ np.array(v, dtype=object)            # = U^-1 diag(d)
    y = [Fr(0)] * n
    # Hermite on a (columns span is triangular up to unimodular rows): solve by the lattice method
    m = [[*map(int, r), t] for r, t in zip(a, rhs, strict=True)]
    for j in range(n):
        if d[j] == 0:
            continue
        piv = [r for r in m if any(r[:n])]
        while True:
            c = [r for r in piv if r[j]]
            if len(c) < 2:
                break
            p = min(c, key=lambda r: abs(r[j]))
            for r in c:
                if r is not p:
                    k = r[j] // p[j]
                    r[:] = [s - k * t for s, t in zip(r, p, strict=True)]
        c = [r for r in m if r[j]]
        assert len(c) == 1 and not any(c[0][k] for k in range(n) if k != j), "not diagonal"
        y[j] = c[0][n] / c[0][j]
        c[0][:] = [0] * n + [Fr(0)]
    bad = sum(1 for r in m if r[n] % 1 != 0)
    x = [sum((Fr(int(v[i][j])) * y[j] for j in range(n)), Fr(0)) % 1 for i in range(n)]
    return x, d, v, bad


def main(path, out):
    rec = pickle.load(open(path, "rb"))
    right, es = ru.Right(), ff.entries()
    f = ff.fields(right, es[ENTRY])
    lab, roots, half = ff.labels(f)
    assert (lab == rec["lab"]).all()
    low = ff.lowered(right)
    supp = [np.array([a for j, a in low if j == i]).round().astype(int) for i in range(3)]
    lt = Lattice(f, lab, roots, supp)
    print("lattice rank", len(lt.b), "det", round(abs(np.linalg.det(lt.g.astype(float)))))
    halves = np.array([lt.co([int(t) for t in np.r_[x, np.zeros(10, int)]]) for x in half])
    ph, pd, cost = currents(supp)
    tf = supercurrent(lt, supp, ph, pd)
    print("commuting currents: cost", cost, "phases x 72", np.round(72 * ph, 6))
    mir = next(r for r in map(json.loads, open(ff.DATA / "det192_filters_mirror.jsonl")) if r["entry"] == ENTRY)
    g = act.matrix(mir["g"][0])
    lift = ff.iy.Hit.lift
    bl = (lift.big @ lift.proj22) * ff.iy.FLAT
    gl = np.linalg.solve(bl, bl @ g.T)                                          # acts on label rows: lab' = lab @ gl'
    gl = np.round(np.linalg.solve(bl.T, (g @ bl.T))).astype(int)
    sols = []
    for s in outer(supp, right.d):
        fr = np.zeros((32, 32))
        fr[:22, :22] = gl                                                       # (p.b_j) -> (gp.b_j) = lab @ (g^-1 b)
        fr[22:28, 22:28] = np.linalg.inv(ru.C) @ s @ ru.C
        fr[28:, 28:] = np.eye(4)
        im = np.array(lt.b, float) @ fr
        assert np.abs(im - im.round()).max() < 1e-6
        try:
            mat = np.array([lt.co(r) for r in im.round().astype(int)])          # n -> n @ mat
        except AssertionError:
            print("s of trace", np.trace(s), ": not an isometry of the lattice")
            continue
        assert (mat @ lt.g @ mat.T == lt.g).all()
        h = (lt.low + mat @ lt.low @ mat.T) % 2
        assert (h == h.T).all()
        rows, rhs = [], []
        for tb in tf:
            for b, t in tb.items():
                rows.append(list(b))
                rhs.append(tb[tuple(int(z) for z in np.array(b) @ mat)] - t - Fr(quad(h, b), 2))
        # trivial on the six half roots: it commutes with the diagonal colour and weak groups
        for hr in halves:
            rows.append(hr.tolist())
            rhs.append(-Fr(quad(h, hr), 2))
            assert (hr @ mat == hr).all()
        x, d, v, bad = solve(rows, rhs, len(lt.b))
        ws = np.array(lt.co([0] * 28 + [6] * 3 + [-18]))

        def xi(n, x=x, h=h):
            return (sum((Fr(int(a)) * b for a, b in zip(n, x, strict=True)), Fr(0)) + Fr(quad(h, n), 2)) % 1
        w = xi(ws)
        at = {tuple(r): i for i, r in enumerate(lt.x.tolist())}
        img = [at.get(tuple(r)) for r in (lt.x @ mat).tolist()]
        print("s of trace", np.trace(s), "| supercurrent and half-root equations violated", bad, "of", len(rows), "| free characters", d.count(0), [t for t in d if t > 1],
              "| W phase", w, "| fields without image", sum(i is None for i in img), "| fixed", sum(i == j for i, j in enumerate(img)))
        if bad or None in img:
            continue
        xis = [xi([int(t) for t in r]) for r in lt.x]
        viol = cub = 0
        cs = {tuple(sorted(m)) for m in rec["cubic"].tolist()}
        for m in cs:
            viol += tuple(sorted(img[i] for i in m)) not in cs
            if all(img[i] == i for i in m):
                cub += 1
                viol += (sum(xis[i] for i in m) - w) % 1 != 0
        print("cubic couplings", len(cs), "all fields fixed", cub, "violations", viol)
        sols.append({"s": s, "mat": mat, "h": h, "x": x, "xi": xis, "xi root": [xi([int(t) for t in r]) for r in lt.root], "w": w, "img": img, "d": d})
    keep = {k: getattr(lt, k) for k in ("b", "g", "low", "x", "root")}
    pickle.dump({"lattice": keep, "sols": sols, "gl": gl, "g": g}, open(out, "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:3])
