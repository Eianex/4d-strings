# ruff: noqa: E501, E741, E731, UP031
"""Vacua of T3 that hold to every order (task t3-vacuum).

A support T with W outside its lattice has W = 0 to every order.  The only conditions left are F_x for the sources x (W - x inside the lattice).
If every source has terms of low degree, and at a solution of D = 0 and those F = 0 the rank of dF plus the number of gauge identities (gauge directions
that move T into the sources: there F.(T z) = 0 holds by itself) equals the number of sources, the solution is transverse: the implicit function theorem
keeps it, a little displaced, for any small higher terms and any nearby coefficients.
search:  Levenberg-Marquardt on D, F (degree 5 or less, one number per invariant) and a fixed total |z|^2, from fixed starting points; vevs may go to zero, and
         then the support, the sources, the content and the group are recomputed for the fields that stay on.
refine:  the cubic terms alone, rational coefficients, mpmath 60 digits: V = sum |F|^2 + sum D^2 / 2.
Run: python FILE search TABLE SETS.json OUT.json SECONDS STARTS      (SETS: list of supports)
     python FILE refine TABLE POINTS.json NAME [OUT.json]
"""

import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import numpy as np
from t2_vacuum import Model
from t2_vacuum_hessian import monomials
from t2_vacuum_point import algebra
from t3_vacuum_invariants import GOLD, rank
from t3_vacuum_solve import System, invariants
from t3_vacuum_split import content_of
from t3_vacuum_unbroken import Group


def solve(s, z, norm, it=200, tol=1e-13):
    n, mu = len(z), 1e-3

    def res(z):
        f, j = s.F(z)
        gz = s.gen @ z
        return np.r_[(z.conj() @ gz.T).real, f.real, f.imag, (np.vdot(z, z).real - norm) * 0.3], np.r_[np.c_[2 * gz.real, 2 * gz.imag], np.c_[j.real, -j.imag], np.c_[j.imag, j.real], 0.6 * np.r_[z.real, z.imag][None]]

    r, j = res(z)
    for _ in range(it):
        if np.abs(r).max() < tol:
            break
        a, g = j.T @ j, j.T @ r
        for _ in range(30):
            d = -np.linalg.solve(a + mu * np.eye(2 * n), g)
            y = z + d[:n] + 1j * d[n:]
            r2, j2 = res(y)
            if np.linalg.norm(r2) < np.linalg.norm(r):
                break
            mu *= 5
        else:
            break
        z, r, j, mu = y, r2, j2, max(mu / 6, 1e-16)
    return z, float(np.abs(r).max())


def clean(m, S, z, mono, inv, small=1e-3):
    """A vev that fades to zero leaves D of its square: take the small ones out and solve again, until none is left.  Without this step a point with
    vevs of 1e-7 looks like a solution with a larger support and a smaller unbroken group."""
    T, e = list(S), 0.0
    while len(T) >= 5:
        s, k = System(m, T, mono, inv), np.abs(z) > small
        if k.all():
            f = s.F(z)[0] if s.f else np.zeros(1)
            return T, z, max(e, np.abs(f).max(), np.abs((z.conj() @ (s.gen @ z).T).real).max())
        T, z = [t for t, x in zip(T, k, strict=True) if x], z[k]
        s = System(m, T, mono, inv)
        if s.f and len(T) >= 5:
            z, e = solve(s, z, np.vdot(z, z).real)
    return T, z, 1.0


def conditions(m, T, z, mono, inv):
    """(sources, sources with a term up to the degree used, gauge identities, rank of dF, largest |F|) at the point z with support T."""
    w, xs = m.generates_w(T)
    assert not w
    s, ne = System(m, T, mono, inv), list(m.ne)
    if not s.f:
        return len(xs), 0, 0, 0, 0.0
    f, j = s.F(z)
    pos = [ne.index(x) for x in xs]
    other = [i for i in range(len(ne)) if ne[i] not in T and ne[i] not in xs]
    v = np.array([x @ z for x in s.full])
    v = v[np.abs(v[:, other]).max(1) < 1e-9]
    return len(xs), len(s.f), int(np.linalg.matrix_rank(v[:, pos], tol=1e-6)) if len(v) else 0, rank(j, 1e-9), float(np.abs(f).max())


def left(m, g, T, z):
    v = np.zeros(len(m.v), complex)
    v[T] = z
    return g.left(v)


def cubic(m, T):
    """{source: [(two fields, rational coefficient)]} for the cubic invariants, one of modulus 1 each (golden-ratio phases are put in refine)."""
    mono = monomials(m, 3)
    on, out, n = set(T), {}, 0
    for ks, v in invariants(m, mono):
        assert len(v) == 1
        r = v[0] / v[0][np.argmax(np.abs(v[0]))]
        q = [Fr(float(x)).limit_denominator(12) for x in r]
        assert max(abs(float(a) - b) for a, b in zip(q, r, strict=True)) < 1e-9
        n += 1
        for k, c in zip(ks, q, strict=True):
            x = [i for i in mono[k] if i not in on]
            if c and len(x) <= 1:
                assert x
                out.setdefault(x[0], []).append(([i for i in mono[k] if i in on], c, n))
    return out


def refine(m, z0, digits=60, steps=14):
    """z0 = {field: vev}: Newton with exact residuals; the derivative is kept in double precision."""
    mp.mp.dps = digits
    T, ne = sorted(z0), list(m.ne)
    f = cubic(m, T)
    phase = lambda n: mp.expjpi(2 * n * (mp.sqrt(5) - 1) / 2)
    pos = {i: a for a, i in enumerate(T)}
    _, mat, _ = algebra(m, ne)
    roots = []
    for e in mat.values():
        l = [(pos[ne[i]], pos[ne[j]], int(round(e[i, j]))) for i, j in zip(*np.nonzero(e), strict=True) if ne[i] in pos and ne[j] in pos]
        assert all(abs(e[i, j] - round(e[i, j])) < 1e-12 for i, j in zip(*np.nonzero(e), strict=True))
        roots += [l] if l else []
    q = [[Fr(x, 6) for x in m.v[i][:22]] for i in T]
    z = [mp.mpc(z0[i]) for i in T]

    def res(z):
        d = [mp.fsum(mp.mpf(q[a][k].numerator) / q[a][k].denominator * abs(z[a]) ** 2 for a in range(len(T))) for k in range(22)]
        d += [mp.fsum(c * mp.conj(z[i]) * z[j] for i, j, c in l) for l in roots]
        return d, [mp.fsum(phase(n) * mp.mpf(c.numerator) / c.denominator * mp.fprod(z[pos[i]] for i in u) for u, c, n in l) for l in f.values()]

    for _ in range(steps):
        d, w = res(z)
        x = np.array([complex(a) for a in z])
        rows, rhs = [], []
        for k in range(22):
            c = np.array([float(a[k]) for a in q])
            rows.append(np.r_[2 * c * x.real, 2 * c * x.imag])
            rhs.append(d[k])
        for l, y in zip(roots, d[22:], strict=True):
            g, h = np.zeros(2 * len(T), complex), len(T)
            for i, j, c in l:  # conj(z_i) z_j
                g[i] += c * x[j]
                g[h + i] += -1j * c * x[j]
                g[j] += c * x[i].conj()
                g[h + j] += 1j * c * x[i].conj()
            rows += [g.real, g.imag]
            rhs += [mp.re(y), mp.im(y)]
        for l, y in zip(f.values(), w, strict=True):
            g = np.zeros(len(T), complex)
            for u, c, n in l:
                for b in range(len(u)):
                    g[pos[u[b]]] += complex(phase(n)) * float(c) * np.prod([x[pos[i]] for i in u[:b] + u[b + 1 :]])
            rows += [np.r_[g.real, -g.imag], np.r_[g.imag, g.real]]
            rhs += [mp.re(y), mp.im(y)]
        big = max(abs(y) for y in rhs)
        if big < mp.mpf(10) ** (-digits + 12):
            break
        dx = np.linalg.lstsq(np.array(rows), np.array([float(-y / big) for y in rhs]), rcond=1e-9)[0]
        z = [a + big * mp.mpc(float(u), float(v)) for a, u, v in zip(z, dx[: len(T)], dx[len(T) :], strict=True)]
    d, w = res(z)
    return dict(zip(T, z, strict=True)), max(map(abs, d)), max([abs(x) for x in w] or [mp.mpf(0)]), mp.fsum(abs(x) ** 2 for x in w) + mp.fsum(abs(x) ** 2 for x in d) / 2


if __name__ == "__main__":
    mo, t0 = Model(sys.argv[2]), time.time()
    if sys.argv[1] == "refine":
        p = {int(i): mp.mpc(*x) for i, x in json.loads(Path(sys.argv[3]).read_text())[sys.argv[4]].items()}
        z, d, f, v = refine(mo, p)
        print(sys.argv[4], len(z), "fields: max D", mp.nstr(d, 2), "max F", mp.nstr(f, 2), "V", mp.nstr(v, 2), "smallest vev", mp.nstr(min(map(abs, z.values())), 3))
        if len(sys.argv) > 5:
            Path(sys.argv[5]).write_text(json.dumps({str(i): [mp.nstr(x.real, 55), mp.nstr(x.imag, 55)] for i, x in z.items()}))
    else:
        mono = monomials(mo, 5)
        inv, gr, out, seen = invariants(mo, mono), Group(mo), [], set()
        for n, S in enumerate(json.loads(Path(sys.argv[3]).read_text())):
            if time.time() - t0 > float(sys.argv[5]):
                print("stopped by time at set", n)
                break
            S, a = sorted(S), np.arange(len(S))
            s = System(mo, S, mono, inv)
            for k in range(int(sys.argv[6]) if s.f else 0):
                z, e = solve(s, (0.5 + 0.3 * np.cos(1.7 * a * (k + 1) + k)) * np.exp(2j * np.pi * (a * a * GOLD * (k + 1) % 1)), 0.25 * len(S))
                if e > 1e-11:
                    continue
                T, z, e = clean(mo, S, z, mono, inv)
                if e > 1e-11 or len(T) < 5 or tuple(T) in seen:
                    continue
                seen.add(tuple(T))
                c = conditions(mo, T, z, mono, inv)
                g = left(mo, gr, T, z)
                print("EXACT" if c[2] + c[3] == c[0] else "open ", n, {k_: v for k_, v in content_of(mo, T).items() if v}, "on", len(T), "sources, seen, identities, rank, |F|", c, "group left", g["hidden generators left"], g["hidden rank"], "U(1)", g["hidden U(1)s"], round(time.time() - t0), "s", flush=True)
                out.append({"exact": c[2] + c[3] == c[0], "set": n, "point": {str(i): [repr(float(x.real)), repr(float(x.imag))] for i, x in zip(T, z, strict=True)}, "conditions": c, "group": str(g)})
                Path(sys.argv[4]).write_text(json.dumps(out))
