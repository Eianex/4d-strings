# ruff: noqa: E501, E731, E741
r"""Does a flat direction of one class open a plane when the exchange is imposed?  Exact arithmetic test (task origin-12, step 3).

The fields of one class R are the part g_1 of a Lie algebra g of left currents graded by the order 3 turn; those kept by sigma are a subspace V.  A flat direction is a normal element X of V
([X, X+] = 0); it is a complex structure on a plane c of a Cartan subalgebra of g.  m = number of independent such planes.  The sizes and mixings that remain are U(m, 1) and
the plane can be opened with the exchange imposed iff the hermitian lattice over Z[w], w = exp(2 pi i / 3), (left part of rank m) - (right plane) has a null vector:
  m = 0: no;  m >= 2: always (an indefinite hermitian form of rank 3 over Q(w) has one);  m = 1: iff (norm of a rational vector of c) / 2 is a norm a^2 - a b + b^2 of Q(w),
that is, every prime 2 mod 3 appears an even number of times.  The norm is read from the roots projected on c: 2 |alpha(X)|^2 / (X, X+).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [SU37]
"""
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
from origin9_frozen import key as k9
from origin12_classes import hull, stages
from origin12_open import exchange_signs, kernel
from origin12_parent import SIG, fields, su37
from origin12_chain import Stage
from scipy.optimize import least_squares
from sympy import factorint


def is_norm(q):
    q = Fr(q)
    return all(e % 2 == 0 for p, e in factorint(q.numerator * q.denominator).items() if p % 3 == 2)


class Algebra:
    """Simply laced algebra on the norm 2 vectors `rt` (rows, closed under sums), with a bilinear sign cocycle."""

    def __init__(self, rt):
        self.rt = rt
        self.ix = {k9(x): i for i, x in enumerate(rt)}
        simple = self.basis(rt)
        self.simple = simple
        c = np.round(rt @ np.linalg.pinv(simple)).astype(int)
        assert np.abs(c @ simple - rt).max() < 1e-5
        g = np.round(simple @ simple.T).astype(int)
        m = np.tril(g, -1) + np.eye(len(g), dtype=int)
        self.sgn = 1 - 2 * ((c @ m @ c.T) % 2)
        self.r = np.linalg.matrix_rank(rt, 1e-5)
        self.q = np.linalg.svd(rt)[2][: self.r]  # orthonormal Cartan coordinates
        self.h = rt @ self.q.T
        n = len(rt)
        self.n = n
        self.neg = np.array([self.ix[k9(-x)] for x in rt])
        gm = np.round(rt @ rt.T).astype(int)
        self.add = -np.ones((n, n), int)
        for i, j in np.argwhere(gm == -1):
            self.add[i, j] = self.ix[k9(rt[i] + rt[j])]

    @staticmethod
    def basis(rt):
        f = np.random.default_rng(5).normal(size=rt.shape[1])
        pos = [x for x in rt if x @ f > 0]
        ks = {k9(x) for x in pos}
        return np.array([x for x in pos if not any(k9(x - y) in ks for y in pos)])

    def ad(self, X):
        """Matrix of ad X, X = coefficients on the root vectors; basis (roots, Cartan)."""
        n, r = self.n, self.r
        A = np.zeros((n + r, n + r), complex)
        for i in np.nonzero(X)[0]:
            for j in range(n):
                k = self.add[i, j]
                if k >= 0:
                    A[k, j] += X[i] * self.sgn[i, j]
            j = self.neg[i]
            A[n:, j] += X[i] * self.sgn[i, j] * self.h[i]
            A[i, n:] -= X[i] * self.h[i]
        return A

    def dagger(self, X):
        """X+ with (E_a)+ = sgn(a, -a) E_-a, so that [E_a, (E_a)+] = h_a."""
        Y = np.zeros(self.n, complex)
        for i in np.nonzero(X)[0]:
            Y[self.neg[i]] = np.conj(X[i]) * self.sgn[i, self.neg[i]]
        return Y


def exchange(al, nu, known):
    """Signs eta_a of sigma E_a = eta_a E_(nu a): an automorphism with the given values on some roots fixed by nu (F2 linear system on the simple roots)."""
    im = np.array([al.ix[k9(x)] for x in al.rt @ nu])
    # eta(a + b) = eta(a) eta(b) sgn(a, b) sgn(nu a, nu b): propagate from unknown simple signs
    s = [al.ix[k9(x)] for x in al.simple]
    vec = {i: (1 << t, 0) for t, i in enumerate(s)}
    todo = list(s)
    bit = lambda z: 0 if z == 1 else 1
    while todo:
        i = todo.pop()
        for j in s:
            k = al.add[i, j]
            if k >= 0 and k not in vec:
                vec[k] = (vec[i][0] ^ vec[j][0], vec[i][1] ^ vec[j][1] ^ bit(al.sgn[i, j]) ^ bit(al.sgn[im[i], im[j]]))
                todo.append(k)
    for i in list(vec):  # negative roots: sigma preserves [E_a, E_-a]
        j = al.neg[i]
        if j not in vec:
            vec[j] = (vec[i][0], vec[i][1] ^ bit(al.sgn[i, j]) ^ bit(al.sgn[im[i], im[j]]))
    assert len(vec) == al.n
    rows = [(vec[i][0], vec[i][1] ^ (0 if e == 1 else 1)) for i, e in known.items()]
    rows += [(vec[i][0] ^ vec[int(im[i])][0], vec[i][1] ^ vec[int(im[i])][1]) for i in range(al.n)]  # sigma^2 = 1
    piv = {}
    for m, y in rows:
        for p, (pm, py) in piv.items():
            if m >> p & 1:
                m, y = m ^ pm, y ^ py
        if m:
            p = m.bit_length() - 1
            for q, (qm, qy) in list(piv.items()):
                if qm >> p & 1:
                    piv[q] = (qm ^ m, qy ^ y)
            piv[p] = (m, y)
        else:
            assert y == 0, "signs are not those of an automorphism"
    sol = 0
    for p, (m, y) in piv.items():
        if y:
            sol |= 1 << p
    return im, np.array([1 - 2 * ((bin(vec[i][0] & sol).count("1") + vec[i][1]) % 2) for i in range(al.n)]), len(s) - len(piv)


def normal(al, V, rng):
    """A generic normal element of the complex span of the rows of V (norm 1) or None."""
    d = len(V)

    def X(z):
        return (z[:d] + 1j * z[d:]) @ V

    def f(z):
        x = X(z)
        y = al.dagger(x)
        c = al.ad(x)[:, : al.n] @ y
        return np.r_[c.real, c.imag, np.vdot(x, x).real - 1]

    for _ in range(6):
        s = least_squares(f, rng.normal(size=2 * d) / np.sqrt(d), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        if s.cost < 1e-20:
            return X(s.x)
    return None


def study(st, only_flat=True):
    _, F, im, sg = st.read()
    nl, S = st.nl, st.S
    nu = S[:nl, :nl]
    roots = st.read()[0]["roots"]
    by = defaultdict(list)
    for i, x in enumerate(F):
        by[k9(x[nl:])].append(i)
    done, out, rng = set(), Counter(), np.random.default_rng(1)
    for r, idx in by.items():
        R = F[idx[0], nl:]
        if k9(-R) in done or np.abs(R @ S[nl:, nl:] - R).max() > 1e-4:
            continue
        done.add(r)
        P = F[idx][:, :nl]
        on = [i for i in idx if sg[i] == 1 or im[i] != i]
        W = F[on][:, :nl]
        flat = bool(on) and hull((W + W @ nu) / 2)
        if not flat:
            out["closed: no flat direction left"] += 1
            continue
        act = [x for x in roots if np.abs(P @ x).max() > 1e-4]
        rt = np.vstack([P, -P, *([np.array(act)] if act else [])])
        # connected parts, joined when the exchange permutes them
        g = np.abs(np.round(rt @ rt.T)) > 0
        left = set(range(len(rt)))
        ix = {k9(x): i for i, x in enumerate(rt)}
        while left:
            comp, stack = set(), [left.pop()]
            while stack:
                i = stack.pop()
                comp.add(i)
                for j in [*np.nonzero(g[i])[0].tolist(), ix[k9(rt[i] @ nu)]]:
                    if j in left:
                        left.discard(j)
                        stack.append(j)
            al = Algebra(rt[sorted(comp)])
            mine = [i for i in idx if k9(F[i, :nl]) in al.ix]
            if not mine:
                continue
            e0 = st.eps(np.r_[np.zeros(nl), R], 3)
            known = {al.ix[k9(F[i, :nl])]: int(sg[i]) * e0 for i in mine if im[i] == i}
            known |= {al.ix[k9(x)]: st.eps(np.r_[x, np.zeros(st.n - nl)]) for x in act if k9(x) in al.ix and np.abs(x @ nu - x).max() < 1e-4}
            im2, eta, free = exchange(al, nu, known)
            V = []
            for i in mine:
                a = al.ix[k9(F[i, :nl])]
                v = np.zeros(al.n, complex)
                v[a] += 1
                v[im2[a]] += eta[a] * e0
                if np.abs(v).max() > 1e-9 and a <= im2[a]:
                    V.append(v / np.linalg.norm(v))
            name = f"algebra rank {al.r} with {al.n} roots, {len(mine)} fields, {len(V)} kept, sign of (0; R) {e0}"
            X = normal(al, np.array(V), rng) if V else None
            if X is None:
                out[name + ": m = 0"] += 1
                continue
            A = al.ad(X)
            B = al.ad(al.dagger(X))
            M = np.vstack([A[:, : al.n] @ np.array(V).T, B[:, : al.n] @ np.array(V).T])
            m = len(V) - np.linalg.matrix_rank(M, 1e-6)
            ev = np.linalg.eigvals(A)
            nr = np.array(sorted({round(float(2 * abs(z) ** 2), 4) for z in ev if abs(z) > 1e-4}))
            fr = [Fr(float(x)).limit_denominator(60) for x in nr]
            good = max(abs(float(a) - b) for a, b in zip(fr, nr, strict=True)) < 2e-4
            ans = f"m <= {m}, projected norms {[str(x) for x in fr[:6]]}" if good else f"m <= {m}, projected norms not rational (m > 1)"
            if m == 1 or good:
                cl = {is_norm(x / 2) for x in fr}
                ans += f", norm of Q(w): {cl}"
            out[name + ": " + ans + f" [{free} signs free]"] += 1
    return out


def swap_stage():
    b, S = su37()
    sp, P, R, lab, image, _ = fields(b, S)
    F = kernel(b, S - np.eye(31))
    from origin12_open import fit

    X = np.hstack([P, R])
    fix = [i for i in range(len(P)) if image[i] == i]
    rt = np.array([x for x in sp["roots"] if np.abs(x @ S[:22, :22] - x).max() < 1e-5])
    more, q = exchange_signs(b, S, 22)
    rows = np.vstack([X[fix], np.hstack([rt, np.zeros((len(rt), 9))]), more])
    # the 54 fixed fields are projected out (comparison with the stored spectrum), the fixed roots are gauge bosons (group SU(3)^7)
    e, free = fit((F, rows), [1] * len(fix) + [0] * len(rt) + q)
    print("SU(3)^7: signs fitted", len(fix), "fields", len(rt), "roots, free", free)
    return [("SU(3)^7", Stage(b, 22, S, F, e))]


if __name__ == "__main__":
    for name, st in swap_stage() if sys.argv[1:] == ["SU37"] else stages():
        print(name, "D =", 26 - st.nl, flush=True)
        for k, v in study(st).items():
            print("   ", v, "x", k, flush=True)
    assert len(SIG) == 31
