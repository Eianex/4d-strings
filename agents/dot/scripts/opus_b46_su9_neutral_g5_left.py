"""Ball certificate for the standard affine E8 cover of the marked W18 tensor."""

import time
from collections import deque
from fractions import Fraction as F
from functools import cache
from itertools import product

import sympy as sp
from flint import acb, acb_mat, arb, ctx
from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_neutral_g5_blocks import data
from opus_b46_su9_toral import projector

# isort: split
from strings4d.leech import short_vectors_exact


def is_e8(a):
    s = [sp.Rational(x) for x in a]
    # The integer parts have even sum in either common fractional class.
    return len({x % 1 for x in s}) == 1 and s[0] % 1 in (0, sp.S.Half) and sum(s) % 2 == 0


def e8frame(g, prefer):
    rr = {
        tuple(r)
        for r in short_vectors_exact(g.tolist(), 2)
        if (sp.Matrix([r]) * g * sp.Matrix(r))[0] == 2
    }
    assert len(rr) == 240
    power = sp.Matrix([7**i for i in range(8)])
    d = g * power
    plus = {r for r in rr if (sp.Matrix([r]) * d)[0] > 0}
    assert len(plus) == 120
    simple = sorted(
        plus - {tuple(x + y for x, y in zip(r, s, strict=True)) for r in plus for s in plus}
    )
    assert len(simple) == 8
    M = sp.Matrix(simple)
    E = sp.eye(8)
    S = sp.Matrix.vstack(
        (E[0, :] + E[7, :] - sum((E[i, :] for i in range(1, 7)), sp.zeros(1, 8))) / 2,
        E[0, :] + E[1, :],
        *[E[i, :] - E[i - 1, :] for i in range(1, 7)],
    )
    k = M * g * M.T
    z = S * S.T

    def neighbors(G, i):
        return sum(G[i, j] == -1 for j in range(8))

    groups = [tuple(j for j in range(8) if neighbors(z, j) == neighbors(k, i)) for i in range(8)]

    def f(i, path):
        if i == 8:
            return tuple(path)
        for j in groups[i]:
            if j in path or any(k[i, a] != z[j, p] for a, p in enumerate(path)):
                continue
            q = f(i + 1, (*path, j))
            if q is not None:
                return q

    ans = f(0, ())
    assert ans is not None
    C = M.inv() * S[list(ans), :]
    assert C * C.T == g and abs(C.det()) == 1
    assert all(is_e8(r) for r in C.tolist())
    R = tuple(tuple(int(2 * y) for y in sp.Matrix([r]) * C) for r in rr)
    targets = [E[0, :] - E[j, :] for j in (1, 2, 3)]

    def dh(a, b):
        return sum(u * v for u, v in zip(a, b, strict=True))

    def t2(a):
        return tuple(int(2 * x) for x in a)

    old = []
    for r, w in zip(prefer, targets, strict=True):
        src, dest = t2(r * C), t2(w)
        rr = [v for v in R if all(not dh(v, s) for s in old)]
        Q = deque([(src, ())])
        visited = {src}
        while Q:
            u, path = Q.popleft()
            if u == dest:
                for v in path:
                    a = sp.Matrix([v]) / 2
                    C = C * (sp.eye(8) - a.T * a)
                assert r * C == w
                old.append(dest)
                break
            for v in rr:
                dp = dh(u, v)
                assert dp % 4 == 0
                t = tuple(a - dp // 4 * b for a, b in zip(u, v, strict=True))
                if t not in visited:
                    visited.add(t)
                    Q.append((t, (*path, v)))
        else:
            raise AssertionError(("A3 alignment failed", src, dest))
    assert C * C.T == g and all(is_e8(r) for r in C.tolist())
    return C


def charges(saved, dat, shift):
    names, legs, *rest = dat
    d, ib, gi, st, tab, w, support = saved
    _, GL, P, L1, L2, _ = d
    G = L1 * GL * L1.T
    E = projector(L1, GL)
    Et = projector(L1 + L2, GL)
    ri = GL * L1.T * G.inv()
    M = sp.Matrix([q for g, q, h in legs]) * gi * ib * P
    X = 2 * M * E * ri
    V = 2 * shift * P * E * ri
    assert (L1 * GL * L1.T).det() == (L2 * GL * L2.T).det() == 1
    assert all(x.is_Integer for x in P * GL * L1.T * G.inv())
    assert all(x.is_Integer for x in 3 * V)
    C = e8frame(G, (X[11, :], X[16, :], X[17, :]))
    p = X * C
    vv = V * C
    F0 = tuple(i for i, s in enumerate(names) if s == "F0")
    F3 = tuple(i for i, s in enumerate(names) if s == "F3")
    F6 = tuple(i for i, s in enumerate(names) if s == "F6")
    F0F3F6 = F0 + F3 + F6
    assert len(F0) == len(F3) == len(F6) == 4
    a = [(1 if i in F0F3F6 else 0) for i in range(18)]
    a[F0[0]] = a[F0[1]] = -5
    assert sum(a) == 0
    q = p - sp.Matrix(a) * vv
    assert all(is_e8(v) for v in q.tolist())
    assert all(not sum(q[:, j]) and not sum(p[:, j]) for j in range(8))
    L = (3, 17, 7, 16, 11, 15)
    print("V", tuple(vv), "a_F", a, flush=True)
    assert tuple((p[i, :] * vv.T)[0] for i in L) == (F(1, 3), 0, F(1, 3), 0, F(1, 3), F(1, 3))
    assert all(not any(M[i, :] * (sp.eye(28) - Et)) for i in L)
    return F0F3F6, L, tuple(tuple(v) for v in q.tolist()), p, tuple(vv), a


def rat(x):
    y = F(x)
    return arb(y.numerator) / y.denominator


class RealCover:
    def __init__(self, branch):
        self.b = tuple(map(rat, branch))
        n = len(self.b)
        self.g = n // 2 - 1
        g = self.g
        assert n == 2 * g + 2 and all(self.b[j + 1] > self.b[j] for j in range(n - 1))
        S = acb_mat(g, n - 1)
        for k in range(n - 1):
            a, b = self.b[k : k + 2]
            others = [(h, i <= k) for i, h in enumerate(self.b) if i not in (k, k + 1)]
            for j in range(g):

                def f(t, analytic, a=a, b=b, others=others, j=j):
                    x = (a + b) / 2 + (b - a) * t.cos() / 2
                    W = acb(1)
                    for h, left in others:
                        W *= x - h if left else h - x
                    return x**j / W.sqrt(analytic=analytic)

                S[j, k] = (
                    2 * acb.integral(f, 0, arb.pi(), deg_limit=30) / (acb(0, 1) ** (n - 1 - k))
                )
        M = acb_mat(g, g)
        N = acb_mat(g, g)
        for i in range(g):
            assert (sum(S[i, 2 * k] for k in range(g + 1))).contains(0)
            for j in range(g):
                M[i, j] = S[i, 2 * j]
                N[i, j] = sum(S[i, 2 * k + 1] for k in range(j, g))
        self.inv = M.inv()
        T = self.inv * N
        assert all((T[i, j] - T[j, i]).contains(0) for i in range(g) for j in range(i))
        self.t = acb_mat(
            g, g, [acb(0, ((T[i, j] + T[j, i]) / 2).imag) for i in range(g) for j in range(g)]
        )
        for i in range(1, g + 1):
            assert (
                acb_mat(i, i, [self.t[j, k] * acb(0, -1) for j in range(i) for k in range(i)])
                .det()
                .real
                > 0
            )
        # Exact Abel characteristics in this real-cut homology basis.
        ach = tuple(tuple(int(2 * i + 1 <= j < 2 * g + 1) for i in range(g)) for j in range(n))
        bch = tuple(tuple(-int(j // 2 == i) for i in range(g)) for j in range(n))
        self.ab = []
        for j in range(n):
            K = acb_mat(g, 1, [ach[j][i] for i in range(g)])
            L = acb_mat(g, 1, [bch[j][i] for i in range(g)])
            C = (K + self.t * L) * acb(1) / 2
            D = self.inv * acb_mat(
                g, 1, [-sum(S[i, k] for k in range(j, n - 1)) / 2 for i in range(g)]
            )
            assert all((C[i, 0] - D[i, 0]).contains(0) for i in range(g)), (j, C, D)
            self.ab.append(C)

    def mark(self, j):
        n = len(self.b)
        b = self.b[j]
        W = arb(1)
        for i, a in enumerate(self.b):
            if i != j:
                W *= abs(b - a)
        y = W.sqrt() * acb(0, 1) ** (n - 1 - j)
        return self.ab[j], self.inv * acb_mat(self.g, 1, [2 * b**m / y for m in range(self.g)])

    def ordinate(self, z):
        x = rat(z)
        b = self.b[-1]
        assert x > b
        V = acb_mat(self.g, 1)
        for j in range(self.g):

            def f(v, analytic, j=j):
                t = b + v**2
                W = acb(1)
                for a in self.b[:-1]:
                    W *= t - a
                return 2 * t**j / W.sqrt(analytic=analytic)

            V[j, 0] = acb.integral(f, 0, (x - b).sqrt(), deg_limit=30)
        D = arb(1)
        for a in self.b:
            D *= x - a
        W = self.inv * acb_mat(self.g, 1, [x**j / D.sqrt() for j in range(self.g)])
        return self.inv * V, W


UNIT_I = acb(0, 1)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), acb(0))


def product0(xs):
    ans = acb(1)
    for x in xs:
        ans *= x
    return ans


def row_bits(i, g):
    return tuple((i >> (g - 1 - k)) & 1 for k in range(g))


def bits_row(a):
    t = 0
    for x in a:
        t = 2 * t + x
    return t


class Evaluation:
    def __init__(self, C, centers):
        self.bo = cache(self.bo)
        self.oo = cache(self.oo)
        self.all_theta = cache(self.all_theta)
        self.C = C
        g = C.g
        self.pi = arb.pi()
        self.tau = C.t
        self.g = g
        self.pts = [C.ordinate(z) for z in centers]
        self.mark = [C.mark(j) for j in range(2 * g + 2)]
        log = time.monotonic()
        T0 = C.t.theta_jets(acb_mat(g, 1), 1)
        for q in range(2 ** (2 * g)):
            a = row_bits(q >> g, g)
            b = row_bits(q % 2**g, g)
            if sum(x * y for x, y in zip(a, b, strict=True)) % 2 == 0:
                continue
            der = [T0[q, k + 1] for k in range(g)]
            w = [dot(der, [u[i, 0] for i in range(g)]) for z, u in self.mark]
            zero = tuple(i for i, v in enumerate(w) if v.contains(0))
            if len(zero) == g - 1:
                self.row = q
                self.grad = der
                self.zeros = zero
                self.a, self.b = a, b
                break
        else:
            raise AssertionError("no certified nonsingular odd characteristic")
        self.theta_ordinary = [C.t.theta_jets(v, 1) for v, _ in self.pts]
        self.ab_chars = []
        for j in range(2 * g + 2):
            a = tuple(int(2 * i + 1 <= j < 2 * g + 1) for i in range(g))
            b = tuple(-int(j // 2 == i) for i in range(g))
            self.ab_chars.append((a, b))
        print(
            "prime-form odd characteristic",
            self.row,
            self.zeros,
            "setup sec",
            time.monotonic() - log,
            flush=True,
        )

    def bo(self, j, k, sign):
        """Prime numerator at a branchpoint, stripped of known simple zeros."""
        g = self.g
        ac, bc = self.ab_chars[j]
        bvec = tuple(rat(F(v, 2)) for v in bc)
        nA = [(a + c) % 2 for a, c in zip(self.a, bc, strict=True)]
        nB = [(b + c) % 2 for b, c in zip(self.b, ac, strict=True)]
        old_B = [(b + c) // 2 for b, c in zip(self.b, ac, strict=True)]
        row = (bits_row(nA) << g) + bits_row(nB)
        charsign = (-1) ** sum(x * y for x, y in zip(nA, old_B, strict=True))
        T = self.theta_ordinary[k]
        abu = self.pts[k][0]
        u0 = [-sign * abu[i, 0] for i in range(g)]
        qt = [sum(self.tau[i, j] * bvec[j] for j in range(g)) for i in range(g)]
        phase = (
            -self.pi
            * UNIT_I
            * (
                dot(bvec, qt)
                + 2 * dot(bvec, [u0[i] + rat(F(self.b[i] + ac[i], 2)) for i in range(g)])
            )
        )
        fac = phase.exp() * charsign
        ps = 1 if sign == -1 else (-1) ** sum(x * y for x, y in zip(nA, nB, strict=True))
        th = T[row, 0] * ps
        if j in self.zeros:
            df = [
                -sign * ps * T[row, ell + 1] - 2 * self.pi * UNIT_I * bvec[ell] * th
                for ell in range(g)
            ]
            omega_at_mark = self.mark[j][1]
            th = dot(df, [omega_at_mark[i, 0] for i in range(g)])
        ans = fac * th
        assert ans.is_finite() and not ans.contains(0), (j, k, sign, ans)
        return ans

    def oo(self, i, j, s, t):
        """Ordinary prime numerator; normalize using the odd parity."""
        if s == -1:
            return -self.oo(i, j, 1, -t)
        x = self.pts[i][0] - t * self.pts[j][0]
        ans = self.tau.theta(x)[0, self.row]
        assert ans.is_finite() and not ans.contains(0), (i, j, s, t, ans)
        return ans

    def thetacol(self, ax, bx, sx):
        v = []
        for i in range(self.g):
            z = rat(F(ax[i], 2)) + sum(self.tau[i, j] * rat(F(bx[j], 2)) for j in range(self.g))
            z += sum(rat(t) * self.pts[j][0][i, 0] for j, t in enumerate(sx) if t)
            v.append(z)
        return tuple(v)

    def all_theta(self, ax, bx, sx):
        v = self.thetacol(ax, bx, sx)
        return tuple(self.tau.theta(acb_mat(self.g, 1, list(v))).entries())

    def E8theta(self, cols):
        g = self.g
        th = [self.all_theta(*v) for v in cols]
        ans = sum((product0(t) for t in zip(*th, strict=True)), acb(0)) / (2**g)
        assert ans.is_finite()
        return ans

    def placements(self, lambdaF, X):
        """Branch-branch prime factors and oscillator determinant are common."""
        assert len(lambdaF) == 2 * self.g + 2 and len(X) == 6
        g = self.g
        ax, bx = tuple(
            tuple(
                tuple(
                    sum(self.ab_chars[j][ell][i] * r[a] for j, r in enumerate(lambdaF))
                    for i in range(g)
                )
                for a in range(8)
            )
            for ell in (0, 1)
        )
        bp = [[sum(a * b for a, b in zip(u, v, strict=True)) for v in X] for u in lambdaF]
        op = [[sum(a * b for a, b in zip(u, v, strict=True)) for v in X] for u in X]
        assert all(F(q).denominator == 1 for row in bp + op for q in row)
        out = {}
        time0 = time.monotonic()
        for index, s in enumerate(product((1, -1), repeat=6)):
            # Local coordinates over each ordinary point are the base z.
            # h_odd(P)^2 reverses sign on the other sheet. Each root has h=1,
            # and the associated h_odd contributes exactly this factor.
            coef = acb((-1) ** sum(v < 0 for v in s))
            for j in range(2 * g + 2):
                for k, sign in enumerate(s):
                    if bp[j][k]:
                        coef *= self.bo(j, k, sign) ** int(bp[j][k])
            for i in range(6):
                for j in range(i + 1, 6):
                    if op[i][j]:
                        coef *= self.oo(i, j, s[i], s[j]) ** int(op[i][j])
            c = [(ax[k], bx[k], tuple(s[j] * X[j][k] for j in range(6))) for k in range(8)]
            th = self.E8theta(c)
            out[s] = th * coef
            if index % 8 == 0:
                print(
                    "placement",
                    index,
                    "sec",
                    time.monotonic() - time0,
                    "cache",
                    self.all_theta.cache_info(),
                    flush=True,
                )
        assert all(v.is_finite() for v in out.values())
        ref = out[(1, 1, 1, 1, -1, -1)]
        assert not ref.contains(0), ref
        normalized = {s: x / ref for s, x in out.items()}
        for s, q in normalized.items():
            t = tuple(-x for x in s)
            if not (q - normalized[t]).contains(0):
                raise AssertionError(("COMPLEMENT DIFFERENCE", s, q, normalized[t]))
        sums = {}
        for ca, aa in product((1, -1), repeat=2):
            ans = sum(
                q * ca ** sum(s[i] < 0 for i in (0, 2, 4, 5)) * aa ** sum(s[i] < 0 for i in (1, 3))
                for s, q in normalized.items()
            )
            sums[ca, aa] = ans
            print("parity", ca, aa, "sum", ans, flush=True)
        return normalized, sums


def run(saved, right, mom, shift):
    ctx.prec = 112
    dat = data(saved, right, mom)
    f, o, q, p, v, a = charges(saved, dat, shift)
    d = F(1, 10000)
    C = RealCover([F(m, 10) + sign * d for m in (-8, -5, -2, 1, 4, 7) for sign in (-1, 1)])
    Q = Evaluation(C, [F(y, 10) for y in (32, 27, 19, 16, 12, 10)])
    branch = tuple(tuple(map(F, q[i])) for i in f)
    ordinary = tuple(tuple(map(F, q[i])) for i in o)
    first, sums = Q.placements(branch, ordinary)
    a2 = a.copy()
    a2[f[0]] = a2[f[1]] = 1
    a2[f[4]] = a2[f[5]] = -5
    rr = tuple(tuple(F(q[i][k]) + (a[i] - a2[i]) * F(v[k]) for k in range(8)) for i in f)
    assert all(is_e8(z) for z in rr)
    second, sums2 = Q.placements(rr, ordinary)
    assert all((val - second[key]).contains(0) for key, val in first.items())
    assert all((val - sums2[key]).contains(0) for key, val in sums.items())
    assert all(not val.contains(0) for val in sums.values())
    assert all(val.imag.contains(0) and val.imag.rad() < rat(F(1, 10**12)) for val in sums.values())
    expected = {
        (1, 1): F("95.258737781668546008"),
        (1, -1): F("-91.258737550106515068"),
        (-1, 1): F("95.258736358414678116"),
        (-1, -1): F("-91.258736953265140316"),
    }
    assert all(abs(val.real - rat(expected[key])) < rat(F(1, 10**12)) for key, val in sums.items())
    assert Q.all_theta.cache_info().misses < 100
    print(
        "Both balanced representatives give the same left block in all four parity choices",
        flush=True,
    )
    return sums


if __name__ == "__main__":
    run(*rebuild(with_shift=True))
