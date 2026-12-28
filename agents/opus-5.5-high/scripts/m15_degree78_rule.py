# ruff: noqa: E501
r"""Coefficients of W of degree 7 and 8 (four and five integrations) from the coefficient rule (task m15-degree78).

coefficient = V T:  T = sum_t w_t lambda(L_t) lambda(R_t), a rational number read modulo primes p = 1 mod 6 (coefficient_rule_zero, no integral);  V = int |H|^2, H the holomorphic right-moving form.
coefficient_rule_value stops at degree 6 because V was only known when a member of the family integrates point by point.  Here V = int |C P|^2 / lambda(P)^2 for a monomial P whose integral converges and whose class is a
multiple of H (K P = lambda K H as polynomials, modulo every prime: `same`; without that test other holomorphic forms enter and the values of V disagree).  The integrand is positive, the Monte Carlo has no
cancellation, and two monomials P give two independent values of the same V.
Status: the rule is a heuristic statement (checked against integrals), the residues are exact, V is numerical.
"""

import itertools
import math
from fractions import Fraction as Fr

import coefficient_rule as cr
import coefficient_rule_value as cv
import coefficient_rule_zero as cz
import higher_couplings_mc as hmc
import numpy as np

L3 = float(cr.lam())


class Lazy(cv.Value):
    """coefficient_rule_value.Value with some factors (z_i - z_j)^a left out of the stored polynomial and multiplied in only at the coefficients that the Cartier operator reads: p = 19 with five points then fits."""

    lazy, room = 0, 3e8

    def array(self, p):
        n = self.n
        m = {k: int((p - 1) * -v) for k, v in self.c.items() if v}
        lead = [0] * n
        for k, a in m.items():
            if cz.origin(k, n):
                lead[k[0] - 1] += a
        fac = {k: a for k, a in m.items() if not cz.origin(k, n)}

        def size(fs):
            top = [1] * (n + 1)
            for k, a in fs.items():
                for i in k[:2]:
                    top[i] += a
            return math.prod(top[1:])

        out = []
        while size(fac) > self.room / 30 and math.prod(a + 1 for _, a in out) < 200 or size(fac) > self.room:
            if len(out) == 5:
                raise MemoryError
            k = min(fac, key=lambda k: (size({q: a for q, a in fac.items() if q != k}), str(k)))
            out.append((k, fac.pop(k)))
        kind = np.uint16 if p < 41 else np.int64                             # a sum of at most p terms below p^2: p^3 < 65536 up to p = 37 after the reduction below
        x = np.ones([1] * n, kind)
        for k, a in sorted(fac.items(), key=str):
            i, j, s = k[0], k[1], (k[2] if len(k) == 3 else 1)
            y = np.zeros([d + (a if q + 1 in (i, j) else 0) for q, d in enumerate(x.shape)], kind)
            for b in range(a + 1):
                w = math.comb(a, b) * (-s) ** b % p
                if w:
                    d = [0] * n
                    if i:
                        d[i - 1] = a - b
                    d[j - 1] = b
                    y[tuple(slice(u, u + v) for u, v in zip(d, x.shape, strict=True))] += kind(w) * x
            y %= kind(p)
            x = y
        off, wt = np.zeros((1, n), np.int64), np.ones(1, np.int64)
        for k, a in out:
            i, j, s = k[0], k[1], (k[2] if len(k) == 3 else 1)
            o, w = [], []
            for b in range(a + 1):
                c = math.comb(a, b) * (-s) ** b % p
                if c:
                    d = np.zeros(n, np.int64)
                    if i:
                        d[i - 1] = a - b
                    d[j - 1] = b
                    o.append(off + d)
                    w.append(wt * c % p)
            off, wt = np.concatenate(o), np.concatenate(w)
        full = np.array(x.shape) + off.max(0)
        self.flat, self.shape, self.off, self.wt, self.full, self.lead, self.p = x.ravel(), np.array(x.shape), off, wt, full, lead, p
        self.step = np.array([math.prod(x.shape[i + 1 :]) for i in range(n)], np.int64)

    def cartier(self, P):
        p, cols = self.p, {}
        for k, v in P.items():
            q = np.array([p - 1 - a - b for a, b in zip(k, self.lead, strict=True)])
            lo, hi = np.maximum(0, -(q // p)), (self.full - 1 - q) // p
            if (hi < lo).any():
                continue
            g = np.stack(np.meshgrid(*[np.arange(a, b + 1) for a, b in zip(lo, hi, strict=True)], indexing="ij"), -1).reshape(-1, self.n)
            tot = np.zeros(len(g), np.int64)
            t = p * g + q
            for b in range(0, len(self.off), max(1, 2_000_000 // len(g))):
                o, w = self.off[b : b + max(1, 2_000_000 // len(g))], self.wt[b : b + max(1, 2_000_000 // len(g))]
                ix = t[:, None, :] - o[None]
                good = ((ix >= 0) & (ix < self.shape)).all(-1)
                a, c = np.nonzero(good)
                tot += np.bincount(a, self.flat[ix[a, c] @ self.step].astype(np.int64) * w[c], len(g)).astype(np.int64) % p
            for j in np.flatnonzero(tot % p):
                key = tuple(int(u) for u in g[j])
                cols[key] = (cols.get(key, 0) + v * int(tot[j])) % p
        return {j: v for j, v in cols.items() if v}


def setup(amp, o):
    tt, n = cz.forms(amp, o)
    if not tt:
        return None
    r = Lazy(tt, n)
    H = cv.right_sum(r)
    return (tt, n, r, H) if H else None


def rational(x, primes=(7, 13, 19, 31)):
    """(T, {prime: residue}, smallest rational, chance that random residues give one so small)."""
    tt, n, r, H = x
    polys = [H] + [q for t in r.poly for q in t]
    out = []
    for p in primes:
        try:
            c = r.comps(p, [cv.modp(P, p) for P in polys])
        except MemoryError:
            continue
        if c is not None:
            out.append((sum(w.numerator * pow(w.denominator, -1, p) * c[1 + 2 * i] * c[2 + 2 * i] for i, w in enumerate(r.w)) % p, p))
    if not out:
        return None, {}, 1.0
    if not any(a for a, _ in out):
        return Fr(0), dict((p, a) for a, p in out), 1 / math.prod(p for _, p in out)      # one prime is no proof of a zero: 1/19 at p = 19
    f, _ = cv.ratio(out)
    return f, dict((p, a) for a, p in out), 1.0 if f is None else cv.chance(f, out)


def divisors(pairs, n):
    """Rows A and constants c: margin of a set of exponents e = min(2 A e + c) over all collisions of integrated points, with each other, with a fixed point, or going to infinity."""
    at, rows, cs = {p: i for i, p in enumerate(pairs)}, [], []

    def add(ps, c, sg=1):
        v = np.zeros(len(pairs))
        for i, j in ps:
            v[at[min(i, j), max(i, j)]] += sg
        rows.append(v)
        cs.append(c)

    for m in range(1, n + 1):
        for s in itertools.combinations(range(1, n + 1), m):
            inner = list(itertools.combinations(s, 2))
            if m > 1:
                add(inner, 2 * (m - 1))
            for f in (0, n + 1):
                add(inner + [(i, f) for i in s], 2 * m)
            add(inner + [(i, j) for i in s for j in range(n + 2) if j not in s], -2 * m, -1)
    return np.array(rows), np.array(cs)


def monomials(r, n, most=400, block=1 << 16):
    """[(margin, exponents, extra powers over the base of r)] of convergent monomials: every exponent in (-1, 1] above its fractional part."""
    pairs = sorted(set(itertools.combinations(range(n + 2), 2)) - {(0, n + 1)})
    base = {k if k[1] != cr.O else (k[0], n + 1): float(v) for k, v in r.c.items()}
    low = np.array([base.get(k, 0.0) for k in pairs])
    start = np.array([max(0, math.ceil(-v - 1 + 1e-9)) for v in low])
    a, c = divisors(pairs, n)
    out = []
    for b in range(0, 1 << len(pairs), block):
        x = (np.arange(b, min(b + block, 1 << len(pairs)))[:, None] >> np.arange(len(pairs))) & 1
        e = low + start + x
        w = (2 * e @ a.T + c).min(1)
        for k in np.flatnonzero(w > 0.1):
            out.append((round(float(w[k]), 3), x[k]))
    out = sorted(out, key=lambda t: (-t[0], int(t[1].sum())))[:most]
    return [(w, dict(zip(pairs, (low + start + x).tolist(), strict=True)), {k: int(u) for k, u in zip(pairs, start + x, strict=True) if u}) for w, x in out]


def solve_mod(rows, b, p):
    """x with sum x_i rows_i = b modulo p, rows independent: list, or None."""
    keys = sorted(set(b).union(*rows))
    m = np.array([[v.get(k, 0) for v in rows] + [b.get(k, 0)] for k in keys], np.int64) % p
    r = 0
    for c in range(len(rows)):
        z = np.flatnonzero(m[r:, c])
        if not len(z):
            return None
        m[[r, r + z[0]]] = m[[r + z[0], r]]
        m[r] = m[r] * pow(int(m[r, c]), -1, p) % p
        k = np.flatnonzero(m[:, c])
        k = k[k != r]
        m[k] = (m[k] - m[k, c][:, None] * m[r]) % p
        r += 1
    return None if m[r:, -1].any() else [int(a) for a in m[:r, -1]]


def holomorphic(x, primes=(7, 13, 19, 31), want=1, most=80, rng=None):
    """[(coefficients, monomials (margin, exponents, extra powers), dimension of the convergent holomorphic forms, chance)]: convergent representatives sum a_i P_i of the class of H, K H = sum a_i K P_i modulo every prime."""
    tt, n, r, H = x
    ms = monomials(r, n)[:most]
    if not ms:
        return []
    im = {}
    for p in primes:
        try:
            r.array(p)
        except MemoryError:
            continue
        h = r.cartier(cv.modp(H, p))
        if h:
            im[p] = h, [r.cartier(cv.modp(cz.expand(m[2], n), p)) for m in ms]
    if not im:
        return []
    p0 = max(im)
    seen, out = set(), []
    order = list(range(len(ms)))
    for _ in range(20 * want):
        basis = []
        for i in order:                                                    # a basis of the convergent classes at the largest prime
            v = im[p0][1][i]
            if v and solve_mod([im[p0][1][j] for j in basis], v, p0) is None:
                basis.append(i)
        res = {p: solve_mod([q[j] for j in basis], h, p) for p, (h, q) in im.items()}
        res = {p: v for p, v in res.items() if v is not None}
        if res:
            a, ch = [], 0.0
            for k in range(len(basis)):
                o = [(v[k], p) for p, v in res.items()]
                f, _ = cv.ratio(o) if any(z for z, _ in o) else (Fr(0), True)
                a.append(f)
                ch = max(ch, 1.0 if f is None else 0.0 if f == 0 else cv.chance(f, o))
            if None not in a:
                key = tuple(j for j, f in zip(basis, a, strict=True) if f)
                if key not in seen:
                    seen.add(key)
                    out.append(([f for f in a if f], [ms[j] for j in key], len(basis), ch, sorted(res)))
        if len(out) >= want or rng is None:
            break
        rng.shuffle(order)
    return out


def positive(a, ms, n, samples, seed, blocks=20):
    """int |sum a_i C P_i|^2 / (2 pi)^n / Lambda^n and its error."""
    s, v = hmc.Sampler(n, (0, 1), False, np.random.default_rng(seed)), []
    e0 = {k: min(m[1][k] for m in ms) for k in ms[0][1]}
    for _ in range(blocks):
        z, d = s.draw(samples // blocks)
        one = np.ones(len(d), complex)
        y = [one, *z, 0 * one]
        dz = {k: y[k[0]] - y[k[1]] for k in e0}
        w = np.exp(sum(2 * c * np.log(np.abs(dz[k])) for k, c in e0.items() if c)) / d
        q = sum(float(f) * math.prod((dz[k] ** round(m[1][k] - e0[k]) for k in e0 if round(m[1][k] - e0[k])), start=one) for f, m in zip(a, ms, strict=True))
        w = w * np.abs(q) ** 2
        v.append(np.where(np.isfinite(w), w, 0).mean())
    v = np.array(v) / (2 * np.pi) ** n / L3**n
    return v.mean(), v.std() / math.sqrt(blocks - 1)


def volume(x, samples=200000, seed=1, want=1, primes=(7, 13, 19, 31)):
    """[(V, error, coefficients, extra powers, dimension, chance, primes)]."""
    out = []
    for a, ms, dim, ch, pr in holomorphic(x, primes, want, rng=np.random.default_rng(seed) if want > 1 else None):
        v, s = positive(a, ms, x[1], samples, seed + len(out))
        out.append((v, s, [str(f) for f in a], [{str(k): u for k, u in m[2].items()} for m in ms], dim, ch, pr))
    return out


def pieces_of_h(x):
    """[(weight, right exponents over all pairs)]: H as it comes from the pictures, a sum of monomials with factored exponents."""
    tt, n, r, _ = x
    pairs = sorted(set(itertools.combinations(range(n + 2), 2)) - {(0, n + 1)})
    fix = lambda e: {(k if k[1] != cr.O else (k[0], n + 1)): float(v) for k, v in e.items()}  # noqa: E731
    out = []
    for t, w, (pl, _) in zip(tt, r.w, r.poly, strict=True):
        if pl == r.poly[0][0]:
            e = fix(t[2])
            out.append((float(w), np.array([e.get(k, 0.0) for k in pairs])))
    return pairs, out


def partners(x, block=1 << 16, most=200):
    """Monomials P with int H conj(P) convergent piece by piece, for forms H without a convergent |H|^2: [(margin, exponents, extra powers)]."""
    tt, n, r, _ = x
    pairs, hs = pieces_of_h(x)
    base = {k if k[1] != cr.O else (k[0], n + 1): float(v) for k, v in r.c.items()}
    low = np.array([base.get(k, 0.0) for k in pairs])
    a, c = divisors(pairs, n)
    out = []
    for b in range(0, 1 << len(pairs), block):
        x_ = (np.arange(b, min(b + block, 1 << len(pairs)))[:, None] >> np.arange(len(pairs))) & 1
        e = low + x_
        w = np.min([((e + h) @ a.T + c).min(1) for _, h in hs], 0)
        for k in np.flatnonzero(w > 0.1):
            out.append((round(float(w[k]), 3), x_[k]))
    out = sorted(out, key=lambda t: (-t[0], int(t[1].sum())))[:most]
    return [(w, low + v, {k: int(u) for k, u in zip(pairs, v, strict=True) if u}) for w, v in out]


def mixed(x, e, samples, seed, blocks=20):
    """int H conj(C P) / (2 pi)^n / Lambda^n, H relative to its first weight, and its error."""
    n = x[1]
    pairs, hs = pieces_of_h(x)
    s, v = hmc.Sampler(n, (0, 1), False, np.random.default_rng(seed)), []
    for _ in range(blocks):
        z, d = s.draw(samples // blocks)
        one = np.ones(len(d), complex)
        y = [one, *z, 0 * one]
        lg = [np.log(y[i] - y[j]) for i, j in pairs]
        w = 0
        for a, h in hs:
            w = w + a * np.exp(sum((u + q) * k.real + 1j * round(u - q) * k.imag for u, q, k in zip(h, e, lg, strict=True) if u or q)).real
        w = w / d
        v.append(np.where(np.isfinite(w), w, 0).mean())
    v = np.array(v) / (2 * np.pi) ** n / L3**n
    return v.mean(), v.std() / math.sqrt(blocks - 1)


def volume_mixed(x, samples=400000, seed=1, want=2, primes=(7, 13, 19, 31)):
    """[(V, error, lambda, margin, extra powers)] from int H conj(P) = lambda(P) V."""
    tt, n, r, H = x
    out = []
    for w, e, extra in partners(x):
        P, o = cz.expand(extra, n), []
        for p in primes:
            c = r.comps(p, [cv.modp(H, p), cv.modp(P, p)])
            if c is not None:
                o.append((c[1], p))
        if not any(a for a, _ in o):
            continue
        f, _ = cv.ratio(o)
        if f is None or cv.chance(f, o) > 0.05:
            continue
        v, s = mixed(x, e, samples, seed + len(out))
        out.append((v / float(f), s / abs(float(f)), str(f), w, {str(k): u for k, u in extra.items()}))
        if len(out) == want:
            break
    return out


def bad(x):
    """[(points, centre, exponents left + right)] of the collisions where a piece of the integrand does not converge absolutely; None if one of them has spin 0 (a true subtraction would be needed)."""
    tt, n, _, _ = x
    pairs = sorted(set(itertools.combinations(range(n + 2), 2)) - {(0, n + 1)})
    a, c = divisors(pairs, n)
    fix = lambda e: np.array([{(k if k[1] != cr.O else (k[0], n + 1)): float(v) for k, v in e.items()}.get(k, 0.0) for k in pairs])  # noqa: E731
    names = []
    for m in range(1, n + 1):
        for s in itertools.combinations(range(1, n + 1), m):
            names += ([(s, None)] if m > 1 else []) + [(s, 0), (s, n + 1), (s, "oo")]
    out = {}
    for _, le, ri in tt:
        a_, b_ = fix(le), fix(ri)
        w, spin = (a_ + b_) @ a.T + c, np.rint((a_ - b_) @ a.T).astype(int)
        for k in np.flatnonzero(w < 0.01):
            if spin[k] % 4 == 0:
                return None
            out[names[k]] = min(out.get(names[k], 9), round(float(w[k]), 3))
    return [(*k, v) for k, v in out.items()]


def direct(x, samples, seed, blocks=20, turns=4):
    """The amplitude itself, all pieces, without the rule: (value over Lambda^n, error).  A collision that diverges but has spin is averaged over TURNS rotations of the colliding points about their centre, in the
    region where they are at least twice closer than anything else: the measure is the same, the leading term cancels, and the limit is the analytic continuation."""
    tt, n, _, _ = x
    cl = bad(x)
    if cl is None or any(c[1] is None or c[1] == "oo" for c in cl) or len(cl) > 1:
        return None
    pairs = sorted(set(itertools.combinations(range(n + 2), 2)) - {(0, n + 1)})
    ex = []
    for w, le, ri in tt:
        f = [{(k if k[1] != cr.O else (k[0], n + 1)): float(v) for k, v in e.items()} for e in (le, ri)]
        ex.append((w, [(k, f[0].get(q, 0.0), f[1].get(q, 0.0)) for k, q in enumerate(pairs) if f[0].get(q, 0.0) or f[1].get(q, 0.0)]))

    def integrand(z):
        y = [np.ones(len(z[0]), complex), *z, np.zeros(len(z[0]), complex)]
        lg = [np.log(y[i] - y[j]) for i, j in pairs]
        return sum((w * np.exp(sum((a + b) * lg[k].real + 1j * round(a - b) * lg[k].imag for k, a, b in e))).real for w, e in ex)

    s, v = hmc.Sampler(n, (0, 1), False, np.random.default_rng(seed)), []
    for _ in range(blocks):
        z, d = s.draw(samples // blocks)
        f = integrand(z)
        for pts, c, _ in cl:
            c = 1.0 if c == 0 else 0.0
            near = np.max([np.abs(z[i - 1] - c) for i in pts], 0)
            far = np.min([np.abs(z[i - 1] - c) for i in range(1, n + 1) if i not in pts] + [np.ones(len(d))], 0)
            q = np.flatnonzero(near < far / 2)
            g = f[q].copy()
            for t in range(1, turns):
                g += integrand([c + (z[i - 1][q] - c) * np.exp(2j * np.pi * t / turns) if i in pts else z[i - 1][q] for i in range(1, n + 1)])
            tight = np.min([np.abs(z[i - 1][q] - z[j - 1][q]) for i, j in itertools.combinations(pts, 2)] + [near[q]], 0)
            f[q] = np.where(tight > 1e-8, g / turns, 0)                   # closer than that the rounding eats the cancellation; what is dropped is of order 1e-8^(2/3)
        w = f / d
        v.append(np.where(np.isfinite(w), w, 0).mean())
    v = np.array(v) / (2 * np.pi) ** n / L3**n
    return v.mean(), v.std() / math.sqrt(blocks - 1)
