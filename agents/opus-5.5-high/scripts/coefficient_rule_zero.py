# ruff: noqa: E501
r"""The coefficient rule modulo a prime (task coefficient-rule): no integral, no random number.

An amplitude is sum_t w_t int eta(L_t) conj(eta(R_t)), eta(e) = prod (z_i - z_j)^(e_ij) dz, exponents in Z/6, L_t = R_t mod 1. Take a common base c <= 0 (c = e mod 1), so
eta(e) = C P dz with a polynomial P. For a prime p = 1 mod 6, C = C^p G with G = prod (z_i - z_j)^((p-1)(-c_ij)) a polynomial, and the Cartier operator is
  K(C z^k dz) = C sum_j [z^(p j + p - 1 - k)] G z^j dz   (mod p);   K kills exact forms, so K is an operator on cohomology with finite image.
The right-moving form is an eigenvector H of K (the holomorphic top form). lambda(P) = component of K P along H in the eigenspace decomposition, over that of H.
Rule: coefficient = V_H sum_t w_t lambda(L_t) lambda(R_t), V_H = int |H|^2; zero if the sum is 0 mod p.
"""

import math
from collections import defaultdict
from fractions import Fraction as Fr

import coefficient_rule as cr
import numpy as np

ORIGIN = cr.O


def forms(amp, ids, acc=None):
    """[(weight, left exponents, right exponents)], n; on the z plane if the images match, else on the cover."""
    import higher_couplings_mc as mc

    n = len(ids) - 3
    try:
        p, n, _ = cr.plane(amp, ids, acc)
        return [(w, {q: a for q, a, b in k if a}, {q: b for q, a, b in k if b}) for k, w in p.items()], n
    except AssertionError:
        acc = mc.pieces(amp, ids)[0] if acc is None else acc
        t = cr.cover_terms({k: w for k, w in acc.items() if abs(w) > 1e-12})
        return [(w, {q: v[0] for q, v in e.items() if v[0]}, {q: v[1] for q, v in e.items() if v[1]}) for e, w in t], n


def origin(k, n):
    return k[1] == ORIGIN or k[1] == n + 1


def expand(powers, n):
    """prod (z_i - s z_j)^m (and z_i^m) as {exponents: integer}."""
    cur = {(0,) * n: 1}
    for k, m in powers.items():
        if not m:
            continue
        new = defaultdict(int)
        if origin(k, n):
            for e, v in cur.items():
                q = list(e)
                q[k[0] - 1] += m
                new[tuple(q)] += v
        else:
            i, j, s = k[0], k[1], (k[2] if len(k) == 3 else 1)
            for e, v in cur.items():
                for a in range(m + 1):
                    q = list(e)
                    if i:
                        q[i - 1] += m - a
                    q[j - 1] += a
                    new[tuple(q)] += v * math.comb(m, a) * (-s) ** a
        cur = {e: v for e, v in new.items() if v}
    return cur


class Rule:
    """Set up for a list of terms: base c, polynomials of the left and right forms."""

    def __init__(self, terms, n, cut=4e8):
        self.n, self.terms, self.cut = n, terms, cut
        ex = [e for t in terms for e in t[1:]]
        keys = set().union(*ex)
        self.c = {}
        for k in keys:
            m = min(e.get(k, Fr(0)) for e in ex)
            self.c[k] = m if m <= 0 else m - math.ceil(m)
        self.poly = [tuple(expand({k: int(e.get(k, Fr(0)) - v) for k, v in self.c.items()}, n) for e in t[1:]) for t in terms]
        w0 = terms[0][0]
        self.w = []
        for t in terms:
            r = Fr(float((t[0] / w0).real)).limit_denominator(4096)
            assert abs(complex(t[0] / w0) - float(r)) < 1e-9, "weights not in rational ratio"
            self.w.append(r)

    def size(self, p):
        """Number of entries of the array of G."""
        top = [1] * (self.n + 1)
        for k, v in self.c.items():
            if not origin(k, self.n):
                for i in k[:2]:
                    top[i] += int((p - 1) * -v)
        return math.prod(top[1:])

    def array(self, p):
        """Coefficients of G without the powers of z_i alone (kept in lead)."""
        n, kind = self.n, np.int16 if p <= 31 else np.int64    # a sum of a + 1 <= p terms below p^2 fits in 16 bits up to p = 31
        if self.size(p) > self.cut:
            raise MemoryError
        m = {k: int((p - 1) * -v) for k, v in self.c.items() if v}
        assert all(((p - 1) * v).denominator == 1 for v in self.c.values())
        lead = [0] * n
        for k, a in m.items():
            if origin(k, n):
                lead[k[0] - 1] += a
        x = np.zeros([1] * n, kind)
        x[(0,) * n] = 1
        for k, a in sorted(m.items(), key=str):
            if origin(k, n):
                continue
            i, j, s = k[0], k[1], (k[2] if len(k) == 3 else 1)
            new = [d + (a if q + 1 in (i, j) else 0) for q, d in enumerate(x.shape)]
            out = np.zeros(new, kind)
            for b in range(a + 1):
                w = math.comb(a, b) * (-s) ** b % p
                if w:
                    d = [0] * n
                    if i:
                        d[i - 1] = a - b
                    d[j - 1] = b
                    out[tuple(slice(u, u + v) for u, v in zip(d, x.shape, strict=True))] += kind(w) * x
            out %= p
            x = out
        self.x, self.lead, self.p = x, lead, p

    def cartier(self, P):
        p, x, cols = self.p, self.x, defaultdict(int)
        for k, v in P.items():
            q = [p - 1 - a - b for a, b in zip(k, self.lead, strict=True)]       # index p j + q
            j0 = [max(0, -(a // p)) for a in q]
            part = x[tuple(slice(p * j + a, None, p) for j, a in zip(j0, q, strict=True))]
            for j in np.argwhere(part):
                cols[tuple(int(a) + b for a, b in zip(j, j0, strict=True))] += v * int(part[tuple(j)])
        return {j: v % p for j, v in cols.items() if v % p}

    def solve(self, p):
        """(sum_t w_t lambda(L_t) lambda(R_t) mod p, eigenvalue, H, list of (lambda L, lambda R)), or a string that says why not."""
        self.array(p)
        memo = {}

        def K(k):
            if k not in memo:
                memo[k] = self.cartier({k: 1})
            return memo[k]

        def apply(P):
            out = defaultdict(int)
            for k, v in P.items():
                for j, w in K(k).items():
                    out[j] += v * w
            return {j: v % p for j, v in out.items() if v % p}

        imgs = [tuple(self.cartier(P) for P in t) for t in self.poly]
        if not any(any(t) for t in imgs):
            return 0, None, None, []
        # closed space
        basis, piv, todo = [], {}, [v for t in imgs for v in t if v]

        def red(v, keep=False):
            v, co = dict(v), defaultdict(int)
            while v:
                k = max(v)
                if k not in piv:
                    if keep:
                        return v, co
                    return v, co
                b, inv = piv[k]
                w = v[k] * inv % p
                co[b] = (co[b] + w) % p
                for m, x in basis[b].items():
                    y = (v.get(m, 0) - w * x) % p
                    if y:
                        v[m] = y
                    else:
                        v.pop(m, None)
            return v, co

        rows = []
        while todo:
            v = todo.pop()
            r, _ = red(v)
            if r:
                k = max(r)
                piv[k] = (len(basis), pow(r[k], -1, p))
                basis.append(r)
                rows.append(None)
                todo.append(apply(r))
        d = len(basis)
        A = np.zeros((d, d), np.int64)                         # columns: K b_i
        for i, b in enumerate(basis):
            r, co = red(apply(b))
            assert not r
            for j, w in co.items():
                A[j, i] = w

        def vec(v):
            r, co = red(v)
            assert not r
            return np.array([co.get(i, 0) for i in range(d)], np.int64)

        self.dim = d
        L = [(vec(a), vec(b)) for a, b in imgs]
        # the right-moving form sum: with one left form it is the eigenvector itself
        groups = defaultdict(lambda: np.zeros(d, np.int64))
        for (pl, _), (_, b), w in zip(self.poly, L, self.w, strict=True):
            key = tuple(sorted(pl.items()))
            groups[key] = (groups[key] + w.numerator * pow(w.denominator, -1, p) * b) % p
        cand = [g for g in groups.values() if g.any()]
        if not cand:
            return 0, None, None, []
        eig = []
        for u in range(1, p):
            M = (A - u * np.eye(d, dtype=np.int64)) % p
            Mk = M.copy()
            for _ in range(d.bit_length()):
                Mk = Mk @ Mk % p
            ker = nullspace(Mk, p)
            if len(ker):
                eig.append((u, ker, nullspace(Mk.T % p, p)))   # generalized eigenspace and its left partner
        self.eig = [(u, len(k)) for u, k, _ in eig]
        used = [(u, k, d) for u, k, d in eig if any((d @ g % p).any() for g in cand)]
        self.used = [(u, len(k)) for u, k, _ in used]
        if not used:
            return 0, None, None, []
        parts = []
        for u, k, dual in used:
            # pairing in this eigenspace: matrices dual.L and dual.R in the dual basis
            G = dual @ k.T % p
            Gi = inverse(G, p)
            T = np.zeros((len(k), len(k)), np.int64)
            for (a, b), w in zip(L, self.w, strict=True):
                x, y = Gi @ (dual @ a % p) % p, Gi @ (dual @ b % p) % p
                T = (T + w.numerator * pow(w.denominator, -1, p) * np.outer(x, y)) % p
            parts.append((u, T, k))
        self.parts = parts
        H = {m: v for m, v in combine(basis, parts[0][2][0], p).items()}
        return (0 if not any(T.any() for _, T, _ in parts) else 1), [(u, T.tolist()) for u, T, _ in parts], H, []


def combine(basis, v, p):
    out = defaultdict(int)
    for b, w in zip(basis, v, strict=True):
        for k, x in b.items():
            out[k] += int(w) * x
    return {k: x % p for k, x in out.items() if x % p}


def nullspace(M, p):
    M = M.copy() % p
    r, piv, (m, n) = 0, [], M.shape
    for c in range(n):
        z = [i for i in range(r, m) if M[i, c]]
        if not z:
            continue
        M[[r, z[0]]] = M[[z[0], r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, p) % p
        for i in range(m):
            if i != r and M[i, c]:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    out = np.zeros((len(free), n), np.int64)
    for a, f in enumerate(free):
        out[a, f] = 1
        for i, c in enumerate(piv):
            out[a, c] = -M[i, f] % p
    return out


def inverse(M, p):
    n = len(M)
    A = np.concatenate([M % p, np.eye(n, dtype=np.int64)], 1)
    for c in range(n):
        z = next(i for i in range(c, n) if A[i, c])
        A[[c, z]] = A[[z, c]]
        A[c] = A[c] * pow(int(A[c, c]), -1, p) % p
        for i in range(n):
            if i != c:
                A[i] = (A[i] - A[i, c] * A[c]) % p
    return A[:, n:]


def zero(amp, ids, primes=(7, 13)):
    """True if the rule says zero for every prime, False if not, None if there is no piece at all."""
    t, n = forms(amp, ids)
    if not t:
        return None
    r = Rule(t, n)
    return all(r.solve(p)[0] == 0 for p in primes)
