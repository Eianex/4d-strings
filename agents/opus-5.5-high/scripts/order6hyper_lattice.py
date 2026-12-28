# ruff: noqa: E501, E731, E741
r"""Every hypercharge that leaves the whole string without fractional charges, for given models (task order6-hyper).

Statement.  Let q(p) = lambda.p with lambda = Y + (weak coweight) - (colour coweight): electric charge corrected by triality.  If q is whole on every state of the string, at any mass, lambda lies in E8 x E8 (the lattice is its own dual) and lambda.P = 0 mod N
for every shift or line P / N.  Then lambda.lambda = (k_Y + 1)/2 + 2/3 is even:  k_Y = 5/3, 17/3, 29/3, 41/3, ...  For k_Y = 5/3 lambda is a root of E8 x E8 left alone by all shifts, with colour and weak charge: a massless SU(5) boson that no neutral vev can break.
So these hypercharges are a finite list of lattice vectors for each k_Y: no search tree.  The hypercharge may also lie in non-abelian hidden groups.
Run: python FILE TOP OUT.pkl   (Z3 x Z3, all spectra of /tmp/order6/z33sig.pkl, norms 4 to TOP)
"""

import pickle
import sys
import time
from collections import Counter

import numpy as np
import order6_close as K
import order6_full as f
import origin2_weights as ow

T = K.T
WANT = {"32": {1: 3}, "3b": {-4: 3, 2: 3}, "2": {-3: 3}, "1": {6: 3}}
KIND = {(1, 0, 1): ("32", 1), (0, 1, 1): ("32", -1), (0, 1, 0): ("3b", 1), (1, 0, 0): ("3b", -1), (0, 0, 1): ("2", 1), (0, 0, 0): ("1", 1)}


def lattice(top):
    """{norm: vectors of E8} up to norm top."""
    v = ow.e8_vectors(top) / 2
    n = np.rint((v**2).sum(1)).astype(int)
    return {k: v[n == k] for k in range(0, top + 1, 2)}


class Table:
    """lambda = (l1, l2) with products (-1, 0, 1) with the colour and weak roots, the visible roots in the first E8 (split=False) or colour in the first and weak in the second."""

    def __init__(self, top):
        E = lattice(top)
        t = T[:, :8]
        self.top = top
        self.l1 = {n: v[(np.rint(v @ t.T) == [-1, 0, 1]).all(1)] for n, v in E.items()}
        self.l2 = E

    def pick(self, P, N=3):
        """All lambda with lambda.P = 0 mod N for the shifts P (sums over the two E8 matched through their residues)."""
        out = []
        w = N ** np.arange(len(P))
        A = np.array(P).T
        key1 = {n: (np.rint(v @ A[:8]).astype(int) % N) @ w for n, v in self.l1.items() if len(v)}
        key2 = {n: (-np.rint(v @ A[8:]).astype(int) % N) @ w for n, v in self.l2.items()}
        for n1, k1 in key1.items():
            for n2, k2 in key2.items():
                if not 4 <= n1 + n2 <= self.top:
                    continue
                o = np.argsort(k2, kind="stable")
                s = k2[o]
                lo, hi = np.searchsorted(s, k1), np.searchsorted(s, k1, side="right")
                c = hi - lo
                i = np.repeat(np.arange(len(k1)), c)
                j = o[np.concatenate([np.arange(a, b) for a, b in zip(lo, hi, strict=True)])] if c.sum() else np.zeros(0, int)
                out.append(np.c_[self.l1[n1][i], self.l2[n2][j]])
        return np.concatenate(out)


def fields(w, n):
    """{kind: (weights p, net numbers)} of the highest weights, sign chosen so that quark doublets are positive; w in units 1/6."""
    d = np.rint(w @ T.T / 6).astype(int)
    q = (((d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1)) * n).sum()
    sg = 1 if q > 0 else -1
    F = {k: Counter() for k in WANT}
    for a, x, m in zip(map(tuple, (d * sg).tolist()), map(tuple, np.rint(2 * w * sg).astype(int).tolist()), n.tolist(), strict=True):
        if a in KIND:
            k, s = KIND[a]
            F[k][tuple(s * z for z in x)] += s * m
    out = {}
    for k, c in F.items():
        c = {x: m for x, m in c.items() if m}
        out[k] = np.array(list(c)).reshape(-1, 16) / 12, np.array(list(c.values()), int)
    return out, sg


def exact(F, L):
    """Which lambda give exactly three families: every net charge right.  Moments first, then the full count."""
    y = 6 * (L - T[2] / 2 + (2 * T[0] + T[1]) / 3)
    for k, (p, m) in F.items():
        q = np.rint(p @ y.T)
        assert np.abs(q - p @ y.T).max(initial=0) < 1e-6
        for e in (1, 2, 3, 4):
            if k in ("2", "1") and e % 2 == 0:
                continue                                              # these kinds are their own conjugates: only odd moments
            ok = m @ q**e == sum(n * v**e for v, n in WANT[k].items())
            q, y, L = q[:, ok], y[ok], L[ok]
            if not len(L):
                return y / 6, L
    good = []
    for i, v in enumerate(y):
        ok = True
        for k, (p, m) in F.items():
            c = Counter()
            for a, b in zip(np.rint(p @ v).astype(int).tolist(), m.tolist(), strict=True):
                s = -1 if k in ("2", "1") and a < 0 else 1
                if a or k not in ("2", "1"):
                    c[s * a] += s * b
            ok &= {a: b for a, b in c.items() if b} == {(abs(a) if k in ("2", "1") else a): (b if a > 0 or k == "3b" else -b) for a, b in WANT[k].items()}
        if ok:
            good.append(i)
    return y[good] / 6, L[good]


def dominant(L, S):
    """One lambda for each orbit of the Weyl group of the unbroken roots that do not touch colour or the weak force."""
    R = f.gauge_roots(S)
    R = R[(np.abs(R @ T.T) < 1e-9).all(1)]
    if len(R) and len(L):
        s = f.simple(R)
        while True:
            q = np.rint(L @ s.T)
            if (q >= 0).all():
                break
            for i in range(len(s)):
                q = np.rint(L @ s[i])
                L = L - np.minimum(q, 0)[:, None] * s[i]
    return np.unique(np.rint(2 * L).astype(int), axis=0) / 2


def order(y, w, sg):
    """Hypercharges that differ by nothing visible on the massless fields count once."""
    keep = {}
    for i, v in enumerate(np.rint(6 * w @ y.T / 6 * sg).astype(int).T):
        keep.setdefault(v.tobytes(), i)
    return sorted(keep.values())


if __name__ == "__main__":
    from order6_z33_top import spec

    top = int(sys.argv[1])
    tab = Table(top)
    print({n: (len(tab.l1[n]), len(tab.l2[n])) for n in tab.l2}, flush=True)
    with open("/tmp/order6/z33sig.pkl", "rb") as fh:
        reps = [v[0] for v in pickle.load(fh).values()]
    C, out, t0 = Counter(), [], time.time()
    for n, (i, x, a, b, e) in enumerate(reps):
        P, (w, I) = spec(i, x, a, b, e)
        L = dominant(tab.pick(P), [2 * p for p in P])
        F, sg = fields(w, I[:, 2] * I[:, 6])
        C["lambda tried"] += len(L)
        assert not len(L) or np.abs((w / 6) @ L[:50].T - np.rint((w / 6) @ L[:50].T)).max() < 1e-6
        y, L = exact(F, L)
        if len(y):
            C["models"] += 1
            for j in order(y, w, sg):
                k = round(float(L[j] @ L[j]))
                C["norm", k] += 1
                out.append((n, (i, x, a, b, e), k, y[j], sg))
        if n % 500 == 0:
            print(n, dict(C), round(time.time() - t0), flush=True)
    print(len(reps), dict(C), round(time.time() - t0))
    with open(sys.argv[2], "wb") as fh:
        pickle.dump(out, fh)
