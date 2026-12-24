"""Faster left lattice sums for the two-point functions of e6_z6i_twopoint and e6_z6i_even, same
numbers (task z6i-stability).

L is the union of cosets (par, perp) of (planes of I) + (planes of the reversed part). The sum over
the reversed part depends on the par class only through its glue g in L_perp*/L_perp, so with the
planes of I in two groups
    sum = sum over (r, c) A_r(z) F_{K[r, c]}(z) B_c(z),
A, B = products of plane sums added over the classes with the same row or column of K (54 x 54
instead of 144 x 3456 for row Y169), F_g = reversed sum of the glue g. A shift al delta + fa h moves
only the par coordinates, so K is found once per lattice.
`use()` replaces the methods of LeftTwisted and LeftEven; `nodes4` the points of tau.
Run (check against the old sums): PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW GROUP
"""

import sys
import time

import e6_scalar_masses_theta as st
import e6_z6i_even as ev
import e6_z6i_twopoint as tp
import numpy as np

G24 = tp.G24


def structure(S):
    """Per class c of E6*/E6: (par classes, index tuples of the two groups, glue of each pair, perp
    classes, tuples of each glue, glue id of zero)."""
    if hasattr(S, "fast"):
        return S.fast
    out = []
    for c in range(3):
        x = S.reps + c * S.glue
        cl, ct = S.lp.classes(x), S.tp.classes(x)
        shape = [len(u) for u, _ in ct]
        perp = np.ravel_multi_index([i for _, i in ct], shape)
        grp, code = [], []
        for ks in (range(3), range(3, 7)):
            u, i = np.unique(np.ravel_multi_index([cl[k][1] for k in ks],
                                                  [len(cl[k][0]) for k in ks]), return_inverse=True)
            grp.append(np.stack(np.unravel_index(u, [len(cl[k][0]) for k in ks]), 1))
            code.append(i.ravel())
        n1, n2 = map(len, grp)
        pos = code[0] * n2 + code[1]
        o = np.lexsort((perp, pos))
        filled, first = np.unique(pos[o], return_index=True)
        k = len(pos) // len(filled)
        assert (np.diff(np.r_[first, len(pos)]) == k).all()
        tup, gl = np.unique(perp[o].reshape(-1, k), axis=0, return_inverse=True)
        M = np.full(n1 * n2, -1)
        M[filled] = gl.ravel()
        M = M.reshape(n1, n2)
        # glue that contains p_perp = 0
        z = [np.flatnonzero(np.abs(u).max(1) < 1e-6) for u, _ in ct]
        zero = -2
        if all(len(t) for t in z):
            t0 = np.ravel_multi_index([int(t[0]) for t in z], shape)
            hit = np.flatnonzero((tup == t0).any(1))
            zero = int(hit[0]) if len(hit) else -2
        pu = np.stack(np.unravel_index(tup, shape), -1)                  # glue, k, plane
        out.append(([u for u, _ in cl], grp, M, [(u, None) for u, _ in ct], pu, zero))
    S.fast = out
    return out


def merge(d, mark):
    """Glues with the same row of `mark` taken as one function, then equal rows and columns:
    (us, ordered groups, starts, K, perp classes, tuples of one glue of each function)."""
    us, grp, M, ct, pu, _ = d
    _, rep, i = np.unique(np.round(mark, 7), axis=0, return_index=True, return_inverse=True)
    M = np.where(M >= 0, i.ravel()[M], -1)
    _, r1, i1 = np.unique(M, axis=0, return_index=True, return_inverse=True)
    _, r2, i2 = np.unique(M, axis=1, return_index=True, return_inverse=True)
    o1, o2 = (np.argsort(x.ravel(), kind="stable") for x in (i1, i2))
    s1, s2 = (np.searchsorted(x.ravel()[o], np.arange(len(r)))
              for x, o, r in ((i1, o1, r1), (i2, o2, r2)))
    return us, (grp[0][o1], grp[1][o2]), (s1, s2), M[r1][:, r2], ct, pu[rep]


def perp_twisted(S, ct, pu, Pi):
    per = 1
    for j, ((u, _), b) in enumerate(zip(ct, S.perp, strict=True)):
        per = per * st.planar(list(u), b @ G24 @ b.T, Pi)[0][pu[:, :, j]]
    return per.sum(1)                                                       # glue, z


def perp_even(S, ct, pu, src, z, tau):
    vt = S.tp.sums(ct, src, z, tau)                                         # z, src, class
    per = 1
    for j in range(4):
        per = per * vt[j][:, :, pu[:, :, j]]
    return np.moveaxis(per.sum(-1), 2, 0)                                   # glue, z, src


def marks(x):
    x = x.reshape(len(x), -1)
    x = x / np.abs(x).max(0)
    return np.hstack([x.real, x.imag])


PROBE = np.array([.13 + .7j, .31 + .9j, -.2 + .61j])


def par_sums(self, al, be, fa, fb, z, tau, d):
    """The two compressed groups of plane sums."""
    S, (us, grp, starts, *_) = self.S, d
    nu = be * S.delta + fb * S.h
    x = al * S.delta + fa * S.h
    cl = [(u + x @ co, None) for u, co in zip(us, S.lp.co, strict=True)]
    val = S.lp.sums(cl, self.q, z, tau, nu if be or fb else None)
    part = []
    for g, ks, s in zip(grp, (range(3), range(3, 7)), starts, strict=True):
        t = 1
        for j, k in enumerate(ks):
            t = t * val[k][..., g[:, j]]
        part.append(np.add.reduceat(t, s, axis=2))
    return part


def contract(part, F, K):
    """sum_rc A_r F_K B_c; F (glue + 1, z) with a last row of zeros."""
    W = np.moveaxis(F[K], -1, 0)
    return ((part[0] @ W) * part[1]).sum(2)


def twisted(self, z, Pi, tau, al, be, fa=0, fb=0):
    S = self.S
    out = np.zeros((len(z), len(self.q), 3), complex)
    if not hasattr(S, "fast_t"):
        S.fast_t = [merge(d, marks(perp_twisted(S, d[3], d[4], PROBE))) for d in structure(S)]
    if getattr(self, "lastt", (None,))[0] is not Pi:
        self.lastt = Pi, [pad(perp_twisted(S, d[4], d[5], Pi)) for d in S.fast_t]
    for c, d in enumerate(S.fast_t):
        part = par_sums(self, al, be, fa, fb, z, tau, d)
        out[:, :, (c * S.first) % 3] = contract(part, self.lastt[1][c], d[3])
    return out


def pad(F):
    return np.concatenate([F, np.zeros((1, *F.shape[1:]))])


def even(self, z, tau, al, be, fa, fb):
    S = self.S
    out = np.zeros((len(z), len(self.q), 3), complex)
    if not hasattr(self, "fast"):
        self.fast = [[merge(d, marks(perp_even(S, d[3], d[4], self.src[s:s + 1], PROBE / 3,
                                               .1 + .8j))) for d in structure(S)]
                     for s in range(len(self.src))]
        self.last = {}
    if self.last.get("z") is not z or self.last["tau"] != tau:
        self.last = {"z": z, "tau": tau}
    for s, ds in enumerate(self.fast):
        on = self.which == s
        q, self.q = self.q, self.q[on]
        for c, d in enumerate(ds):
            if (s, c) not in self.last:
                self.last[s, c] = pad(perp_even(S, d[4], d[5], self.src[s:s + 1], z, tau)[..., 0])
            part = par_sums(self, al, be, fa, fb, z, tau, d)
            out[:, on, (c * S.first) % 3] = contract(part, self.last[s, c], d[3])
        self.q = q
    return out


def fixed(self, z, tau, al, be, fa, fb):
    S = self.S
    out = np.zeros((len(z), len(self.q), 3), complex)
    if not hasattr(S, "fast_0"):
        S.fast_0 = [merge(d, np.where(np.arange(len(d[4])) == d[5], 1., 0.)[:, None])
                    for d in structure(S)]
    for c, d in enumerate(S.fast_0):
        part = par_sums(self, al, be, fa, fb, z, tau, d)
        one = len(np.unique(d[3][d[3] >= 0])) - 1                 # the mark 1 is the last one
        W = (d[3] == one).astype(float) if structure(S)[c][5] >= 0 else 0 * d[3]
        out[..., (c * S.first) % 3] = ((part[0] @ W) * part[1]).sum(2)
    return out


def closed_phase(S, left, a, al, b, be):
    """The closed formula of e6_z6i_even.phase (h.delta integer) without the partition function,
    which needs too much memory in the larger lattices. Checked there pair by pair for small ones;
    `defects` tests the covariance of every model."""
    hh = S.h @ G24 @ S.h - ev.V @ ev.V - S.R.v @ S.R.v
    hd, dd = S.h @ G24 @ S.delta, S.delta @ G24 @ S.delta - 1
    assert abs(hd - round(hd)) < 1e-6
    a, b = a % 6, b % 6
    return np.exp(-1j * np.pi * (a * b * hh + al * be * dd)) * S.s**(a * be + b * al)


def defects(func):
    """Relative defects of a two-point function under S, T, z -> -z, z + 1, z + tau."""
    z, tau = np.array([.31 + .17j]), .21 + 1.07j
    v = func(z, tau)
    size = np.abs(v).max()
    return [float(np.abs(w - v).max() / size) for w in (
        func(z / tau, -1 / tau) / abs(tau)**4, func(z, tau + 1), func(-z, tau), func(z + 1, tau),
        func(z + tau, tau))]


OLD = tp.LeftTwisted.__call__, ev.LeftEven.even, ev.LeftEven.fixed


def zero(self, tau, al, be, fa, fb):
    q, self.q = self.q, np.zeros((1, 24))
    out = tp.LeftTwisted.__call__(self, np.zeros(1, complex), np.array([tau]), tau, al, be, fa,
                                  fb)[0, 0]
    self.q = q
    return out


PHASE = ev.phase


def use(on=True, closed=False):
    ev.phase = closed_phase if closed else PHASE
    new = (twisted, even, fixed) if on else OLD
    tp.LeftTwisted.__call__, ev.LeftEven.even, ev.LeftEven.fixed = new
    ev.LeftEven.zero = zero


if __name__ == "__main__":
    import e6_z6i_masses as ms
    S = tp.Setup(sys.argv[1])
    S.row = sys.argv[1]
    z, tau = np.array([.31 + .17j, .11 + .4j, .02 - .33j]), .21 + 1.07j
    use()
    t = time.time()
    structure(S)
    print("structure", round(time.time() - t, 1), "s", [d[2].shape for d in S.fast],
          [len(d[4]) for d in S.fast], [d[5] for d in S.fast])
    for name in sys.argv[2:]:
        val = []
        for new in (True, False):
            use(new)
            S.__dict__.pop("phases", None)
            fields, f = ms.group(S, name)
            t = time.time()
            f(z[:1], tau)
            t1 = time.time()
            val.append(f(z, tau))
            print(name, "new" if new else "old", round(t1 - t, 1), round(time.time() - t1, 1), "s",
                  flush=True)
        if hasattr(S, "fast_t"):
            print("   K", [d[3].shape for d in S.fast_t], [len(d[5]) for d in S.fast_t])
        print("   relative difference", np.abs(val[0] - val[1]).max() / np.abs(val[1]).max())
