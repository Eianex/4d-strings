"""Counting of large up values with one light Higgs, N and nu on (task build-five2).

stat: random valleys with F = 0 and one light Hu; how many up values the four families left by the
first pair have, and whether a triplet is light with it.
one: the same with the second up value asked to vanish as an extra condition.
Third word: seed.  Word c2=: the free ratio of contractions.
Word heavy: the lightest triplet is asked to have size 0.1.
Word dflat: D = 0 is asked too, for the SU(2) that mixes N and nu and the four U(1) that act.
"""

import sys
from collections import Counter

import build_five2 as b
import numpy as np
import scipy.optimize as so


def split(v):
    z = v[:22] + 1j * v[22:]
    return z[:3], z[3:13].reshape(5, 2), z[13:15], z[15:22]


def up_values(x, s, y, k):
    c = b.weights(x)
    ll = np.array([0, *(s[b.PARTNER[i]] @ y for i in range(1, 5))])
    q = b.light([ll])
    up = b.matrix(c["Q"], c["u"], c["Hu"], k[:5])
    return np.linalg.svd(q.T @ up @ q, compute_uv=False)


def dterms(x, s, y, g):
    """D = 0 after a complexified gauge transformation: S' = g S, y' = g^-T y, S-field g M g^-1.
    g: 9 real numbers: triangular SU(2) part (3), rescalings of the 27s under the U(1) of E6 and
    the three U(1) (4), size of V+ and size of the S field (2)."""
    h = np.array([[np.exp(g[0]), g[1] + 1j * g[2]], [0, np.exp(-g[0])]])
    q = np.array([(1, 0, -2, 0), (1, 0, 1, 1), (1, 0, 1, -1), (1, 0, 1, 1), (1, 0, 1, -1)])
    sp = np.exp(q @ g[3:7])[:, None] * (s @ h.T)
    yp = np.exp(np.array([-1, -1, -1, 0]) @ g[3:7]) * (np.linalg.inv(h).T @ y)
    m = (3 * x[0] - x[1] + x[2] / 2) / 2  # half of N - nu
    a = g[8] * h @ np.diag([m, -m]) @ np.linalg.inv(h)
    d = sp.T @ sp.conj() - np.outer(yp, yp.conj()).conj() + a @ a.conj().T - a.conj().T @ a
    n = (abs(sp) ** 2).sum(1)
    ny, nv = np.vdot(yp, yp).real, g[7] ** 2
    return [d[0, 0].real - d[1, 1].real, d[0, 1].real, d[0, 1].imag, d.trace().real,
            3 * nv - ny, q[:, 2] @ n - ny + 3 * nv, q[:, 3] @ n]  # fmt: skip


def minors(x, s, y, k):
    """All 2 x 2 minors of the up matrix on the copies left by the first pair (smooth)."""
    c = b.weights(x)
    ll = np.array([0, *(s[b.PARTNER[i]] @ y for i in range(1, 5))])
    p = np.eye(5) - np.outer(ll.conj(), ll) / np.vdot(ll, ll)
    m = p.T @ b.matrix(c["Q"], c["u"], c["Hu"], k[:5]) @ p
    i, j = np.triu_indices(5, 1)
    d = m[np.ix_(i, i)] * m[np.ix_(j, j)] - m[np.ix_(i, j)] * m[np.ix_(j, i)]
    return d.ravel(), np.linalg.norm(m)


def run(one, seed, tries, heavy=False, dflat=False):
    rng = np.random.default_rng(seed)
    table = Counter()
    ratios = []
    for _ in range(tries):

        def f(v):
            x, s, y, k = split(v[:44])
            out = np.array(list(b.flat(s, y)) + list(k @ b.wide(x, s, y, "Hu", "Hd")))
            if one:
                d, size = minors(x, s, y, k)
                out = np.concatenate([out, d])
            norms = [np.linalg.norm(t) - 1 for t in (x, y, k, s[0], s[1:3], s[3:])]
            if one:
                norms.append(size - 0.5)
            if dflat:
                norms += dterms(x, s, y, v[44:])
            if heavy:
                t = b.wide(x, s, y, "T", "Tb")
                norms.append(np.linalg.svd(t, compute_uv=False)[-1] - 0.1)
            return np.concatenate([out.real, out.imag, norms])

        start = rng.normal(size=53 if dflat else 44)
        r = so.least_squares(f, start, xtol=1e-15, ftol=1e-15, gtol=1e-15,
                             max_nfev=60 if one and tries > 25 else 150)  # fmt: skip
        if r.cost > 1e-20:
            table["no solution from this start"] += 1
            continue
        x, s, y, k = split(r.x[:44])
        w = up_values(x, s, y, k)
        hu = np.linalg.svd(b.wide(x, s, y, "Hu", "Hd"), compute_uv=False)
        t = np.linalg.svd(b.wide(x, s, y, "T", "Tb"), compute_uv=False)
        rank2 = np.linalg.svd(s, compute_uv=False)[1] > 1e-3
        key = (
            f"up values {int((w > 1e-5).sum())}",
            f"light Hu {int((hu < 1e-6).sum())}",
            f"light triplets {int((t < 1e-6).sum())}",
            "N, nu independent" if rank2 else "N, nu parallel",
        )
        table[key] += 1
        if w[1] > 1e-5:
            ratios.append(w[1] / w[0])
        elif heavy and w[0] > 0.1:
            c = np.array(list(b.weights(x).values()))
            print("   opposites y", np.round(abs(y), 3), "frame", np.round(r.x[44:], 2).tolist())
            print("   Hu copies", np.round(abs(k), 2), "|S|", np.round(abs(s), 2).tolist())
            print("      charges over the one of Q", np.round(c / c[0], 2).tolist())
    for key, n in table.most_common():
        print("  ", n, key)
    if ratios:
        print("   second/first: min, median, max", np.round(np.quantile(ratios, [0, 0.5, 1]), 3))


if __name__ == "__main__":
    mode = sys.argv[1]
    b.C2 = float(next((a[3:] for a in sys.argv if a.startswith("c2=")), b.C2))
    run(mode == "one", int(sys.argv[3]), int(sys.argv[2]), "heavy" in sys.argv, "dflat" in sys.argv)
