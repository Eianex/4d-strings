"""One point of the published 5 - 2 string with the charge rule put in (task build-five2).

Order of the copies: 0 = x0, 1 = x++, 2 = x+-, 3 = x-+, 4 = x--; exchange labels 0, 1, 1, 2, 2.
On: S = X (Cartan), N_0..N_4, the opposite Nt in y-, and V+.  Terms with S: x0 x+ x- with weight
X.(l_0 + w l_1 + w^2 l_2) (R17460); terms y+ y- x+ x- without S have no phase.
The matter of y- itself pairs only through longer terms, at a lower scale (not used here).
"""

import itertools

import mpmath as mp
import numpy as np
import scipy.optimize as so

W = np.exp(2j * np.pi / 3)
LABEL = (0, 1, 1, 2, 2)
C2 = 0.6  # second E6 contraction of y+ y- x x, relative to the first (not computed: free)
PARTNER = {1: 4, 2: 3, 3: 2, 4: 1}  # x++ with x--, x+- with x-+


def weights(x):
    a, b, c = x
    q, u, d, ll, e = a + b / 3, a - b / 3 - c / 2, a - b / 3 + c / 2, a - b, a + b + c / 2
    return dict(Q=q, u=u, d=d, L=ll, e=e, N=4 * a, Hu=-2 * a + c / 2, Hd=-2 * a - c / 2,
                T=-2 * a - 2 * b / 3, Tb=-2 * a + 2 * b / 3)  # fmt: skip


SPECIAL = (W / 4, 9 * W / 4, W * W - 1)


def triples():
    for p, q in ((1, 4), (2, 3)):
        yield from itertools.permutations((0, p, q))


def matrix(f, g, h, vev):
    """5 x 5 matrix of the copies of f and g when the copies of h have the given values."""
    m = np.zeros((5, 5), complex)
    for i, j, k in triples():
        m[i, j] += vev[k] * (W ** LABEL[i] * f + W ** LABEL[j] * g + W ** LABEL[k] * h)
    return m


def valley(r, phase=0.0, scale=1.0):
    """D = 0 and F = 0 of the published terms: N_- = r (N_+1, -N_+2), |N_0|^2 = |Nt|^2 / 3."""
    s = scale / np.sqrt(1 + r * r)
    n = np.array([1, s, s, r * s, -r * s], complex)
    n[0] = scale * np.exp(1j * phase)
    return n


def check():
    mp.mp.dps = 60
    r = mp.mpf("2.5")
    s = 1 / mp.sqrt(1 + r * r)
    n = [mp.mpf(1), s, s, r * s, -r * s]
    nt, v = mp.sqrt(3), mp.mpf(1)
    q2, q3 = (-2, 1, 1, 1, 1), (0, 1, -1, 1, -1)
    d = [sum(x * x for x in n) - nt**2, 3 * v**2 - nt**2,
         sum(q * x * x for q, x in zip(q2, n, strict=True)) - nt**2 + 3 * v**2,
         sum(q * x * x for q, x in zip(q3, n, strict=True))]  # fmt: skip
    f = nt * (n[1] * n[4] + n[2] * n[3])  # the only F of the published terms not zero by charge
    print("valley: D (E6, U1, U2, U3) and F(y+):", [mp.nstr(x, 3) for x in (*d, f)])
    print("   V =", mp.nstr(sum(x * x for x in d) + f * f, 3))


def pairing(n):
    """Vector l: the copies that the first opposite (y+) pairs with."""
    v = np.zeros(5, complex)
    for i, j in PARTNER.items():
        v[i] = n[j]
    return v


def tenplets(x, n, up, down):
    """Rows: up-type of the five copies and of the opposite in y+; columns the same for down."""
    c = weights(x)
    m = np.zeros((6, 6), complex)
    m[:5, :5] = matrix(c[up], c[down], c["N"], n)
    m[:5, 5] = m[5, :5] = pairing(n)
    return m


def light(vectors):
    """Orthonormal combinations (columns) that do not pair with the given vectors."""
    a = np.array(vectors)
    return np.linalg.svd(a)[2][np.linalg.matrix_rank(a, 1e-9) :].conj().T


def sv(m):
    return np.round(np.linalg.svd(m, compute_uv=False), 4).tolist()


def special_point():
    for r in (1.0, 20.0):
        n = valley(r)
        for a, b in (("Hu", "Hd"), ("T", "Tb")):
            print(f"special direction, |N_-|/|N_+| = {r}:", a, b, sv(tenplets(SPECIAL, n, a, b)))


def two_light_pairs():
    """N alone, any direction of S: sizes of the 6 x 6 matrices of doublets and triplets."""
    rng = np.random.default_rng(3)
    print("N alone, directions of S drawn at random: singular values")
    for _ in range(4):
        x = rng.normal(size=3) + 1j * rng.normal(size=3)
        n = valley(np.exp(rng.normal()), rng.uniform(0, 6.28))
        for a, b in (("Hu", "Hd"), ("T", "Tb")):
            print("  ", a, b, sv(tenplets(x, n, a, b)))


def wide(x, s, y, up, down):
    """N and nu on.  s: 5 x 2 values (N_i, nu_i); y: opposites (Nt, nut) in y-.
    Rows: 5 up-type copies and the doublet of opposites in y+; columns: (Hd, L) of each copy and
    the opposite up-type of y+.  The two contractions are
    (y.S)(Dt.D) and (S.D)(Dt.y).  Partner charges follow from N + Hu + Hd = nu + Hu + L = 0."""
    c = weights(x)
    val = (c["N"], x[0] + x[1] - x[2] / 2)
    m = np.zeros((7, 11), complex)
    for i, j, k in triples():
        for a in range(2):
            low = -c[up] - val[a]
            amp = W ** LABEL[i] * c[up] + W ** LABEL[j] * low + W ** LABEL[k] * val[a]
            m[i, 2 * j + a] += s[k, a] * amp
    for i, j in PARTNER.items():
        m[i, 10] += (1 + C2) * (s[j] @ y)
        for a, b in itertools.product(range(2), repeat=2):
            m[5 + b, 2 * i + a] += (a == b) * (s[j] @ y) + C2 * s[j, a] * y[b]
    assert down in ("Hd", "Tb")
    return m


def flat(s, y):
    """F of y+ : sum over partners of (s_i.y) s_j + (s_j.y) s_i."""
    return sum((s[i] @ y) * s[j] + (s[j] @ y) * s[i] for i, j in ((1, 4), (2, 3)))


def with_nu(count=8):
    rng = np.random.default_rng(5)
    print("N and nu on, F = 0, no other condition:")
    for case in range(count + 3):
        tuned = case >= 3

        def split(v):
            z = v[:22] + 1j * v[22:]
            return z[:3], z[3:13].reshape(5, 2), z[13:15], z[15:22]

        def f(v, tuned=tuned):
            x, s, y, k = split(v)
            out = list(flat(s, y))
            norms = [np.linalg.norm(t) - 1 for t in (x, y, k, s[0], s[1:3], s[3:])]
            if tuned:
                out += list(k @ wide(x, s, y, "Hu", "Hd"))
            out = np.array(out)
            return np.concatenate([out.real, out.imag, norms])

        for _ in range(40):
            r = so.least_squares(f, rng.normal(size=44), xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                 max_nfev=200)  # fmt: skip
            if r.cost < 1e-24:
                break
        else:
            print("   no solution found")
            continue
        x, s, y, k = split(r.x)
        if case == 3:
            print("N and nu on, F = 0, one light Hu asked for:")
        md = sv(wide(x, s, y, "Hu", "Hd"))
        mt = sv(wide(x, s, y, "T", "Tb"))
        print("   doublets", md[-3:], "triplets", mt[-2:])
        if tuned:
            jac = so.approx_fprime(r.x, f, 1e-7)
            c = weights(x)
            ll = np.array([0, *(s[PARTNER[i]] @ y for i in range(1, 5))])
            kk = rng.normal(size=5) + 1j * rng.normal(size=5)
            kk[0] = 0
            up = matrix(c["Q"], c["u"], c["Hu"], k[:5])
            b5, b4, b3 = np.eye(5), light([ll]), light([ll, kk])
            print("      Hu in copies", np.round(abs(k[:5]), 2), "conditions",
                  np.linalg.matrix_rank(jac, 1e-4), "up: 5, 4, 3 families",
                  *[sv(b.T @ up @ b) for b in (b5, b4, b3)])  # fmt: skip


if __name__ == "__main__":
    check()
    special_point()
    two_light_pairs()
    with_nu()
