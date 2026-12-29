# ruff: noqa: E501, E741
r"""How large a family-dependent factor Z_n must be, with one neutral field phi of size eps that breaks it  (task target-symmetry, part 1b)

Every mass term has eps^((sum of charges) mod n).  Masses from the least exponents of the minors, mixing from the least exponent of each angle; coefficients of size one, no draws.
Score = largest |log10(model / measured)| over the quark ratios, three mixing angles and lepton ratios.  The top has exponent 0.  Anomalies: colour, weak and hypercharge sums fit one axion (k_Y = 5/3): sum(Q + u) etc. as in target_symmetry_algebra.py.
Measured ratios at the high scale, rounded (from memory, factor 2): see DATA.
Run: python FILE
"""
import itertools
from math import log10

DATA = {"u": (7e-6, 3e-3), "d": (1e-3, 2e-2), "e": (2.9e-4, 6e-2), "V": (.225, .04, .0037)}


def minors(a, b, n, h=0):
    """Exponents of (m1, m2, m3) of eps^((a_i + b_j + h) mod n)."""
    m = [[(x + y + h) % n for y in b] for x in a]
    s1 = min(map(min, m))
    s2 = min(m[i][k] + m[j][l] for i, j in itertools.permutations(range(3), 2) for k, l in itertools.permutations(range(3), 2))
    s3 = min(sum(m[i][p[i]] for i in range(3)) for p in itertools.permutations(range(3)))
    return s3 - s2, s2 - s1, s1


def dev(exps, data, le):
    return max(abs(x * le - log10(y)) for x, y in zip(exps, data, strict=True))


def best(n, le):
    """Least score for eps = 10^le, with and without the anomaly condition."""
    R = range(n)
    out = {}
    for q in itertools.product(R, repeat=2):
        a = (*q, 0)
        # angles from the left differences: exponent of theta_ij = least of the two directions
        dq = lambda i, j: min((a[i] - a[j]) % n, (a[j] - a[i]) % n)   # noqa: E731, B023
        v = max(abs(dq(i, j) * le - log10(y)) for (i, j), y in zip(((0, 1), (1, 2), (0, 2)), DATA["V"], strict=True))
        up, down = {}, {}
        for u in itertools.combinations_with_replacement(R, 2):
            b = (*u, 0)
            m = minors(a, b, n)
            if m[2] == 0:
                s = max(v, dev((m[0] - m[2], m[1] - m[2]), DATA["u"], le))
                up[sum(b) % n] = min(up.get(sum(b) % n, 99), s)
        for d in itertools.combinations_with_replacement(R, 3):
            m = minors(a, d, n)
            down[sum(d) % n] = min(down.get(sum(d) % n, 99), dev((m[0] - m[2], m[1] - m[2]), DATA["d"], le))
        for (x, s), (y, t) in itertools.product(up.items(), down.items()):
            k = (sum(a) % n, x, y)
            out[k] = min(out.get(k, 99), max(s, t))
    lep = {}
    for l1 in (0, 1, n - 1):
        for l0 in R:
            L = (l0 + l1, l0, l0)                                       # mu and tau neutrinos mix fully: equal charges; the electron at most one step away
            for e in itertools.combinations_with_replacement(R, 3):
                m = minors(L, e, n)
                k = sum(L) % n, sum(e) % n
                lep[k] = min(lep.get(k, 99), dev((m[0] - m[2], m[1] - m[2]), DATA["e"], le))
    free = max(min(out.values()), min(lep.values()))
    ok = 99.
    for (q, u, d), s in out.items():
        A3 = (2 * q + u + d) % n
        for (L, e), t in lep.items():
            if max(s, t) >= ok:
                continue
            # Higgs charges 0; one axion: A3 = A2 = delta, X = sum over the flux (e1 - e4, e2 - e5) = 0
            if (3 * q + L - A3) % n == 0 and (L + e - q - d) % n == 0:      # A2 - A3 + X = L + e - Q - d, the sum rule E1
                ok = max(s, t)
    return free, ok


if __name__ == "__main__":
    for n in (2, 3, 4, 6):
        r = [(best(n, -x / 20), -x / 20) for x in range(8, 56, 2)]
        f, g = min(r, key=lambda t: t[0][0]), min(r, key=lambda t: t[0][1])
        print(f"Z_{n}: largest factor off {10**f[0][0]:.1f} at eps = {10**f[1]:.3f};  with one axion {10**g[0][1]:.1f} at eps = {10**g[1]:.3f}", flush=True)
