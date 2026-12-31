"""How the adjoint born with the exchange enters a mass term (task build-swap3).

Three fields of the sector of the exchange live on a sphere with three points where the three E6
copies are permuted.  The threefold cover is a torus with tau = exp(2 pi i / 3) that carries ONE
copy of E6 at level one; the points sit at w_k = k (2 + tau) / 3, k = 0, 1, 2.  For weights
l_0 + l_1 + l_2 = 0 of the 27 and loop class c (class of E6*/E6):
  Z_c = sum over P in E6 + c + sum l_k k/3 of exp(pi i tau P^2 + 2 pi i P.sum l_k 2k/3),
and one field S = X (Cartan direction X, phase w under the exchange) inserts X.P.
blocks(): sum X.P = X.(a_0 l_0 + a_1 l_1 + a_2 l_2), modulo (1, 1, 1), for definite labels.
directions(): the two first-order masses of three families for a direction X inside SO(10) x U(1).
"""

import itertools

import four_planes_scan as sc
import numpy as np
from four_planes_engine import E6, INV6, short

W = np.exp(2j * np.pi / 3)
REPS = [np.zeros(6), INV6[0], -INV6[0]]


def sums(ls, c, top=16):
    y = sum(k * x for k, x in enumerate(ls)) / 3
    p = short(E6, REPS[c] + y, top)
    f = np.exp(1j * np.pi * W * np.einsum("ij,jk,ik->i", p, E6, p) + 4j * np.pi * p @ E6 @ y)
    return f.sum(), f @ p


def blocks():
    """Mixtures of the loop classes that belong to definite exchange labels: phases p_c = w^(m c)
    times (1, w, w), the only family of three compatible with rotating the three points."""
    ks = np.array(list(sc.ZS))
    z = ks if abs(ks[0] - INV6[0] - np.round(ks[0] - INV6[0])).max() < 1e-6 else -ks
    trip = [t for t in itertools.combinations(range(27), 3) if abs(z[list(t)].sum(0)).max() < 1e-6]
    ls = z[list(trip[0])]
    got = [sums(ls, c) for c in range(3)]
    print("triples", len(trip), "without the field:", [f"{abs(n):.0e}" for n, _ in got])
    for c, (_, v) in enumerate(got):
        a, *_ = np.linalg.lstsq(ls[1:].T.astype(complex), v, rcond=None)
        print("loop class", c, "ratio a2/a1", np.round(a[1] / a[0], 6), "size", np.round(a, 5))
    for m in range(3):
        v = sum(p * W ** (m * c) * got[c][1] for c, p in enumerate((1, W, W)))
        a, *_ = np.linalg.lstsq(ls[1:].T.astype(complex), v, rcond=None)
        # (a1, a2) with a0 = 0 is the pattern (1, x, x^2) up to a common shift: a2/a1 = x + 1
        if abs(a).max() < 1e-9:
            print("label difference", m, "zero")
        else:
            x = a[1] / a[0] - 1
            show = np.round(x, 6), "x^3 =", np.round(x**3, 6)
            print("label difference", m, "pattern (1, x, x^2), x =", *show)


def pair(q, u, h):
    """The two entries (Q in label 1, u in label 2) and (Q in 2, u in 1), Higgs in label 0."""
    return h + W * q + W * W * u, h + W * W * q + W * u


def charges(a, b, c):
    """Of the SO(10) spinor and tens under a psi + b (B - L) + c T3R."""
    q, u, d, ll, e = a + b / 3, a - b / 3 - c / 2, a - b / 3 + c / 2, a - b, a + b + c / 2
    assert abs(q + d - ll - e) < 1e-12  # the same Higgs for down and lepton
    return q, u, d, ll, e


def ratios(x):
    q, u, d, ll, e = charges(*x)
    out = []
    for f, g in ((q, u), (q, d), (ll, e)):
        m = sorted(abs(np.array(pair(f, g, -f - g))))
        out.append((m[0] / m[1] if m[1] > 1e-12 else np.nan, m[1]))
    return out


def directions():
    print("real directions: small/large for up, down, lepton")
    real = {"T3R": (0, 0, 1), "B-L": (0, 1, 0), "other": (0, 1, -2), "mixed": (0.3, 1.0, 0.4)}
    for name, x in real.items():
        print("  ", name, [f"{r:.6f} ({m:.3f})" for r, m in ratios(x)])
    print("directions with one heavy up (Q = w^s u) and one heavy down or lepton; u = 1")
    rows = np.array([charges(*v) for v in np.eye(3)]).T  # q u d l e as linear forms
    q, u, d, ll, e = rows
    worst = []
    for s, t in itertools.product((1, 2), repeat=2):
        for name, (f, g) in (("down", (q, d)), ("lepton", (ll, e))):
            m = np.array([q - W**s * u, f - W**t * g, u])
            if abs(np.linalg.det(m)) < 1e-9:
                print("  ", s, t, name, "impossible")
                continue
            x = np.linalg.solve(m, [0, 0, 1])
            r = ratios(x)
            worst.append(max(v for v, _ in r))
            print("  ", s, t, name, [f"{a:.4f} ({b:.3f})" for a, b in r])
    print("all three with one heavy at once: smallest of the largest ratios", round(min(worst), 4))


def matrix(first, second, third, vevs):
    """Three labels, all different: entry (a, b) = sum over c of vev_c (w^a f + w^b g + w^c h)."""
    m = np.zeros((3, 3), complex)
    for a, b, c in itertools.permutations(range(3)):
        m[a, b] += vevs[c] * (W**a * first + W**b * second + W**c * third)
    return m


def special():
    """The direction with one heavy up and one massless doublet entry; nothing left free."""
    # unknown (a, b, c): Q = w u, u = 1, N + w Hu + w^2 Hd = 0 with N = 4a, Hu, Hd = -2a +- c/2
    m = np.array([[1, 1 / 3, 0], [1, -1 / 3, -1 / 2], [6, 0, (W - W * W) / 2]])
    a, b, c = np.linalg.solve(m, [W, 1, 0])
    q, u, d, ll, e = charges(a, b, c)
    n, hu, hd = 4 * a, -2 * a + c / 2, -2 * a - c / 2
    t, tb = -2 * a - 2 * b / 3, -2 * a + 2 * b / 3
    names = "Q u d L e N Hu Hd T Tbar".split()
    for name, x in zip(names, (q, u, d, ll, e, n, hu, hd, t, tb), strict=True):
        print(
            "  ",
            name,
            np.round(x, 4),
            "size",
            round(abs(x), 4),
            "angle",
            round(np.degrees(np.angle(x)), 1),
        )

    def show(name, m):
        print("  ", name, "masses", np.round(np.linalg.svd(m)[1], 4).tolist())
        return m

    for vevs in ((1, 0, 0), (1, 1, 0), (1, 1, 1)):
        print("  singlets N on in labels", vevs)
        show("doublets", matrix(hu, hd, n, vevs))
        show("triplets", matrix(t, tb, n, vevs))
    print("  light pair Hu in label 1, Hd in label 0 (N on in labels 0 and 1)")
    up = show("up", matrix(q, u, hu, (0, 1, 0)))
    down = show("down", matrix(q, d, hd, (1, 0, 0)))
    show("lepton", matrix(ll, e, hd, (1, 0, 0)))
    big = [np.linalg.svd(x)[0][:, 0] for x in (up, down)]
    print("   overlap of the heavy up and the heavy down doublet", round(abs(np.vdot(*big)), 6))


if __name__ == "__main__":
    blocks()
    directions()
    special()
