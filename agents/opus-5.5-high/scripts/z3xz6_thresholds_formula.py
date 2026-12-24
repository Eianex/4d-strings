"""Second method for z3xz6_thresholds.py: the thresholds from modular forms and the massless
content alone.

1. `right`  Every right-moving function of the models (each pair of group elements, each class of
E6) lies in
   the span of a(q) = theta of A2 and c(q) = theta of a coset of A2 in A2*, the weight-1 forms of
   Gamma(3).
2. Hence B = L_0(tau) conj a + 2 L_1(tau) conj c, where (L_0, L_1) transforms like (a, c). With
one power of
   1/Delta these spaces are finite: weight -1 (no charge), 2 dimensions; weight 1, 3 dimensions.
   E2hat = E2 - 3/(pi tau_2) carries the 1/tau_2 term. Data: N0 = -3 (left vacuum times the
   vector multiplet
   of the right movers), no state of left norm 2/3, and b_a.
3. Then Delta_a = c b_a - y k_a for all the models, c = -ln[8 pi e^(1-gamma)/(3 sqrt 3) (T_2
|eta(T)|^4)^2] at
   T = e^(2 pi i/3), and the massless content obeys (chiral) - 3 (vectors + 2) = 216.
Run: python FILE
"""

import json
import sys

import numpy as np
import z3xz6_check_spectrum as cs
import z3xz6_thresholds as zt
from local_thresholds import eta

A2 = np.array([[2.0, -1.0], [-1.0, 2.0]])


def forms(tau):
    """theta = (a, c), its Serre derivative, E2, E4, E6, Delta. c: one of the two cosets."""
    q = zt.ph(tau)
    z = np.array([(i, j) for i in range(-12, 13) for j in range(-12, 13)], float)
    e = [np.ones_like(q) for _ in range(3)]
    for n in range(1, 40):
        for i, (k, w) in enumerate(((1, -24), (3, 240), (5, -504))):
            e[i] = e[i] + w * n**k * q**n / (1 - q**n)
    th, dth = [], []
    for s in (np.zeros(2), np.array([2, 1]) / 3):
        x = z + s
        h = np.einsum("ni,ij,nj->n", x, A2, x) / 2
        h = h[h < 60]
        f = zt.ph(h[:, None] * tau)
        th.append(f.sum(0))
        dth.append(h @ f)
    th, dth = np.array(th), np.array(dth)
    return th, dth - e[0] * th / 12, *e, eta(tau) ** 24


def left(tau, tau2, n0, b, k, extra=0.0):
    """(L_n, L_a): neutral and charged left functions [2 classes, points]. `extra` would be the
    number of
    states of left norm 2/3 per unit of 3 q^(-2/3)."""
    th, d, e2, e4, e6, dl = forms(tau)
    # L_n = (al E4 E6 th + be E4^2 d)/Delta: th = (1 + 6q, 3 q^(1/3)), d = (-1/12 + 15/2 q, 3/4
    # q^(1/3))
    al, be = np.linalg.solve([[1, -1 / 12], [3, 3 / 4]], [n0, 3 * extra])
    ln = (al * e4 * e6 * th + be * e4**2 * d) / dl
    neutral = al * (24 - 264 + 6) + be * (-(24 + 480) / 12 + 7.5)
    t2 = k / 2
    # L_a = t^2/12 E2hat L_n + (x E4^3 th + y Delta th + z E4 E6 d)/Delta
    x, z = np.linalg.solve([[1, -1 / 12], [3, 3 / 4]], [-t2 / 12 * n0, 0])
    y = b - t2 / 12 * (neutral - 24 * n0) - x * (24 + 720 + 6) - z * (-(24 - 264) / 12 + 7.5)
    la = t2 / 12 * (e2 - 3 / (np.pi * tau2)) * ln
    return ln, la + ((x * e4**3 + y * dl) * th + z * e4 * e6 * d) / dl, neutral


def threshold(b, k, n=(16, 16, 14, 28), cut=40.0):
    """int d^2 tau / tau_2 (L_0 conj a + 2 L_1 conj c - b), same integration rule as
    zt.integrate."""
    pts, w = zt.nodes(*n[:2])
    edges = [1, 1.5, 2.5, 4.5, 9, 18, cut]
    z, wz = np.polynomial.legendre.leggauss(n[2])
    out = 0

    def bb(tl, tr, t2):
        th = forms(tr)[0].conj()
        la = left(tl, t2, -3.0, b, k)[1]
        return la[0] * th[0] + 2 * la[1] * th[1]

    out += (w / pts.imag) @ (bb(pts, pts, pts.imag) - b)
    t1 = np.arange(n[3]) / n[3]
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        for x, wx in zip(z, wz, strict=True):
            t2 = (lo + hi) / 2 + (hi - lo) / 2 * x
            v = bb(t1 + 1j, t1 + 1j * (2 * t2 - 1), t2).mean()
            out += (hi - lo) / 2 * wx / t2 * (v - b)
    out -= k / 2 * left(np.array([2j]), 1.0, -3.0, b, k)[2] / (4 * np.pi * cut)
    assert abs(out.imag) < 1e-9
    return out.real


def right_span(row, torsion, lift):
    """Largest residual of the right functions outside the span of a and c, over all pairs."""
    rec = zt.record(row, torsion, lift)["definition"]
    m = cs.Model(rec["case"], [(6, rec["216 h"], 1), (3, rec["216 s"], 0)], torsion, lift=lift)
    p = zt.Partition(m, np.zeros((0, 24)))
    rng = np.random.default_rng(3)
    tau = rng.uniform(-1.5, 1.5, 12) + 1j * rng.uniform(0.75, 1.6, 12)
    base = forms(tau)[0].T
    worst, size, count = 0.0, 0.0, 0
    for n in p.elements:
        for m2 in p.elements:
            f = p.right(n, [m2], False, tau)[0]
            for x in f:
                y = np.linalg.lstsq(base, x, rcond=None)[0]
                worst, size = max(worst, np.abs(base @ y - x).max()), max(size, np.abs(x).max())
                count += 1
    return worst, size, count


def main():
    c = -np.log(
        8
        * np.pi
        * np.exp(1 - np.euler_gamma)
        / (3 * np.sqrt(3))
        * (np.sqrt(3) / 2 * abs(eta(np.array([-0.5 + 1j * np.sqrt(3) / 2]))[0]) ** 4) ** 2
    )
    y, one = threshold(0.0, 1.0), threshold(1.0, 0.0)
    print(
        "Delta_a = c b_a + y k_a: c closed",
        c,
        "c integral",
        one,
        "y",
        y,
        threshold(0.0, 1.0, (12, 12, 10, 24), 60.0),
    )
    print("chiral - 3 (vectors + 2) =", left(np.array([1.1j]), 1.1, -3.0, 0.0, 1.0)[2])
    for name, chiral, vec in (("A6", 294, 24), ("B10", 330, 36), ("A35", 300, 26), ("A8", 300, 26)):
        print("  ", name, chiral - 3 * (vec + 2))
    # gauge group SU(3) x E6 x E8 x SU(3)^3; untwisted 3 (3, 27) + 3 (3, 3, 3), twisted 27 (27 +
    # 3 x 3)
    print(
        "   Z3 standard embedding at the E6 point", 243 + 81 + 27 * 36 - 3 * (8 + 78 + 248 + 24 + 2)
    )
    d = json.loads((zt.HERE / "data/z3xz6_thresholds.json").read_text("utf8"))
    for name, r in d.items():
        if "Delta/k" in r:
            b, k = np.array(r["b"]), np.array(r["level"])
            print(
                name,
                "largest |Delta/k - (c b/k + y)| over",
                len(k),
                "directions:",
                np.abs(np.array(r["Delta/k"]) - c * b / k - y).max(),
                "b",
                b[:4],
                "neutral",
                sum(r["neutral massless part by family"]),
            )
    print("Z3 standard embedding:", 72 * c + y, -90 * c + y)
    for x in (("A6", 0, 0), ("A6", 1, 2), ("A8", 2, 1)):
        print(x, "right functions outside span(a, c): residual, size, number", right_span(*x))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    main()
