"""Orbit 0 with a large plane-3 torus: six-dimensional one-loop gauge couplings (R6044).

For volume V -> oo only the block-lattice points in the isotropic plane N of the limit survive in
the g^2 orbit, and each class sums to T/tau_2 with T = V / sqrt(det N0) (N0 = integer points of N;
T = V / (4 sqrt 3) here). So the large-V slope of the threshold is, for each gauge factor,
    Delta_a / k_a -> T int_F d^2tau/tau_2^2 F_a,
F_a = six-dimensional index with insertion (v.p)^2/2 - 1/(8 pi tau_2), modular invariant of weight
0. Its tau_2 -> oo limit is half (|<g^2>|/6 = 1/2) of b_a/k_a of the K3-like model on a two-torus.
A holomorphic-anomaly argument gives int F_a = (pi/3)(b_a/2k_a - 6), i.e. (standard result)
    alpha_a^-1 / k_a = S + (T/2) r_a,    r_a = b_a/(12 k_a) - 1 = vtilde_a/v_a,
the tree plus one-loop kinetic function v_a e^-phi + vtilde_a e^phi of the 6D theory (Sagnotti,
hep-th/9210127), which has no further loop corrections. r_a < 0 would mean a strong-coupling wall.
`index` computes b_a/2k_a and the integral separately; `split` puts the numbers of R6040 in.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_large_torus.py [--cache FILE]
"""

import itertools
import math
import sys

import e6_thresholds as et
import numpy as np

PI = math.pi
DET = 4 * math.sqrt(3)


class Six(et.Moduli):
    def limit(self, plane):
        """Keep the classes of the block lattice that meet the isotropic plane."""
        pts = [np.array(a) @ plane for a in itertools.product(range(4), repeat=2)]
        self.on = [i for i, c in enumerate(self.c)
                   if any(np.allclose(x - c, np.round(x - c)) for x in pts)]
        # `plane` is a basis of N; the integer points are 2N
        gram = plane @ self.maj @ plane.T
        assert len(self.on) == 4 and abs(4 * math.sqrt(np.linalg.det(gram)) - DET) < 1e-9

    def lattice(self, tau):
        """Lattice sum over the kept classes of (v.p)^2 - 1/(4 pi tau_2)."""
        two, zero = self.frame.second(tau, 1)[self.on].sum(0), 1
        for b in self.frame.blocks[:-1]:
            assert not b["neg"]
            pts = self.frame.points(b, 40 / (PI * tau.imag))
            zero = zero * np.array([(np.exp(1j * PI * tau * q) * ph).sum()
                                    for q, ph, _ in pts])[b["inv"]]
        keep = np.isin(self.frame.blocks[-1]["inv"], self.on)
        return two - zero[keep].sum() / (4 * PI * tau.imag)

    def __call__(self, tau):
        out = 0
        for (p, q, c, e), k in self.gammas:
            t = (p * tau + q) / (c * tau + e)
            out = out + k * self.seed(t - round(t.real))
        return out


def index(m, cut=1.4):
    """(error under tau -> -1/tau, b_a/2k_a, (3/pi) int_F, misfit of the form b + a/tau_2)"""
    def f(tau):
        return et.collapse(m(tau))
    t = .13 + 1.2j
    cov = abs(f(t) - f(-1 / t)).max()
    mean = {h: sum(f(complex((j + .5) / 16 - .5, h)) for j in range(16)).real / 16
            for h in (1., 1.2, 1.4)}
    a = (mean[1.] - mean[1.2]) / (1 - 1 / 1.2)
    b = mean[1.] - a
    tot = sum(w * f(tau).real / tau.imag for tau, w in et.nodes(8, 8, cut))
    tot = tot + b / cut + a / (2 * cut**2)                  # tail of int dt/t^2 (b + a/t)
    return cov, b, 3 / PI * tot, abs(b + a / 1.4 - mean[1.4]).max()


def split(nonabelian=42.5, hyper=31.8, r=(1.5, .3)):
    """(T, V, tree part of alpha^-1, loop part of each, loop expansion parameter (T/2)/S), k = 2."""
    t = (nonabelian - hyper) / (r[0] - r[1])
    tree = nonabelian - r[0] * t
    return t, DET * t, tree, (r[0] * t, r[1] * t), t / tree


def main(args):
    d = et.setup(args[args.index("--cache") + 1] if "--cache" in args else None)
    m = Six(d, et.operators(d))
    slopes = set()
    for k, plane in enumerate(m.cusps().values()):
        m.limit(plane)
        cov, b, tot, fit = index(m)
        r = b / 6 - 1
        print(f"limit {k}: b/2k su(3)s {b[:3].round(6)}, Y {np.unique(b[3:].round(6))};",
              f"integral - (b/2k - 6): {abs(tot - b + 6).max():.0e}; covariance {cov:.0e};",
              f"fit {fit:.0e}; r = su(3) {r[0]:.4f}, Y", *np.unique(r[3:].round(6)), flush=True)
        slopes |= set((PI / 3 * (b[3:] - b[0]) / DET).round(6))
    print("slopes in V of Delta_Y/k_Y - Delta_3/k_3:", sorted(slopes),
          "closed form of e6_thresholds: 2.1766, -1.0883")
    t, v, tree, loop, x = split()
    print(f"alpha_2^-1 = 42.5, alpha_1^-1 = 31.8: T = {t:.1f}, V = {v:.0f}, tree {tree:.1f},",
          f"loop {loop[0]:.1f} and {loop[1]:.1f}, expansion parameter {x:.2f}")


if __name__ == "__main__":
    main(sys.argv[1:])
