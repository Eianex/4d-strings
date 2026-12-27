"""Why the N = 1 family gives Delta/k = -3.254 in R6134 and -3.236 here: the piece above tau_2 = 3.

`fixed` of e6_thresholds_s5c.py replaces it by one exponential fitted at tau_2 = 3, 3.5, 4 and takes
the neutral trace at tau_2 = 3 for the massless one. Here its recipe is applied to my averages and
compared with their exact integral.
"""

import numpy as np
from local_thresholds import Blocks, Frame, forces
from scipy.special import exp1

CUT = 3.


def main():
    fr = Frame()
    t = forces(fr)[0]["colour"]
    bl, n = Blocks(fr, t), 24
    x, w = np.polynomial.legendre.leggauss(12)
    edges = [3, 5, 9, 20, 80]
    y = np.concatenate([(a + b) / 2 + (b - a) / 2 * x for a, b in zip(edges, edges[1:],
                                                                    strict=False)])
    wy = np.concatenate([(b - a) / 2 * w for a, b in zip(edges, edges[1:], strict=False)])
    v = np.r_[3, 3.5, 4, 80, y]
    t1 = np.arange(n) / n
    m = bl.raw(np.tile(t1 + 1j, len(v)), (t1 + 1j * (2 * v[:, None] - 1)).ravel())
    m = m.reshape(3, 3, len(v), n).mean(3).real / bl.t2 / 2            # per unit of k
    q, zero = m[:, 2], m[:, 0] * bl.t2
    u, wu = np.polynomial.legendre.leggauss(40)
    s = (u + 1) / 4
    logs = (wu / 2 * np.log(CUT / np.sqrt(1 - s * s))).sum()  # int_F d^2tau/tau_2 below
    for i, name in ((0, "N = 1"), (2, "theta^3")):
        b0, b1, b2, b = q[i, :4]
        r = (b2 - b1) / (b1 - b0)
        lim, rate = b0 + (b1 - b0) / (1 - r), -np.log(np.clip(r, 1e-9, .9)) / .5
        old = (b0 - lim) * np.exp(rate * CUT) * exp1(rate * CUT) - zero[i, 0] / (4 * np.pi * CUT)
        new = ((q[i, 4:] - b) / y * wy).sum() - (zero[i, 4:] / (4 * np.pi * y**2) * wy).sum()
        new -= zero[i, 3] / (4 * np.pi * 80)
        print(name, "b/k exact", b, "fitted", lim, "| neutral trace at 3 and massless", zero[i, 0],
              zero[i, 3], "| tail recipe", old, "exact", new, "| recipe - exact in Delta/k",
              old - new - (lim - b) * logs)


if __name__ == "__main__":
    main()
