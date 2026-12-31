"""core-onecut (R16302): a torus cut at fixed relative turn.

SO(16) x SO(16) string in D = 10 (a published example, not ours).  The amplitude
at fixed shape tau is the same for both cuts, tau and -1/tau, only if every state
of the surface crosses, the unmatched q^-1 state included.  With only the strings
that fly (relative turn averaged in each cut) the two cuts disagree.
"""

import numpy as np

N = np.arange(-40, 41)


def pieces(tau):
    q = np.exp(2j * np.pi * tau)
    eta = np.exp(2j * np.pi * tau / 24) * np.prod(1 - q ** np.arange(1, 400))
    t3 = np.sum(np.exp(1j * np.pi * tau * N**2))
    t4 = np.sum((-1.0) ** N * np.exp(1j * np.pi * tau * N**2))
    t2 = np.sum(np.exp(1j * np.pi * tau * (N + 0.5) ** 2))

    def ch(n):  # characters O, V, S = C of SO(2n) at level 1
        a, b, c = (t3 / eta) ** n, (t4 / eta) ** n, (t2 / eta) ** n
        return (a + b) / 2, (a - b) / 2, c / 2

    return eta, ch(4), ch(8)


def z(tau, drop=False):
    eta, (o8, v8, s8), (o, v, s) = pieces(tau)
    right = [np.conj(x) for x in (o8, v8, s8)]
    tot = right[1] * (o * o + s * s) - right[2] * 2 * o * s
    tot += right[0] * 2 * v * s - right[2] * (v * v + s * s)
    tot /= abs(eta) ** 16
    if drop:  # the eight states with left energy -1 and right energy 0
        tot -= 8 * np.exp(-2j * np.pi * tau)
    return tot / tau.imag**4


def flying(y, m=256):
    """Only the matched states: average over the relative turn."""
    return np.mean([z(x + 1j * y) for x in np.arange(m) / m]).real


if __name__ == "__main__":
    print("tau | full, cut 1 | full, cut 2 | without q^-1: 1, 2 | flying only: 1, 2")
    for tau in (0.2 + 0.9j, 0.3 + 1.1j, 0.1 + 1.3j):
        dual = -1 / tau
        a, b = z(tau), z(dual)
        assert abs(a - b) < 1e-9 * abs(a)
        c, d = z(tau, True), z(dual, True)
        e, f = flying(tau.imag), flying(dual.imag)
        print(tau, f"| {a:.8f} | {b:.8f} | {c:.5f}, {d:.5f} | {e:.5f}, {f:.5f}")
