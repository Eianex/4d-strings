# ruff: noqa: E501, E741
r"""Upper bound for the sum of the masses^2 of the ten neutral directions of the string of origin25_escape.py, from modular invariance alone  (task origin-25).

K = II_(10,2) even unimodular:  Theta(-1/tau) = W Theta(tau).  Dual linear program of origin21_bound.py with one sector; no tachyon = no null vector with w_R^2 < 1.
The sum over the ten directions kept by the turn is the sum over the twenty of the lattice space with half weight on each pair (w_R z conj): the same function of (w^2, w_R^2) as in origin25_escape.py / checked there.
Units: the string without the turn (divide by 3).  Run: python FILE
"""
import numpy as np
from origin21_bound import MASS, NH, PI, Case, bound, sectors


class Even(Case):
    def __init__(self):
        super().__init__(8, 8, 10, 2)
        S = sectors(8)
        l, r = S["s"][0]                                               # the spinors of SO(16): theta_2^8 = q ..
        m = np.zeros(NH)
        m[2:] = l[:-2]
        self.sec = {"e": [*S["e"], (m, r)]}

    def points(self, top, dx=.02):
        out = []
        for n in range(-2 * int(top // 2), int(top) + 1, 2):
            lo, hi = 1. if n == 0 else max(0., -n), (top - n) / 2
            if hi > lo:
                out.append(("w", float(n), lo + (hi - lo) * np.linspace(0, 1, max(3, int((hi - lo) / dx)))**1.3))
        return out

    def functionals(self, kind, n, x, taus):
        ex = lambda t: np.exp(1j * PI * (t * n + 2j * t.imag * x))     # noqa: E731
        rows = []
        for t in taus:
            r = np.sqrt((-1j * t)**(self.a / 2) * (1j * np.conj(t))**(self.b / 2))
            y = ex(-1 / t) / r - ex(t) * r + 0j
            rows += [y.real, y.imag]
        return np.array(rows)


if __name__ == "__main__":
    C = Even()
    for n1, n2 in ((2, 1), (3, 1), (4, 2), (5, 2), (6, 3)):
        R, act, _ = bound(C, n1=n1, n2=n2)
        if R.status == 0:
            print("points", n1, n2, "largest sum of masses^2 <=", round(R.fun * MASS, 1), "with the turn:", round(R.fun * MASS / 3, 1), [(t[1], round(t[2], 3), round(m, 1)) for t, m in act][:10], flush=True)
