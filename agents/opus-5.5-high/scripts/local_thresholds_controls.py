"""Known answers for local_thresholds.py (same functions e8, right_fermions, integrate):

1. Z3 orbifold, standard embedding, hep-th/9205070 p. 16: b_8 = -90, b_6 = b_3 = 72, B_3 = B_6,
   Delta_3 - Delta_8 = 11 (two printed digits).
2. (2,2) torus, constant included (hep-th/9303017, with the normalisation of Dixon, Kaplunovsky and
   Louis): int (Z - 1) = -ln[8 pi e^(1-gamma)/(3 sqrt 3) T_2 |eta(T)|^4 U_2 |eta(U)|^4].
"""

import numpy as np
from local_thresholds import BOX, e, e8, eta, integrate, line, right_fermions, times

Z3 = np.array([0, 1, 1, -2]) / 3


class StandardZ3:
    def __init__(self, t, second=False):
        self.w, self.second, self.t2 = np.array(t, float), second, np.dot(t, t)

    def raw(self, tl, tr=None):
        tr, out = tl if tr is None else tr, np.zeros((3, 3, len(tl)), complex)
        x, zero = np.r_[Z3[1:], np.zeros(5)], np.zeros(8)
        for k in range(3):
            for m in range(3):
                if not k and not m:
                    continue
                w1, w2 = (zero, self.w) if self.second else (self.w, zero)
                y = times(e8([zero], k * x, m * x, w1, tl)[0] * e(-k * m * x @ x / 2),
                          e8([zero], zero, zero, w2, tl)[0]) / eta(tl) ** 15
                r = right_fermions(k, m, tr, Z3) / eta(tr) ** 3
                for v in Z3[1:]:
                    y = y / line(k * v, m * v, 0, tl, .5, .5)[0]
                    r = r / line(k * v, m * v, 0, tr, .5, .5)[0]
                out[0] += -2 * 27 / 3 * y * r.conj()
        return out

    def full(self, raw, tau2):
        return raw[:, 2] - self.t2 / (4 * np.pi * tau2) * raw[:, 0]


class Torus:
    t2 = 0

    def __init__(self, tt, uu):
        m1, m2, n1, n2 = BOX[4].T
        r = abs(tt * uu * n2 + tt * n1 - uu * m1 + m2) ** 2 / (2 * tt.imag * uu.imag)
        ll = r + 2 * (m1 * n1 + m2 * n2)
        ok = r < 40
        self.l, self.r = ll[ok], r[ok]

    def raw(self, tl, tr=None):
        tr, out = tl if tr is None else tr, np.zeros((3, 3, len(tl)), complex)
        for i in range(0, len(tl), 100):
            a, b = tl[i:i + 100, None], tr[i:i + 100, None]
            out[0, 2, i:i + 100] = np.exp(1j * np.pi * (a * self.l - b.conj() * self.r)).sum(1)
        return out

    def full(self, raw, tau2):
        return raw[:, 2]


def closed(tt, uu):
    f = [x.imag * abs(eta(np.array([x]))[0]) ** 4 for x in (tt, uu)]
    return -np.log(8 * np.pi * np.exp(1 - np.euler_gamma) / (3 * np.sqrt(3)) * f[0] * f[1])


def main():
    for tt, uu in ((1.1j, 1.3j), (.31 + 1.7j, .2 + .95j), (.5 + 3**.5 / 2 * 1j,) * 2):
        b, d, _ = integrate(Torus(tt, uu), (24, 16, 16, 32), 80.)
        print("torus", tt, uu, "b", b[0], "integral", d[0], "error", d[0] - closed(tt, uu))
    t = {"3": StandardZ3([.5, -.5, 0, 0, 0, 0, 0, 0]), "6": StandardZ3([0] * 6 + [.5, -.5]),
         "8": StandardZ3([.5, -.5, 0, 0, 0, 0, 0, 0], True)}
    tau = np.array([.13 + 1.05j, -.31 + .97j])
    res = {}
    for n, x in t.items():
        f = [(x.full(x.raw(u), u.imag) * u.imag)[0] for u in (tau, tau + 1, -1 / tau)]
        res[n] = integrate(x, (18, 14, 14, 32), 80.)
        print("Z3, factor", n, "b", res[n][0][0], "Delta", res[n][1][0], "modular error",
              max(abs(f[1] - f[0]).max(), abs(f[2] - f[0]).max()) / abs(f[0]).max(),
              "B at a point", f[0][0])
    print("b3 - b8", res["3"][0][0] - res["8"][0][0], "Delta3 - Delta8",
          res["3"][1][0] - res["8"][1][0], "Delta3 - Delta6", res["3"][1][0] - res["6"][1][0])


if __name__ == "__main__":
    main()
