"""Massless part of the one-loop mass of any scalar by counting states, without lattice sums
(task z6i-stability): an independent check of e6_z6i_twopoint / e6_z6i_even and a fast filter.

For tau_2 -> infinity the torus two-point function of a massless scalar phi is a sum over the
massless states s in the loop of the sphere amplitude phi phi* s s*. Charges q, right labels (r, P)
are free exponentials; the 8 reversed directions enter only through fields of weight 1/2 (twist
fields for odd theta, exp(i p X) with p^2 = 1 for even theta), free fermions up to relative
half-integer powers. With l = q.q_s, b = r'.r_s + w.P_s and |c_w|^2 the ghost-0 vertex (r', w):
    S = - sum_s (-1)^F sum_w |c_w|^2 k(l, b),       K(a, b) = -a b [psi(a) + psi(1 - b)],
    k = K(l, b)                                  l - b integer,
        [K(l + 1/2, b) + K(l - 1/2, b)] / 2      l - b half-integer,
        K(l + 1, b) + K(l - 1, b) - K(l, b)      if s has the same reversed fermion as phi.
K comes from int d^2x x^a xbar^b |1 - x|^-4 = -pi a b [psi(a) + psi(1 - b)] + a term in a b that
cancels in the sum; at integers a, b -> a + d, b + d. States with q = 0 are left out: a constant.
In field theory S is the coefficient of the quadratic divergence (gauge + quartics - Yukawas); the
mass from massless states alone is S in units g_a^2 M_s^2/(48 pi^2).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE     (comparison for row 3)
"""

import pickle

import e6_next_class as nc
import e6_z6i_models as mo
import e6_z6i_rule as ru
import e6_z6i_scan as sc
import e6_z6i_states as st
import e6_z6i_su4 as su
import e6_z6i_twopoint as tp
import numpy as np
from scipy.special import psi


def K(a, b, d=1e-5):
    out = 0
    for x in (d, -d):
        out = out - (a + x) * (b + x) * (psi(a + x) + psi(1 - b - x)) / 2
    return out


def glue(row):
    """Vector of L* with a right part of class 1 and no reversed part (as e6_z6i_states.glue, for a
    lattice with an extra even shift too)."""
    m = nc.model(row["case"])
    even, k = su.even_shift(row)
    cf = np.array((mo.Quotient(m, even, k).coords if k > 1 else m.coords).tolist(), float)
    r = cf[:, 24:]
    j = next(i for i, x in enumerate(r) if np.abs(x - np.round(x)).max() > 1e-6)
    x = cf[j, :24]
    return 2 * (x + x @ np.array(m.action(1).tolist(), float)[:24, :24])


class Count:
    def __init__(self, row):
        self.m = m = st.Model(row)
        self.s = s = m.s
        self.r0 = np.round(2 * s["r"][:, 0]).astype(int)
        self.sign = np.where(np.abs(self.r0) == 1, -1., 1.)
        self.base = sc.euclid(sc.proj(np.array(su.split_of(row)[2])))
        self.co = np.linalg.pinv(self.base)
        self.glue = sc.euclid(sc.proj(glue(row)))[0]            # in the dual, class 1, invariant
        self.eh, self.ed = (sc.euclid(sc.proj(x))[0] for x in (m.h, m.delta))
        self.eps = row["eps"]
        self.right = type("R", (), {"R": st.right()})()
        self.memo = {}

    def terms(self, r, p):
        key = tuple(np.round(np.r_[r, p], 5) + 0.)
        if key not in self.memo:
            self.memo[key] = [(m[0, 0].real, r2, w) for m, r2, w in
                              tp.right_terms(self.right, -r, [-p])]
        return self.memo[key]

    def same(self, c):
        """States with the reversed fermion of c: the product (or the ratio) of the two is an
        exponential without reversed momentum, invariant under theta."""
        s, m, out = self.s, self.m, np.zeros(len(self.r0), bool)
        for sg in (1, -1):
            q, r, p = (s[k] + sg * s[k][c] for k in ("q", "r", "P"))
            a, k = s["a"] + sg * s["a"][c], s["k"] + sg * s["k"][c]
            on = np.zeros(len(a), bool)
            for j in range(3):
                x = q - a[:, None] * self.eh - k[:, None] * self.ed - j * self.glue
                on |= np.abs(np.round(x @ self.co) @ self.base - x).max(1) < 1e-3
            on &= a % 2 == 0
            t = q @ self.eh - k * m.hd - r @ st.V - p @ st.right().v + k * self.eps / 2
            t = t - a * (m.hh - st.V @ st.V - st.right().v @ st.right().v) / 2
            out |= on & (np.abs(t - np.round(t)) < 1e-3)
        return out & (np.abs((s["q"]**2).sum(1) - 1) < 1e-3)

    def __call__(self, c):
        """S of the scalar state c."""
        s, out = self.s, 0.
        l = np.round(s["q"] @ s["q"][c] * 36) / 36                           # noqa: E741
        half = abs(s["q"][c] @ s["q"][c] - 1) < 1e-3
        same = self.same(c) if half else np.zeros(len(l), bool)
        for m, r2, w in self.terms(s["r"][c], s["P"][c]):
            b = np.round(-(s["r"] @ r2 + s["P"] @ w) * 36) / 36
            t = l - b
            i = np.abs(t - np.round(t)) < 1e-3
            assert (i | (np.abs(t - .5 - np.round(t - .5)) < 1e-3)).all()
            k = np.where(i, K(l, b), (K(l + .5, b) + K(l - .5, b)) / 2)
            k = np.where(same & i, K(l + 1, b) + K(l - 1, b) - K(l, b), k)
            out -= m * (self.sign * k).sum()
        return float(out)


def main():
    import e6_z6i_masses as ms
    row = "3"
    c = Count(su.row_of(row))
    s, seen = c.s, []
    for name in ("0.0", "1.0", "1.1", "2.0", "3.0", "3.1"):
        f = pickle.loads((ru.TMP / f"G3_{name}.fields").read_bytes())
        d = pickle.loads((ru.TMP / f"G3_{name}.pkl").read_bytes())
        tot, _, rows = ms.integrate(np.array([d[i] for i in range(23)]), ms.nodes())
        y, g = np.array(list(rows)), np.array(list(rows.values()))
        A = np.linalg.solve(np.exp(-2 * np.pi / 3 * np.outer(y[-3:], np.arange(3))), g[-3:])[0]
        fac = -3 / (4 * np.pi**4)
        for (q, r, _, _), t, a in zip(f, tot * fac, A * fac * np.pi / 3, strict=True):
            x = sc.euclid(sc.proj(q))[0]
            i = np.flatnonzero((c.r0 == 0) & (s["a"] == int(name[0])) & (s["k"] == int(name[2])) & (
                np.abs(s["q"] - x).max(1) < 1e-4) & (np.abs(np.abs(s["r"]) - np.abs(r)).max(1)
                                                     < 1e-3))
            v = [c(j) for j in i]
            seen.append((np.mean(v), a, t, x @ x))
            print(name, "q^2", round(x @ x, 2), "torus", round(a, 2), "count",
                  sorted(np.round(v, 2)), "difference", round(a - np.mean(v), 2), "smooth",
                  round(t, 1))
    v = np.array(seen)
    print("correlation count - smooth", np.corrcoef(v[:, 0], v[:, 2])[0, 1])


if __name__ == "__main__":
    main()
