"""Massless part of the one-loop mass of a scalar by counting states, without lattice sums
(task z6i-stability): an independent check of e6_z6i_twopoint / e6_z6i_even.

For a scalar of an untwisted or theta^2 sector with p_perp = 0 (q^2 = 2) both sides are free
exponentials. For tau_2 -> infinity the torus function is a sum over the massless states s in the
loop of the sphere amplitude phi phi* s s*,
    S = sum_s (-1)^F sum_w |c_w|^2 K(q.q_s, r'.r_s + w.P_s),
    K(a, b) = -a b [psi(a) + psi(1 - b)],                          from
    int d^2x x^a xbar^b |1 - x|^-4 = -pi a b [psi(a) + psi(1 - b)] + a term in a b that cancels,
with (r', w), |c_w|^2 the ghost-0 vertex of the scalar (right_terms). K has limits at integers,
taken with a, b -> a + d, b + d.
In field theory S is the coefficient of the quadratic divergence: gauge loops + quartics - Yukawas,
and the mass from the massless states alone is S in units g_a^2 M_s^2/(48 pi^2).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE     (row 3, fields with q^2 = 2)
"""

import pickle

import e6_z6i_even as ev
import e6_z6i_masses as ms
import e6_z6i_rule as ru
import e6_z6i_scan as sc
import e6_z6i_su4 as su
import e6_z6i_twopoint as tp
import numpy as np
from scipy.special import psi


def K(a, b, d=1e-5):
    out = 0
    for x in (d, -d):
        out = out - (a + x) * (b + x) * (psi(a + x) + psi(1 - b - x)) / 2
    return out


def count(c, S, q, r, p):
    """S for a scalar with charge q (orthonormal), H-momentum r and right momentum p."""
    s = c.s
    sign = np.where(np.abs(c.r0) == 1, -1., 1.)
    lam = s["q"] @ q
    out = np.zeros(2)
    for m, r2, w in tp.right_terms(S, r, [p]):
        b = s["r"] @ r2 + s["P"] @ w
        t = lam - b
        for j, sg in enumerate((1, -1)):                       # the labels of the engine: -r, -P
            b2 = sg * b
            ok = np.abs(lam - b2 - np.round(lam - b2)) < 1e-4
            if ok.all():
                out[j] += m[0, 0].real * (sign * K(np.round(lam * 36) / 36, np.round(b2 * 36) / 36)
                                          ).sum()
            else:
                out[j] = np.nan
        del t
    return out


def main():
    row = "3"
    tp.TMP = ru.TMP
    S, c = tp.Setup(row), ru.Counter(su.row_of(row))
    for name in ("0.0", "2.0"):
        f = pickle.loads((ru.TMP / f"G3_{name}.fields").read_bytes())
        d = pickle.loads((ru.TMP / f"G3_{name}.pkl").read_bytes())
        v = np.array([d[i] for i in range(23)])
        _, _, rows = ms.integrate(v, ms.nodes())
        y, g = np.array(list(rows)), np.array(list(rows.values()))
        k = 2 * np.pi / 3
        A = np.linalg.solve(np.exp(-k * np.outer(y[-3:], np.arange(3))), g[-3:])[0]
        A = A * -3 / (4 * np.pi**4) * np.pi / 3
        for i, (q, r, _, _) in enumerate(f):
            x = sc.euclid(sc.proj(q))[0]
            if abs(x @ x - 2) > 1e-4:
                continue
            for _, (P, r1, p) in ev.content(S, int(name[0]), 0, [(q, r, None, None)]) if 0 else [
                    (0, (q, r, z)) for z in ([np.zeros(6)] if name == "0.0" else
                                             [t for P1, c1 in ev.exponentials(S, 2, q)
                                              for t in ev.right_states(S, 2, 0, P1, r, c1)][:3])]:
                print(name, np.round(r, 2).tolist(), "torus, tau_2 -> infinity", A[i].round(2),
                      "count", count(c, S, x, r1, p).round(4), count(c, S, -x, r1, p).round(4))


if __name__ == "__main__":
    main()
