# ruff: noqa: E501, E741
r"""D = 8, quarter turn, SO(32): the one shift that origin20_quarter.py leaves, V = (0, 1/4^9, 1/2^6) (or 0 <-> 1/2), with its Wilson lines  (task origin-20).

Demands: at the second fixed point V + A must be of the same kind;  at the exchanged points of g^2 no left state of norm 1/4 or 5/4 in 2V + A;  the turn must map the lattice to itself: A^2 integer.
Then the sector of h: P in L + 4V + w.A,  mt_i = m_i - Q.A - (w.A).A/2,  Q = P - 4V - w.A,  tachyon if P^2 + 2 mt.w = 1 and p_R^2 < 1 with some momentum, or without momentum and kept by g.
U = i is fixed by the turn; the least p_R^2 is maximised over T.
Run: python FILE
"""
import itertools

import numpy as np
from scipy.optimize import minimize


def d16(s, cap):
    """Vectors of D16+ + s with norm < cap (s half-integer or integer entries), by layers."""
    out = []
    for spin in (0, .5):
        X = np.zeros((1, 0))
        for k in range(16):
            r = np.arange(-3, 4) + s[k] + spin
            r = r[r * r < cap]
            X = np.concatenate([np.hstack([X, np.full((len(X), 1), y)]) for y in r])
            X = X[(X * X).sum(1) < cap - 1e-9]
        n = np.round((X - s - spin).sum(1)).astype(int)
        out.append(X[n % 2 == 0])
    return np.concatenate(out)


V = np.r_[0, np.full(9, .25), np.full(6, .5)]


def lines():
    """Every A with entries 0, 1/2 on p zeros, s quarters, q halves of V (two parities), and what the twisted sectors say."""
    good = []
    for z, s, q in itertools.product(range(2), range(10), range(7)):
        a = z + s + q
        if a % 2:
            continue
        zeros, H = 1 - z + q, 9 - s + z + q                            # V + A: number of entries 0;   2V + A: number of entries 1/2
        why = []
        if zeros not in (1, 6):
            why.append("tachyon at the second fixed point")
        if H in (1, 5) or 16 - H in (1, 5):
            why.append("tachyon at the exchanged points")
        if a % 4:
            why.append("A^2 not an integer")
        if not why:
            for e in (0, 1):
                A = np.r_[[.5] * z + [0] * (1 - z), [.5] * s + [0] * (9 - s), [.5] * q + [0] * (6 - q)]
                A[0] += e
                good.append((z, s, q, e, A))
    return good


def h_sector(A, box=5):
    """(rows (mt1, mt2, w1, w2) with momentum, number of states without momentum kept by g)."""
    rows, free = set(), 0
    cls = {}
    for r in (0, 1):
        P = d16(4 * V + r * A, 2.0)
        cls[r] = P
    for w in itertools.product(range(-box, box + 1), repeat=2):
        t = w[0] + w[1]
        P = cls[t % 2]
        Q = P - 4 * V - t * A
        # P is a vector of L + 4V + (t mod 2) A; it belongs to 4V + t A because 2A is in L
        n = (P * P).sum(1)
        mt = -(Q @ A) - t * (A @ A) / 2
        for p2, f, pv in {(round(float(x), 5), round(float(y) % 1, 5) % 1, round(float(z) % 1, 5) % 1) for x, y, z in zip(n, mt, P @ V - 2 * V @ V + 1 / 8, strict=True)}:
            if w == (0, 0) and abs(p2 - 1) < 1e-6 and f == 0 and pv == 0:
                free += 1
            for a, b in itertools.product(range(-box, box + 1), repeat=2):
                m = (a + f, b + f)
                if abs(p2 + 2 * (m[0] * w[0] + m[1] * w[1]) - 1) < 1e-6 and (any(w) or any(m)):
                    rows.add((*m, *w))
    return np.array(sorted(rows)), free


def pr2(T, R):
    U = 1j
    return np.abs(R @ np.array([U, 1, -T, T * U]))**2 / (2 * T.imag * U.imag)


def best(R):
    top = (0, None)
    for x, y in itertools.product(np.linspace(-2, 2, 81), np.exp(np.linspace(-3, 1.5, 46))):
        v = pr2(x + 1j * y, R).min()
        if v > top[0]:
            top = (v, (x, np.log(y)))
    r = minimize(lambda z: -pr2(z[0] + 1j * np.exp(z[1]), R).min(), top[1], method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-11, "maxiter": 4000})
    return -r.fun, r.x[0], np.exp(r.x[1])


if __name__ == "__main__":
    for z, s, q, e, A in lines():
        R, free = h_sector(A)
        v, t1, t2 = best(R)
        print("A = 1/2 on", z, "zero,", s, "quarters,", q, "halves of V; parity", e, "| unit vectors kept without momentum", free, "| largest least w_R^2", round(v, 6), "at T =", round(t1, 4), "+", round(t2, 4), "i", flush=True)
