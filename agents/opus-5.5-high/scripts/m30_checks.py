# ruff: noqa: E501, E741
"""Directed checks of the task m30-couplings (about two minutes).  Run: python m30_checks.py

1. The turn (1/6, 1/6, 1/3) of E6 and the shift rho/6 have the same trace on the 78 for every power, with an explicit lift.
2. Anomalies of hypercharge with every simple factor, and gauge identities of the cubic terms.
3. The four-field coefficients do not depend on which two fields are the fermions nor on the pictures (24 orders).
4. Gauge identities of the four-field terms.
5. First-order ranks for every matter parity of the stored list.
"""

import itertools
from collections import Counter

import m30_engine as eng
import numpy as np
from m30_compare import stored
from m30_quartic import Quartic
from m30_values import Values, hypercharge


def traces():
    """Traces on the 78 of the powers of a lift of a Weyl element with eigenvalues e(+-1/6)^2 e(+-1/3), and of the shift."""
    S = eng.S6
    R = eng.short(S, np.zeros(6), 2 + 1e-7)
    R = R[np.abs((R**2).sum(1) - 2) < 1e-6]
    n = np.round(R @ np.linalg.inv(S)).astype(int)
    G = np.round(S @ S.T).astype(int)
    B = np.tril(G, -1) + np.eye(6, dtype=int)
    eps = lambda a, b: (-1) ** int(a @ B @ b)                           # noqa: E731
    at = {tuple(x): i for i, x in enumerate(n)}
    rng = np.random.default_rng(0)
    refl = [np.eye(6, dtype=int) - np.outer(G @ n[i], n[i]) for i in range(72)]
    want = np.sort(np.cos(2 * np.pi * np.array([1, 1, 1, 1, 2, 2]) / 6))
    for _ in range(200000):
        w = np.eye(6, dtype=int)
        for i in rng.integers(0, 72, 6):
            w = w @ refl[i]
        if np.trace(w) == 1 and np.abs(np.sort(np.linalg.eigvals(w).real) - want).max() < 1e-6:
            break
    else:
        raise AssertionError
    # lift: E_a -> u(a) E_{a w}, u = 1 on simple roots, u(a+b) = u(a) u(b) eps(aw, bw) / eps(a, b)
    u = {tuple(x): 1 for x in np.eye(6, dtype=int)}
    pos = [x for x in sorted(n.tolist(), key=sum) if sum(x) > 0]
    for x in pos:
        if tuple(x) in u:
            continue
        for a in np.eye(6, dtype=int):
            y = tuple(np.array(x) - a)
            if y in u:
                y = np.array(y)
                u[tuple(x)] = u[tuple(y)] * eps(y @ w, a @ w) * eps(y, a)
                break
    for x in pos:
        a = np.array(x)
        u[tuple(-a)] = u[tuple(a)] * eps(a @ w, a @ w) * eps(a, a)
    nxt = [at[tuple(x @ w)] for x in n]
    sg = [u[tuple(x)] for x in n]
    ht = n.sum(1)
    out = []
    for k in range(1, 7):
        t = np.trace(np.linalg.matrix_power(w, k))
        for i in range(72):
            j, s = i, 1
            for _ in range(k):
                j, s = nxt[j], s * sg[j]
            t += s * (j == i)
        out.append((int(t), int(np.round(6 + np.cos(2 * np.pi * k * ht / 6).sum()))))
    return out


def permutations(s, Q, want=80):
    rng = np.random.default_rng(1)
    key = {}
    for i in range(len(s.P)):
        key.setdefault(tuple(np.round(s.P[i] * 72).astype(int)), []).append(i)
    good = poles = 0
    worst = 0.0
    while good < want:
        i, j, k = (int(x) for x in rng.integers(0, len(s.P), 3))
        for m in key.get(tuple(np.round(-(s.P[i] + s.P[j] + s.P[k]) * 72).astype(int)), []):
            f = (i, j, k, m)
            if len(set(f)) < 4 or Q.lam(*f)[0] == 0:
                continue
            r = [Q.lam(*p) for p in itertools.permutations(f)]
            if any(x[1] for x in r):
                poles += 1
                continue
            v = np.abs([x[0] for x in r])
            worst = max(worst, float(np.ptp(v)))
            good += 1
    return good, poles, worst


def quartic_gauge(s, Q, want=40):
    """Largest |variation of the four-field terms| under roots of the gauge group, roles of the fields fixed (fermion, fermion, scalar, scalar)."""
    rng = np.random.default_rng(2)
    at = {tuple(np.round(np.r_[s.P[i], s.q[i], s.H[i]] * 72).astype(int)): i for i in range(len(s.P))}
    left = {}
    for i in range(len(s.P)):
        left.setdefault(tuple(np.round(s.P[i] * 72).astype(int)), []).append(i)
    n = done = 0
    worst = 0.0
    V = (Q.fp, Q.fm, Q.b1, Q.b1)
    while done < want and n < 400000:
        n += 1
        r = int(rng.integers(0, len(s.gauge)))
        al = s.gauge[r]
        i, j, k = (int(x) for x in rng.integers(0, len(s.P), 3))
        for m in left.get(tuple(np.round(-(al + s.P[i] + s.P[j] + s.P[k]) * 72).astype(int)), []):
            f, tot, cnt = [i, j, k, m], 0, 0
            for a in range(4):
                up = at.get(tuple(np.round(np.r_[s.P[f[a]] + al, s.q[f[a]], s.H[f[a]]] * 72).astype(int)))
                if up is None:
                    continue
                g = f.copy()
                g[a] = up
                x, p = Q.lam(*g)
                if p:
                    cnt = -9
                if x:
                    tot += Q.eps(Q.cG[r], Q.co(V[a][f[a]])[0]) * x
                    cnt += 1
            if cnt >= 2:
                done += 1
                worst = max(worst, abs(tot))
    return done, worst


def parity_ranks(s):
    from sixth_susy_look import cubic_ranks, parities
    from sixth_susy_signs import Cocycle

    _, _, M, _ = stored()
    _, X, Z = parities(M)
    C = Cocycle(M)
    return Counter(tuple(cubic_ranks(M, (X @ z % 2).astype(bool), C)[k][0] for k in ("up", "down", "lepton")) for z in Z)


if __name__ == "__main__":
    print("traces of the powers 1..6 on the 78 (turn, shift):", traces())
    s = Values(eng.M30, hypercharge())
    y = s.P @ s.Y
    an = [abs((y**3).sum()), abs(y.sum())] + [abs((y * ((s.P @ f.T) ** 2).sum(1)).sum()) for f in eng.simple_factors(s.gauge)]
    print("largest hypercharge anomaly", f"{max(an):.0e}", "; cubic gauge identities (violation, number)", s.gauge_check())
    Q = Quartic(s)
    print("dZ conditions", f"{Q.dz_error:.0e}", "; four fields, 24 orders: (terms, with massless exchange, largest spread)", permutations(s, Q))
    print("four-field gauge identities (number, largest violation)", quartic_gauge(s, Q))
    print("first-order ranks (up, down, lepton): number of parities", dict(parity_ranks(s)))
