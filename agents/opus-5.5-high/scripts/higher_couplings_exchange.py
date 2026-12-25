# ruff: noqa: E501
r"""Factorisation control: <psi_i psibar_i phi_j phibar_j> of two N-even fields, same constant K as the contact terms.

phibar_j is in picture 0, only its k.psi part contributes. Near k = 0 the integral must be
  I = pi [ Q_i.Q_j / s - sum_X C_ijX^2 / u + G_ij^2 / t ], G_ij = 0 unless a root links i and j (gaugino),  s, t, u the shifts of the exponents,
Q the N-even charges (the minus sign: ubar (k1 + k3) u = - ubar k4 u). Then K (alpha'/2)^(1/2) 2^(-1/2) 4 pi / alpha' = g_st^2, K = g_st^2 sqrt(alpha') / (2 pi), for the
gauge boson, and the same K gives y = g_st C for the exchanged fermion.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE FIELDS.pkl [number of pairs]
"""

import itertools
import pickle
import sys
from collections import defaultdict

import higher_couplings_amplitude as h
import higher_couplings_run as hr
import mpmath as mp
import numpy as np
from higher_couplings_algebra import DIM, S


def state(A, i, conj, extra):
    """Terms (coefficients, vector, weight) of (P or -P) + extra, summed over images."""
    al, v = A.al, A.al.vec(i)
    v[33] = 0
    v = (-v if conj else v) + extra
    k = al.coef(v)
    if not A.moved(i):
        assert al.eta(k) == 0 or conj
        return [(k, v, 1.0)]
    r = 0.5**0.5
    return [(k, v, r), (al.coef(v @ al.N), v @ al.N, r * complex(h.e1(al.eta(k))))]


def residues(A, i, j):
    al = A.al

    def x(l1, l2, r, q):
        y = np.zeros(DIM)
        y[28], y[29], y[30:33], y[33] = l1 * S, l2 * S, r * S, q * S
        return y

    f = [state(A, i, False, x(.5, .5, .5, -.5)), state(A, i, True, x(.5, -.5, -.5, -.5)),
         state(A, j, False, x(0, 0, 0, -1)), state(A, j, True, x(-1, 0, 0, 0))]
    # order (oo, 1, x, 0) = (phibar_j, phi_j, psi_i, psibar_i)
    acc = defaultdict(complex)
    for u in itertools.product(f[3], f[2], f[0], f[1]):
        if np.abs(sum(z[1] for z in u) - A.K0).max() > 1e-6:
            continue
        n = [z[0] for z in u]
        ph = al.eps(n[0], n[1]) + al.eps(n[0] + n[1], n[2]) + al.eps(n[0] + n[1] + n[2], n[3])
        acc[(*A.pair(u[2][1], u[3][1]), *A.pair(u[1][1], u[2][1]))] += u[0][2] * u[1][2] * u[2][2] * u[3][2] * (-1) ** ph
    e = mp.mpf("1e-9")

    def total(s, t):
        return sum(w * A._i0(k, s, t) for k, w in acc.items() if abs(w) > 1e-12)

    # I ~ pi (a / s + b / u + c / t'), t' = -s - u : three directions
    dirs = [(1, 1), (1, -3), (2, 1)]
    m = mp.matrix([[1 / mp.mpf(s), 1 / mp.mpf(u), 1 / mp.mpf(-s - u)] for s, u in dirs])
    y = mp.matrix([total(e * s, e * u) * e / mp.pi for s, u in dirs])
    return [complex(z) for z in mp.lu_solve(m, y)]


def main(path, n=40):
    mp.mp.dps = 40
    d = pickle.load(open(path, "rb"))
    A = h.Amplitude(d)
    al = A.al
    y2 = defaultdict(float)
    for t in d["terms"][3]:
        if not any(al.tw[i] for i in t):
            c = abs(complex(A.cubic(t))) ** 2
            for a, b in {tuple(sorted(x)) for x in itertools.permutations(t, 2)}:
                y2[a, b] += c
    ev = [i for i, t in enumerate(al.tw) if not t]
    rng = np.random.default_rng(2)
    todo = [p for p in y2 if p[0] != p[1]][: int(n) // 2]
    todo += [tuple(int(v) for v in sorted(rng.choice(ev, 2, replace=False))) for _ in range(int(n) // 2)]
    gen = hr.Ward(A, d["vec"]).gen
    for g in gen:
        todo += [tuple(sorted(k)) for k in list(g) if not al.tw[k[0]]][:2]
    worst = [0, 0, 0]
    used = 0
    for i, j in todo:
        qi, qj = al.e(al.vec(i)), al.e(al.vec(j))
        r = residues(A, i, j)
        want = [al.ip(qi, qj, al.metl), -y2.get((i, j), 0.0), 0.0]
        want[2] = sum(abs(g.get((i, j), 0)) ** 2 for g in gen)
        sg = 1
        if max(map(abs, want)) > 1e-6:
            k = int(np.argmax(np.abs(want)))
            sg = np.sign(r[k].real * want[k])                    # one overall sign of the conjugate states
        worst = [max(w, abs(sg * a - b)) for w, a, b in zip(worst, r, want, strict=True)]
        used += 1
    print(used, "pairs; largest error of the three residues (gauge boson, fermion, gaugino):", worst)


if __name__ == "__main__":
    main(*sys.argv[1:])
