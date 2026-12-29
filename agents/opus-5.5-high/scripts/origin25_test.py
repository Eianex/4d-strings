# ruff: noqa: E501
"""Short checks of the task origin-25.  Run: python FILE"""
from collections import Counter
from itertools import combinations
from math import gcd

import numpy as np
from origin20_room import short
from origin25_bound import Even
from origin25_escape import Point, climb
from origin25_frames import classes, lefts, right_action
from origin25_scan import number
from origin25_shifts import GEN, Family, right_levels
from origin25_square import h_units
from origin25_third import Ball, lattice, planes


def mark(F, v):
    """Class invariants of a shift: phases of the currents kept by tau, tachyons of the two generating sectors."""
    R = F.L.R[np.abs(F.L.R @ F.T - F.L.R).max(1) < 1e-6]
    ph = tuple(sorted(Counter(np.round(F.N * (R @ v) % F.N).astype(int).tolist() if len(R) else []).items()))
    lev = {k: right_levels(k, F.n) for k in GEN[F.n]}
    return ph, *(number(F, k, v, lev[k]) for k in GEN[F.n])


def levels(F, v):
    """The left and right energies of every sector differ by multiples of gcd(k, N)/N."""
    for k in range(1, F.n):
        E0, C, beta, osc, _ = F.sector(k)
        w = C(k * v + beta, 3.)
        if not len(w):
            continue
        x = (float(E0) + (w * w).sum(1) / 2 - float(min(right_levels(k, F.n)))) * F.N / gcd(k, F.N)
        t = np.array([float(o) * F.N / gcd(k, F.N) for o in osc])
        y = (x[:, None] + t).ravel()
        if abs(y - np.round(y)).max() > 1e-5:
            return False
    return True


def six(rng, times=300):
    """K = Z^(6,2) with any right plane kept by the quarter turn: largest value found of the least w_R^2 of the vectors of norm 1 and the null ones (the proof gives at most 1/2)."""
    top = 0
    J = np.array([[0, 1], [-1, 0]])
    eta = np.diag([1.] * 6 + [-1.] * 2)
    R = np.kron(np.eye(4), J)
    for _ in range(times):
        x = np.r_[rng.normal(size=6), 0, 0]
        x *= rng.random()**.2 / np.linalg.norm(x)
        x[6] = 1.
        N = np.array([x, x @ R]) / np.sqrt(-(x @ eta @ x))
        G = eta + 2 * (N @ eta).T @ (N @ eta)
        w = short(G, 2.0 + 1e-9)
        n = np.round(np.einsum("ij,jk,ik->i", w, eta, w)).astype(int)
        r = ((w @ eta @ N.T)**2).sum(1)
        # a vector of norm -1 with left part below 1/2 gives a unit of its complement
        k = (n == 1) | (n == 0)
        best = r[k].min() if k.any() else 9
        if best > .5 + 1e-9:
            for y in w[n == -1]:
                c = short(G, 12.)
                c = c[(np.abs(c @ eta @ y) < 1e-9) & (np.abs(c @ eta @ (y @ R)) < 1e-9)]
                m = np.einsum("ij,jk,ik->i", c, eta, c)
                q = ((c[np.abs(m - 1) < 1e-9] @ eta @ N.T)**2).sum(1)
                best = min(best, q.min() if len(q) else 9)
        top = max(top, best)
    return top


def escape():
    """The string of origin25_escape.py: slope and second derivative by differences, trace with the code of origin-21, bound, anomaly."""
    L = next(x for x in lefts(["E6"]) if x.label() == "A2 E8^2 ")
    F = Family(L, np.eye(L.rank, dtype=int), 3)
    for v in F.shifts():
        if h_units(F, v) == 16 and not any(number(F, k, v, right_levels(k, 3)) for k in (1, 5)):
            break
    B, eta = lattice(L, v)
    P = Point(Ball(B, eta, planes(L, v)))
    G = P.gram()
    assert len(G) == 12 and round(np.linalg.det(G)) == 1 and (np.diag(G) % 2 == 0).all()
    P, b = climb(P, np.random.default_rng(0))
    P = P.moved(.02 * np.array([1, 1j, 0, .5, 0]))
    V, s, h = P.value(6.)
    e = 1e-3
    for i in (0, 6, 9):
        y = np.zeros(10)
        y[i] = e
        y = y[:5] + 1j * y[5:]
        a, c = P.moved(y).value(6.), P.moved(-y).value(6.)
        assert abs((a[0] - c[0]) / 2 / e - s[i]) < 2e-2 and abs((a[0] + c[0] - 2 * V) / e**2 - h[i, i]) < .05 * abs(h[i, i]), (i, (a[0] - c[0]) / 2 / e, s[i], (a[0] + c[0] - 2 * V) / e**2, h[i, i])
    C = Even()
    _, _, x, n = P.vectors(6.)
    t = 2 * sum(C.psi("e", float(m), x[n == m])[1].sum() for m in np.unique(n)) / 3
    f = sum(2 * C.functionals("w", float(m), x[n == m], [np.exp(1.2j), 1.1j]).sum(1) for m in np.unique(n)) + C.functionals("w", 0., np.zeros(1), [np.exp(1.2j), 1.1j])[:, 0]
    # fermions of one hand: 1 + 28bar + 56bar without turn, 27 (8bar + singlets) turned:  tr F^5 of SU(8)
    A = []                                                             # tr F^5 and tr F^2 tr F^3 parts, from two choices of F
    for T in (np.r_[np.ones(7), -7.], np.r_[np.ones(6), -2., -4.]):
        w = [sum(sum(T[list(c)])**5 for c in combinations(range(8), k)) for k in (6, 5, 7)]
        A.append(([(T**5).sum(), (T**2).sum() * (T**3).sum()], w[0] + w[1] + 27 * w[2]))
    q = np.linalg.solve(np.array([x[0] for x in A]), np.array([x[1] for x in A]))
    assert abs(q[0]) < 1e-6
    print("escaping string: room", round(b, 4), "| trace of the second derivative", round(np.trace(h), 1), "code of origin-21", round(t, 1), "| modular equations", f"{np.abs(f).max():.1e}", "| tr F^5 of SU(8): 28bar + 56bar + 27 x 8bar = 0")
    assert abs(t / np.trace(h) - 1) < 5e-3


def main():
    rng = np.random.default_rng(0)
    escape()
    top = six(rng)
    assert top <= .5 + 1e-9
    print("Z^(6,2): largest least w_R^2 in 300 planes", round(top, 4))
    for M, n, kind, name, tr in (["D6"], 4, "quarter", "E8E8E8", 16), (["D6"], 4, "quarter", "D6D6D6D6", 4), (["D6"], 4, "quarter", "A11D7E6", 4), (["E6"], 6, "sixth", "E8E8E8", 0), (["E6"], 6, "sixth", "E6E6E6E6", None):
        L = next(x for x in lefts(M) if x.name == name)
        for m, _ in classes(L, L.autos()):
            if n % np.gcd.reduce([n]) or not right_action(L, m, kind) or (tr is not None and np.trace(m) != tr):
                continue
            F = Family(L, m, n)
            full = list(F.shifts())
            know = {mark(F, v) for v in full}
            assert all(levels(F, v) for v in full[::max(1, len(full) // 40)]), "levels"
            hit = miss = 0
            lr = float(F.sector(1)[0] - min(right_levels(1, n)))
            for _ in range(1500):
                v = rng.integers(0, F.N, len(F.I)) @ F.I / F.N
                x = F.N * (lr + v @ v / 2)
                if abs(x - round(x)) < 1e-6:
                    q = mark(F, v) in know
                    hit += q
                    miss += not q
            assert miss == 0 and hit > 10, (name, F.mult, hit, miss)
            print(name, L.label(), "angles", F.mult, "| list", len(full), "different marks", len(know), "| random shifts of the whole group:", hit, "all in the list")


if __name__ == "__main__":
    main()
