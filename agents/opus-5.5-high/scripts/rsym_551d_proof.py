# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): exact certificate that F = 0 at ALL orders on a support, by the selection rules G, S, H, P.

A term of W that has every field on, or is linear in one off field j, is a solution of A (n, m, a, s) = b with n, m, a >= 0 integers (n on the support only; n_j moved
to the right side), s free integers: the integer system of structure_551d.Rules (36 rows). For each such equation, one of
  lattice    w (or w - l_j) is not in the lattice of the labels: exact integer elimination, no solution even with negative exponents;
  farkas     a rational vector y with y.A >= 0 on the columns of n, m, a, y.A = 0 on the columns of s and y.b < 0: exact fractions, checked here, no solution even with
             real exponents (the vector is found by a linear program, but the check does not use it);
  finite     the exponents are bounded (each bound by an exact rational vector z with z.A >= unit vector on that column, >= 0 on the others: n_i <= z.b), and
             none of the finitely many vectors solves the integer system: exhaustive, exact;
  periodic   as finite, but some exponents have no bound because the product P of those fields is neutral under every rule: see `periodic`.
prove X.pkl LEAVES.json INDEX OUT.json       INDEX: position in the file (key leaves, found or a list), or -1 for all; the certificate is stored
check CERT.json X.pkl                        repeats only the exact checks from the stored vectors
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import itertools
import json
import sys
from fractions import Fraction
from math import floor

import numpy as np
import rsym_551d as rs
import sympy as sp
from scipy.optimize import linprog


class System:
    def __init__(self, lb):
        self.lb, ru = lb, lb.ru
        self.n = lb.n
        self.A = lb.A                                                    # integers, 36 rows; columns: n (62), m (3), a (7), s (2)
        self.nv = self.A.shape[1]
        assert self.nv == ru.nv
        self.free = [self.nv - 2, self.nv - 1]

    def cols(self, on):
        return [int(i) for i in np.flatnonzero(on)] + list(range(self.n, self.nv - 2))

    def rhs(self, j):
        return self.lb.w if j is None else self.lb.wl[j]


def rational(y):
    for den in (12, 720, 10**4, 10**6, 10**9):
        yield [Fraction(float(t)).limit_denominator(den) for t in y]


def dots(S, y, cols):
    return [sum(int(S.A[r, c]) * y[r] for r in range(len(y)) if S.A[r, c] and y[r]) for c in cols]


def farkas(S, on, b):
    """Exact y with y.A >= 0 on the non-negative columns, 0 on the free ones, y.b < 0; or None."""
    cols = S.cols(on)
    A = S.A.astype(float)
    for obj in (1, 0):                                                   # a vertex, then one with the smallest entries
        m = len(b)
        if obj:
            r = linprog(np.array(b, float), A_ub=-A[:, cols].T, b_ub=np.zeros(len(cols)), A_eq=A[:, S.free].T, b_eq=np.zeros(2), bounds=[(-1, 1)] * m, method="highs-ds")
            y = r.x if r.status == 0 and r.fun < -1e-7 else None
        else:
            r = linprog(np.ones(2 * m), A_ub=np.c_[-A[:, cols].T, A[:, cols].T], b_ub=np.zeros(len(cols)), A_eq=np.r_[np.c_[A[:, S.free].T, -A[:, S.free].T], np.r_[np.array(b, float), -np.array(b, float)][None]], b_eq=[0, 0, -1],
                        bounds=[(0, None)] * (2 * m), method="highs-ds")
            y = r.x[:m] - r.x[m:] if r.status == 0 else None
        if y is None:
            continue
        for q in rational(y):
            if good_farkas(S, on, b, q):
                return q
    return None


def good_farkas(S, on, b, y):
    return all(t >= 0 for t in dots(S, y, S.cols(on))) and all(t == 0 for t in dots(S, y, S.free)) and sum(a * int(c) for a, c in zip(y, b, strict=True)) < 0


def good_bound(S, on, i, z):
    return all(t >= (1 if c == i else 0) for c, t in zip(S.cols(on), dots(S, z, S.cols(on)), strict=True)) and all(t == 0 for t in dots(S, z, S.free))


def bound(S, on, b, i):
    """(exact upper bound of n_i, its vector z)."""
    cols, A, m = S.cols(on), S.A.astype(float), len(b)
    r = linprog(np.array(b, float), A_ub=-A[:, cols].T, b_ub=[-1.0 if c == i else 0.0 for c in cols], A_eq=A[:, S.free].T, b_eq=np.zeros(2), bounds=[(None, None)] * m, method="highs-ds")
    if r.status != 0:
        return None
    for z in rational(r.x):
        if good_bound(S, on, i, z):
            return sum(a * int(c) for a, c in zip(z, b, strict=True)), z
    return None


def aux_solves(S, v):
    """Is v = sum of the auxiliary columns with m, a >= 0 integers and s integers? Exact: the three rows of r fix m, sum of a_i. = m_i leaves few a."""
    A, n = S.A, S.n
    rr = [int(np.flatnonzero(np.abs(A[:, n + i]) == 6)[0]) for i in range(3)]
    m = []
    for i in range(3):
        t = Fraction(int(v[rr[i]]), int(A[rr[i], n + i]))
        if t.denominator != 1 or t < 0:
            return False
        m.append(int(t))
    v = [int(x) - sum(m[i] * int(A[r, n + i]) for i in range(3)) for r, x in enumerate(v)]
    last = len(v) - 3                                                    # rows sum_s a_is - m_i = 0
    groups = [[c for c in range(n + 3, S.nv - 2) if A[last + i, c]] for i in range(3)]

    def parts(total, k):
        if k == 1:
            yield (total,)
            return
        for t in range(total + 1):
            for rest in parts(total - t, k - 1):
                yield (t, *rest)

    for sel in itertools.product(*[list(parts(m[i], len(groups[i]))) for i in range(3)]):
        w = list(v)
        for i in range(3):
            for c, k in zip(groups[i], sel[i], strict=True):
                if k:
                    w = [x - k * int(A[r, c]) for r, x in enumerate(w)]
        ok = True
        for c in S.free:
            r = int(np.flatnonzero(A[:, c])[0])
            if w[r] % int(A[r, c]):
                ok = False
                break
            k = w[r] // int(A[r, c])
            w = [x - k * int(A[q, c]) for q, x in enumerate(w)]
        if ok and not any(w):
            return True
    return False


def exhaust(S, on, b, tops, linear=False, low=None):
    """(no vector 0 <= n_i <= tops[i] solves the integer system, number of vectors covered). The vectors are split in two halves joined on the exact gauge charges
    (22 rows: no auxiliary column enters them), so all of them are covered; every match is tested exactly."""
    low = [] if low is None else low
    act = sorted((i for i, t in tops.items() if t > 0), key=lambda i: -tops[i])
    size, halves = 1, [[], []]
    prod = [1, 1]
    for i in act:
        size *= tops[i] + 1
        h = 0 if prod[0] <= prod[1] else 1
        halves[h].append(i)
        prod[h] *= tops[i] + 1
    if max(prod) > 3_000_000:
        return None, size
    assert not S.A[:22, S.n:].any()

    def table(h):
        n, q = np.zeros((1, len(h)), np.int64), np.zeros((1, 22), np.int64)
        for k, i in enumerate(h):
            c = S.A[:22, i].astype(np.int64)
            nn = [n + t * np.eye(len(h), dtype=np.int64)[k] for t in range(tops[i] + 1)]
            qq = [q + t * c for t in range(tops[i] + 1)]
            n, q = np.vstack(nn), np.vstack(qq)
        return n, q

    (n1, q1), (n2, q2) = table(halves[0]), table(halves[1])
    need = np.array([int(t) for t in b[:22]], np.int64) - q2
    d1 = {}
    for k, r in enumerate(q1):
        d1.setdefault(r.tobytes(), []).append(k)
    for k2, r in enumerate(need):
        for k1 in d1.get(r.tobytes(), ()):
            v = list(b)
            for h, e in ((halves[0], n1[k1]), (halves[1], n2[k2])):
                for i, t in zip(h, e, strict=True):
                    if t:
                        v = [p - int(t) * z for p, z in zip(v, S.lb.lab[i], strict=True)]
            if aux_solves(S, v):
                k = int(n1[k1].sum() + n2[k2].sum())
                if k + (1 if linear else 0) > 10:
                    return False, size
                low.append(k)                                            # degree <= 10: the table (all rules) decides, and `prove` checks that it has no such term
    return True, size


def periodic(S, on, b, tops):
    """For equations where some exponents have no bound (tops[i] is None): a monomial P of exactly those fields, each once, that is neutral under every rule. A solution n is n' + t P with
    min n' = 0 on P; the bounded exponents are those of n, n' obeys the gauge rows, and the label system with auxiliary integers of ANY sign. No such n' -> no solution. (proved, vectors, cap)."""
    lb, loose = S.lb, [i for i, t in tops.items() if t is None]
    v = [0] * len(b)
    for i in loose:
        v = [p - z for p, z in zip(v, lb.lab[i], strict=True)]
    if not aux_solves(S, v):
        return None, None, None
    G = [[Fraction(int(S.A[r, i])) for i in loose] for r in range(22)]
    cap = 0
    for p, q in itertools.permutations(range(len(loose)), 2):            # u with u.G = e_p - e_q: then n_p - n_q = u.(b - bounded part) has an exact upper bound
        want = [Fraction(int(k == p) - int(k == q)) for k in range(len(loose))]
        u = None
        for rows in itertools.combinations(range(22), len(loose) - 1):
            M = sp.Matrix([[G[r][k] for r in rows] for k in range(len(loose))])
            if M.rank() < len(rows):
                continue
            try:
                z = M.gauss_jordan_solve(sp.Matrix(want))[0]
            except ValueError:
                continue
            u = [Fraction(0)] * 22
            for r, t in zip(rows, z, strict=True):
                u[r] = Fraction(int(t.p), int(t.q))
            break
        if u is None:
            return None, None, None
        top = sum(x * int(c) for x, c in zip(u, b[:22], strict=True))
        for i, t in tops.items():
            if t:
                top += t * max(Fraction(0), -sum(x * int(S.A[r, i]) for r, x in enumerate(u)))
        cap = max(cap, floor(top))
    act = sorted((i for i, t in tops.items() if t), key=lambda i: -tops[i])
    halves, prod = [[], []], [1, 3 * (cap + 1) ** (len(loose) - 1)]
    for i in act:
        h = 0 if prod[0] <= prod[1] else 1
        halves[h].append(i)
        prod[h] *= tops[i] + 1
    if max(prod) > 4_000_000:
        return None, prod[0] * prod[1], cap

    def table(ids, n, q):
        for i in ids:
            e = np.zeros(S.n, np.int16)
            e[i] = 1
            n, q = np.vstack([n + t * e for t in range(tops[i] + 1)]), np.vstack([q + t * S.A[:22, i].astype(np.int64) for t in range(tops[i] + 1)])
        return n, q

    lo = np.array([t for t in itertools.product(range(cap + 1), repeat=len(loose)) if min(t) == 0], np.int16)
    n0 = np.zeros((len(lo), S.n), np.int16)
    n0[:, loose] = lo
    n1, q1 = table(halves[0], np.zeros((1, S.n), np.int16), np.zeros((1, 22), np.int64))
    n2, q2 = table(halves[1], n0, lo.astype(np.int64) @ S.A[:22][:, loose].T.astype(np.int64))
    need = np.array([int(t) for t in b[:22]], np.int64) - q2
    d1, piv = {}, lb.lattice(np.zeros(lb.n, bool))
    for k, r in enumerate(q1):
        d1.setdefault(r.tobytes(), []).append(k)
    for k2, r in enumerate(need):
        for k1 in d1.get(r.tobytes(), ()):
            v = list(b)
            for i in np.flatnonzero(n1[k1] + n2[k2]):
                t = int(n1[k1, i] + n2[k2, i])
                v = [p - t * z for p, z in zip(v, lb.lab[i], strict=True)]
            if rs.inside(piv, v):
                return False, prod[0] * prod[1], cap
    return True, prod[0] * prod[1], cap


def equations(S, on):
    lb = S.lb
    piv = lb.lattice(on)
    out = {None: rs.inside(piv, lb.w)}
    out.update({int(j): rs.inside(piv, lb.wl[j]) for j in np.flatnonzero(~on)})
    return out


def prove(path, file, index, out):
    lb = rs.Labels(path)
    S = System(lb)
    r = json.load(open(file))
    rows = r if isinstance(r, list) else r.get("leaves", r.get("found"))
    rows = rows if int(index) < 0 else [rows[int(index)]]
    res = []
    for z in rows:
        on = lb.mask(z["on"])
        assert (lb.x[:, ~on].sum(1) >= 2).all()                          # no term of the table (degree <= 10, all rules)
        cert, ok = {}, True
        for j, allowed in equations(S, on).items():
            nm = "every field on" if j is None else lb.keys[j]
            if not allowed:
                cert[nm] = {"by": "lattice"}
                continue
            b = S.rhs(j)
            y = farkas(S, on, b)
            if y is not None:
                cert[nm] = {"by": "farkas", "y": [str(t) for t in y]}
                continue
            tops, zs = {}, {}
            for i in np.flatnonzero(on):
                q = bound(S, on, b, int(i))
                if q is None:
                    tops[int(i)] = None
                    continue
                tops[int(i)], zs[lb.keys[i]] = floor(q[0]), [str(q[0]), [str(t) for t in q[1]]]
            low, cap, by = [], None, "finite"
            if None in tops.values():
                by = "periodic"
                good, size, cap = periodic(S, on, b, tops)
            else:
                good, size = exhaust(S, on, b, tops, j is not None, low)
            cert[nm] = {"by": by if good else "NOT PROVED", "cap of the unbounded exponents": cap, "vectors tried": size, "solutions of G, S, H, P of degree <= 10 that the table (rules N, I) does not have": len(low), "bounds": zs if good else None}
            ok &= bool(good)
        cnt = {t: sum(v["by"] == t for v in cert.values()) for t in ("lattice", "farkas", "finite", "periodic", "NOT PROVED")}
        res.append({"on": z["on"], "F = 0 at all orders, proved": ok, "equations by kind of proof": cnt, "certificate": cert})
        print(int(on.sum()), "proved" if ok else "NOT PROVED", cnt, [k for k, v in cert.items() if v["by"] == "NOT PROVED"], flush=True)
        json.dump(res, open(out, "w"))


def check(file, path):
    lb = rs.Labels(path)
    S = System(lb)
    for r in json.load(open(file)):
        on, n = lb.mask(r["on"]), 0
        assert (lb.x[:, ~on].sum(1) >= 2).all()
        for j, allowed in equations(S, on).items():
            c = r["certificate"]["every field on" if j is None else lb.keys[j]]
            b = S.rhs(j)
            if c["by"] == "lattice":
                assert not allowed
            elif c["by"] == "farkas":
                assert good_farkas(S, on, b, [Fraction(t) for t in c["y"]])
            else:
                assert c["by"] in ("finite", "periodic")
                tops = {}
                for i in np.flatnonzero(on):
                    if lb.keys[i] not in c["bounds"]:
                        tops[int(i)] = None
                        continue
                    z = [Fraction(t) for t in c["bounds"][lb.keys[i]][1]]
                    assert good_bound(S, on, int(i), z)
                    tops[int(i)] = floor(sum(p * int(q) for p, q in zip(z, b, strict=True)))
                assert periodic(S, on, b, tops)[0] if c["by"] == "periodic" else exhaust(S, on, b, tops, j is not None)[0]
            n += 1
        print(int(on.sum()), "fields:", n, "equations, every certificate checked in exact arithmetic")


if __name__ == "__main__":
    a = sys.argv[1:]
    {"prove": prove, "check": check}[a[0]](*a[1:])
