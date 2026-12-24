"""Verify explicit marked 6A isometries, with optional transported spectrum."""

import argparse
import json
from collections import Counter
from pathlib import Path

import sympy as sp
from opus_two_codes_ternary_neighbor import glued_neighbor, neighbor_lattices

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import z6ii_chirality as zc

DATA = Path(__file__).resolve().parents[1] / "data" / "opus_two_codes_ternary_isometries.json"


def witnesses():
    out = {}
    for key, entries in json.loads(DATA.read_text()).items():
        U = sp.zeros(24)
        for i, j, x in entries:
            assert U[i, j] == 0
            U[i, j] = sp.Rational(x, 3)
        out[key] = U
    return out


def marked_map(U, src, dst):
    _, _, P, B, F, w, _, _ = src
    _, _, Q, C, R, v, _, _ = dst
    Z = B * U * C.inv()
    assert abs(Z.det()) == 1 and all(x.q == 1 for x in Z)
    assert U * R * U.T == F and w * U == U * v
    D = P * U * R * Q.T * (Q * R * Q.T).inv()
    assert D * Q == P * U
    perm = []
    for i in range(4):
        row = D[2 * i : 2 * i + 2, :]
        marks = [j for j in range(4) if not row[:, 2 * j : 2 * j + 2].is_zero_matrix]
        assert len(marks) == 1 and abs(row[:, 2 * marks[0] : 2 * marks[0] + 2].det()) == 1
        perm.extend(marks)
    return tuple(perm), D


def narain_map(U, m, n):
    V = sp.diag(U, sp.eye(6))
    D = m.coords * V * n.form * n.coords.T * n.gram.inv()
    assert D * n.coords == m.coords * V and abs(D.det()) == 1 and all(x.q == 1 for x in D)
    assert m.action() * V == V * n.action() and D * n.gram * D.T == m.gram
    mi, _ = zc.invariant_basis(m, 1)
    ni, Ng = zc.invariant_basis(n, 1)
    E = mi * V * n.form * ni.T * Ng.inv()
    assert E * ni == mi * V and abs(E.det()) == 1 and all(x.q == 1 for x in E)
    return E, Ng


def go(a, E):
    return tuple(int(x) % 6 for x in sp.Matrix([a]) * E)


def shift_action(E, gram, shifts):
    return {
        label: tuple(x % 1 for x in sp.Matrix([go(a, E)]) * gram / 6) for label, a in shifts.items()
    }


def check_spectrum(a, b, m, n, U):
    lm = f25.orbifold(m, a, "Z6-II")
    rn = f25.orbifold(n, b, "Z6-II")
    Am = sp.Matrix(lm.I.basis.tolist()) * m.coords * sp.diag(U, sp.eye(6))
    An = sp.Matrix(rn.I.basis.tolist()) * n.coords
    E = Am * n.form * An.T * (An * n.form * An.T).inv()
    assert E * An == Am and all(x.q == 1 for x in E) and abs(E.det()) == 1
    left, right = fa.spectrum(lm), fa.spectrum(rn)
    X = E.inv().T

    def change(c):
        return tuple(sp.Matrix([[sp.Rational(str(x)) for x in c]]) * X)

    for k, sec in left.items():
        lhs = Counter({(change(ql), qr, e): v for (ql, qr, e), v in sec.items()})
        rhs = Counter(
            {
                (tuple(sp.Rational(str(x)) for x in ql), qr, e): v
                for (ql, qr, e), v in right[k].items()
            }
        )
        print("Sector", k, sum(lhs.values()), sum(rhs.values()), flush=True)
        assert lhs == rhs, (k, len(lhs - rhs), len(rhs - lhs))


def run(spectrum=False):
    a, b = tuple(neighbor_lattices())
    assert a[0][-1] == -1 and b[0][-1] == 1
    m, n = [glued_neighbor(z[1], z[3], z[4]) for z in (a, b)]
    checks = witnesses()
    perm, V = marked_map(checks["exchange"], a, b)
    assert perm == (0, 1, 2, 3) and V == sp.diag(1, 1, 1, 1, 1, 1, -1, -1)
    E, Ng = narain_map(checks["exchange"], m, n)
    ms, ns = f25.chiral_shifts(m), f25.chiral_shifts(n)
    assert set(shift_action(E, Ng, ms).values()) == set(ns) and len(ms) == 80
    shift = min(ms.values())
    target = go(shift, E)
    print(
        "Chiral shift bijection",
        len(ms),
        shift,
        target,
        "independent minimum",
        min(ns.values()),
        flush=True,
    )
    actions = {}
    for k in ("0231", "0213", "1023"):
        U = checks[k]
        perm, V = marked_map(U, a, a)
        assert perm == tuple(map(int, k)) and U**12 == sp.eye(24)
        print("Ambient centralizer lift", perm, flush=True)
        if perm[0] != 0:
            continue
        assert V[:2, :2] == sp.eye(2)
        W = U**4 if k == "0231" else U
        if k == "0231":
            assert W**3 == sp.eye(24) and W != sp.eye(24)
        A, Mg = narain_map(W, m, m)
        p = shift_action(A, Mg, ms)
        assert set(p.values()) == set(ms)
        actions[k] = p
        if k == "0231":
            assert all(p[p[p[q]]] == q for q in p)
            print(
                "Order-three cycle on chiral shifts; fixed", sum(p[q] == q for q in p), flush=True
            )
    p, q = (actions[k] for k in ("0231", "0213"))
    assert sum(p[x] == x for x in p) == 14 and not any(q[x] == x for x in q)
    assert all(q[q[x]] == x and p[q[p[x]]] == q[x] for x in p)
    unseen = set(ms)
    sizes = Counter()
    while unseen:
        x = unseen.pop()
        orbit = {x, p[x], p[p[x]], q[x], q[p[x]], q[p[p[x]]]}
        unseen -= orbit
        sizes[len(orbit)] += 1
    assert sizes == {2: 7, 6: 11}
    print("Induced internal S3 on chiral shifts", sizes, flush=True)
    if spectrum:
        check_spectrum(shift, target, m, n, checks["exchange"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--spectrum", action="store_true")
    run(parser.parse_args().spectrum)
