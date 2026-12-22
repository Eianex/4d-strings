"""Toral resolution of the 44-vector fourth E6 transposition representative.

Run with Opus-b R5031 checkout on PYTHONPATH. Compares every projected
spectator charge/right-spin dictionary with the original. The finite spectrum
test alone is not a proof of full VOA/cocycle equivalence.
"""

import argparse
import pickle
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import sympy as sp
from opus_two_codes_ternary_cycle import lifts
from strings4d.niemeier_completion import GluedModelNiemeier

from strings4d import front_a3 as fa
from strings4d import front_b25 as f
from strings4d import front_b39 as f39
from strings4d import front_b43 as f43
from strings4d.leech import short_vectors_exact


def model():
    name = "E6^4"
    sig, dia = f39.code_automorphisms(name, lambda p: tuple(p) == (1, 1, 2))[0]
    assert sig == (0, 1, 3, 2)
    w, _ = f39.six_a_elements(name, sig, dia)[3]
    u = [3, 6, 6, 6, 3, 0] + [0] * 18
    v = [0, 0, 0, 3, 0, 3] + [0] * 18
    m = GluedModelNiemeier(name, sp.Matrix([u]) / 3, sp.Matrix([v]) / 3, w)
    g = f43.model_glue(m)
    assert g["type"] == "one-line"
    assert sorted(f43.d1_with_plane(g["words"], j) for j in range(4)) == [3, 3, 12, 12]
    return m


m = model()
W = sp.Matrix(m.element)
omega = sp.Matrix(f39.perm_matrix(f39.diagram_automorphisms("E", 6)[1]).tolist())
W[6:12, 6:12] = omega
mm = GluedModelNiemeier("E6^4", m.ku, m.kw, W)
assert mm.coords == m.coords
delta = sp.zeros(1, 30)
delta[:, 6:12] = sp.Matrix([[0, 1, 0, 2, 0, 0]]) * sp.Rational(2, 3)


def toralize(m):
    M, G = m.gram, m.action_in_basis(1)
    I = sp.eye(28)
    B = sp.Matrix(28, 28, lambda i, j: M[i, j] if i > j else (M[i, i] / 2 if i == j else 0))
    conv = m.form * m.coords.T * M.inv()
    A = []
    nfixed = None
    for j, w in [(0, m.element[:6, :6]), (2, (m.element**2)[12:18, 12:18])]:
        i = 6 * j
        g = m.form[i : i + 6, i : i + 6]
        roots = [
            sp.Matrix([r])
            for r in short_vectors_exact(g.tolist(), 2)
            if any(r)
            and not any(m.ku[:, i : i + 6] * g * sp.Matrix(r))
            and not any(m.kw[:, i : i + 6] * g * sp.Matrix(r))
        ]
        todo = sp.Matrix(w)
        local = []
        while todo != sp.eye(6):
            found = None
            for a in roots:
                if any((a * g * x.T)[0] for x in local):
                    continue
                for b in (a * todo, a * todo**2):
                    if (a * g * b.T)[0] != -1 or (
                        a + b + a * todo**2 != sp.zeros(1, 6) and a + b + a * todo != sp.zeros(1, 6)
                    ):
                        continue
                    u = (sp.eye(6) - g * a.T * a) * (sp.eye(6) - g * b.T * b)
                    if a * u == a * todo and b * u == b * todo:
                        found = a, b, u
                        break
                if found:
                    break
            assert found, (j, todo)
            a, b, u = found
            local.extend([a, b])
            todo = u.inv() * todo
        assert len(local) == (2 if j == 0 else 4)
        for r in local:
            x = sp.zeros(1, 30)
            x[:, i : i + 6] = r
            A.append(x * conv)
        if j == 0:
            nfixed = len(A)
    assert nfixed == 2 and len(A) == 6
    J0 = sp.Matrix.vstack(*A)
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    assert J0 * M * J0.T == sp.diag(a2, a2, a2)
    assert all(x.q == 1 for r in A for x in r)
    T = [I - M * r.T * r for r in A]
    U = sp.prod(T)
    R = U.inv() * G
    assert (
        R**6 == I and all(r * R == r for r in A[:nfixed]) and all(r * R**2 == r for r in A[nfixed:])
    )
    aa, _, _, _ = lifts(M, G, I)
    ar, _, _, _ = lifts(M, R, I)
    DG = (G * B * G.T - B).applyfunc(lambda x: int(x) % 2)
    DR = (R * B * R.T - B).applyfunc(lambda x: int(x) % 2)

    def q(D, al, r):
        return (
            sum(x * y for x, y in zip(al, r))
            + sum(D[i, j] * r[i] * r[j] for i in range(28) for j in range(i + 1, 28))
        ) % 2

    def qu(r):
        v = 0
        for a, W in zip(A, T):
            v += (r * M * a.T)[0] * (a * B * r.T)[0]
            r = r * W
        return v % 2

    def dp(r):
        return (q(DG, aa, r) - qu(r) - q(DR, ar, r * U)) % 2

    line = sp.Matrix([[dp(I.row(i)) for i in range(28)]])
    assert all(
        dp(I.row(i) + I.row(j)) == (line[i] + line[j]) % 2
        for i in range(28)
        for j in range(i + 1, 28)
    )
    s0 = line * M.inv() / 2
    J = sp.Matrix.vstack(*A, *(r * R for r in A[nfixed:]))
    Pa = M * J.T * (J * M * J.T).inv() * J
    de = (
        sum(A[:nfixed], sp.zeros(1, 28)) / 3
        + sum((r + r * R for r in A[nfixed:]), sp.zeros(1, 28)) / 6
    )
    fix = sum((R**i for i in range(6)), sp.zeros(28)) / 6
    s = s0 * (I - Pa) * fix + de
    assert s * R == s and not any((s * m.coords)[:, 24:]) and all(x.q == 1 for x in 6 * s)
    print(
        "roots", [(r * m.coords).tolist() for r in A], "shift", (s * m.coords).tolist(), flush=True
    )
    return R, s


R, s = toralize(mm)
print("toral final", len((R - sp.eye(28)).nullspace()), flush=True)


def go(a):
    o = f.orbifold(m, a, "Z6-II")
    ha = sp.Matrix([o.h]) * m.coords
    ha[:, 6:12] = sp.zeros(1, 6)
    h = (ha + delta) * mm.form * mm.coords.T * mm.gram.inv() + s
    assert h * R == h
    new = fa.Orbifold(6, o.gram_l, o.gram_r, R, list(h), (fa.HALF,) * 4, o.phiR, o.v)
    assert new.I.r == 14
    E = (o.I.basis * m.coords)[:, 6:12]
    Z = sp.Matrix.hstack(*E.T.nullspace()).T
    F0 = Z * o.I.basis
    F1 = new.I.basis
    conv = F0 * m.gram * F1.T * sp.Matrix(new.I.G.tolist()).inv()
    assert conv * F1 == F0

    def read(spec, convert=False):
        out = Counter()
        for (q, r, p), n in spec.items():
            if convert:
                q = tuple(conv * sp.Matrix(q))
            else:
                q = tuple(Z * sp.Matrix(q))
            out[q, r] += n
        return out

    spec = {}
    for k in range(6):
        org = o.sector(k)
        upd = new.sector(k)
        spec[k] = upd
        ok = read(org) == read(upd, True)
        print(a, k, sum(org.values()), sum(upd.values()), ok, flush=True)
        assert ok
    assert fa.supersymmetries(new, spec) == 1 and f.anomaly_free(spec)
    return (a, spec, new.I.G, new.I.basis)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", help="write local benchmark pickle for embedding audit")
    args = parser.parse_args()
    shifts = list(f.chiral_shifts(m).values())
    with ProcessPoolExecutor(max_workers=8) as p:
        result = list(p.map(go, shifts))
    with open(args.output, "wb") as out:
        pickle.dump(result, out)
