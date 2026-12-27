"""Exact standard-lift conjugacy between E6 transposition monodromies 1 and 2."""

from itertools import permutations

import numpy as np
import sympy as sp
from opus_e6_monodromy2_toral import R as R1
from opus_e6_monodromy2_toral import model
from opus_e6_monodromy2_toral import s as s1
from opus_two_codes_ternary_cycle import lifts
from strings4d.niemeier_completion import GluedModelNiemeier

from strings4d import front_a3 as fa
from strings4d import front_b25 as f
from strings4d import front_b39 as f39
from strings4d.leech import short_vectors_exact


def first_model():
    sig, dia = f39.code_automorphisms("E6^4", lambda p: tuple(p) == (1, 1, 2))[0]
    w, _ = f39.six_a_elements("E6^4", sig, dia)[0]
    u = [0, -3, -3, -6, -3, -3, 0, -3, -3, -3, -3, 0] + [0] * 12
    v = [0, 3, 3, 3, 0, 0, 0, 3, 3, 3, 0, 0] + [0] * 12
    return GluedModelNiemeier("E6^4", sp.Matrix([u]) / 3, sp.Matrix([v]) / 3, w)


m0 = first_model()
m1 = model()


def toral0(m):
    M, G = m.gram, m.action_in_basis(1)
    I = sp.eye(28)
    conv = m.form * m.coords.T * M.inv()
    A = []
    for j, w in [
        (0, m.element[:6, :6]),
        (1, m.element[6:12, 6:12]),
        (2, (m.element**2)[12:18, 12:18]),
    ]:
        i = 6 * j
        g = m.form[i : i + 6, i : i + 6]
        roots = [
            sp.Matrix([r])
            for r in short_vectors_exact(g.tolist(), 2)
            if any(r)
            and not any(m.ku[:, i : i + 6] * g * sp.Matrix(r))
            and not any(m.kw[:, i : i + 6] * g * sp.Matrix(r))
        ]
        for a, b in permutations(roots, 2):
            if (a * g * b.T)[0] != -1:
                continue
            u = (sp.eye(6) - g * a.T * a) * (sp.eye(6) - g * b.T * b)
            if j == 0:
                if a * u != a * w or b * u != b * w:
                    continue
                for c, d in permutations(roots, 2):
                    if (c * g * d.T)[0] != -1 or any(
                        (x * g * y.T)[0] for x in (a, b) for y in (c, d)
                    ):
                        continue
                    v = (sp.eye(6) - g * c.T * c) * (sp.eye(6) - g * d.T * d)
                    if u * v == w:
                        break
                else:
                    continue
                local = [a, b, c, d]
            elif j == 1:
                if any((x * g * (y * w).T)[0] for x in (a, b) for y in (a, b)):
                    continue
                if a * u != a * w**2 or b * u != b * w**2:
                    continue
                local = [a, b]
            else:
                if u != w:
                    continue
                local = [a, b]
            break
        else:
            raise ValueError(j)
        for r in local:
            x = sp.zeros(1, 30)
            x[:, i : i + 6] = r
            A.append(x * conv)
    J0 = sp.Matrix.vstack(*A)
    assert J0 * M * J0.T == sp.diag(*([sp.Matrix([[2, -1], [-1, 2]])] * 4))
    assert all(x.q == 1 for r in A for x in r)
    T = [I - M * r.T * r for r in A]
    U = sp.prod(T)
    R = U.inv() * G
    assert R**6 == I and all(r * R == r for r in A[:4]) and all(r * R**2 == r for r in A[4:])
    B = sp.Matrix(28, 28, lambda i, j: M[i, j] if i > j else M[i, i] / 2 if i == j else 0)
    aa, *_ = lifts(M, G, I)
    ar, *_ = lifts(M, R, I)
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
    J = sp.Matrix.vstack(*A, *(r * R for r in A[4:]))
    assert J * M * J.T == sp.diag(*([sp.Matrix([[2, -1], [-1, 2]])] * 6))
    Pa = M * J.T * (J * M * J.T).inv() * J
    de = sum(A[:4], sp.zeros(1, 28)) / 3 + sum((r + r * R for r in A[4:]), sp.zeros(1, 28)) / 6
    fix = sum((R**i for i in range(6)), sp.zeros(28)) / 6
    s = s0 * (I - Pa) * fix + de
    assert s * R == s and not any((s * m.coords)[:, 24:]) and all(x.q == 1 for x in 6 * s)
    print("rank", len((R - I).nullspace()), flush=True)
    return R, s


R0, s0 = toral0(m0)
# Parent actions reconstructed (right plane not needed).
U0 = m0.element
U1 = m1.element
for m, R, name in [(m0, R0, "0"), (m1, R1, "1")]:
    # each block has root complement, action uniquely extends as identity on marks
    E = m.coords[:, :24]
    Z = sp.Matrix.vstack(E, m.ku, m.kw)
    Y = sp.Matrix.vstack((R * m.coords)[:, :24], m.ku, m.kw)
    W = Z.gauss_jordan_solve(Y)[0]
    assert Z * W == Y and all(x.q == 1 for x in W)
    if name == "0":
        U0 = W
    else:
        U1 = W
print("fixed block1 actions", U0[6:12, 6:12], U1[6:12, 6:12], flush=True)
npW = np.array(f39.weyl_group("E", 6), dtype=np.int64)
a = np.array(U0[6:12, 6:12], dtype=np.int64)
b = np.array(U1[6:12, 6:12], dtype=np.int64)
k0 = np.array((3 * sp.Matrix.vstack(m0.ku, m0.kw))[:, 6:12], dtype=np.int64)
k1 = np.array((3 * sp.Matrix.vstack(m1.ku, m1.kw))[:, 6:12], dtype=np.int64)
w1 = npW[((npW @ b == a @ npW).all(axis=(1, 2))) & ((k0 @ npW == k1).all(axis=(1, 2)))]
print("W1 candidates", len(w1), flush=True)

W = npW


def arr(x):
    A = np.asarray(x.tolist(), dtype=np.int64)
    assert x.tolist() == A.tolist()
    return A


K0 = arr(3 * sp.Matrix.vstack(m0.ku, m0.kw))
K1 = arr(3 * sp.Matrix.vstack(m1.ku, m1.kw))
w0 = W[(K0[:, :6] @ W == K1[:, :6]).all(axis=(1, 2))]
assert U0[:6, :6] == U1[:6, :6] == sp.eye(6)
W2 = W
W3 = arr(U0[12:18, 18:24].inv()) @ W2 @ arr(U1[12:18, 18:24])
S = {z.tobytes() for z in W}
assert all(z.tobytes() in S for z in W3)
assert (arr(U0[18:24, 12:18]) @ W2 == W3 @ arr(U1[18:24, 12:18])).all()
# 6*h ambient times 3, 3*F ambient; pairing divided by54.
a0 = next(iter(f.chiral_shifts(m1).values()))
o = f.orbifold(m1, a0, "Z6-II")
F = (
    fa.Orbifold(
        6, o.gram_l, o.gram_r, R1, list(sp.Matrix([o.h]) + s1), (fa.HALF,) * 4, o.phiR, o.v
    ).I.basis
    * m1.coords
)
g = m1.form
G = arr(3 * F * g)


def sig(h):
    return tuple((arr(18 * h) @ G.T % 54).flat)


H = []
for m, s in [(m0, s0), (m1, s1)]:
    hs = []
    for a in f.chiral_shifts(m).values():
        h = (sp.Matrix([f.orbifold(m, a, "Z6-II").h]) + s) * m.coords
        hs.append((a, h))
    H.append(hs)
print("W sizes", len(w0), len(w1), len(W2), flush=True)
results = []
for a, h in H[0]:
    A = arr(18 * h)[0]
    S0 = (A[:6] @ w0 @ G[:, :6].T) % 54
    S1 = (A[6:12] @ w1 @ G[:, 6:12].T) % 54
    Sp = (A[12:18] @ W2 @ G[:, 12:18].T + A[18:24] @ W3 @ G[:, 18:24].T) % 54
    pd = {tuple(z): i for i, z in enumerate(Sp)}
    right = A[24:] @ G[:, 24:].T
    matches = []
    for b, u in H[1]:
        target = np.array(sig(u), dtype=np.int64)
        for i, t in enumerate(S0):
            for j, v in enumerate(S1):
                p = pd.get(tuple((target - t - v - right) % 54))
                if p is None:
                    continue
                T = sp.diag(
                    *[sp.Matrix(z.tolist()) for z in (w0[i], w1[j], W2[p], W3[p])], sp.eye(6)
                )
                assert m0.ku * T[:24, :24] == m1.ku and m0.kw * T[:24, :24] == m1.kw
                U = m0.coords * T * m1.form * m1.coords.T * m1.gram.inv()
                assert (
                    U * m1.coords == m0.coords * T
                    and all(x.q == 1 for x in U)
                    and abs(U.det()) == 1
                )
                assert U * m1.gram * U.T == m0.gram and R0 * U == U * R1
                assert all(x.q == 1 for x in (h * T - u) * g * F.T)
                matches.append((b, T))
                break
            if matches and matches[-1][0] == b:
                break
    print(a, "matches", [b for b, T in matches], flush=True)
    results.append((a, matches))
assert len(results) == 8 and all(len(ms) == 4 for a, ms in results)
assert len({b for a, ms in results for b, T in ms}) == 8
assert any(
    all(b in {v for v, _ in ms} for (_, ms), b in zip(results, target, strict=True))
    for target in permutations([b for b, _ in H[1]])
)
print("All eight chiral shifts conjugate across monodromies", flush=True)
