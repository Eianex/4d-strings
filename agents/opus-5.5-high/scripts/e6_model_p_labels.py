"""Labels for the selection rules of model P: charge, H-momentum and right momentum on A2 + D4.

At a point where the vectors with p_L = 0 contain the roots of A2 + D4 the right twist is a Coxeter
element, equivalent to a shift rho/3 + rho/6 (the method of e6_orbit5_labels.py for a lattice with
an odd form p.theta(p)). There the exact modular engine gives the right momentum of every state.
This is a third independent count of the states: compared with the Hamiltonian enumeration.
Output: DIR/model_p_rows.pkl. The rows of the generic point are in data/e6_model_p.json.
Run (5 min): PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_model_p_labels.py DIR
"""

import itertools
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_model_p as mp
import e6_no_susy as ns
import e6_orbit5_labels as lab
import e6_parent_first as pf
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh
from opus_two_codes_ternary_cycle import solve

from strings4d import front_a3 as fa


def right_roots(G, GR, GL):
    K = pf.kernel(GL)  # p with p_L=0
    q = K * GR * K.T
    v = pf.short(pf.num(q), 2.01)
    n = np.einsum("ni,ij,nj->n", v, pf.num(q), v)
    return K, q, [sp.Matrix([list(map(int, x))]) * K for x in v[np.abs(n - 2) < 1e-6]]


def coxeter(roots, G, act, kind):
    """(simple roots in the order of CARTAN, order whose reflections multiply to act on their span);
    right roots have norm -2."""
    C = lab.CARTAN[kind]
    n = C.rows

    def ip(x, y):
        return -(x * G * y.T)[0]

    def go(sim):
        if len(sim) == n:
            B = sp.Matrix.vstack(*sim)
            for order in itertools.permutations(sim):
                X = B
                for r in order:
                    X = X + (X * G * r.T) * r  # reflection v -> v + (v.r) r  for r^2=-2
                if X == B * act:
                    return list(sim), list(order)
            return None
        for r in roots:
            if all(ip(r, s) == C[len(sim), k] for k, s in enumerate(sim)):
                got = go([*sim, r])
                if got:
                    return got
        return None

    return go([])


def toral(space, act, h):
    """returns new action, new shift h' (row in basis coords), simple roots A2+D4 (rows)"""
    GL, GR = space.gram_l, space.gram_r
    G = GL - GR
    one = sp.eye(28)
    K, q, roots = right_roots(G, GR, GL)
    # split in components
    comp = []
    left = list(roots)
    while left:
        c = [left.pop()]
        for x in c:
            for y in left[:]:
                if (x * G * y.T)[0] != 0:
                    c.append(y)
                    left.remove(y)
        comp.append(c)
    print("right lattice", K.rows, "det", q.det(), "root components", [len(x) for x in comp])
    axes, rho, sims = [], sp.zeros(1, 28), []
    for kind, n, hh in (("A2", 6, 3), ("D4", 24, 6)):
        rt = next(x for x in comp if len(x) == n)
        sim, order = coxeter(rt, G, act, kind)
        co = lab.CARTAN[kind].inv() * sp.ones(len(sim), 1)
        rho += sum((k * r for k, r in zip(co, sim, strict=True)), sp.zeros(1, 28)) / hh
        axes += order
        sims += sim
    # sign: e(p.shift) uses the form G = left - right.  p.rho with right negative form.
    refl = [one + G * r.T * r for r in axes]
    u = one
    for t in refl:
        u = u * t
    new = u.inv() * act
    assert new * u == u * new and all(r * new == r for r in axes)
    low = sp.Matrix(28, 28, lambda i, j: G[i, j] if i > j else G[i, i] / 2 if i == j else 0)

    def cocycle(x):
        d = (x * low * x.T - low).applyfunc(lambda t: int(t) % 2)
        rows = []
        for v in pf.kernel(x - one).tolist():  # lift trivial on the fixed lattice
            z = [int(t) % 2 for t in v]
            val = sum(z[i] * z[j] * int(d[i, j]) for i in range(28) for j in range(i + 1, 28)) % 2
            rows.append((sum(t << i for i, t in enumerate(z)), val))
        a, _ = solve(rows, 28)
        return d, [(a >> i) & 1 for i in range(28)]

    def quad(data, r):
        d, line = data
        return sum(x * y for x, y in zip(line, r, strict=True)) + sum(
            d[i, j] * r[i] * r[j] for i in range(28) for j in range(i + 1, 28) if d[i, j]
        )

    full, part = cocycle(act), cocycle(new)

    def sign(r):
        s, v = quad(full, r) - quad(part, r * u), r
        for a, t in zip(axes, refl, strict=True):
            s -= (v * G * a.T)[0] * (a * low * v.T)[0]
            v = v * t
        return s % 2

    line = sp.Matrix([[sign(one.row(i)) for i in range(28)]])
    assert all(
        sign(one.row(i) + one.row(j)) == (line[i] + line[j]) % 2
        for i in range(28)
        for j in range(i + 1, 28)
    )
    char = line * G.inv() / 2
    PR = -(GR * G.inv())  # row vector v -> right part: v_R.y = -(v GR y) => v_R = -v GR G^-1
    assert PR * PR == PR and all(r * PR == r for r in axes)
    char = char * (one - PR)
    avg = sum((new**i for i in range(6)), sp.zeros(28)) / 6
    hn = h + char * avg + rho
    assert hn * new == hn
    return new, hn, sims, PR


def point(c, w):
    """A plane where the roots of plane 1 (A2) and two more vectors with p^2 = -2 make D4."""
    b, g = c.basis, c.par.form
    G, act, one = b * g * b.T, c.action, sp.eye(28)
    p1, N = pf.kernel(act**2 - act + one), pf.kernel(act + one)
    gn, gp = N * G * N.T, p1 * G * p1.T
    S = pf.kernel((act + one) * (act**2 - act + one))
    part = S * G * p1.T * gp.inv()
    i = next(i for i in range(S.rows) if any(t.q == 3 for t in part.row(i)))
    y0 = pf.num(S.row(i) * G * N.T * gn.inv())[0]
    gnf, W = pf.num(gn), pf.num(w * g * (N * b).T * gn.inv())
    rng = np.random.default_rng(0)
    for t in range(400):
        pl = W + (0.3 if t else 0) * np.abs(W).mean() * rng.normal(size=W.shape)
        k = -(pl @ gnf @ pl.T)
        if np.linalg.eigvalsh(k).min() < 1e-9:
            continue
        mj = gnf + 2 * gnf @ pl.T @ np.linalg.inv(k) @ pl @ gnf
        u, cc = pf.num(fa._lll(mj)), y0 - np.round(y0)
        v = vh.short(u @ mj @ u.T, cc @ np.linalg.inv(u), 4.0) @ u
        v = v[np.abs(np.einsum("ni,ij,nj->n", v, gnf, v) + 4 / 3) < 1e-6]
        for i, j in np.argwhere(np.abs(v @ gnf @ v.T - 2 / 3) < 1e-6):
            if i < j:
                return (
                    sp.Matrix(2, 10, [sp.Rational(int(round(3 * x)), 3) for x in (*v[i], *v[j])])
                    * N
                    * b
                )
    raise ArithmeticError


def main():
    folder = sys.argv[1]
    c, w = mp.get(folder)
    pl = point(c, w["zero"])
    m = c.model(pl)
    s = c.space
    new, hn, sims, _ = toral(s, s.A, sp.Matrix([list(s.h)]))
    G = s.gram_l - s.gram_r

    def fr(v):
        return [Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in v]

    orb = fa.Orbifold(6, s.gram_l, s.gram_r, new, [0] * 28, s.phiL, [], s.v)
    orb.h = fr(hn)
    half = [
        sp.Rational(
            int((orb.lats[2].basis.row(k) * G * new.T * orb.lats[2].basis.row(k).T)[0]) % 2, 2
        )
        for k in range(orb.lats[2].r)
    ]
    orb.lift_z[2] = fr(half)
    odd6 = [
        sp.Rational(
            int((orb.lats[6].basis.row(k) * G * new.T * orb.lats[6].basis.row(k).T)[0]) % 2, 2
        )
        for k in range(28)
    ]
    orb.lift_z[6] = fr(odd6)
    delta = c.delta * c.basis.inv()
    inv = orb.I.basis
    d = 2 * delta * G * inv.T * (inv * G * inv.T).inv()
    assert all(x.q == 1 for x in d)
    split = ns.Split(orb, [int(x) for x in d])
    print(
        "closure",
        split.closure(
            [
                (1, 0, 0, 1),
                (1, 1, 2, 1),
                (2, 1, 1, 0),
                (3, 1, 1, 1),
                (0, 1, 1, 0),
                (0, 0, 0, 1),
                (0, 0, 2, 1),
            ]
        ),
        flush=True,
    )
    conv_q = np.array(((inv * G * inv.T).inv() * inv * G * (c.i * c.basis.inv()).T).tolist(), float)
    S = sp.Matrix.vstack(*sims)
    conv_p = -np.array(((inv * G * inv.T).inv() * inv * G * S.T).tolist(), float)
    rows = []
    for a, al in itertools.product(range(4), (0, 1)):
        sec = ns.sector(split, a, al)
        split.vecs.clear()
        theirs, mine = Counter(), Counter()
        for (x, _, r), n in sec.items():
            x = np.array([float(t) for t in x])
            q = x @ conv_q
            p = x @ conv_p
            assert (
                abs(6 * q - np.round(6 * q)).max() < 1e-6
                and abs(6 * p - np.round(6 * p)).max() < 1e-6
            )
            rows.append(
                [
                    a,
                    al,
                    " ".join(str(Fr(int(round(6 * t)), 6)) for t in q),
                    " ".join(map(str, r)),
                    " ".join(str(Fr(int(round(6 * t)), 6)) for t in p),
                    n,
                ]
            )
            theirs[tuple(np.round(6 * q).astype(int).tolist()), tuple(int(6 * t) for t in r)] += n
        for (q, r), n in m.states(a, al).items():
            mine[tuple(map(int, q)), tuple(-int(t) for t in r)] += n
        diff = sum((mine - theirs).values()) + sum((theirs - mine).values())
        print(
            (a, al),
            "states",
            sum(theirs.values()),
            "enumeration",
            sum(mine.values()),
            "differences",
            diff,
            flush=True,
        )
    pickle.dump(dict(rows=rows, gi=c.gi, sm=c.sm), open(Path(folder) / "model_p_rows.pkl", "wb"))


if __name__ == "__main__":
    main()
