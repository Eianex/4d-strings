"""Order-3 rotations of the right lattice E6 that commute with a twist and keep N >= 1 (task z3xz6).

For the twists Z6-I (1/6, 1/6, -1/3), Z6-II (1/6, 1/3, -1/2) and Z3 (1/3, 1/3, 1/3), all in W(E6):
the whole
centraliser is listed, its order-3 elements are typed by exact characteristic polynomials, and the
supercharge left by the twist is tested on each: phase of phi on the product of the three complex
planes of the twist (exact: an integral matrix pair is reduced to eigenvalues in Z[1/6]/Z).
Only W(E6) matters: Aut(E6) = W(E6) x (-1), and an element of order 3 of it lies in W(E6).
`planes`   E6 cut by the planes that an element turns: A2 + A2 (det 9) for phi = (1/3, -1/3, 0),
           D4 (det 4) for theta^3 = (1/2, 1/2, 0). Both would turn the same planes: impossible.
Control: the same program on the root lattice A2^3, where such a phi exists.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE
"""

import itertools
import json
from collections import Counter
from pathlib import Path

import e6_next_class as nc
import e6_sixa_classes as cl
import numpy as np
import sympy as sp

from strings4d import niemeier_e6 as ne

X = sp.Symbol("x")
CYC = {n: sp.Poly(sp.cyclotomic_poly(n, X), X) for n in range(1, 13)}
E6 = np.array(ne.E6_CARTAN.tolist(), int)
A2 = np.array([[2, -1], [-1, 2]])


def polynomial(m):
    p = sp.Matrix(m.tolist()).charpoly(X).as_poly(X)
    out = {}
    for n, c in CYC.items():
        while p.degree() >= c.degree() and p.rem(c).is_zero:
            p, out[n] = p.quo(c), out.get(n, 0) + 1
    return " ".join(f"{n}^{k}" for n, k in out.items())


def moved(m, gram):
    """(rank, det) of the sublattice orthogonal to the vectors fixed by m."""
    fixed = sp.Matrix((m - np.eye(len(m), dtype=int)).tolist()).T.nullspace()
    if not fixed:
        return len(m), round(np.linalg.det(gram))
    f = sp.Matrix([list(v.T * sp.ilcm(*[x.q for x in v])) for v in fixed]) * sp.Matrix(
        gram.tolist()
    )
    b = sp.Matrix([list(v.T * sp.ilcm(*[x.q for x in v])) for v in f.nullspace()])
    from sympy.matrices.normalforms import smith_normal_decomp

    _, _, v = smith_normal_decomp(b, domain=sp.ZZ)
    b = sp.Matrix(v.inv()[: b.rows, :])
    return b.rows, abs(int((b * sp.Matrix(gram.tolist()) * b.T).det()))


def planes(theta, gram, angles):
    """Orthonormal complex basis (rows) of the holomorphic planes of theta (row vectors)."""
    ch = np.linalg.cholesky(gram.astype(float))
    t = np.linalg.inv(ch) @ theta @ ch  # acts on orthonormal row vectors
    out = []
    for a in sorted(set(angles)):
        w, v = np.linalg.eig(t.T)
        s = np.abs(w - np.exp(2j * np.pi * a)) < 1e-6
        q = np.linalg.qr(v[:, s])[0]
        assert q.shape[1] == list(angles).count(a), (a, q.shape)
        out.append((ch, q))
    return out


def study(name, elements, theta, gram, angles):
    c = elements[(elements @ theta == theta @ elements).all((1, 2))]
    one = np.eye(6, dtype=int)
    three = c[((c @ c @ c) == one).all((1, 2)) & (c != one).any((1, 2))]
    ps = planes(theta, gram, angles)
    stat, keep = Counter(), []
    for m in three:
        ev, det = [], 1
        for ch, q in ps:
            b = np.linalg.pinv(q) @ (np.linalg.inv(ch) @ m @ ch).T @ q
            ev += [int(k) for k in np.round(np.angle(np.linalg.eigvals(b)) * 3 / 2 / np.pi) % 3]
            det *= np.linalg.det(b)
        power = any((m == np.linalg.matrix_power(theta, k)).all() for k in range(6))
        susy = abs(det - 1) < 1e-6
        assert susy == (sum(ev) % 3 == 0)
        stat[
            f"3 x angles {sorted(ev)}, polynomial {polynomial(m)}, "
            f"{'keeps' if susy else 'breaks'} the supercharge, "
            f"{'power of theta' if power else 'new'}"
        ] += 1
        if susy and not power:
            keep.append(m)
    row = {
        "lattice det": round(np.linalg.det(gram)),
        "centraliser": len(c),
        "order 3": len(three),
        "types": dict(sorted(stat.items())),
        "new with N >= 1": len(keep),
    }
    print(name, json.dumps(row, indent=1), flush=True)
    return row, keep, c


def a2_cubed():
    """Aut(A2^3) = (order 12)^3 : S3, 10368 elements."""
    cox, ref = np.array([[0, 1], [-1, -1]]), np.array([[0, 1], [1, 0]])
    d = [
        s * np.linalg.matrix_power(cox, k) @ r
        for s in (1, -1)
        for k in range(3)
        for r in (np.eye(2, dtype=int), ref)
    ]
    out = []
    for p in itertools.permutations(range(3)):
        for t in itertools.product(d, repeat=3):
            m = np.zeros((6, 6), int)
            for i in range(3):
                m[2 * i : 2 * i + 2, 2 * p[i] : 2 * p[i] + 2] = t[i]
            out.append(m)
    return np.array(out)


def main():
    w = np.array(cl.weyl_elements(), int).reshape(-1, 6, 6)
    assert len(w) == 51840
    twists = {
        "Z6-I": (np.array(ne.weyl_class("C3C6C6").tolist(), int), (1 / 6, 1 / 6, -1 / 3)),
        "Z6-II": (np.array(ne.weyl_class(nc.RIGHT["Z6-II"]).tolist(), int), (1 / 6, 1 / 3, -1 / 2)),
    }
    twists["Z3"] = (np.linalg.matrix_power(twists["Z6-I"][0], 2), (1 / 3, 1 / 3, 1 / 3))
    out, kept = {}, {}
    for k, (t, ang) in twists.items():
        if k == "Z6-II":  # complex planes: 1/2 is a real pair
            c = w[(w @ t == t @ w).all((1, 2))]
            m3 = [m for m in c if (m @ m @ m == np.eye(6)).all() and (m != np.eye(6)).any()]
            # planes with different angles: phi is diagonal, and theta^2 = (1/3, -1/3, 0)
            t2 = t @ t
            types = Counter(
                f"polynomial {polynomial(m)}, times theta^2: {polynomial(m @ t2)}, times "
                f"theta^-2: {polynomial(m @ t2 @ t2)}"
                for m in m3
            )
            # Diagonal of order 3 with N >= 1 is (a, b, -a-b)/3. If it is not a power of theta^2 its
            # multiples by theta^2k are (1/3, 1/3, 1/3), (1/3, 0, -1/3), (0, 1/3, -1/3) up to sign.
            want = ["1^2 3^2", "1^2 3^2", "3^3"]
            new = [
                m
                for m in m3
                if sorted(polynomial(m @ np.linalg.matrix_power(t2, j)) for j in range(3)) == want
            ]
            out[k] = {
                "centraliser": len(c),
                "order 3": len(m3),
                "types": dict(types),
                "new with N >= 1": len(new),
            }
            print(k, json.dumps(out[k], indent=1))
            continue
        out[k], kept[k], _ = study(k, w, t, E6, ang)
    t, phi = twists["Z6-I"][0], kept["Z3"][0]
    out["planes"] = {
        "theta^3 turns (rank, det)": moved(np.linalg.matrix_power(t, 3), E6),
        "phi = (1/3, -1/3, 0) turns (rank, det)": moved(phi, E6),
    }
    g = np.kron(np.eye(3, dtype=int), A2)
    r = np.array([[0, 1], [-1, -1]])  # 120 degrees; -r^-1.. = 60 degrees
    z = np.zeros((2, 2), int)
    six = -(r @ r)
    ev = np.linalg.eigvals(six.astype(float))
    assert np.abs(np.abs(np.angle(ev)) - np.pi / 3).max() < 1e-9
    theta = np.block([[six, z, z], [z, six, z], [z, z, r @ r]])
    ang = (1 / 6, 1 / 6, -1 / 3)
    try:
        out["control A2^3"], good, _ = study("control A2^3, Z6-I", a2_cubed(), theta, g, ang)
    except AssertionError:
        theta = np.block([[six, z, z], [z, six, z], [z, z, r]])
        out["control A2^3"], good, _ = study("control A2^3, Z6-I", a2_cubed(), theta, g, ang)
    out["control planes"] = {
        "theta^3": moved(np.linalg.matrix_power(theta, 3), g),
        "phi": moved(good[0], g) if good else None,
    }
    print(json.dumps({k: out[k] for k in ("planes", "control planes")}))
    out["phi for Z3"] = phi.tolist()
    p = Path(__file__).parents[1] / "data/z3xz6.json"
    d = json.loads(p.read_text()) if p.exists() else {}
    d["right"] = out
    p.write_text(json.dumps(d, indent=1) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
