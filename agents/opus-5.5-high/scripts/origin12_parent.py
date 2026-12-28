# ruff: noqa: E501, E731, E741
r"""Exchange twists and flat rays that open dimensions (task origin-12, step 3).

Parent P of an order-6 model: the string divided only by the elements that do not exchange anything (order 3 rotations of the right planes, plus left shifts).
P is a lattice string in the nine-letter form of origin-9.  The model is P divided by the involution sigma = theta^3, which exchanges blocks on the left and,
on the right, letters inside planes (M1 = 551D40AD725A) or whole planes (the SU(3)^7 model).  sigma acts on P as an isometry S of the lattice (times signs).
Rays: TRIANGLE = three fields of one class with p1 + p2 + p3 = 0 (opens a plane, origin-7); CYCLE = the four-letter ray of origin-10 (opens a line).
A ray survives the exchange if S maps it to itself, or to a second ray that commutes with it: then the two sizes are tied, L1 = L2.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE M1 | SU37
"""
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from origin9_frozen import EPS, fac
from origin9_gamma import check, generate, lll, spectrum, twist
from origin9_mixed import words

DATA = Path(__file__).resolve().parent.parent / "data"
SIG = np.r_[np.ones(22), -np.ones(9)]
A = fac("A2")
RHO = A.dual.sum(0) / 3
TAU = np.linalg.inv(A.b) @ A.b[::-1]  # x -> x TAU exchanges the two simple roots: inverts the classes, fixes rho
key = lambda x: tuple(np.round(np.asarray(x) * 4096).astype(int).tolist())


def right_shift(phi):
    return np.concatenate([(x if x < 2 else -1) * RHO for x in (round(3 * (p % 1)) for p in phi)])


def start(L, glue):
    """Gamma + Z^3 (the h part) from orthonormal rows L and glue rows (left vector, right classes)."""
    rows = [np.r_[x, np.zeros(9)] for x in L]
    for i in range(3):
        for x in A.b:
            rows.append(np.r_[np.zeros(22 + 2 * i), x, np.zeros(7 - 2 * i)])
        rows.append(np.eye(31)[28 + i])
    rows += [np.concatenate([l, *[A.reps[c % 3] for c in cl], np.zeros(3)]) for l, cl in glue]
    b = lll(generate(np.array(rows)))
    check(b, SIG)
    return b


def torsion_vector(b, V):
    """c in Gamma with c.V = 1/3 mod 1 (adding it to the second generator changes the discrete torsion)."""
    x = np.round(3 * ((b * SIG) @ V)).astype(int) % 3
    i = np.nonzero(x)[0][0]
    return b[i] * (1 if x[i] == 1 else -1)


def m1(kappa=0, name="551D40AD725A"):
    import a2cubed_lattices as al

    m = next(m for m in json.loads((DATA / "a2cubed_wide.json").read_text())["models"] if m["key"] == name)
    lat = list(al.cases().values())[int(m["case"])]
    h, s = np.array(m["432 h"]) / 432, np.array(m["432 s"]) / 432
    b = start(lat.euclid(lat.L), [(lat.euclid(lat.R[i]), [int(i == j) for j in range(3)]) for i in range(3)])
    phi1, phi2 = (1 / 3, -1 / 3, 0), (1 / 3, 1 / 3, -2 / 3)
    V1 = np.concatenate([lat.euclid(s), right_shift(phi1), phi1])
    V2 = np.concatenate([lat.euclid(2 * h + lat.chi), right_shift(phi2), phi2]) + kappa * torsion_vector(b, V1)
    c = np.linalg.inv(lat.chol)
    S = np.zeros((31, 31))
    S[:22, :22] = c @ lat.nu @ lat.chol
    S[22:24, 22:24] = S[24:26, 24:26] = TAU
    S[26:, 26:] = np.eye(5)
    return twist(twist(b, SIG, V1, 3), SIG, V2, 3), S


def su37():
    import a2_11_second as sec

    orb = sec.base("Z6I-swap")
    h = np.array([s for s in sec.shifts(orb) if s[2]][0][3].tolist(), float)[0][:22]
    gl = np.array(orb.gl.tolist(), float)[:22, :22]
    ch = np.linalg.cholesky(gl)
    full = np.zeros((28, 28))
    full[:22, :22] = ch
    for i in range(3):
        full[22 + 2 * i:24 + 2 * i, 22 + 2 * i:24 + 2 * i] = A.b
    g = np.array(orb.ambient.tolist(), float) @ full
    b = lll(generate(np.vstack([np.hstack([g, np.zeros((28, 3))]), np.eye(31)[28:]])))
    check(b, SIG)
    amb = np.array((orb.ambient.inv() * orb.A * orb.ambient).tolist(), float)
    cube = np.linalg.matrix_power(amb, 3)
    S = np.zeros((31, 31))
    S[:22, :22] = np.linalg.inv(ch) @ cube[:22, :22] @ ch
    S[22:24, 22:24] = TAU
    S[24:26, 26:28] = S[26:28, 24:26] = TAU
    S[28, 28] = S[29, 30] = S[30, 29] = 1
    phi = (1 / 3, 1 / 3, -2 / 3)
    V = np.concatenate([2 * h @ ch, right_shift(phi), phi])
    return twist(b, SIG, V, 3), S


def fields(b, S):
    """Left-handed scalars (P, letters triple R sign fixed) and the permutation of them by S."""
    sp = spectrum(b, SIG, 22)
    w = words(sp, 22)
    P = np.vstack(list(w.values()))
    # right part of each: read back from the list of scalars
    lab = [t for t, p in w.items() for _ in p]
    look = {}
    for x in sp["sc"]:
        look.setdefault(key(x[:22]), []).append(x[22:])
    ref = {}
    ax = {}
    full = []
    for t, p in zip(lab, P, strict=True):
        full.append((t, p))
    from origin9_frozen import key as k9
    from origin9_gamma import classes
    from origin9_mixed import axes

    cl = classes(sp["sc"], 22)
    ax = axes(cl, 3)
    g0 = np.round(ax @ sp["ino"][0][22:] * 2 * np.sqrt(3)).astype(int)
    R = np.array([sum(g0[j] * ax[j] for j in t) / np.sqrt(3) for t in lab])
    X = np.hstack([P, R])
    index = {key(x): i for i, x in enumerate(X)}
    assert len(index) == len(X)
    del look, ref, k9, full
    image = np.array([index[key(y)] for y in X @ S])
    letters = [int(np.argmax(np.abs(ax @ (g0[j] * ax[j] @ S[22:, 22:])))) for j in range(9)]
    return sp, P, R, lab, image, letters


def triangles(P, lab):
    g, by, out = np.round(3 * P @ P.T).astype(int), {}, []
    for i, t in enumerate(lab):
        by.setdefault(t, []).append(i)
    for idx in by.values():
        for i, j in itertools.combinations(idx, 2):
            if g[i, j] == -3:
                out += [(i, j, k) for k in idx if k > j and g[i, k] == -3 and g[j, k] == -3]
    assert all(np.abs(P[list(c)].sum(0)).max() < 1e-5 for c in out)
    return out


def cycles(P, R):
    gp, gr = np.round(3 * P @ P.T).astype(int), np.round(3 * R @ R.T).astype(int)
    adj, out = (gp == -1) & (gr == 2), set()
    for i, j in np.argwhere(np.triu((gp == -4) & (gr == 2))):
        for k, l in itertools.combinations(np.nonzero(adj[i] & adj[j])[0], 2):
            if gp[k, l] == -4 and gr[k, l] == 2:
                out.add(tuple(sorted(map(int, (i, j, k, l)))))
    assert all(np.abs(P[list(c)].sum(0)).max() < 1e-5 for c in out)
    return sorted(out)


def verdict(rays, P, R, image):
    """Counter over rays: 'to itself (n fixed fields)', 'to a commuting ray', 'clash'; with the examples."""
    s, out = set(rays), {}
    for c in rays:
        d = tuple(sorted(int(image[i]) for i in c))
        assert d in s, "S does not permute the rays"
        if d == c:
            v = f"to itself, {sum(image[i] == i for i in c)} fixed fields"
        elif np.abs(P[list(c)] @ P[list(d)].T).max() < 1e-5 and np.abs(R[list(c)] @ R[list(d)].T).max() < 1e-5:
            v = "to a commuting ray"
        else:
            v = f"clash, {len(set(c) & set(d))} common fields"
        out.setdefault(v, []).append(c)
    return out


def main(name):
    todo = [(f"M1 torsion {k}", *m1(k)) for k in range(3)] if name == "M1" else [("SU37", *su37())]
    for lab_, b, S in todo:
        x = np.linalg.solve(b.T, (b @ S).T)
        assert np.abs(x - np.round(x)).max() < 1e-5 and np.abs(S @ S - np.eye(31)).max() < 1e-9, "S is no symmetry"
        sp, P, R, lab, image, letters = fields(b, S)
        print(lab_, "roots", len(sp["roots"]), "tachyons", len(sp["tach"]), "gravitini", len(sp["ino"]) // 2, "left-handed scalars", len(P), "classes", len(set(lab)), "fermions", len(sp["fe"]), flush=True)
        print("   letters under the exchange", letters, "fields fixed", int((image == np.arange(len(P))).sum()), flush=True)
        for nm, rays in (("triangles", triangles(P, lab)), ("cycles", cycles(P, R))):
            v = verdict(rays, P, R, image)
            print("  ", nm, len(rays), {k: len(c) for k, c in v.items()}, flush=True)
            for k, c in v.items():
                print("      ", k, "letter sets", Counter(tuple(sorted(set().union(*[lab[i] for i in x]))) for x in c).most_common(4))


if __name__ == "__main__":
    main(sys.argv[1])
    assert EPS
