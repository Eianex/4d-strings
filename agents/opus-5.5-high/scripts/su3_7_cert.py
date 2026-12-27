# ruff: noqa: E501
"""Certificate of a vacuum of the SU(3)^7 model that is exact to every degree of W (task su3-7-vacuum, question P1).

1. F = 0: for the support S, W and every F component of the 64 neutral scalars has an exact certificate of su3_7_exact.py (no coefficient enters).
2. D = 0: a point of S with small integers as entries is moved by exp(H), H hermitian in su(3) of Y2, X1, X2, X3 (complexified gauge group: F stays 0), by Newton on the
   convex function |exp(H) z|^2; 60 digits; D of all 48 generators that act.
3. Group: rank of the 48 generators on the point, eigenvalues of the matrix <T_a z, T_b z> with 60 digits.
4. Flat directions: dimension of the F-flat set found (gauge orbits of S) modulo the complexified group.
Run: python FILE OUT.json SUPPORT(comma separated) [SEED]
"""

import json
import sys
import time

import mpmath as mp
import numpy as np
import su3_7_exact as ex
import su3_7_supports as ss
import su3_7_w as sw

mp.mp.dps = 60
FAC = ["Y1", "Y2", "Y3", "X1", "X2", "X3"]


def gellmann():
    out = []
    for i in range(3):
        for j in range(i + 1, 3):
            a, b = np.zeros((3, 3), complex), np.zeros((3, 3), complex)
            a[i, j] = a[j, i] = 0.5
            b[i, j], b[j, i] = -0.5j, 0.5j
            out += [a, b]
    return out + [np.diag([0.5, -0.5, 0]).astype(complex), None]


def tomp(x):
    return np.vectorize(lambda t: mp.mpc(t.real, t.imag), otypes=[object])(np.asarray(x, complex))


GM = gellmann()
GM[7] = np.diag([1, 1, -2]) / (2 * 3**0.5) + 0j
GMP = [tomp(g) for g in GM[:7]] + [np.array([[mp.mpf(0)] * 3 for _ in range(3)], object)]
for _i, _c in enumerate((1, 1, -2)):
    GMP[7][_i, _i] = mp.mpc(_c) / (2 * mp.sqrt(3))


def tensors(z, exact):
    """{block: tensor} from the 64 neutral scalars."""
    names, comps, _ = sw.neutral_components()
    out = {}
    for nm, ent in comps.items():
        k = len(sw.axes(nm))
        t = np.full((3,) * k, mp.mpc(0), dtype=object) if exact else np.zeros((3,) * k, complex)
        for ix, var, c in ent:
            c = mp.sign(c) * mp.sqrt(mp.mpf(round(c * c * 6)) / 6) if exact else c
            t[ix] += c * z[var]
        out[nm] = t
    return out


def act(t, nm, f, m):
    """Matrix m of the factor f acting on the tensor of a block as in the Lie algebra (adjoint: commutator)."""
    out = 0
    for a, (g, s) in enumerate(sw.axes(nm)):
        if g == f:
            x = np.moveaxis(np.tensordot(m if s > 0 else -m.T, t, (1, a)), 0, a)
            out = out + x
    return out


def move(ts, hs, expm):
    out = {}
    for nm, t in ts.items():
        for a, (g, s) in enumerate(sw.axes(nm)):
            if g in hs:
                t = np.moveaxis(np.tensordot(expm(hs[g]) if s > 0 else expm(-hs[g]).T, t, (1, a)), 0, a)
        out[nm] = t
    return out


def orbit(ts, facs, gm):
    """List of (factor, a, flattened T_a z)."""
    out = []
    zero = {nm: 0 * t for nm, t in ts.items()}
    for f in facs:
        for a, g in enumerate(gm):
            v = [np.ravel(act(t, nm, f, g) if any(x == f for x, _ in sw.axes(nm)) else zero[nm]) for nm, t in ts.items()]
            out.append((f, a, np.concatenate(v)))
    return out


def flow(ts):
    """Newton for the moment map with the factors Y2, X1, X2, X3; matrix inverted in double precision, everything else with 60 digits.  Largest component set to 0.3."""
    facs = [1, 3, 4, 5]
    conj = np.vectorize(mp.conj, otypes=[object])

    def expm(h):
        e = mp.expm(mp.matrix(h.tolist()))
        return np.array([[e[i, j] for j in range(3)] for i in range(3)], object)

    for _ in range(400):
        o = orbit(ts, facs, GMP)
        flat = np.concatenate([t.ravel() for t in ts.values()])
        cf = conj(flat)
        d = [mp.re(cf @ v) for _, _, v in o]
        r = max(abs(x) for x in d)
        if r < mp.mpf(10) ** -52:
            break
        v = np.array([np.asarray(x, complex) for _, _, x in o])
        g = 2 * np.real(v.conj() @ v.T)
        c = np.linalg.pinv(g, 1e-11) @ np.array([float(x / r) for x in d])
        top = float(np.abs(c).max() * float(r))
        s = min(1.0, 0.7 / top)
        c = [mp.mpf(float(x)) * r * s for x in c]
        ts = move(ts, {f: -sum(c[8 * k + a] * GMP[a] for a in range(8)) for k, f in enumerate(facs)}, expm)
    top = max(abs(x) for t in ts.values() for x in t.ravel())
    k = mp.mpf(3) / 10 / top
    return {nm: np.vectorize(lambda x: x * k, otypes=[object])(t) for nm, t in ts.items()}, r


def main(out, on, seed=0):
    t0 = time.time()
    w = ss.Weights()
    rows = np.round(w.m.T).astype(int)
    proof = {"W": ex.prove(rows, on, [])}
    names = sw.neutral_components()[0]
    for x in range(64):
        if x not in on:
            proof[f"{w.tag[x]}#{x}"] = ex.prove(rows, on, [x])
    kinds = {k: sum(v[0] == k for v in proof.values()) for k in ("sym", "cone", "tree", "mixed", "open", None)}
    print("F = 0 certificates (W and", len(proof) - 1, "components outside S):", kinds, f"[{time.time() - t0:.0f} s]", flush=True)
    assert kinds["sym"] + kinds["cone"] + kinds["tree"] == len(proof)
    # the same fields in the order of su3_7_w
    tor = sw.neutral_components()[2]
    here = {}
    for i in range(64):
        here[i] = next(j for j in range(64) if j not in here.values() and names[j] == w.tag[i] and tuple(map(int, tor[j])) == tuple(map(int, w.q[i])))
    rng = np.random.default_rng(seed)
    z0 = np.zeros(64, complex)
    at = [here[i] for i in on]
    z0[at] = rng.integers(1, 6, len(on)) * rng.choice([1, -1, 1j, -1j], len(on))
    ts, r = flow(tensors(z0, True))
    d = [mp.re(np.vectorize(mp.conj, otypes=[object])(np.concatenate([t.ravel() for t in ts.values()])) @ v) for _, _, v in orbit(ts, range(6), GMP)]
    v_d = sum(x * x for x in d) / 2
    print("60 digits: max D of 48 generators", mp.nstr(max(abs(x) for x in d), 3), " V_D (g = 1)", mp.nstr(v_d, 3), f"[{time.time() - t0:.0f} s]", flush=True)
    o = orbit(ts, range(6), GMP)
    cj = [np.vectorize(mp.conj, otypes=[object])(v) for _, _, v in o]
    g = mp.matrix(48, 48)
    for a in range(48):
        for b in range(a, 48):
            g[a, b] = g[b, a] = mp.re(cj[a] @ o[b][2])
    e = sorted(mp.eigsy(g, eigvals_only=True))
    dim = sum(x < mp.mpf(10) ** -40 for x in e)
    print("unbroken generators:", dim, " largest zero", mp.nstr(e[dim - 1], 3), " smallest non-zero", mp.nstr(e[dim], 5), f"[{time.time() - t0:.0f} s]", flush=True)
    # flat directions
    full = lambda t: np.concatenate([np.asarray(x, complex).ravel() for x in t.values()])  # noqa: E731
    zc = tensors(z0, False)
    dirs = []
    for i in at:
        e1 = np.zeros(64, complex)
        e1[i] = 1
        dirs.append(full(tensors(e1, False)))
    orb = [v for _, _, v in orbit(zc, range(6), GM)]
    a = np.linalg.matrix_rank(np.array(dirs + orb), 1e-9)
    b = np.linalg.matrix_rank(np.array(orb), 1e-9)
    print("complex flat directions of this branch:", a - b, "(set of dimension", a, "orbit", b, ")")
    val = {}
    for nm, t in ts.items():
        val[nm] = [[list(ix), mp.nstr(mp.re(x), 45), mp.nstr(mp.im(x), 45)] for ix, x in np.ndenumerate(t) if abs(x) > mp.mpf(10) ** -45]
    with open(out, "w") as h:
        json.dump({"what": "vacuum exact to every degree of W; F = 0 by the listed certificates (y: rational Farkas vector on the 19 rules of su3_7_exact.TARGET), D = 0 with 60 digits", "support": list(map(int, on)), "names": [w.tag[i] for i in on], "charges under the torus of Y2, X1, X2 and X3": [list(map(int, w.q[i])) for i in on],
                   "certificates": {k: list(v) for k, v in proof.items()}, "start (integers)": [[int(x.real), int(x.imag)] for x in z0[at]], "V_D": mp.nstr(v_d, 5), "unbroken generators of 48": dim,
                   "smallest non-zero eigenvalue": mp.nstr(e[dim], 10), "complex flat directions": int(a - b), "point": val}, h)


if __name__ == "__main__":
    main(sys.argv[1], [int(x) for x in sys.argv[2].split(",")], int(sys.argv[3]) if len(sys.argv) > 3 else 0)
