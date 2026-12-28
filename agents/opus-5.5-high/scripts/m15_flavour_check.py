# ruff: noqa: E501, E741
r"""The sizes of m15_flavour.py against matrices with numbers of order one (task m15-flavour): is the largest minor the size of the product of singular values?

At a point l every listed product gets a coefficient between 1/2 and 2 and a phase; light states as null vectors, Yukawas, mixings, exchange of the d pairs and seesaw with 60 digits.  Not a solution of F: only the arithmetic of sizes.
Run: python FILE TERMS.pkl POINT.pkl DRAWS        POINT: pickle whose item 1 is l
"""

import pickle
import sys

import m15_flavour as mf
import m15_window as mw
import mpmath as mp
import numpy as np


def svd(a):
    """Singular values (largest first) and vectors with 60 digits, as arrays of double precision."""
    A = mp.matrix(a.tolist())
    n, m = a.shape
    e, q = mp.eighe(A * A.transpose_conj())                                    # rising
    e2, q2 = mp.eighe(A.transpose_conj() * A)
    c = lambda z: np.array([[complex(z[i, j]) for j in range(z.cols)] for i in range(z.rows)])[:, ::-1]  # noqa: E731
    s = np.array([float(mp.sqrt(max(x, 0))) for x in list(e)[::-1]])[: min(n, m)]
    return c(q), s, c(q2)


def draw(d, l, seed):
    """{quantity: value} for one draw."""
    rng = np.random.default_rng(seed)
    ent = {}
    for t, e in d.e.items():
        if t[0] != "F":
            v = np.exp(e @ l + d.c[t]) * rng.uniform(0.5, 2, len(e)) * np.exp(2j * np.pi * rng.random(len(e)))
            ent[t] = v.sum() if len(e) else 0j
    M = {b: np.array([[ent["mass", b, i, j] for j in range(len(c))] for i in range(len(r))]) for b, (_, r, c) in mw.BLOCKS.items()}
    null = lambda a, n: svd(a.T if False else a)[0][:, -n:].conj()  # noqa: E731
    hu, hd = null(M["Hu"].T, 1)[:, 0], null(M["Hd"], 1)[:, 0]
    dl, ll, el = null(M["d71"], 3), null(M["L46"], 3), null(M["e"], 4)
    ten = lambda kind, kinds, sh: np.array([[[ent.get((kind, *kinds, i, j, k), 0j) for k in range(sh[2])] for j in range(sh[1])] for i in range(sh[0])])  # noqa: E731
    vu, su, wu = svd(ten("Y", ("Q", "u", "Hu"), (3, 3, 3)) @ hu)
    vd, sd, wd = svd((ten("Y", ("Q", "d", "Hd"), (3, 4, 2)) @ hd) @ dl)
    vl, sl, wl = svd(np.einsum("ijk,ia,jb,k->ab", ten("Y", ("L", "e", "Hd"), (4, 7, 2)), ll, el, hd))
    o = {"up": su * mw.GST, "down": sd * mw.GST, "lepton": sl[:3] * mw.GST}
    ckm = abs(vu.conj().T @ vd)
    o["CKM: cb, ub, td"], o["CKM: us"] = [ckm[1, 0], ckm[2, 0], ckm[0, 2]], ckm[2, 1]  # largest first
    # Y = v s w^+  : left fields q = v^*, right fields w
    qu, qd, ur, dr, le, er = vu.conj(), vd.conj(), wu, dl @ wd, ll @ vl.conj(), el @ wl
    inv = lambda a: np.array([[complex(x) for x in r] for r in (mp.inverse(mp.matrix(a.tolist()))).tolist()])  # noqa: E731
    it, ib = inv(M["T"]), inv(M["Tb"]).T
    ql, ud = ten("T", ("T", "Q", "L"), (3, 3, 4)), ten("T", ("T", "u", "d"), (3, 3, 4))
    qq, ue = ten("T", ("Tb", "Q", "Q"), (2, 3, 3)), ten("T", ("Tb", "u", "e"), (2, 3, 7))
    qq = qq + qq.transpose(0, 2, 1)
    ga = lambda t, a, b: np.einsum("dij,i,j->d", t, a, b)  # noqa: E731
    am = lambda g, x, y: abs((g @ x) @ (g @ y).conj())  # noqa: E731
    f = 2                                                                    # first family = last column
    a = {"T: p to nu K": max(np.sqrt(sum(am(it, ga(ql, qd[:, p], le[:, k]), ga(ud, ur[:, f], dr[:, q])) ** 2 for k in range(3))) for p, q in ((f, 1), (1, f))),
         "T: p to e pi0": am(it, ga(ql, qu[:, f], le[:, f]), ga(ud, ur[:, f], dr[:, f])), "Tb: p to e pi0": am(ib, ga(qq, qu[:, f], qd[:, f]), ga(ue, ur[:, f], er[:, f]))}
    o["proton: amplitude / limit"] = {k: v / mf.AMP[k] / mw.MS**2 for k, v in a.items()}
    k = len(d.N)
    N = np.array([[ent["NN", min(i, j), max(i, j)] for j in range(k)] for i in range(k)])
    Y = ll.T @ np.array([[sum(ent["LNH", i, j, h] * hu[h] for h in range(3)) for j in range(k)] for i in range(4)])
    S = mp.matrix(Y.tolist()) * mp.lu_solve(mp.matrix(N.tolist()), mp.matrix(Y.T.tolist())) if False else mp.matrix(Y.tolist()) * mp.inverse(mp.matrix(N.tolist())) * mp.matrix(Y.T.tolist())
    s = svd(np.array([[complex(x) for x in r] for r in S.tolist()]))[1]
    o["neutrinos, eV"] = s * mw.GST * mf.VU**2 / mw.MS * 1e9
    o["heavy pairs, log"] = {b: np.round(np.log(svd(m)[1][: min(m.shape)] * mw.GST), 1).tolist() for b, m in M.items()}
    return o


def main(terms, point, draws):
    d, l = mf.Data(terms), pickle.load(open(point, "rb"))[1]
    t = mf.Program(d, l, mf.ALL).out
    rows = []
    with mp.workdps(60):
        rows = [draw(d, l, s) for s in range(int(draws))]
    med = lambda k: np.exp(np.median([np.log(np.maximum(np.atleast_1d(r[k]), 1e-300)) for r in rows], 0))  # noqa: E731
    out = {}
    for k in ("up", "down", "lepton", "CKM: cb, ub, td", "CKM: us"):
        out[k] = np.atleast_1d(t[k]), med(k)
    for k in mf.AMP:
        out[k] = np.atleast_1d(t["proton: amplitude / limit"][k]), np.exp(np.median([np.log(r["proton: amplitude / limit"][k]) for r in rows], keepdims=True))
    out["neutrinos, eV"] = np.atleast_1d(t["neutrino, eV"]), med("neutrinos, eV")
    for k, (a, b) in out.items():
        print(f"{k:22s} sizes", [f"{x:.1e}" for x in a], " drawn, median", [f"{x:.1e}" for x in b])
    print(rows[0]["heavy pairs, log"])
    return out


if __name__ == "__main__":
    main(*sys.argv[1:])
