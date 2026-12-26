# ruff: noqa: E501
"""Set 2 with another Higgs chosen by hand: one doublet pair of the class H_u {C, D2, P3} made massless (det of its 3 x 3 mass matrix = 0) on the flat directions.

Same W as su3_7_nine_point.py (one example of the unknown coefficients, degree 13).  Prints for several sizes of the vevs the top matrix on the light fields.
A set of flat directions remains (two complex), so the largest top over a few starts is an example, not a bound.
Run: python FILE [STARTS]
"""

import sys

import numpy as np
import su3_7_lattice as la
import su3_7_nine as nn
import su3_7_nine_point as pt
import su3_7_nine_read as nr
import su3_7_nine_w as nw
import su3_7_pairs as sp
from scipy.optimize import least_squares


def main(starts=12):
    n = 2
    e = pt.Eqs(n, 13)
    w = nw.build(n, 13)
    s, p, wt = la.Search(), sp.Pairs(), nn.ss.Weights()
    b, _ = s.violations(np.array(w["on"]))
    inside = lambda v: la.coords(b, v) is not None  # noqa: E731
    ld, hu = w["charged"]["L"]
    rows = np.asarray(w["rows"]).astype(int)
    first = next(h for h in hu if w["names"][h] == "P3")
    cl = [h for h in hu if inside(rows[h] - rows[first])]
    ls = [x for x in ld if inside(s.t - rows[first] - rows[x])]
    print("class of H_u", [w["names"][x] for x in cl], "against L", [w["names"][x] for x in ls])
    pos = {x: i for i, x in enumerate(w["on"])}

    def tab(a, c):
        out = []
        for m, v in w["poly"].items():
            o = [x for x in m if x >= 64]
            if len(o) == 2 and ((o[0] in a and o[1] in c) or (o[1] in a and o[0] in c)):
                x, y = (o if o[0] in a else o[::-1])
                out.append((a.index(x), c.index(y), [pos[k] for k in m if k < 64], v))
        return out

    small = tab(ls, cl)
    allm = {k: tab(w["charged"][k][0], w["charged"][k][1]) for k in "QuL"}
    yuk = []
    q, u = w["charged"]["Q"][0], w["charged"]["u"][0]
    for m, v in w["poly"].items():
        o = [x for x in m if x >= 64]
        if len(o) == 3:
            yuk.append((q.index(next(x for x in o if x in q)), u.index(next(x for x in o if x in u)), hu.index(next(x for x in o if x in hu)), [pos[k] for k in m if k < 64], v))

    def mat(t, shape, z):
        m = np.zeros(shape, complex)
        for *i, k, v in t:
            m[tuple(i)] += v * np.prod(z[k])
        return m

    gen = wt.md.gen.reshape(-1, wt.md.dim, wt.md.dim)
    eh = nr.vectors(wt, p.by[sp.anti(sp.KEYS["L"])])
    k = len(e.on)
    rng = np.random.default_rng(1)
    for size in (0.3, 0.5, 0.7):
        sc = {x: size ** min(len(m) for m, _ in r) for x, r in e.f.items()}

        def res(x, size=size, sc=sc):
            z = (x[:k] + 1j * x[k:]) * size
            f, d = e(z)
            f = [a / sc[c] for a, c in zip(f, e.f, strict=True)]
            m = mat(small, (3, 3), z)
            f.append(np.linalg.det(m) / max(1e-300, np.prod([np.linalg.norm(m[i]) for i in range(3)])))
            f, d = np.array(f), np.array(d) / size**2
            return np.concatenate([f.real, f.imag, d.real, d.imag, [np.vdot(z, z).real / size**2 - k / 2]])

        got = []
        for _ in range(starts):
            r = least_squares(res, rng.normal(size=2 * k) * 0.7, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
            if np.linalg.norm(r.fun) > 1e-10:
                continue
            z = (r.x[:k] + 1j * r.x[k:]) * size
            ml = mat(allm["L"], (25, 22), z)
            _, sv, vh = np.linalg.svd(ml)
            nl = vh[-5:].conj().T  # 3 protected + 1 Goldstone + 1 tuned
            phi = sum(z[pos[i]] * wt.vec[i] for i in w["on"])
            g = (eh.conj().T @ (gen @ phi).T)
            uq, sg, _ = np.linalg.svd(g, full_matrices=False)
            c = uq[:, sg > 1e-8].conj().T @ nl
            nl = nl @ np.linalg.svd(c)[2].conj().T[:, 1:]
            nq, nu = (np.linalg.svd(mat(allm[t], (4, 1), z).T)[2][1:].conj().T for t in "Qu")
            y = np.einsum("abc,ai,bj,ck->ijk", mat(yuk, (4, 4, 22), z), nq, nu, nl)
            # only the tuned doublet couples: principal direction in k
            _, _, d = np.linalg.svd(y.reshape(9, -1))
            t = np.linalg.svd(y @ d[0].conj())[1]
            got.append((float(t[0]), t.tolist(), float(np.abs(z).min()), float(np.abs(z).max()), sv[-7:].tolist()))
        got.sort(reverse=True)
        print("size", size, "| points", len(got), "of", starts, "| top values", [f"{x[0]:.1e}" for x in got])
        if got:
            print("    best: top, charm, up", [f"{x:.1e}" for x in got[0][1]], "| vevs from", round(got[0][2], 3), "to", round(got[0][3], 3), "| lowest seven doublet masses", [f"{x:.0e}" for x in got[0][4]], flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 12)
