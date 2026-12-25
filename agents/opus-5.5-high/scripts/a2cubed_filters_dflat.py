# ruff: noqa: E501
"""D = 0 with every hidden generator, for a character where one component per multiplet is not enough (task a2cubed-filters).

Hidden multiplets here are products of small representations (every weight once): the step operators of the simple roots have entries 1,
the others are commutators. Least squares for all D terms from random complex starts; then the rank of T^a v (all broken?).
Certificate looked for as well: hidden SU(n) whose invariant fields are all of one orientation, so that no invariant exists.
Run: python FILE ROW STARTS
"""

import sys

import a2cubed_filters as fl
import a2cubed_proton_sym as ps
import numpy as np
from scipy.optimize import least_squares


def operators(g, f, on):
    """(positive hidden roots, step operators on the components `on`)."""
    a, b, w = f.sm
    hid = [r for r in f.roots if all(abs(float(f.lat.ip(r, x))) < 1e-9 for x in (a, b, w)) and abs(float(f.lat.ip(r / fl.rf.en.U, f.y))) < 1e-9]
    comps = [g.comp[g.s[i]] for i in on]
    hi = [np.array(f.mult[i]["high"][h]) for i, h in comps]
    v = np.random.default_rng(5).normal(size=len(hid[0])) if hid else None
    pos = [r for r in hid if r @ v > 0]
    key = {tuple(r): r for r in pos}
    simple = [r for r in pos if not any(tuple(r - s) in key for s in pos)]
    n = len(on)
    ops = {}
    for r in simple:
        ops[tuple(r)] = np.array([[float(comps[i][0] == comps[j][0] and np.array_equal(hi[i], hi[j] + r)) for j in range(n)] for i in range(n)])
    while len(ops) < len(pos):
        for r in pos:
            for s in simple:
                k = tuple(r - s)
                if tuple(r) not in ops and k in ops:
                    x, y = ops[tuple(s)], ops[k]
                    ops[tuple(r)] = x @ y - y @ x
    return pos, [ops[tuple(r)] for r in pos], comps


def main(row, starts):
    for _, f, _, rec in fl.known([int(row)]):
        g = ps.Group(f)
        for n, chi, gr in rec["kept"]:
            if gr not in "AB":
                continue
            on = g.even([(np.array(chi, dtype=object), n)])
            pos, ops, comps = operators(g, f, on)
            a, m = g.A[:, on], len(on)
            tb = sum(bool(o.any()) for o in ops)
            print("character", chi, "fields", m, "hidden positive roots", len(pos), "that act on them", tb)
            for o in ops:
                if o.any():
                    print("   root joins", [(comps[i], comps[j]) for i, j in np.argwhere(o != 0)])
            ops = [o for o in ops if o.any()]

            fi = g.b / np.abs(g.b).max()

            def res(z, a=a, m=m, ops=ops, b=fi):
                v = z[:m] + 1j * z[m:2 * m]
                off = [v.conj() @ o @ v for o in ops]
                return np.r_[a @ abs(v) ** 2 - b, np.real(off), np.imag(off)]

            rng = np.random.default_rng(0)
            hist = []
            for _ in range(int(starts)):
                s = least_squares(res, rng.normal(size=2 * m), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=3000)
                v = s.x[:m] + 1j * s.x[m:2 * m]
                t = np.array([*(a * v), *(o @ v for o in ops), *(o.T @ v for o in ops)])
                sv = np.linalg.svd(np.r_[np.c_[t.real, t.imag]], compute_uv=False)
                big = int((sv > 1e-3).sum())
                hist.append((float(np.sqrt(2 * s.cost)), round(float(np.abs(v).max()), 2), big, len(t)))
            hist.sort()
            print("   best residuals (|D| with the Fayet-Iliopoulos vector of size 1, largest vev, broken directions, of)", [(f"{h[0]:.1e}", *h[1:]) for h in hist[:6]], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
