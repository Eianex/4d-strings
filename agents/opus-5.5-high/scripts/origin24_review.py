# ruff: noqa: B007, E501, E741
r"""Review of origin-23: (1) the falling three-family string with another mesh; (2) the tree-level cubic of D = 6 counted by hand against the coefficient fitted to the integrand  (task origin-24).

(2): a scalar w of the sector h has a cubic coupling with every pair (w1 in g, w2 in gh) with w + w1 + w2 = 0; the pole of the two-point function is proportional to their number.
Run: python FILE three | python FILE cubic
"""
import sys

import numpy as np
import origin23_torus as T23

TOL = 1e-6


def three():
    from origin23_points import build, strings
    r = next(r for r in strings() if 3 in r["families"].get("SU(5)", []))
    M = build(r)
    old = T23.Integrator()
    n0, tab = T23.nodes, T23.table
    T23.TOPY = 3.3
    T23.nodes = lambda: n0(18, 16, 17)
    T23.table = lambda t: tab(t, 152, .47)
    new = T23.Integrator("/tmp/origin-24/tables_fine.npz")
    T = T23.Torus(M)
    res = {}
    for a, w, k0 in T23.scalar_list(M):
        y = []
        for v, n in zip(T.vec, T.norm, strict=True):
            m = v @ w if len(v) else np.zeros(0)
            y += [round((m * m)[n == z].sum(), 2) for z in range(T.top + 1)]
        res.setdefault((a, tuple(np.round(np.abs(k0), 3)), hash(tuple(y))), (w, k0))
    rows = []
    for (a, _, _), (w, k0) in res.items():
        ks = T23.pieces(k0, T23.pairs(M))
        T23.TOPY = 3.6
        x = np.mean(old.mass(T, w, ks)[0])
        T23.TOPY = 3.3
        z = np.mean(new.mass(T, w, ks)[0])
        rows.append((z, x))
    rows.sort()
    print("different scalars", len(rows), "| new mesh, old mesh:", [tuple(np.round(q, 3)) for q in rows[:4] + rows[-2:]])
    d = np.array([abs(a - b) for a, b in rows])
    print("largest difference", d.max().round(3), "| relative, lowest scalar", abs(rows[0][0] / rows[0][1] - 1))


def cubic(count=6):
    from origin23_six import strings
    I, out = T23.Integrator(), []
    for i, (name, *_, M) in enumerate(strings()):
        if i > 25 or count == 0:
            break
        S = T23.scalar_list(M)
        W = {a: np.array([w for b, w, _ in S if b == a]) for a in ((0, 1), (1, 0), (1, 1))}
        T, seen, got = T23.Torus(M), set(), False
        for w, k0 in [(w, k0) for a, w, k0 in S if a == (0, 1)]:
            n = [int((np.abs(W[a] @ w + 1) < 1e-4).sum()) if len(W[a]) else 0 for a in ((1, 0), (1, 1))]   # states: (left vector, right vector)
            if tuple(n) in seen or len(seen) > 3:
                continue
            seen.add(tuple(n))
            r = I.mass(T, w, T23.pieces(k0, T23.pairs(M)))
            A = np.mean(r[5])
            if n[0]:
                got = True
                out.append((n[0], A))
            print(i, name, "partners in g and gh with charge -1:", n, "fitted coefficient", round(A, 2), "ratio", round(A / n[0], 4) if n[0] else None, "mass", round(np.mean(r[0]), 2), flush=True)
        count -= got
    r = np.array([a / n for n, a in out])
    print("ratio: mean", r.mean(), "in units of 16 pi^2", r.mean() / 16 / np.pi**2, "pairs with a different number of states", sum(n == 0 for n, _ in out), "spread", np.ptp(r) / r.mean())


if __name__ == "__main__":
    {"three": three, "cubic": cubic}[sys.argv[1]]()
