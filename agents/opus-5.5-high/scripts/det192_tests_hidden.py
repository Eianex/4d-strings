"""Hidden factors that can stay unbroken: D = 0 with fields neutral under the factor, and b.

For each factor that commutes with both halves and with Y: one D-flat point made of singlets of
SU(3) x SU(2) x U(1)_Y x factor, unbroken dimension, and b = 3 C2 - sum T with all matter, with
what is
left after the eaten fields and the masses of order <= NMAX at that point (random invariant
coefficients), and with the least that chirality allows.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;(index_audit_*.py) python FILE H_DIR LIST NMAX ROW
...
"""

import sys

import det192_tests_orders as od
import det192_tests_rules as ru
import det192_tests_scan as sc
import det192_tests_vacuum as va
import numpy as np


def neutral(f, vac, comp):
    """Singlets of the Standard Model killed by all the roots `comp`."""
    a = vac.singlets()
    m = sum((g := f.e[i] @ a).conj().T @ g for i in comp)
    s, u = np.linalg.eigh(m)
    return a @ u[:, s < 1e-8]


def main(d, path, nmax, todo):
    right, rows = ru.Right(), list(sc.rows22(path))
    for i in map(int, todo):
        f = sc.from_audit(right, d, rows[i])
        base = va.Vacuum(f, v=np.zeros(len(f.p), complex) + 1e-30)
        inv = ru.invariants(f, ru.monomials3(f)[0])
        for rank, n, c2, b, low, comp in sc.hidden(f, base):
            z = neutral(f, base, comp)
            v = base.solve(0, z, tries=6)
            print(i, f.name, f"factor rank {rank}, roots {n}, 3 C2 {c2}, b all {b},"
                  f" b chiral {low:g},"
                  f" neutral singlets {z.shape[1]}", end=" | ")
            if v is None:
                print("no D-flat point found, residue", f"{base.residue:.2f}", flush=True)
                continue
            vac = va.Vacuum(f, v=v)
            o, rng = od.Orders(f, vac), np.random.default_rng(0)
            o.known = dict(va.terms3(inv, 0))
            w = np.round(f.p @ f.roots[comp[0]]).astype(int)
            plus, minus = np.flatnonzero(w == 1), np.flatnonzero(w == -1)
            heads = [(a, c) for a in plus.tolist() for c in minus.tolist()
                     if (vac.lab[a] == -vac.lab[c]).all()]
            left = []
            for m in range(3, nmax + 1):
                if m > 3:
                    o.terms(heads, m - 2, rng)
                w2 = va.second(f, o.known.items(), v * va.UNIT).toarray()
                e = [np.linalg.svd(vac.x[q], full_matrices=True) for q in (plus, minus)]
                k = [int((s > 1e-5 * np.abs(v).max()).sum()) for _, s, _ in e]
                a, c = (u[:, j:].conj() for (u, _, _), j in zip(e, k, strict=True))
                r = va.rank(a.T.conj().conj() @ w2[np.ix_(plus, minus)] @ c)[0]
                left.append(c2 - (len(plus) - k[0] - r) / 2 - 2 * (np.abs(w) == 2).sum() / 2)
            print("unbroken", vac.unbroken, f"(12 + {n + rank} wanted) |",
                  "b after masses of order 3..",
                  left, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4:])
