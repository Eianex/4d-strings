# ruff: noqa: E501
r"""Task a2cubed-37: neutral fermions with charge under the kept Z3, L H_u N, and the orders of masses with heavy fields integrated out.

With H_u and H_d on, B + L mod 3 stays: the L (charge 2 = -1 of X, nu) and the singlets of charge 1 have the same B + L, the singlets N of charge 2 the opposite one.
Every mass term joins opposite charges, so at least (nu + n_1 - n_2) neutral fermions stay massless at every order.
Run: python FILE FIELDS.json CLASSES.json CLASS "SET NAME"|all [K]
"""

import json
import sys
import time

import a2cubed_37_check as ck
import numpy as np
from a2cubed_37_model import DATA, OPS, Model, Terms, memory
from scipy.optimize import linear_sum_assignment


def effective(least):
    """Orders of the singular values with all lighter mixings integrated out: differences of the least total order of r x r minors (generic coefficients)."""
    n, out, last = min(least.shape), [], 0
    a, b = least.shape
    for r in range(1, n + 1):
        c = np.zeros((a + b - r, a + b - r))
        c[:a, :b] = np.where(least > 90, 1e6, least)
        c[a:, b:] = 1e7
        i, j = linear_sum_assignment(c)
        t = c[i, j].sum()
        if t >= 1e6:
            return out + [None] * (n - len(out))
        out.append(int(t - last))
        last = t
    return out


def least_orders(m, t, legs, rows, chi, kmax, k0):
    out = np.full([len(r) for r in rows], 99)
    for x in np.ndindex(*out.shape):
        ids = [rows[a][i] for a, i in enumerate(x)]
        if sum(int(chi[k]) for k in ids) % 3:
            continue
        for k in range(k0, kmax + 1):
            if t.find(ids, k, legs, first=True):
                out[x] = k
                break
    return out


def main(path, classes, number, name, kmax=6):
    t0, kmax = time.time(), int(kmax)
    m = Model(path)
    chi = np.array(json.loads(open(classes, encoding="utf8").read())["classes"][int(number)]["chi"])
    if name == "all":
        vevs = [k for k in m.by["1"] if chi[k] == 0 and m.q[k].any()]
    else:
        vevs = ck.find_vevs(m, json.loads((DATA / "a2cubed_37_sets.json").read_text(encoding="utf8"))["sets"][name])
    if any(chi[k] for k in vevs):
        for s in range(len(m.hid)):  # the class is given up to Weyl reflections of the hidden SU(2)s
            import a2cubed_37_classes as cl

            z = cl.reflect(m, chi, s)
            if not any(z[k] for k in vevs):
                chi = z
                break
    assert not any(chi[k] for k in vevs), "the set breaks this symmetry"
    t = Terms(m, vevs, (kmax + 1) // 2)
    print("==", path, "class", number, name, len(vevs), "vevs, terms up to", kmax, f"[{memory()} MB]")
    for o in ("Qb Q", "ub u", "db d", "eb e", "H L"):
        (a, wa), (b, wb) = OPS[o]
        if m.by.get(a) and m.by.get(b):
            le = least_orders(m, t, [wa, wb], [m.by[a], m.by[b]], chi, kmax, 1)
            print(f"  {o}: orders with the rest integrated out", effective(le), f"[{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
            if o == "H L":
                i, j = [x for x, k in enumerate(m.by["H"]) if chi[k] == 2], [x for x, k in enumerate(m.by["L"]) if chi[k] == 1]
                print("    H_u - H_d block (charges 2, 1):", len(i), "x", len(j), effective(le[np.ix_(i, j)]), "| lepton block (H charge 1, L charge 2):", effective(le[np.ix_([x for x, k in enumerate(m.by["H"]) if chi[k] == 1], [x for x, k in enumerate(m.by["L"]) if chi[k] == 2])]) if any(chi[k] == 1 for k in m.by["H"]) else "no H", "| H charge 0:", effective(le[np.ix_([x for x, k in enumerate(m.by["H"]) if chi[k] == 0], [x for x, k in enumerate(m.by["L"]) if chi[k] == 0])]))
    n1, n2 = ([k for k in m.by["1"] if chi[k] == c] for c in (1, 2))
    le = least_orders(m, t, None, [n1, n2], chi, kmax, 1)
    ef = effective(le)
    print("  singlets of charge 1:", len(n1), "of charge 2:", len(n2), "| masses, orders", ef, "| N without mass", ef.count(None) + max(0, len(n2) - len(n1)), "| least number of massless neutral fermions at every order, 3 nu included:", 3 + len(n1) - len(n2), f"[{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    hs = [k for k in m.by["H"] if chi[k] == 2]
    ls = [k for k in m.by["L"] if chi[k] == 2]
    # L (highest weak weight) H (lowest) N
    ln = np.full((len(ls), len(hs), len(n2)), 99)
    for i, h in enumerate(hs):
        ln[:, i] = least_orders(m, t, [(0, 0, 0), (0, 0, 1), (0, 0, 0)], [ls, [h], n2], chi, min(4, kmax), 0)[:, 0]
    print("  L H N entries up to 4 vevs:", {k: int((ln == k).sum()) for k in range(5)}, "| by H", {h: [int((ln[:, i] == k).sum()) for k in range(5)] for i, h in enumerate(hs)}, f"[{memory()} MB, {time.time() - t0:.0f} s]", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
