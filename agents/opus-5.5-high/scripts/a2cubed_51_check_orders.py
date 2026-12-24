# ruff: noqa: E501
"""Content 51: orders in the 39 vevs of pair masses, Yukawas and mu; light Higgs; ranks with random coefficients.

Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE KMAX_MASS KMAX_YUKAWA [set number]
"""

import json
import sys
import time

import a2cubed_51_check_rules as ru
import numpy as np


def tables(c, f, op, kmax, pairs=None):
    """{k: list of (row, column, term)} for a two-leg operator, every term of each order."""
    a, b = ru.legs(c, op)
    out = {}
    for k in range(1, kmax + 1):
        out[k] = [(i, j, t) for i, (_, x) in enumerate(a) for j, (_, y) in enumerate(b)
                  for t in f.terms((x, y), k, first=k > 5)]
        print(op, len(a), "x", len(b), "order", k, "terms", len(out[k]), flush=True)
    return [k for k, _ in a], [k for k, _ in b], out


def rank(m):
    s = np.linalg.svd(m, compute_uv=False)
    return int((s > 1e-9 * max(s[0], 1e-30)).sum()) if s.size else 0


def matrices(shape, out, rng, v, sym=False):
    """Sum of random coefficient x vevs, cumulated by order."""
    m, cum = np.zeros(shape), []
    for k in sorted(out):
        for i, j, t in out[k]:
            z = rng.normal() * np.prod([v[x] for x in t])
            m[i, j] += z
            if sym:
                m[j, i] += z
        cum.append(m.copy())
    return cum


def null(m, tol=1e-9):
    """Right null space (columns)."""
    _, s, v = np.linalg.svd(m)
    r = int((s > tol * max(s[0], 1e-30)).sum())
    return v[r:].T


def main(km=6, ky=6, which=0):
    c = ru.Content()
    s = c.d["sets"][which]
    comps = [c.neutral[tuple(k)] for k in s["set"]]
    f = ru.Finder(c, comps, 3 if max(km, ky) <= 6 else 4)
    v2 = np.array([float(eval(x)) for x in s["v2"]])
    v = dict(zip(comps, 0.3 * np.sqrt(np.clip(v2 / v2.max(), 0.05, 1)), strict=True))
    rng, res, light = np.random.default_rng(1), {"set": which, "mass orders": {}}, {}
    t0 = time.time()
    for op in ("eb e", "db d", "ub u", "W3 W3", "H L"):
        a, b, out = tables(c, f, op, km)
        sh = (len(a), len(b))
        cum = matrices(sh, out, rng, v, op == "W3 W3")
        low = np.full(sh, 99)
        for k in sorted(out, reverse=True):
            for i, j, _ in out[k]:
                low[i, j] = k
        if op == "W3 W3":
            low = np.minimum(low, low.T)
        rk = [rank(m) for m in cum]
        print(op, "ranks up to order 1 ..", km, rk, f"{time.time() - t0:.0f} s")
        res["mass orders"][op] = {"rows": a, "columns": b, "lowest order": low.tolist(), "rank by order": rk}
        ra, rb = op.split()
        light[rb] = (b, null(cum[-1]))
        light[ra] = (a, null(cum[-1].T)) if ra != rb else light[rb]
        if op == "H L":
            res["doublets"] = [m.tolist() for m in cum]
    for r in ("e", "d", "u", "L", "H"):
        b, n = light[r]
        print("massless", r, n.shape[1], "from", [(b[i][0], round(float(np.linalg.norm(n[i])), 3)) for i in range(len(b)) if np.linalg.norm(n[i]) > 1e-6])
    yuk(c, f, light, v, rng, ky, res)
    ru.DATA.joinpath(f"a2cubed_51_check_orders{'' if which == 0 else '_' + str(which)}.json").write_text(json.dumps(res) + "\n")


def yuk(c, f, light, v, rng, ky, res):  # down and lepton matrices need the class X of H_d: a2cubed_51_check_light.py
    """Orders entry by entry between all fields, then matrices between the massless ones."""
    import itertools
    for op in ("Q u H", "Q d L", "L L e"):
        lg = ru.legs(c, op)
        if op == "L L e":
            lg = [lg[0], lg[1], lg[2]]
        shape = tuple(map(len, lg))
        ten, low, cub = np.zeros((ky + 1, *shape)), np.full(shape, 99), []
        for (i, x), (j, y), (k, z) in itertools.product(*map(enumerate, lg)):
            if op == "L L e" and x[0] == y[0]:
                continue
            for n in range(ky + 1):
                t = f.terms((x[1], y[1], z[1]), n, first=n > 3)
                if t and low[i, j, k] == 99:
                    low[i, j, k] = n
                if n == 0 and t:
                    cub.append([x[0], y[0], z[0]])
                for m in t:
                    ten[n, i, j, k] += rng.normal() * np.prod([v[a] for a in m])
        if op == "L L e":                                             # antisymmetric in the two doublets
            ten = ten - ten.transpose(0, 2, 1, 3)
        print(op, "cubic", cub, "| entries by lowest order", {int(k): int(n) for k, n in zip(*np.unique(low, return_counts=True), strict=True)})
        res[op] = {"fields": [[k for k, _ in x] for x in lg], "lowest order": low.tolist(), "cubic": cub}
        res[op + " tensor"] = ten
    hu, lep = light["H"][1], light["L"][1]
    print("massless Hu", hu.shape[1], "massless L-type", lep.shape[1])
    if hu.shape[1]:
        up = [np.einsum("ijk,jb,kc->ibc", res["Q u H tensor"][: n + 1].sum(0), light["u"][1], hu) for n in range(ky + 1)]
        print("up matrix, first massless Hu, ranks by order", [rank(m[:, :, 0]) for m in up], "singular values", np.linalg.svd(up[-1][:, :, 0])[1])
    for op in ("Q u H", "Q d L", "L L e"):
        del res[op + " tensor"]


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
