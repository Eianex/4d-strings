"""All rows of the index-audit list at levels (2, 2, 10/3): cubic up matrix, cubic masses, hidden groups.

One JSON line per row: contents before and after the breaking, charge-neutral and allowed Q u H_u
monomials at order 3, up tensor, one D-flat point, rank of the cubic mass matrices, b of the hidden
level-1 factors with all their matter and with the least their chirality allows.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;(index_audit_*.py) python FILE H_DIR LIST OUT [row ...]
"""

import json
import sys
import time
from collections import Counter

import det192_tests_rules as ru
import det192_tests_vacuum as va
import numpy as np


def from_audit(right, d, row):
    import index_audit_break as ib
    g = ib.Fields(d, row)
    x = g.x
    lift = ib.iy.Hit.lift
    b = (lift.big @ lift.proj22) * ib.iy.FLAT
    dual = np.linalg.inv(b @ b.T) @ b
    z = next(z for z in dual if abs(3 * (z @ z) % 6 - 4) < 1e-6 or abs(3 * (z @ z) % 3) > 1e-6)
    assert abs((3 * z @ z) % 3 - 1) < 1e-6
    n = np.round(x.n).astype(int)
    sec = np.repeat(x.sec, n)
    k = np.array([{"U": 0, "T1": 1, "T2": 2, "T3": 3}[s] for s in sec])
    keys = ib.iy.r22.whole(g.p @ (36 * x.lat.b.T))
    tag, seen = [], {}
    for s, c in zip(sec, map(bytes, keys), strict=True):
        tag.append(seen.get((s, c), 0))
        seen[s, c] = tag[-1] + 1
    v = x.v
    plane = [2 if abs((q @ v) % 1 - 2 / 3) < 1e-4 else t for q, t in zip(g.p, tag, strict=True)]
    c = 3 * ((g.p - np.outer(k, v)) @ z)
    assert np.abs(c - np.round(c)).max() < 1e-4
    f = ru.Fields(right, g.p, v, k, plane, tag, g.roots, g.e, np.round(c).astype(int) % 3)
    col, w = row["colour"], row["weak"]
    f.halves, f.y = np.array([g.roots[i] for i in (*col, *w)]), g.y
    q = f.p @ (f.halves[:4].reshape(2, 2, 22).sum(0)).T
    t3, y = f.p @ (f.halves[4] + f.halves[5]), 6 * f.p @ f.y
    q = np.round(np.column_stack([q[:, 1], q[:, 0], t3, y])).astype(int)
    net = sum((q == (1, 0, 1, 1)).all(1)) - sum((q == (0, 1, 1, -1)).all(1))
    if net != 3:                                                 # mirror names: 3 <-> 3bar, Y -> -Y
        net = [int(((q == a).all(1)).sum()) for a in ((0, 1, 1, 1), (1, 0, 1, -1), (1, 0, 1, 1),
                                                      (0, 1, 1, -1))]
        if net[0] - net[1] == 3:
            f.halves = f.halves[[1, 0, 3, 2, 4, 5]]
        elif net[1] - net[0] == 3:
            f.y = -f.y
        else:
            assert net[3] - net[2] == 3, net
            f.halves, f.y = f.halves[[1, 0, 3, 2, 4, 5]], -f.y
    f.trace, f.name = f.p.sum(0), f"{row['type']}:{row['class']}"
    return f


def hidden(f, vac):
    """Factors that commute with both halves and with Y: (rank, roots, 3 C2, b all, b chiral)."""
    r = f.roots
    ok = np.flatnonzero((np.abs(r @ np.vstack([f.halves, f.y]).T) < 1e-5).all(1))
    out, left = [], set(ok.tolist())
    lab = vac.lab
    while left:
        comp = [left.pop()]
        for i in comp:
            near = {j for j in left if abs(r[i] @ r[j]) > 1e-5}
            left -= near
            comp += near
        a = r[comp]
        rank = int(np.linalg.matrix_rank(a, tol=1e-5))
        out.append((rank, len(comp), *running(f, lab, a, rank), comp))
    return out


def running(f, lab, a, rank):
    """(3 C2, b with all matter, b with the chiral matter only) for the root system a."""
    c2 = 3 * len(a) // rank
    w = np.round(f.p @ a.T).astype(int)
    idx = w[:, 0]**2 / 4
    c = Counter()
    for t, x in zip(lab.tolist(), w.tolist(), strict=True):
        c[tuple(t), tuple(x)] += 1
    low = sum(max(n - c.get((tuple(-z for z in t), tuple(-z for z in x)), 0), 0) * x[0]**2 / 4
              for (t, x), n in c.items())
    return c2, float(c2 - idx.sum()), float(c2 - low)


def least_ratio(y, seed=0, tries=30):
    """min of sigma_2 / sigma_1 over the H_u directions that couple."""
    from scipy.optimize import minimize
    m = y.reshape(-1, y.shape[2])
    _, s, vh = np.linalg.svd(m, full_matrices=False)
    k = int((s > 1e-9).sum())
    if not k:
        return None, 0
    b = (m @ vh[:k].conj().T).reshape(*y.shape[:2], k)

    def ratio(c):
        t = np.linalg.svd(b @ (c[:k] + 1j * c[k:]), compute_uv=False)
        return t[1] / t[0] if len(t) > 1 else 0.
    if k == 1:
        return float(ratio(np.array([1., 0]))), 1
    rng = np.random.default_rng(seed)
    best = min(ratio(np.r_[e, 0 * e]) for e in np.eye(k))
    for _ in range(tries):
        if best < 1e-4:
            break
        r = minimize(ratio, rng.normal(size=2 * k), method="Nelder-Mead" if k < 4 else "Powell",
                     options={"maxiter": 400})
        best = min(best, r.fun)
    return float(best), k


def study(f, order3=None):
    out = {"model": f.name, "fields": len(f.p), "not placed": f.bad}
    good, other = ru.monomials3(f)
    inv = ru.invariants(f, good)
    out["invariants per coupling"] = sorted({k.shape[1] for _, _, k in inv})
    vac = va.Vacuum(f)
    lab = [tuple(x) for x in vac.lab.tolist()]
    want = sorted([(1, 0, 1, 1), (-1, 0, 0, -4), (0, 0, -1, 3)])
    out["Q u H neutral"] = sum(sorted(lab[i] for i in m[:3]) == want for m in (*good, *other))
    out["Q u H allowed"] = sum(sorted(lab[i] for i in m) == want for m in good)
    t = va.terms3(inv, 1)
    y = va.up_tensor(vac, t)
    out["up shape"] = y.shape
    if np.abs(y).max(initial=0) > 1e-9:
        out["least y2/y1, all quarks"], out["H_u that couple"] = least_ratio(y)
        out["rank by unfolding"] = [va.rank(np.moveaxis(y, i, 0).reshape(y.shape[i], -1))[0]
                                    for i in range(3)]
    out["hidden (rank, roots, 3C2, b, b chiral)"] = [h[:5] for h in hidden(f, vac)]
    if vac.v is None:
        out["D-flat"] = None, vac.residue
        return out, vac, inv
    out["D-flat"], out["unbroken"] = vac.residue, vac.unbroken
    w = va.second(f, t, vac.v * va.UNIT)
    out["extras after"], out["cubic rank"] = {}, {}
    for n, (sh, r, _, _) in va.masses(vac, w).items():
        out["extras after"][n], out["cubic rank"][n] = min(sh), r
    return out, vac, inv


def rows22(path):
    for z in open(path):
        if z.startswith('{"type'):
            r = json.loads(z)
            if r["levels"] == [2, 2] and all(r["ties"]):
                yield r


if __name__ == "__main__":
    right = ru.Right()
    rows = list(rows22(sys.argv[2]))
    todo = [int(x) for x in sys.argv[4:]] or range(len(rows))
    with open(sys.argv[3], "a") as fo:
        for i in todo:
            t0 = time.time()
            try:
                f = from_audit(right, sys.argv[1], rows[i])
                rec, _, _ = study(f)
            except AssertionError as e:
                rec = {"model": f"{rows[i]['type']}:{rows[i]['class']}", "error": repr(e)}
            rec = {"row": i, "group": rows[i]["group"], **rec, "s": round(time.time() - t0, 1)}
            fo.write(json.dumps(rec, default=float) + "\n")
            fo.flush()
