# ruff: noqa: E501, E741
r"""Half turn of the three right planes: every scalar is a flat direction, and the Standard Model content of the stored strings  (task nosusy-half).

flat: for every stored spectrum of origin22 (D6, D4 + A1^2, A1^6) the massless scalars are (left current w, w^2 = 2) x (free right fermion): no scalar in odd powers of g; for each w the right vectors
come as +-k0 with k0^2 = 1, that is as whole real right directions (6 at D6, 2 or 4 at D4 + A1^2, 2 at A1^6) for each hermitian left current; -w is always there with w.
content: hypercharges with three complete net families (the U(1)s only), all pairs SU(3) x SU(2) with net three quark doublets, charges whole or fractional; U(1) count.
even: fermions of the even powers of g by simple factor (they stay massless to all orders).
Run: python FILE flat | python FILE even | python FILE content OUT.json
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from nosusy_e6_scan import orient, solve, species
from origin21_quarter import niemeier
from origin22_half import TOL, Left, factors, half4, summary
from origin22_points import model

DATA = Path(__file__).parents[1] / "data"


def snap(L, x, n):
    c = np.linalg.solve(L.G, L.L @ x) * n
    assert np.abs(c - np.round(c)).max() < 1e-4
    return np.round(c) @ L.L / n


def build(r):
    L = Left(niemeier(r["lattice"])[0], np.array(r["frame"]))
    v = snap(L, np.array(r["v"]), 4)
    return model(L, v, [snap(L, np.array(x), 2) for x in r["T"]]) if "T" in r else half4(L, v)


def stored():
    return [("D6", r) for r in json.loads((DATA / "origin22_half.json").read_text())["strings"]] + [({1: "D4+A1^2", 2: "A1^6"}[len(r["T"])], r) for r in json.loads((DATA / "origin22_points.json").read_text())]


def flat(M):
    """(scalars, scalars in odd powers of g, bad left norms, not whole real right directions), {real right directions of one w (cos and sin of each +-k0): number of w}."""
    n = odd = bad = mult = 0
    by, dirs = {}, {}
    for a, st in M.light().items():
        for w, u, r, b, el, er, _ in st:
            if not b or abs(er) > TOL or np.abs(r[0]) > .5 or el < -.5:
                continue
            n += 1
            odd += a[0] % 2
            bad += abs(w @ w - 2) > TOL or abs(u @ u + r @ r - 1) > TOL
            by.setdefault(tuple(np.round(w, 4) + 0.), []).append(np.r_[u, r])
    for w, k in by.items():
        s = {tuple(np.round(x, 4) + 0.) for x in k}
        dirs[len(k)] = dirs.get(len(k), 0) + 1
        mult += len(k) != len(s) or any(tuple(-np.array(x) + 0.) not in s for x in s) or tuple(-np.array(w) + 0.) not in by
    return (n, odd, bad, mult), dirs


def even(M):
    """For every simple factor (and the whole group): (name, fermions charged under it in even powers of g, in odd powers).  The even ones come in 4 equal copies and nothing can give them a mass."""
    s = summary(M)
    p = np.array([w for _, w in s["fermions"]]).reshape(len(s["fermions"]), -1)
    sec = np.array([a[0] % 2 for a, _ in s["fermions"]])
    R = np.unique(np.round(np.array([w for _, w in s["vec"]]), 6), axis=0)
    out = []
    for n, S in factors(R):
        ch = np.abs(p @ S.T).max(1) > .5
        out.append((n, int((ch & (sec == 0)).sum()), int((ch & (sec == 1)).sum())))
    return out, int((sec == 0).sum()), len(p), 22 - sum(len(S) for _, S in factors(R))


def null(R, X):
    """Orthonormal basis of the span of X (22-dimensional) orthogonal to R."""
    X = np.linalg.svd(X)[2][:np.linalg.matrix_rank(X, tol=1e-6)]
    _, d, vt = np.linalg.svd(R @ X.T)
    return vt[int((d > 1e-6).sum()):] @ X


def content(M):
    s = summary(M)
    p = np.array([w for _, w in s["fermions"]])
    sec = np.array([a[0] for a, _ in s["fermions"]])
    R = np.unique(np.round(np.array([w for _, w in s["vec"]]), 6), axis=0)
    al = factors(R)
    B = null(np.vstack([x for _, x in al]), M.left.L)
    t = p.sum(0) @ B.T
    out = []
    for i, (a, c) in enumerate(al):
        for j, (b, w) in enumerate(al):
            if a != "A2" or b != "A1":
                continue
            c2, n = orient(p, c, w)
            if n != 3:
                continue
            sol, cut = solve(species(p, c2, w, B), len(B), t, cap=30000)
            ch = np.abs(p @ np.vstack([c, w]).T).max(1) > .5
            q = (np.round(p @ c2.T).astype(int) == [1, 0]).all(1) & (np.round(p @ w[0]).astype(int) == 1)
            qb = (np.round(p @ c2.T).astype(int) == [0, 1]).all(1) & (np.round(p @ w[0]).astype(int) == 1)
            out.append({"c": i, "w": j, "Q by power of g": [int((q & (sec == z)).sum() - (qb & (sec == z)).sum()) for z in range(4)], "coloured or weak in even sectors": int((ch & (sec % 2 == 0)).sum()), "cut": bool(cut), "Y": [{"Y": (y @ B).round(6).tolist(), "free": len(F), "kY": round(float(2 * y @ y), 4)} for y, F in sol]})
    return {"group": "+".join(x for x, _ in al), "U(1)": len(B), "anomalous": bool(np.abs(t).max(initial=0) > 1e-6), "net 3": out}, (s, p, sec, al, B)


if __name__ == "__main__":
    tot, out = Counter(), []
    for i, (pt, r) in enumerate(stored()):
        if sys.argv[1] == "flat":
            x4, dirs = flat(build(r))
            tot[pt, "spectra"] += 1
            for k, x in zip(("scalars", "odd power of g", "not current x fermion", "not real"), x4, strict=True):
                tot[pt, k] += x
            for k, x in dirs.items():
                tot[pt, "right directions", k] += x
        elif sys.argv[1] == "even":
            e, n0, n, u = even(build(r))
            pos = r.get("masses") and min(x[2] for x in r["masses"]) > .5 and r["net"]
            tot[pt, "spectra"] += 1
            for a, x, _ in e:
                tot[pt, "factors", a] += 1
                tot[pt, "factors without charged fermions in even sectors", a] += x == 0
            out.append((pt, bool(pos), n0, n, u))
        elif pt == "A1^6":
            e, _ = content(build(r))
            print(i, e["group"], "U(1)", e["U(1)"], "anomalous", e["anomalous"], [(x["c"], x["w"], x["Q by power of g"], x["coloured or weak in even sectors"], x["cut"], [(y["kY"], y["free"]) for y in x["Y"]]) for x in e["net 3"]], flush=True)
            out.append(e | {"index": i})
    if sys.argv[1] in ("flat", "even"):
        for k, v in sorted(tot.items(), key=str):
            print(k, v)
        for q in sorted({(x[0], x[1]) for x in out}):
            z = np.array([x[2:] for x in out if (x[0], x[1]) == q])
            print(q[0], "every mass positive" if q[1] else "the rest", len(z), "| fermions massless for good, least and most", z[:, 0].min(), z[:, 0].max(), "| share", (z[:, 0] / z[:, 1]).min().round(2), "| U(1)", z[:, 2].min(), z[:, 2].max())
    else:
        Path(sys.argv[2]).write_text("[\n" + ",\n".join(json.dumps(x) for x in out) + "\n]\n")
