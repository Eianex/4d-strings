# ruff: noqa: E501, E741
r"""Which number separates the strings whose scalars are all stable?   (task origin-23)

For a massless scalar (w; k0) and its current K (vectors k, k^2 = 2):  m = w.p, n = k.p_R of the massless states.
Exact statement: states with half-integer charges (m, n) give nothing (the current is antiperiodic there; origin23_torus.table, even part of the odd block = 0).
Massless tail of the integrand:  f -> -4 pi B tau_2,   B = 16 + 2 V + S/2 - T/2,
    V = gauge bosons (roots, two helicities) with |m| = 1,  S = scalars with m = 0 and |n| = 1,  T = twisted fermions (left- and right-handed) with |m| = 1.
Run: python FILE collect OUT.json (3 min) | python FILE show OUT.json [POINTS.json of origin23_points]
"""
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from origin22_mass import MASS, Mass, integral, integrand, orbits
from origin23_torus import TOL, exact, pairs, pieces, scalar_list

DATA = Path(__file__).parents[1] / "data"
PI = np.pi


def distinct(X):
    """Different rows, without rounding them: the masses are very sensitive to w."""
    return X[np.unique(np.round(X, 5) + 0., axis=0, return_index=True)[1]]


def counts(M):
    """[(dimension, w, V, S, T, other integer-charged states {(kind, m, n): number})] by gauge multiplet."""
    P, kind = [], []
    for a, s in M.light().items():
        for w, u, r, b, el, er, _ in s:
            if abs(er) < TOL and el > -.5:
                P.append(np.r_[w, u, r])
                kind.append("vector" if b and abs(r[0]) > .5 else "scalar" if b else f"fermion {'0h'[a[0] == 2]}" if a[0] % 2 == 0 else "fermion twisted")
    P, kind, sl, out = np.array(P), np.array(kind), scalar_list(M), []
    W = np.array([x[1] for x in sl])
    for o in orbits(distinct(P[kind == "vector"][:, :-10]), u := distinct(W)):
        w = u[o[0]]
        k = pieces(sl[int(np.argmin(np.abs(W - w).sum(1)))][2], pairs(M))[0]
        m, n = np.abs(np.round(2 * P[:, :-10] @ w)).astype(int), np.abs(np.round(2 * P[:, -10:] @ k)).astype(int)
        c = Counter(zip(kind.tolist(), m.tolist(), n.tolist(), strict=True))
        half = sum(v for (x, i, j), v in c.items() if i % 2 and x in ("vector", "scalar"))
        even = sum(v for (x, i, j), v in c.items() if i % 2 == 0 and x in ("fermion 0", "fermion h"))
        assert half == even == 0, "charges"
        out.append((len(o), w, c["vector", 2, 0], c["scalar", 0, 2], c["fermion twisted", 2, 0], c["scalar", 2, 0], c["scalar", 4, 0]))
    return out


def collect(path):
    out = []
    for i, r in enumerate(json.loads((DATA / "origin22_half.json").read_text())["strings"]):
        if not r["net"] or r["neutral"] != [0, 0] or not r["scalars"]:
            continue
        M = exact(r)
        m, memo = Mass(M), {}
        for dim, w, V, S, T, S1, S2 in counts(M):
            j = np.flatnonzero((np.abs(m.vec - w).max(1) < 1e-4) & (np.array([x[0] for x in m.W]) == 1))[0]
            t = "E" if m.gs[j] == 1 else "O"
            co, _ = m.fit(t, m.vec[j] / np.sqrt(2))
            k = tuple(np.round(np.concatenate(co), 5))
            if k not in memo:
                v, A, _ = integral(lambda x, co=co: integrand(x, co))
                memo[k] = round(float(-.5 * v.sum() * MASS), 3), round(float(A.sum()), 2)
            assert S2 == 12 and S1 == 3 * V, (S1, S2, V)
            out.append([i, t, dim, *(int(x) for x in (V, S, T)), *memo[k]])
        Path(path).write_text(json.dumps(out, separators=(",", ":")))
        print(i, r["group"], out[-1], flush=True)


def report(name, string, B, y):
    print(f"{name}: scalars {len(y)}, positive {(y > 0).sum()}, correlation of m^2 and B {np.corrcoef(B, y)[0, 1]:.3f}, slope {np.polyfit(B, y, 1)[0]:.2f}, sign of m^2 = sign of B - 4 in {((B > 4) == (y > 0)).mean():.3f}")
    s = defaultdict(list)
    for i, b, v in zip(string, B, y, strict=True):
        s[i].append((b, v))
    c = Counter((round(min(b for b, _ in x) / 8) * 8, min(v for _, v in x) > 0) for x in s.values())
    for lo, hi in ((-999, -9), (-9, 20), (20, 9999)):
        print(f"   strings with least B in ({lo}, {hi}): stable {sum(v for (b, g), v in c.items() if lo < b < hi and g)}, falling {sum(v for (b, g), v in c.items() if lo < b < hi and not g)}")


def show(path, points=None):
    D = json.loads(Path(path).read_text())
    V, S, T, y, A = (np.array([x[j] for x in D], float) for j in (3, 4, 5, 6, 7))
    B = 16 + 2 * V + S / 2 - T / 2
    print("tail + 4 pi B: half of them below", np.median(np.abs(A + 4 * PI * B)).round(2), "largest", np.abs(A + 4 * PI * B).max().round(2), "(values of A up to", np.abs(A).max().round(0), ")")
    report("point D6", [x[0] for x in D], B, y)
    if points:
        P = json.loads(Path(points).read_text())
        for n, name in ((1, "point D4 + A1^2"), (2, "point A1^6")):
            z = [(i, -np.mean(x[4]) / 4 / PI, np.mean(x[3])) for i, r in P.items() if r["T"] == n for x in r["masses"]]
            if z:
                report(name + " (not used to find B)", [a[0] for a in z], np.array([a[1] for a in z]), np.array([a[2] for a in z]))


if __name__ == "__main__":
    {"collect": collect, "show": show}[sys.argv[1]](*sys.argv[2:])
