#!/usr/bin/env python3
# ruff: noqa: E501
"""Partner Higgs of the top in M71 and M72, by charges only.

For every Higgs of a first-order top: the least number of neutral values in H_u H_d (which H_d gets its mass with it), and for
every H_d the least number of values in Q d H_d with the doublets of the top and with the other doublets.
A product counts if the left charges add up to zero, the sectors add up to zero and the H momentum adds up to a whole number >= 1 in
each plane: necessary, not sufficient.  Neutral fields: those that can be on with D = 0 (all of them, before F = 0).
Run:  python build_partner_higgs.py M71|M72 PURE [hidden force of M72 to keep whole]      PURE holds build_line3.py (branch build-excess, commit 98d59c13; needs
MOTHER=13,26,31 in the environment) and all.txt (data/build_pure8.txt of branch build-pure, commit 8efec505)
"""
import itertools
import pathlib
import sys

import numpy as np

sys.path[:0] = [str(pathlib.Path(__file__).resolve().parent), sys.argv[2]]


def m71():
    import build_line3 as B
    x = B.look((36, 56, 51, 2, 1), B.classes())[1]
    X, lab, sm = x["X"], x["lab"], x["sm"]
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
    y = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    at = lambda *w: np.flatnonzero((y == w).all(1))                            # noqa: E731
    N = np.flatnonzero(x["N"])
    N = N[B.flat(X[N], X.sum(0))]
    S = np.array([z[:2] for z in lab])
    return X, np.array([z[2] for z in lab]), S, (6, 3), N, {
        "Q": at(1, 0, 1, 1), "Q-": at(1, 0, -1, 1), "u": at(-1, 0, 0, -4), "d": at(-1, 0, 0, 2), "Hu": at(0, 0, -1, 3), "Hd": at(0, 0, 1, -3), "Hd-": at(0, 0, -1, -3)}


def m72():
    import sixth_lattices_tests as T
    from build_line3 import flat
    r = [r for r in T.read(sys.argv[2] + "/all.txt") if r["V"] == (17, 0, 78, 54, 95, 1) and abs(r["kY"] - 13 / 6) < 1e-3 and (r["xu"], r["xd"], r["xe"]) == (1, 4, 0) and r["up"]]
    assert len(r) == 1
    M = T.model("d4", r[0])
    a = {k: np.array(v, int) for k, v in M.at.items()}
    big = [(n, s) for i, (n, s) in enumerate(M.al) if i not in (M.ic, M.iw)]
    print("hidden forces", [(n, int((abs(M.P[a["N"]] @ s.T) > 1e-6).any(1).sum())) for n, s in big], "(neutral fields that feel each)")
    if len(sys.argv) > 3:
        s = [s for n, s in big if n == sys.argv[3]]
        a["N"] = a["N"][~(abs(M.P[a["N"]] @ np.vstack(s).T) > 1e-6).any(1)]
    N = a["N"][flat(M.P[a["N"]], M.P.sum(0))]
    print("neutral", len(a["N"]), "first-order tops (positions)", M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"]))
    return M.P, M.h, M.K.reshape(-1, 1), (6,), N, {"Q": a["Q+"], "u": a["u"], "d": a["d"], "Hu": a["Hu-"], "Hd": a["L+"], "Hd-": a["L-"]}


X, H, S, mod, N, F = {"M71": m71, "M72": m72}[sys.argv[1]]()
key = lambda P, s: [p.tobytes() + t.tobytes() for p, t in zip(np.round(P * 72).astype(np.int32), (s % mod).astype(np.int32), strict=True)]      # noqa: E731
good = lambda z: (abs(z - np.round(z)) < 2e-2).all(-1) & (z > .5).all(-1)            # noqa: E731


def table(most):
    """{n: {key of the sum of n neutral fields: list of H sums}}"""
    out = {0: {key(np.zeros((1, X.shape[1])), np.zeros((1, S.shape[1]), int))[0]: [np.zeros(3)]}}
    P, s, h, last = X[N], S[N], H[N], np.arange(len(N))
    for n in range(1, most + 1):
        d = {}
        for k, z in zip(key(P, s), h, strict=True):
            d.setdefault(k, set()).add(tuple(np.round(z, 3)))
        out[n] = {k: [np.array(z) for z in v] for k, v in d.items()}
        if n < most:
            i, j = np.nonzero(last[:, None] <= np.arange(len(N)))
            P, s, h, last = P[i] + X[N][j], S[N][j] + s[i], h[i] + H[N][j], j
    return out


T = table(2)


def least(*f):
    """least number of values (to four, by two halves of at most two)"""
    f = list(f)
    P, s, h = X[f].sum(0), S[f].sum(0), H[f].sum(0)
    for n in range(3):
        k = key(-P[None], -s[None])[0]
        if any(good(h + z) for z in T[n].get(k, [])):
            return n
    for n in (1, 2):
        for k, z in T[n].items():
            p, t = np.frombuffer(k[:4 * X.shape[1]], np.int32), np.frombuffer(k[4 * X.shape[1]:], np.int32)
            q = (np.round(-P * 72).astype(np.int32) - p).tobytes() + ((-s - t) % mod).astype(np.int32).tobytes()
            if q in T[2] and any(good(h + a + b) for a in z for b in T[2][q]):
                return n + 2
    return 9


top = [(int(q), int(u), int(k)) for q, u, k in itertools.product(F["Q"], F["u"], F["Hu"]) if abs(X[[q, u, k]].sum(0)).max() < 1e-4 and abs(H[[q, u, k]].sum(0) - 1).max() < 1e-2]
mine = sorted({t[0] for t in top})
print(sys.argv[1], "neutral that can be on:", len(N), "; Q", F["Q"].tolist(), "u", F["u"].tolist(), "d", F["d"].tolist())
print("first-order tops", top, "(9 below: none up to four values)")
for k in sorted({t[2] for t in top}):
    print(f"  H_u {k} with each H_d, least values:", [(int(b), least(k, b)) for b in F["Hd"]], flush=True)
print("  every other H_u, least values with each H_d (in the same order):", {int(k): [least(k, b) for b in F["Hd"]] for k in F["Hu"] if k not in {t[2] for t in top}}, flush=True)
for b, m in zip(F["Hd"], F["Hd-"], strict=True):
    print(f"  H_d {b}: Q d H_d, least values over d:", {int(q): "".join(map(str, sorted(least(q, d, m) for d in F["d"]))) for q in F["Q"]}, flush=True)
