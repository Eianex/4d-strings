# ruff: noqa: E501, E702
"""build-m1su3: M1 with its hidden SU(3) whole (report build-m1su3.md).  By charges only.

parities [NAME [C]] : every matter parity of the string (complete list of allorders_labels.py) with the hidden force of size C whole: is D = 0 possible with even neutral fields, and how many forces are left
rules [NAME [C [p]]] : every rule of prime order p on the neutral fields that do not feel the hidden force (all characters of the lattice of their charges and of their sector numbers), protecting the proton or not: with how many is D = 0 possible
forces : what the forces ask of the pairs, the octet and the triplet of M1
Needs CORE_TMP/<NAME>.pkl from allorders_labels.py.  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m1su3.py COMMAND
"""

import itertools
import os
import pickle
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from build_anombrake import blocks, data, kind
from scipy.optimize import linprog


def load(nm="M1", C0=3):
    """exact integer charges of every component, neutral fields that do not feel H, trace, all in one frame"""
    d = pickle.loads((Path(os.environ["CORE_TMP"]) / f"{nm}.pkl").read_bytes())
    _, P, _, R, ne, hr, _, A, _ = data(nm)[0]
    H = next((h for h in blocks(R[hr]) if kind(h)[1] == int(C0)), None) if int(C0) else np.zeros((1, 22))
    s = ne & (np.abs(P @ H.T) < 1e-6).all(1)
    q = np.array([h for x in d["mult"] for h in x["high"]], dtype=np.int64)
    g = np.array([x["g"] for x in d["mult"] for _ in x["high"]], dtype=np.int64)
    al = np.array(d["sm"], float); w, V = np.linalg.eigh(np.array(d["gram"], float)); E = V * np.sqrt(np.clip(w, 0, None)) / d["U"]
    our = np.linalg.matrix_rank(np.vstack([al @ E, np.array(d["y"], float) @ E * d["U"]]), tol=1e-6)
    return d, P, A, s, ne, q, g, H, np.linalg.matrix_rank(P, tol=1e-4) - np.linalg.matrix_rank(H, tol=1e-6) - 1, our


def flat(F, A):
    """(D = 0 possible, rank of the fields that can be on together)"""
    if not len(F): return False, 0
    F = F[np.unique(np.round(F, 5), axis=0, return_index=True)[1]]
    u = np.linalg.svd(F, full_matrices=False); B = u[2][u[1] > 1e-3]
    if np.abs(A - (A @ B.T) @ B).max() > 1e-3: return False, 0
    f = F @ B.T; n = len(f)
    # largest number of fields on at once: x = t * (solution of the cone), y <= 1 counts them
    z = linprog(np.r_[np.zeros(n + 1), -np.ones(n)], A_eq=np.c_[f.T, B @ A / 12, np.zeros((len(B), n))], b_eq=np.zeros(len(B)),
                A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1, None)] + [(0, 1)] * n)
    if z.status: return False, 0
    return True, int(np.linalg.matrix_rank(f[z.x[n + 1:] > .5], tol=1e-4))


def parities(nm="M1", C0=3):
    d, P, A, s, ne, _, _, _, need, _ = load(nm, C0)
    out = Counter(); full = Counter(); good = []
    for i, z in enumerate(d["chars"]):
        even = np.array(z["field"]) == 0
        ok, r = flat(P[s & even], A); full[flat(P[ne & even], A)[0]] += 1
        out[z["symmetry"], ok, r if ok else None] += 1
        if ok and r == need: good.append(i)
    print(nm, "hidden force of size", C0, "whole:", len(d["chars"]), "parities; even neutral fields that do not feel it", dict(Counter(int((s & (np.array(z["field"]) == 0)).sum()) for z in d["chars"])))
    print("  (rule, D = 0 possible, directions broken): number", dict(out), "| control, hidden force free to break:", dict(full))
    print("  pass with only our forces and the hidden one left:", len(good), "of", need, "directions:", *good)
    return good


def rules(nm="M1", C0=3, p=2):
    from generic_count_lib import hnf
    p = int(p); d, P, A, s, _, q, g, _, need, _ = load(nm, C0)
    Q = q[s]; b = hnf(Q.tolist()); co = []
    for v in Q.tolist():
        x = []
        for c, e in b:
            k = v[c] // e[c]; x.append(k); v = [a - k * t for a, t in zip(v, e, strict=True)]
        assert not any(v); co.append(x)
    co = np.array(co, dtype=np.int64) % p; sec = [g[s][:, 0] % p] + ([g[s][:, 1] % 3] if p == 3 else [])
    X = np.c_[co, np.array(sec).T]
    print(nm, "size", C0, "order", p, ":", len(Q), "fields, characters", p ** X.shape[1])
    seen = {}
    for lo in range(0, p ** X.shape[1], 4096):
        ch = np.array(list(itertools.islice(itertools.product(range(p), repeat=X.shape[1]), lo, lo + 4096)))
        for c, v in zip(ch, (X @ ch.T % p == 0).T, strict=True): seen.setdefault(v.tobytes(), (c, v))
    res = [(c, v, *flat(P[s][v], A)) for c, v in seen.values()]
    print("  different sets of fields", len(res), "| D = 0 possible:", sum(r[2] for r in res), "| directions broken, number of sets", dict(sorted(Counter(r[3] for r in res if r[2]).items())), "of", need)
    return X, s, res


def forces():
    """what the forces ask of M1 with superpartners at m_S and gauginos of the brake (wino 0.05, gluino 0.1, bino as the wino, in units of m_S) or all at m_S.  One loop.  q, d, l, e, t = sum of ln(M/m)/2pi over the Q, d, L, e pairs and the octet = triplet"""
    M = 5.27e17 * np.sqrt(4 * np.pi / 11.)
    a0, sm, su = np.array([59.0, 29.6, 8.45]), np.array([41 / 10, -19 / 6, -7.]), np.array([33 / 5, 1., -3.])
    for mS in (4e7, 1e8, 1e9):
        for nm, g in (("all at m_S", (1, 1)), ("gauginos of the brake", (.05, .1))):
            r = a0 - (sm * np.log(mS / 91.2) + su * np.log(M / mS)) / 2 / np.pi - np.array([0, 4 / 3 * np.log(1 / g[0]), 2 * np.log(1 / g[1])]) / 2 / np.pi
            qt = ((r[1] - r[0]) + .4 * (r[2] - r[1])) / 2.4                      # q + t (with e = 0), whatever d and l are
            dl = r[2] - r[1]                                                     # d - l = q - t + dl
            print(f"m_S {mS:.0e} {nm}: 1/alpha {np.round(r, 1)} | q + t = {qt:.2f} + e/2: geometric mean of the Q and octet masses {M * np.exp(-np.pi * qt):.1e} GeV | d - l = q - t + {dl:.2f} | 1/alpha = {r[0] - .4 * dl - .1 * qt:.1f} - l at q = t | l for 23.1, 20.9: {r[0] - .4 * dl - .1 * qt - 23.1:.1f} {r[0] - .4 * dl - .1 * qt - 20.9:.1f}, in factors of ten {(r[0] - .4 * dl - .1 * qt - 23.1) * 2.73:.0f} {(r[0] - .4 * dl - .1 * qt - 20.9) * 2.73:.0f}")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
