"""Trinification test at the D4 + E7 + E8 point of the balanced form 1^7 2^-5 3^-5 6^7
(notes/core-trinification.md, R560-R563).

The point: B3 plane = its A2(-2) atom (the "E8 point" of R520) and B2 plane = A1(-1)^2 (the
"E7 point"). Gamma_L = D4 + E7 + E8 (det 144), g0 = su(2)_1 + su(2)_3 + su(3)_1^3 + su(6)_1.
Three level-1 su(3) factors are the gauge content of trinification SU(3)_c x SU(3)_L x SU(3)_R,
whose hypercharge Y = T8_L/sqrt3 + (T3_R + T8_R/sqrt3) has k_Y = 5/3 with no search.

This module only reuses the chi-free spectrum machinery of core_twentysix (core-21 method) at the
new point. Primes 2 and 3 only.
"""

from __future__ import annotations

import itertools
from collections import Counter
from functools import cache
from itertools import permutations

import numpy as np
from scipy.optimize import linprog

from strings4d import core_twentysix as c

K = c.BALANCED
E8_B3 = ((-1, -1, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0))
E7_B2 = ((-2, -3, -4, -5), (-2, -3, -3, -5))
NAME = "D4E7E8"


def planes() -> dict:
    return {**c.gepner_block_planes(K), "B3": E8_B3, "B2": E7_B2}


def register() -> None:
    c.POINTS[NAME] = planes()


def levels() -> tuple:
    """(root name, det, sorted (type, level)) of the point (R520 method)."""
    lr = c.left_roots(c.plane_rows(planes(), K), K)
    g0 = c.g0_levels(lr, K)
    return c.root_name(lr), lr["det"], sorted((t, round(float(lv), 3)) for t, lv in g0["factors"])


@cache
def spectrum() -> dict:
    """chi-free chiral spectrum at the point: weights, labels, factor list."""
    register()
    m = c.point_c21(NAME, K)
    # the private core_twelve rebuilds sigma's fixed subalgebra and the ad matrices on every
    # call (412 x 412 here); cache them once (same results, only speed)
    if not hasattr(m.ct.fixed_subalgebra, "cache_info"):
        m.ct.ad_matrices = cache(m.ct.ad_matrices)
        m.ct.fixed_subalgebra = cache(m.ct.fixed_subalgebra)
    cw = c.chiral_weights(NAME, K)
    labs = {s: [m.labels(mu, K) for mu in ws] for s, ws in cw.items()}
    gf = m.g0_factors(K)["factors"]
    return {"cw": cw, "labs": labs, "factors": [(f["type"], f["rank"]) for f in gf], "m": m}


def su3_factors(sp_: dict) -> list[int]:
    """Indices of the three su(3) factors (A2) among the g0 factors."""
    return [i for i, f in enumerate(sp_["factors"]) if f == ("A2", 2)]


def net_index(sp_: dict, facs: tuple) -> dict:
    """Net chiral content N(R) - N(Rbar) under the product of the factors `facs`."""
    labs = [lb for s in sp_["labs"] for lb in sp_["labs"][s]]
    return c.net_of(c.multi_peel(labs, tuple(facs), sp_["m"], K))


TRI = {"3": (1, 0), "3b": (0, 1), "1": (0, 0)}


def _conj(x: tuple) -> tuple:
    return tuple(reversed(x))


def trinification_count(net3: dict) -> int:
    """Largest n such that, for some ordering (c, L, R) of the three su(3) and some relabelling
    3 <-> 3b of each factor, the net index contains n x [(3, 3b, 1) + (1, 3, 3b) + (3b, 1, 3)]
    with the same sign for the three pieces (signed counts: rep minus conjugate)."""
    best = 0
    for order in permutations(range(3)):
        for flips in range(8):
            def fl(key, flips=flips):
                return tuple(_conj(x) if (flips >> i) & 1 else x for i, x in enumerate(key))
            n2 = {fl(k): v for k, v in net3.items()}

            def signed(cc, ll, rr, n2=n2, order=order):
                lab = [None, None, None]
                lab[order[0]], lab[order[1]], lab[order[2]] = TRI[cc], TRI[ll], TRI[rr]
                key = tuple(lab)
                return n2.get(key, 0) - n2.get(tuple(_conj(x) for x in key), 0)

            q, lep, qc = signed("3", "3b", "1"), signed("1", "3", "3b"), signed("3b", "1", "3")
            if q > 0 and lep > 0 and qc > 0:
                best = max(best, min(q, lep, qc))
    return best


def su3_irreps(labs: list, s3: tuple) -> Counter:
    """Irreps of su(3)^3 (factors s3) in a list of label tuples (Freudenthal peeling)."""
    from strings4d import core_twentyone as c21

    a2 = np.array([[2, -1], [-1, 2]])
    fw: dict = {}
    wts = Counter(tuple(lb[f] for f in s3) for lb in labs)
    dec = Counter()
    while wts:
        top = max(wts, key=lambda t: (sum(sum(x) for x in t), t))
        m = wts[top]
        dec[top] += m
        parts = []
        for hw in top:
            if hw not in fw:
                fw[hw] = c21._freudenthal(a2, hw)
            parts.append(list(fw[hw].items()))
        for combo in itertools.product(*parts):
            wts[tuple(x for x, _ in combo)] -= m * int(np.prod([y for _, y in combo]))
        wts = Counter({k: v for k, v in wts.items() if v})
        assert all(v > 0 for v in wts.values()), "peeling failed"
    return dec


def net(dec: Counter) -> dict:
    out = Counter()
    for hw, m in dec.items():
        out[hw] += m
        out[tuple(_conj(x) for x in hw)] -= m
    return {k: v for k, v in out.items() if v > 0}


def quark_doublet_bound(dec: Counter, colour: int, weak: int) -> int:
    """Upper bound on |n_Q| for any hypercharge, with colour = su(3) number `colour` and SU(2)_L
    inside su(3) number `weak` (0, 1, 2 in s3 order): the larger of the numbers of (3, 2) and
    (3b, 2) multiplets (a 3 or 3b of su(3)_weak holds one doublet), the third su(3) counted by
    dimension. Different hypercharges of the copies can make every copy chiral."""
    third = ({0, 1, 2} - {colour, weak}).pop()
    dim = {(0, 0): 1, (1, 0): 3, (0, 1): 3}
    n3 = n3b = 0
    for hw, m in dec.items():
        if hw[colour] == (0, 0) or hw[weak] == (0, 0):
            continue
        assert hw[weak] in ((1, 0), (0, 1)) and hw[colour] in ((1, 0), (0, 1))
        k = m * dim[hw[third]]
        if hw[colour] == (1, 0):
            n3 += k
        else:
            n3b += k
    return max(n3, n3b)


# ------------------------------------------------------------------ FI-term linear programs


def real_weights(cw: dict) -> np.ndarray:
    """All chiral weights re-expressed in the basis of the first independent ones (the h0 basis
    is complex; this basis is real and rational, and every condition below is linear)."""
    w = np.array([mu for s in cw for mu in cw[s]], dtype=complex)
    rows: list[int] = []
    for i in range(len(w)):
        if np.linalg.matrix_rank(w[rows + [i]], tol=1e-6) > len(rows):
            rows.append(i)
    b = w[rows]
    q = np.linalg.lstsq(b.T, w.T, rcond=None)[0].T
    assert np.max(np.abs(q.imag)) < 1e-6 and np.allclose(q @ b, w, atol=1e-6)
    return q.real


def fi_lp(q: np.ndarray, allowed: list, tol: float = 1e-6) -> dict:
    """Is there w >= 0 on the allowed states with sum_i w_i q_i = -L, L = sum of all weights?
    (all abelian D-terms of the Cartan of g0 vanish after FI cancellation; the FI term sits
    only in the anomalous direction L, so the statement is metric-free). Off-diagonal
    non-abelian D-terms vanish when no two vevs sit in the same multiplet."""
    big_l = q.sum(axis=0)
    idx = [i for i in range(len(q)) if allowed[i]]
    if not idx:
        return {"feasible": False, "n_allowed": 0, "support": [], "weights": []}
    a = q[idx].T
    res = linprog(np.ones(len(idx)), A_eq=a, b_eq=-big_l, bounds=[(0, None)] * len(idx),
                  method="highs")
    ok = res.status == 0 and np.linalg.norm(a @ res.x + big_l) < 1e-6 * np.linalg.norm(big_l)
    sup = [idx[j] for j in np.flatnonzero(res.x > tol)] if ok else []
    return {"feasible": bool(ok), "n_allowed": len(idx), "support": sup,
            "weights": [float(res.x[idx.index(i)]) for i in sup] if ok else []}


def f_flat_all_orders(q: np.ndarray, support: list) -> dict:
    """Gauge rule only (necessary for a superpotential term): is any psi * phi^n with n >= 2
    (phi = vev fields, psi any field) or any phi^n alone gauge invariant? Real relaxation of
    the integer problem: if infeasible over the reals, no such term exists at any order."""
    a = q[support].T
    n = len(support)
    pure = linprog(np.zeros(n), A_eq=np.vstack([a, np.ones(n)]),
                   b_eq=np.r_[np.zeros(a.shape[0]), 1], bounds=[(0, None)] * n, method="highs")
    bad = []
    for k in range(len(q)):
        r = linprog(np.zeros(n), A_ub=-np.ones((1, n)), b_ub=[-2], A_eq=a, b_eq=-q[k],
                    bounds=[(0, None)] * n, method="highs")
        if r.status in (0, 3):
            bad.append(k)
    return {"pure_invariant": pure.status == 0, "dangerous": bad,
            "flat_all_orders": pure.status != 0 and not bad}


def analyse(data: dict) -> dict:
    """Everything of R561-R563 from the stored spectrum (labels, real weights, sectors)."""
    labs = [tuple(tuple(x) for x in lb) for lb in data["labels"]]
    q = np.array(data["q12"], dtype=float) / 12
    s3 = tuple(data["su3"])
    dec = su3_irreps(labs, s3)
    n3 = net(dec)
    nf = len(labs[0])
    sing = lambda facs: [all(not any(lb[f]) for f in facs) for lb in labs]  # noqa: E731
    fi_g0 = fi_lp(q, sing(range(nf)))
    fi_s3 = fi_lp(q, sing(s3))
    ff = f_flat_all_orders(q, fi_s3["support"]) if fi_s3["feasible"] else None
    bounds = {(i, j): quark_doublet_bound(dec, i, j) for i in range(3) for j in range(3) if i != j}
    return {"irreps": dec, "net": n3, "trinification": trinification_count(n3),
            "fi_g0": fi_g0, "fi_su3cubed": fi_s3, "f_flat": ff, "nQ_bound": bounds}


def to_data(sp_: dict) -> dict:
    labs = [lb for s in sp_["labs"] for lb in sp_["labs"][s]]
    sectors = [s for s in sp_["cw"] for _ in sp_["cw"][s]]
    q = real_weights(sp_["cw"])
    assert np.max(np.abs(12 * q - np.rint(12 * q))) < 1e-5  # weights in (1/12) Z
    return {"factors": sp_["factors"], "su3": su3_factors(sp_), "labels": labs,
            "sectors": sectors, "q12": np.rint(12 * q).astype(int).tolist()}


if __name__ == "__main__":  # pragma: no cover
    import json
    import sys
    import time

    t0 = time.time()
    print(levels())
    d = to_data(spectrum())
    if len(sys.argv) > 1:
        json.dump(d, open(sys.argv[1], "w"))
    r = analyse(d)
    print({k: v for k, v in r.items() if k != "irreps"})
    print("time", round(time.time() - t0, 1))
