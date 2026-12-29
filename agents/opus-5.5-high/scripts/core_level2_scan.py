# ruff: noqa: E501, E741
r"""CORE-15, first part: the 441 strings of core_families_h read at levels (2, 2, 10/3), k_Y / k_2 = 5/3  (R10980-R10999).

For every string and every reading with whole charges and exactly three net families (mirrors allowed): do light neutral fields join the two copies of colour AND of the weak force; is there a cubic term H Q u, L Q d;
and, with every neutral field on and one random number for each cubic term (an UPPER bound), how many extra pairs become heavy and how many up masses are left between the light Q, u, H.
    python core_level2_scan.py OUT.pkl [first last]
"""
import json
import pickle
import sys
import time
from collections import Counter

import numpy as np
from core_families import comps, group, readings, residue
from core_families_h import e6_elements
from core_families_model import FAMILY, flat, kind
from core_families_states import build, chirals, irreps, nice, sm_labels
from sixth_susy_engine import cubics


def kinds(lab, g):
    t = {}
    return np.array([t.get(y) or t.setdefault(y, kind(y, g) or "x") for y in lab])


def count(ty, cu, name):
    if not len(cu):
        return 0
    x = [n for n in name]
    t = ty[cu]
    return int(sum(((t[:, i] == x[0]) & (t[:, j] == x[1]) & (t[:, k] == x[2])).sum() for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))))


def null(M):
    """Orthonormal basis (columns) of {x : M x = 0}."""
    u, s, vh = np.linalg.svd(M)
    return vh[int((s > 1e-9).sum()):].T.conj()


def components(lab, g):
    """One colour and weak component of every field: positions of the states in it; the mirror is the opposite weight."""
    q = np.array([0, 1, 1, 1]) * g
    at = lambda y: [i for i, z in enumerate(lab) if z == tuple(int(a) for a in y)]   # noqa: E731
    #        W weight inside a representation: w = Y + (2 d1 + d2) / 3 + t / 2, all numbers times g
    w = lambda y6, d1, d2, t: round(y6 / 6 + (2 * d1 + d2) / 3 + t / 2)   # noqa: E731
    out = {"Q": q}
    out["u"] = g * np.array([0, -1, 0, w(-4, 0, -1, 0)])
    out["d"] = g * np.array([0, -1, 0, w(2, 0, -1, 0)])
    out["H"] = g * np.array([0, 0, -1, w(3, 0, 0, -1)])
    out["L"] = g * np.array([0, 0, -1, w(-3, 0, 0, -1)])
    out["e"] = g * np.array([0, 0, 0, 1])
    out["Hq"] = g * np.array([0, 0, -1, w(3, 0, 0, -1)])
    r = {k: at(v) for k, v in out.items()}
    r |= {k + "b": at(-v) for k, v in out.items()}
    return r


def tables(ch, cu):
    """Cubic terms as {(i, j): [(l, number)]}."""
    T = {}
    for n, t in enumerate(cu):
        for a, b, c in {(t[0], t[1], t[2]), (t[0], t[2], t[1]), (t[1], t[0], t[2]), (t[1], t[2], t[0]), (t[2], t[0], t[1]), (t[2], t[1], t[0])}:
            T.setdefault((int(a), int(b)), []).append((int(c), n))
    return T


def light(ch, cu, lab, g, coef=None, v=None, seed=1):
    """{pair: (fields, mirrors, heavy)}, number of up and down masses among light Q, u, d and light doublets."""
    rng = np.random.default_rng(seed)
    coef = rng.normal(size=len(cu)) if coef is None else coef
    if v is None:
        v = np.where([y == (0, 0, 0, 0) for y in lab], rng.normal(size=len(ch)), 0)
    T, c, out, K = tables(ch, cu), components(lab, g), {}, {}
    def mat(a, b):
        M = np.zeros((len(a), len(b)), complex)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                M[i, j] = sum(coef[n] * v[l] for l, n in T.get((x, y), []))
        return M
    # L and H: mirrors of each other
    for f in ("Q", "u", "d", "e", "H"):
        M = mat(c[f], c[f + "b"])
        K[f] = null(M.T) if M.size else np.eye(len(c[f]))
        K[f + "b"] = null(M) if M.size else np.eye(len(c[f + "b"]))
        out[f] = len(c[f]), len(c[f + "b"]), len(c[f]) - K[f].shape[1]
    def yuk(f, h, KH):
        """One generic light doublet."""
        if not KH.shape[1]:
            return 0
        x = KH @ np.random.default_rng(2).normal(size=KH.shape[1])
        M = np.zeros((len(c["Q"]), len(c[f])), complex)
        for i, a in enumerate(c["Q"]):
            for j, b in enumerate(c[f]):
                M[i, j] = sum(coef[n] * x[h.index(l)] for l, n in T.get((a, b), []) if l in h)
        return int(np.linalg.matrix_rank(K["Q"].T @ M @ K[f], tol=1e-9))
    # the down doublet has the charge of L: component opposite to Q
    ld = [i for i, z in enumerate(lab) if z == tuple(int(a) for a in components_L(g))]
    Hu = c["H"]
    up = yuk("u", Hu, K["H"])
    # light combinations of L in the component t = -g: same mass matrix as the other component, recomputed with H at t = +g
    hu = [i for i, z in enumerate(lab) if z == tuple(int(a) for a in -components_L(g))]
    M = mat(ld, hu)
    KL = null(M.T) if M.size else np.eye(len(ld))
    down = yuk("d", ld, KL)
    return out, up, down


def components_L(g):
    return g * np.array([0, 0, -1, round(-3 / 6 - 1 / 2)])


if __name__ == "__main__":
    X = {k[2]: k for k in e6_elements()}
    rows = json.load(open("../data/core_families_h.json"))
    lo, hi = map(int, sys.argv[2:4]) if len(sys.argv) > 3 else (0, len(rows))
    out, fam = [], {k: 3 * n for k, n in FAMILY.items()}
    for n, d in list(enumerate(rows))[lo:hi]:
        t0 = time.time()
        k1, k2 = tuple(d["h"][0]), tuple(d["h"][1])
        S = build(k1, k2, X[d["h"][2][2]], d["t"])
        S.fac = comps(S.roots())
        assert group(S.roots()) == d["group"]
        readings(S, levels=[(2, 2)])
        rec = {"n": n, "h": d["h"], "t": d["t"], "group": d["group"], "vac": list(d["left vacuum"].values()), "readings": len(S.three), "kinds": []}
        if S.three:
            ch = chirals(S)
            P = np.array([p for _, p, _, _ in ch])
            cu, seen = None, {}
            for _k3, _k2, _kY, A, B, W in S.three:
                neutral = np.abs(np.c_[sum(P @ x.T for x in A), sum(P @ y for y in B), P @ W]).max(1) < 1e-6
                N = P[neutral]
                lk = tuple(int((np.abs(N @ x) > .5).any(1).sum()) for x in (A[0].T, B[0][:, None]))
                if min(lk) == 0:
                    seen[lk] = seen.get(lk, 0) + 1
                    continue
                if cu is None:
                    cu = np.array(cubics(ch), int).reshape(-1, 3)
                lab = sm_labels(P, A, B, W)
                r = irreps(lab)
                g = 1 if r.get((0, 1, 1, 1), 0) > r.get((1, 0, 1, -1), 0) else -1
                ty = kinds(lab, g)
                key = lk, count(ty, cu, ["H", "Q", "u"]), count(ty, cu, ["L", "Q", "d"]), tuple(sorted(Counter(ty).items()))
                if key in seen:
                    seen[key] += 1
                    continue
                seen[key] = 1
                res = residue(S, A, B, W)
                exact = res in (fam, {k: -m for k, m in fam.items()})
                o = {"key": key, "exact": exact, "fields": nice({(a2, a1, t, -y): v for (a1, a2, t, y), v in r.items()} if g < 0 else r), "read": (A, B, W, g)}
                if key[1] and exact:
                    o["light"] = light(ch, cu, lab, g)
                    if o["light"][1]:
                        o["D"] = flat(S, P, lab, A, B, W)
                rec["kinds"].append(o)
            rec["seen"] = {str(k): v for k, v in seen.items()}
        out.append(rec)
        K = [o for o in rec["kinds"] if o["exact"]]
        print(n, d["h"], d["t"], "|", d["group"], "|", rec["vac"], "| three:", len(S.three), "| joined:", len(K), "| HQu:", sum(o["key"][1] > 0 for o in K), "| light top:", sum(o.get("light", (0, 0))[1] > 0 for o in K), f"| {time.time() - t0:.0f} s", flush=True)
        for o in sorted((o for o in K if o.get("light", (0, 0))[1]), key=lambda o: o["fields"].get("Qb", 0) + o["fields"].get("ub", 0))[:3]:
            print("     ", o["fields"], o["key"][:3], o["light"], "D", o["D"], flush=True)
        if n % 20 == 0:
            pickle.dump(out, open(sys.argv[1], "wb"))
    pickle.dump(out, open(sys.argv[1], "wb"))
