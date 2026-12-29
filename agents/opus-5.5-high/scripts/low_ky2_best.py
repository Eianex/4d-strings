# ruff: noqa: E501, E741
r"""The strings with k_Y = 67/45 and three Majorana neutrinos: one set of fields that does everything at once, hidden SU(5) whole  (task low-ky-2, step 3)

Integer programme (low_ky_m39.programme) with D = 0, no lonely F term (terms of W up to degree DEG), up and down terms on; every U(1) that acts on the known matter must be broken: fields charged under what is left are asked for until nothing is left.
With that set: orders by the exact integer programme m33_orders.least (up to 12 values) for N N, L N H_u, Yukawas, uude, QQQL, udd; masses of all pairs with the size of each value; forces; Majorana masses; proton.
Checks: anomalies, three families, k_Y, momenta of each term by exact integers.
Run: python low_ky2_best.py HIT.json OUT.json
"""
import itertools
import json
import sys

import numpy as np
from low_ky2_hit import forces
from low_ky2_m39 import LIMIT, UNIT, X0
from low_ky_m39 import programme, sized
from low_ky_orders import Light
from low_ky_pass import left
from m33_orders import Terms, least
from sixth_lattices_parity import charge_rules, neutrinos
from sixth_lattices_tests import model
from sixth_susy_parity import Even, parities

TOP, DEG = 12, 6                                                        # DEG: degree of the terms of W that may cancel a lonely one; with 5 no string has a set that breaks the last U(1)


class Exact:
    """Input of m33_orders.least."""

    def __init__(self, M):
        S = np.vstack([M.c, M.w])
        out = np.eye(M.P.shape[1]) - np.linalg.pinv(S) @ S
        self.w = M.P.shape[1]
        self.X, self.Xs = 72 * M.X, 72 * np.c_[M.P @ out, M.k, M.h]


def anomaly(M):
    rng, A, worst = np.random.default_rng(3), M.P.sum(0), 0.
    B = np.linalg.pinv(M.P, 1e-9) @ M.P
    for _ in range(4):
        x = rng.normal(size=len(A)) @ B
        worst = max(worst, abs(((M.P @ x)**3).sum() - (x @ x) * (A @ x) / 4))
    return float(worst)


def vacuum(M, odd, keep, floor):
    """(status, set) with every U(1) on known matter broken."""
    v, a = Even(M, odd, keep).prepare(), M.at
    on = [int(f) for k in v.i for f in v.kinds[k]]
    T = Terms(Light(M), on, 3)
    f = lambda n, q=True: [int(i) for i in a[n][odd[a[n]] == q]]        # noqa: E731
    Hu, Hd = f("Hu-", False), f("L+", False)
    assert len(Hu) == len(Hd) == 1
    mon = lambda A, B, H, t: [q for x in A for y in B for z in T.coupled((x, y, H[0]), lo=0, top=t).values() for q in z]   # noqa: E731
    need = {"up": mon(f("Q+"), f("u"), Hu, 1), "down": mon(f("Q-"), f("d"), Hd, 1), "lepton": mon(f("L-"), f("e"), Hd, 1)}
    need = {k: x for k, x in need.items() if () not in x}
    for n in range(12):
        st, x = programme(M, on, need, -1, floor, deg=DEG)
        if x is None:
            return st, None, v, on
        w = Even(M, odd, keep)
        w.p, w.i = M.P[sorted(x)], slice(None)
        if left(w)[1] == 0:
            return st, x, v, on
        s = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
        B = s[2][s[1] > 1e-6]
        g = [r for r in M.g if np.abs(w.p @ r).max() < 1e-6]
        s = np.linalg.svd(np.vstack([M.c, M.w, M.Y[None], w.p, *([np.array(g)] if g else [])]) @ B.T)
        k = s[2][int((s[1] > 1e-6).sum()):] @ B
        need[f"break {n}"] = [(i,) for i in on if np.abs(M.P[i] @ k.T).max() > 1e-6]
    return -1, None, v, on


def study(M, d, m, keep):
    odd, a, r = None, M.at, {"kept": keep}
    _, X, _ = parities(M)
    odd = (X @ np.array(m["z"]) % 2).astype(bool)
    f = lambda n, q=True: [int(i) for i in a[n][odd[a[n]] == q]]        # noqa: E731
    for floor in (2., 1.5, 1., .5, .2, .05):
        st, x, v, on = vacuum(M, odd, keep, floor)
        if x:
            break
    else:
        return r | {"set": None}
    w = Even(M, odd, keep)
    w.p, w.i = M.P[sorted(x)], slice(None)
    r |= {"set": x, "least X": floor, "U(1) left, on known matter": left(w), "fields D = 0 allows": len(on)}
    from relations16_forced import Torus
    w.T, w.i, w.memo = Torus(w.p, w.A), list(range(len(x))), {}
    r["Majorana rank by charges with this set"] = neutrinos(w, odd)
    r["rules with this set"] = charge_rules(w, odd)
    S, E, lg = sized(M, odd, x, w), Exact(M), {i: 1 + np.log(max(y, 1e-3) / 6) / 2 / np.log(.56) for i, y in x.items()}
    r["exponents of the pairs"] = {k: [round(t, 1) for t in n] for k, (_, _, n) in S.items() if n}
    r["miss factor 10, 3"] = forces(d["kY"], S)
    r["mean exponent of one value"] = round(float(np.mean(list(lg.values()))), 2)
    G = sorted(x)
    L, N, H, Hd = f("L-"), f("N"), f("Hu-", False)[0], f("L+", False)[0]
    tab = lambda A, B, h=(), t=TOP, one=False: [[least(E, (p, q, *h), G, t, one, 20) for q in B] for p in A]   # noqa: E731
    r["Q u H_u"] = tab(f("Q+"), f("u"), (H,))
    r["Q d H_d"] = tab(f("Q-"), f("d"), (Hd,))
    r["L e H_d"] = tab(L, f("e"), (Hd,))
    r["mu"] = least(E, (H, Hd), G, TOP, True, 20)
    if len(N) < 6:
        r["N N"], r["L N H_u"] = tab(N, N), tab(L, N, (H,), TOP, True)
    r["L L H_u H_u"] = tab(L, L, (H, H), TOP, True)
    Dm, De = f("~d", False), f("d", False)
    r["D ~D"] = tab(De, Dm)
    r["Q Q ~D"] = {str(h): tab(f("Q+"), f("Q+"), (h,), 8, True) for h in Dm}
    r["Q L D"] = {str(h): tab(f("Q+"), L, (h,), 8, True) for h in De}
    r["u e ~D"] = {str(h): tab(f("u"), f("e"), (h,), 8, True) for h in Dm}
    r["u d D"] = {str(h): tab(f("u"), f("d"), (h,), 8, True) for h in De}
    r["uude"] = {str(k): least(E, k, G, 6, True, 20) for k in itertools.product(f("u"), f("u"), f("d"), f("e")) if k[0] <= k[1]}
    r["QQQL"] = {str(k): least(E, k, G, 6, True, 20) for k in itertools.product(*[f("Q+")] * 3, L) if k[0] <= k[1] <= k[2]}
    r["uude, least m_S^2/m_f (GeV) if flavours were the worst ones"] = {n: float(f"{.56**(n * r['mean exponent of one value']) / (UNIT / (4 * np.pi / X0)) / X0 / 4 / np.pi / LIMIT:.2g}") for n in range(7)}
    return r


if __name__ == "__main__":
    out = []
    for d in json.load(open(sys.argv[1])):
        M = model("a4", d | {"y": np.array(d["y"]), "V": tuple(d["V"])})
        e = {"V": d["V"], "k_Y": d["kY"], "anomaly violation": anomaly(M), "chirals": len(M.ch), "models": []}
        for m in d["models"]:
            for keep in (["A4:3"], []):
                r = study(M, d, m, keep)
                e["models"].append(r | {"z": m["z"]})
                print(d["V"], flush=True)
                for k, x in r.items():
                    print("  ", k, ":", x, flush=True)
                if r["set"]:
                    break
        out.append(e)
        json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"), default=str)
        print({k: x for k, x in e.items() if k != "models"}, flush=True)
