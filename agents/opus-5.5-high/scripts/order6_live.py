# ruff: noqa: E501, E731, E741
"""The Z3 x Z3 models that pass everything asked (task order6): where the families sit, one exact D = 0 solution in whole numbers, cubic top. Writes data/order6_live.json."""

import json
import pickle
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import order6_class as cl
import order6_close as K
import order6_residual as R
from order6_z36_end import prep
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parents[1] / "data" / "order6_live.json"


def monomial(p, t):
    """Whole numbers n >= 1 (12 p integer) and c > 0 with sum n p + c t = 0, exactly."""
    M = np.c_[p.T, t]
    r = linprog(np.ones(M.shape[1]), A_eq=M, b_eq=np.zeros(16), bounds=[(1, None)] * M.shape[1], method="highs")
    assert r.status == 0
    q = [Fr(x).limit_denominator(2000) for x in r.x]
    den = np.lcm.reduce([x.denominator for x in q])
    n = [int(x * den) for x in q]
    assert min(n) > 0 and all(sum(a * b for a, b in zip(row, n, strict=True)) == 0 for row in np.rint(12 * M).astype(int).tolist())
    return n


if __name__ == "__main__":
    with open("/tmp/order6/z33residual.pkl", "rb") as f:
        res = pickle.load(f)
    out, seen = [], set()
    for r, P, a, b, m in res:
        ok = {k: v for k, v in (m or {}).items() if k != "nothing switched on" and k[1] and k[2] == 0 and isinstance(k[3], tuple)}
        if not ok:
            continue
        w, J, c, S, Y, den = R.model([np.array(p) for p in P], a, b, r[5])
        rows, sing, base = prep(w, J, c, S, Y * den, den)
        so, _ = cl.solve(rows, sing, base, cap=3_000_000, e_last=True)
        one = np.nonzero((so["cls"]["Q"] == 1) & (so["cls"]["u"] == 1) & (so["cls"]["Hu"] == 0))[0]
        G, Ks = so["G"][one], so["Ks"]
        while G.shape[1] < Ks.shape[1]:
            G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
        sv, sk, si = (np.array([s[i] for s in sing]) for i in range(3))
        t = (w * J[:, 6][:, None]).sum(0) / 6
        best = None
        for g in G:
            on = (sk + Ks @ g) % 4 == 0
            u, inv = np.unique(sv[on], axis=0, return_inverse=True)
            s, fi = K.support(u / 12, t)
            if not fi or np.linalg.matrix_rank(u[s]) < 12:
                continue
            mm = R.massless(w, J, c, S, Y, den, {"G": g[None], "Ks": Ks}, sing)
            k = next(iter(mm))
            if k[1] and k[2] == 0 and isinstance(k[3], tuple) and (best is None or s.sum() < len(best[0])):
                best = (u[s], monomial(u[s] / 12, t), k)
        d = np.rint(w @ K.T.T / 6).astype(int)
        y = w @ Y
        where = {}
        for nm, q in {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}.items():
            s = ((d == q[:3]).all(1) & (abs(y - q[3]) < 1e-6)).astype(int) - ((d == (q[1], q[0], q[2])).all(1) & (abs(y + q[3]) < 1e-6))
            n = Counter()
            for sec, v in zip(J[:, 0].tolist(), (s * J[:, 6]).tolist(), strict=True):
                n["points" if sec in (1, 2) else "planes" if sec == 0 else "other"] += v
            where[nm] = {k: v for k, v in n.items() if v}
        e = {"P1,P2,A x2": [np.rint(2 * np.array(p)).astype(int).tolist() for p in P], "torsion": [a, b], "Y": r[5], "k_Y": r[7], "group": r[13], "id": list(r[:5]), "net matter by place": where, "gauge elements": int(len(so["G"])), "vacua that pass": f"{sum(ok.values())} of {sum(m.values())}", "operators": list(next(iter(ok))[3])}
        if best:
            e |= {"states switched on (12 p)": best[0].tolist(), "powers": best[1]}
        key = (e["group"], json.dumps(e["id"]), json.dumps(e["net matter by place"], sort_keys=True), e["gauge elements"])
        if key in seen:
            continue
        seen.add(key)
        out.append(e)
        print(e["id"], e["group"], where, "states on", None if not best else len(best[1]), e["vacua that pass"], flush=True)
    OUT.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print(len(out), OUT.stat().st_size)
