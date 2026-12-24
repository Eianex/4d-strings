# ruff: noqa: E501
"""Forces with the masses that a set of vevs really gives, and the least tuning that repairs them (a2cubed-flat).

`miss(eps)`: masses M_s eps^k for a few fixed eps. `draws`: singular values at D-flat points of the size fixed by the
Fayet-Iliopoulos term, random coefficients of modulus 1/3..3. `tuning`: every copy may be moved by hand from its
median mass, within [superpartners, M_s]; the least total number of decades (linear program) for miss <= 0.5.
`all_orders`: which entries of the H_u - L matrix can exist with at most FAR vevs by the rules G, S, R only; its
largest matching bounds the rank at those orders.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE FIELDS H SET.json KMAX FAR [OUT.json NAME]
"""

import json
import sys
from math import log, pi
from pathlib import Path

import a2cubed_flat_descend as de
import a2cubed_flat_forces as ff
import a2cubed_flat_lib as fl
import a2cubed_flat_masses as fm
import a2cubed_flat_search as fs
import numpy as np
from scipy.optimize import linprog

FI = 1 / (48 * pi**2)


def grid_miss(sv):
    """Least miss for masses given in units of M_s: {type: list}."""
    copies = [(np.array(ff.DB[n], float), max(v, 1e-30)) for n, s in sv.items() for v in s]
    b = np.array([c[0] for c in copies])
    u = np.array([-log(min(c[1], 1.0)) for c in copies])
    return min(
        (float(np.abs(r - np.minimum(u, log(m / t)) @ b / 2 / pi).max()), float(x), float(t))
        for x, t, m, r in ff.NEED
    )


def tuning(sv, limit=0.5):
    """Least total decades moved by hand and the moves."""
    names = [(n, i) for n, s in sv.items() for i in range(len(s))]
    b = np.array([ff.DB[n] for n, _ in names], float)
    u = np.array([-log(min(sv[n][i], 1.0)) for n, i in names])
    best = (9e9,)
    for x, t, m, r in ff.NEED:
        top, k = log(m / t), len(names)
        u0 = np.minimum(u, top)
        rest = r - u0 @ b / 2 / pi
        a = np.hstack([b.T, -b.T]) / 2 / pi
        q = linprog(
            np.ones(2 * k),
            np.vstack([a, -a]),
            np.concatenate([rest + limit, limit - rest]),
            bounds=[*((0, top - z) for z in u0), *((0, z) for z in u0)],
        )
        if q.status == 0 and q.fun / log(10) < best[0]:
            d = q.x[:k] - q.x[k:]
            best = (
                q.fun / log(10), float(x), float(t),
                [(n, i + 1, f"{m * np.exp(-z):.1e} -> {m * np.exp(-z - e):.1e} GeV")
                 for (n, i), z, e in zip(names, u0, d, strict=True) if abs(e) > 1e-3],
            )  # fmt: skip
    return best


def main(path, h, name, kmax, far, out=None, tag=None):
    f, on, h, far = fl.Fields(path), sorted(json.load(open(name))), int(h), int(far)
    m, pt, res = fm.Masses(f, on, int(kmax)), fs.exact_point(f, on), {}
    hs, ls = f.of["H"], f.of["L"]
    pat = np.zeros((len(hs), len(ls)), int)
    for a, i in enumerate(hs):
        for b, j in enumerate(ls):
            t = de.order(f, on, (i, m.low[j]), far)
            assert t != "time"
            pat[a, b] = 0 if t is None else len(t)
    res["least vevs of the H_u - L entries, rules G S R"] = pat.tolist()
    res["largest matching"] = fm.matching(pat > 0)
    draws, weight = [], []
    for s in range(100):
        rng = np.random.default_rng(1000 + s)
        v0 = {
            i: (FI * float(pt[i]) * rng.uniform(0.3, 3)) ** 0.5 * np.exp(2j * pi * rng.random())
            for i in on
        }
        v, bad = fm.flat_point(f, v0, FI)
        assert bad < 1e-6
        mats = {n: m.matrix(n, v, rng) for n in fm.PAIRS}
        sv = {n: np.linalg.svd(z, compute_uv=False).tolist() for n, z in mats.items()}
        weight.append(float(np.abs(np.linalg.svd(mats["L"])[0][hs.index(h), -1]) ** 2))
        res.setdefault("lightest L-H singular value, largest draw", 0)
        res["lightest L-H singular value, largest draw"] = max(
            sv["L"][-1], res["lightest L-H singular value, largest draw"]
        )
        sv["L"] = sv["L"][:-1]
        draws.append(sv)
    res["weight of the coupled H_u in the lightest, min median"] = [
        min(weight),
        float(np.median(weight)),
    ]
    w = sorted(grid_miss(s)[0] for s in draws)
    res["miss of 100 draws: least, median, largest"] = [round(w[i], 2) for i in (0, 50, 99)]
    med = {n: np.median([d[n] for d in draws], 0).tolist() for n in fm.PAIRS}
    res["median masses / M_s"] = {n: [float(f"{z:.1e}") for z in s] for n, s in med.items()}
    res["miss with the median masses"] = grid_miss(med)
    res["least tuning: decades, 1/alpha_st, susy, moves"] = tuning(med)
    ks = {
        n: ff.exponents(
            [
                [
                    next((k for k in range(1, int(kmax) + 1) if m.terms[n, i, j].get(k)), 0)
                    if (n, i, j) in m.terms
                    else 0
                    for j in f.of[q]
                ]
                for i in f.of[p]
            ]
        )
        for n, (p, q) in fm.PAIRS.items()
    }
    ks["L"] = ks["L"][:8]
    res["orders"] = ks
    res["miss for eps = 0.05, 0.1, 0.2, 0.3"] = [
        round(ff.miss(ks, [e])[0], 2) for e in (0.05, 0.1, 0.2, 0.3)
    ]
    for k, v in res.items():
        print(" ", k, v)
    if out:
        p = Path(out)
        d = json.loads(p.read_text()) if p.exists() else {}
        d.setdefault(tag, {})["natural"] = res
        p.write_text(json.dumps(d, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
