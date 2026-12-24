# ruff: noqa: E501
"""Everything about one set of vevs: exact D-flatness, orders, ranks, mu term, forces (a2cubed-flat).

Orders up to KMAX use all rules (a2cubed_flat_lib.py); for the mu term, the sextet and the triplet the search goes on
to FAR vevs with the rules S and R alone (integer program), so those orders are lower bounds.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE FIELDS H SET.json KMAX FAR [OUT.json NAME]
"""

import json
import sys
from math import exp, log, pi
from pathlib import Path

import a2cubed_flat_descend as de
import a2cubed_flat_forces as ff
import a2cubed_flat_lib as fl
import a2cubed_flat_masses as fm
import a2cubed_flat_search as fs
import numpy as np

FI = 1 / (48 * pi**2)


def light_modes(m, rank):
    """Weights of the light H_u (left null vector) on the fields H."""
    u = np.linalg.svd(m)[0]
    return np.abs(u[:, rank:]) ** 2


def evaluate(path, h, name, kmax, far, seeds=20):
    f, on = fl.Fields(path), sorted(json.load(open(name)))
    pt = fs.exact_point(f, on)
    res = {"vevs": len(on), "D-flat, exact": pt is not None, "unbroken": fl.unbroken(f, on)}
    m = fm.Masses(f, on, kmax)
    low, ks = m.low, {}
    for n, (p, q) in fm.PAIRS.items():
        a, b = f.of[p], f.of[q]
        o = [
            [
                next((k for k in range(1, kmax + 1) if m.terms[n, i, j].get(k)), 0)
                if (n, i, j) in m.terms
                else 0
                for j in b
            ]
            for i in a
        ]
        ks[n] = ff.exponents(o)
        res[f"orders {n}"] = ks[n]
    mu = {int(j): de.order(f, on, (h, low[j]), far) for j in f.of["L"]}
    res["mu term of the light H_u, vevs"] = {
        str(j): None if t is None else t if t == "time" else [len(t), f.right((h, low[j], *t))]
        for j, t in mu.items()
    }
    res["mu entries up to kmax"] = sum(
        len(x) for (n, i, _), t in m.terms.items() if n == "L" and i == h for x in t.values()
    )
    for n in "ST":
        i, j = f.of[fm.PAIRS[n][0]][0], low[f.of[fm.PAIRS[n][1]][0]]
        if ks[n] == [None]:
            t = de.order(f, on, (i, j), far)
            res[f"far order {n}"] = t if t in (None, "time") else len(t)
            ks[n] = [len(t) if t and t != "time" else None]
    c = [z for z in ks["L"] if z is not None]
    pairs = dict(ks, L=c + [None] * (8 - len(c)))  # the ninth pair is the Higgs pair
    res["forces, orders"] = dict(
        zip(("miss", "eps", "1/alpha_st", "susy GeV"), ff.miss(pairs), strict=True)
    )
    sizes, draws = [], []
    for s in range(seeds):
        rng = np.random.default_rng(s)
        v0 = {
            i: (FI * float(pt[i]) * rng.uniform(0.3, 3)) ** 0.5 * np.exp(2j * pi * rng.random())
            for i in on
        }
        v, bad = fm.flat_point(f, v0, FI)
        assert bad < 1e-6
        sizes.append(np.abs(list(v.values())))
        sv, rk = {}, {}
        for n in fm.PAIRS:
            sv[n] = np.linalg.svd(m.matrix(n, v, rng), compute_uv=False)
            unit = {i: np.exp(0.2 * rng.normal() + 2j * pi * rng.random()) for i in on}
            w = m.matrix(n, unit, rng)
            rk[n] = int(np.linalg.matrix_rank(w, tol=1e-8))
            if n == "L":
                res["weight of the coupled H_u in the light one"] = np.round(
                    light_modes(w, rk[n])[f.of["H"].index(h)], 3
                ).tolist()
        draws.append((sv, rk))
    res["numerical rank, k <= kmax"] = draws[0][1]
    assert all(d[1] == draws[0][1] for d in draws)
    z = np.array(sizes)
    res["vevs in M_s, least median largest"] = [
        float(f"{q:.3g}") for q in (z.min(), np.median(z), z.max())
    ]
    res["median singular values, M_s"] = {
        n: [float(f"{q:.1e}") for q in np.median([d[0][n] for d in draws], 0)] for n in fm.PAIRS
    }
    return res, pairs


def main(path, h, name, kmax, far, out=None, tag=None):
    res, pairs = evaluate(path, int(h), name, int(kmax), int(far))
    grid = [exp(x) for x in np.linspace(log(0.03), log(0.5), 12)]
    n, c, r = ff.tuned(pairs, grid, most=2)
    res["tuned copies for miss <= 0.5"] = {
        "number": n, "copies (type, order)": c, "miss, eps, 1/alpha_st, susy, masses": r,
    }  # fmt: skip
    for k, v in res.items():
        print(" ", k, v)
    if out:
        p = Path(out)
        d = json.loads(p.read_text()) if p.exists() else {}
        d[tag] = res
        p.write_text(json.dumps(d, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
