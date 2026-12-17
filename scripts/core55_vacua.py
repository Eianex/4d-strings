"""core-55 (R904-R906): the full vacua of P50a / P50b from the converged singlet vacua of
scripts/core55_search.py: Phi-sector roots (phi_sector), full warm-started solve with the
(Phi Phibar)^p dressings (pmax = 3), adjoint masses, X-boson scale, vector-like mass matrices
(D, L, Q, U, E) with O(1) coefficients (seed 0), and the light-state count.

    python scripts/core55_vacua.py P50a 6 local/core55/union_P50a_d6.json \
        local/core55/vacua_P50a.json
"""

import json
import sys

import numpy as np

from strings4d import core_fiftyfive as m

G = 0.7
M_S = 5.0e17


def main(name, dmax, inp, out, nmax=40):
    cx = m.ctx(name)
    cat = m.catalogue(cx, dmax)
    var = cat["var"]
    res = [r for r in json.load(open(inp))["res"] if r["converged"]][:nmax]
    rows = []
    for r in res:
        sv = {int(k): complex(*v) for k, v in r["s"].items()}
        W3 = m.superpotential(r["support"], cat, seed=0, pmax=3)
        ps = m.phi_sector(m.f_structures(sv, W3))
        for kind in ("symmetric", "split"):
            for pt in ps[kind]:
                v = m.solve_from(W3, sv, pt["A"], pt["B"])
                if not v.get("converged"):
                    continue
                A, B = v["A"], v["B"]
                svals = {var[k][0]: x for k, x in v["s"].items()}
                mats = m.pair_mass_matrices(cx, svals, A, B, dmax=3, seed=0)
                spec = m.mass_spectrum(mats, M_S)
                tv = m.term_values(v, W3)
                rows.append({
                    "fields": r["fields"], "kind": kind, "resid": v["resid"],
                    "absA": abs(A), "absB": abs(B), "max_s": v["max_abs_s"],
                    "min_s": v["min_abs_s"], "max_phi": float(max(abs(A), abs(B)) ** 0.5),
                    "m8_GeV": v["m8"] * M_S, "m3_GeV": v["m3"] * M_S,
                    "MX_GeV": float(np.sqrt(2) * G * abs(np.sqrt(A) - np.sqrt(B)) * M_S),
                    "max_term": float(tv.max()),
                    "spectrum": {k: {"min_GeV": min(x["sv_GeV"]) if x["sv_GeV"] else None,
                                     "max_GeV": max(x["sv_GeV"]) if x["sv_GeV"] else None,
                                     "n_pairs": x["n_pairs"],
                                     "n_below_1e14": sum(1 for y in x["sv_GeV"] if y < 1e14)
                                     + x["n_pairs"] - len(x["sv_GeV"])}
                                 for k, x in spec.items()}})
                s = rows[-1]
                print(kind, r["fields"], f"A {s['absA']:.3f} B {s['absB']:.3f} "
                      f"maxs {s['max_s']:.2f} m8 {s['m8_GeV']:.2e} MX {s['MX_GeV']:.2e}",
                      {k: (x["n_below_1e14"], f"{x['min_GeV'] or 0:.1e}")
                       for k, x in s["spectrum"].items()}, flush=True)
        json.dump(rows, open(out, "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv
    main(a[1], int(a[2]), a[3], a[4])
