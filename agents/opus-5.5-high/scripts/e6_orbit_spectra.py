"""Gauge vectors and theta^1 families of the seven transposition orbits on N(E6^4) (R6023).

Representatives (plane K, twist w) of dot's cover of the 600 marked planes, commit a88fc73e, are in
agents/opus-5.5-high/data/e6_transposition_orbits.json. For the first chiral shift of each one, the
exact engine (front_b39.readout) gives the massless vectors and the 27 family charges. The roots
are only seen through their projection on the six-dimensional lattice I. `clusters` groups them
into sets that are not mutually orthogonal, and counts for how many families each set is nonzero.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit_spectra.py [orbit ...]
"""

import json
import sys
from collections import Counter
from pathlib import Path

import sympy as sp

from strings4d import front_b25 as f25
from strings4d import front_b39 as f39
from strings4d.niemeier_completion import GluedModelNiemeier

DATA = Path(__file__).resolve().parents[1] / "data/e6_transposition_orbits.json"


def model(rec):
    k = sp.Matrix([[sp.Rational(x) for x in r] for r in rec["plane"]])
    return GluedModelNiemeier("E6^4", k.row(0), k.row(1), sp.Matrix(rec["twist"]))


def clusters(r):
    """[(root norms, distinct nonzero weights and families per weight)] of each root cluster."""
    gi = r["gram"].inv()
    roots = [sp.Matrix([list(c)]) for c in r["roots"]]
    fam = [sp.Matrix([list(q)]) for q, n in r["net"].items() if n == 3]
    left, out = set(range(len(roots))), []
    while left:
        group = [left.pop()]
        for i in group:
            near = {j for j in left if (roots[i] * gi * roots[j].T)[0] != 0}
            left -= near
            group += near
        w = Counter(tuple((q * gi * roots[i].T)[0] for i in group) for q in fam)
        charged = {k: n for k, n in w.items() if any(k)}
        norms = Counter(str((roots[i] * gi * roots[i].T)[0]) for i in group)
        out.append((dict(norms), sum(charged.values()), sorted(charged.values())))
    return sorted(out, key=str), len(fam)


def main(which):
    for i, rec in enumerate(json.loads(DATA.read_text())):
        if which and i not in which:
            continue
        m = model(rec)
        shifts = f25.chiral_shifts(m)
        r = f39.readout(m, next(iter(shifts.values())))
        assert r["anomaly_free"] and r["tachyons"] == 0 and r["susy"] == 1
        cl, n = clusters(r)
        print(f"orbit {i}: det S {rec['det']}, {rec['planes']} planes, {rec['type']}; vectors "
              f"{r['vectors'][0]}, families {n}")
        for norms, charged, mult in cl:
            print("    roots by projected norm", norms, "families charged", charged,
                  "states per weight", dict(Counter(mult)), flush=True)


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1:]])
