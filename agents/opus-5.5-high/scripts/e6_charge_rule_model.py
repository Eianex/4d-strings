"""The two three-family models found with e6_charge_rule.py (../data/e6_charge_rule.json).

Orbit 0, shift 2532, eps = -1 (safe directions) and orbit 5, shift 945, eps = -1 (fewest extras).
For each one: states against the stored ones, F.h and F.delta, content, dimension of the safe set.
For the first one also a finite move of the torus moduli to a point without scalars at the edge, its
content, its distance to the edge and 8 random steps from it in the 16 moduli.
Run (4 min): PYTHONPATH=src:agents/opus-5.5-high/scripts
    python .../e6_charge_rule_model.py ORB0.pkl ORB5.pkl
"""

import json
import sys
from collections import Counter
from pathlib import Path

import e6_charge_rule as cr
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_charge_rule.json"


def unpack(rows):
    return Counter({tuple(k): n for n, *k in rows})


def margin(model):
    """Smallest p_R^2 - threshold of the vectors with p_R != 0 in the sectors h and theta^2 h."""
    out = [.3]
    for a, level, top in ((0, 1., 1.), (2, 5 / 3, 1 / 3)):
        _, l2, r2 = model.momenta(a, 1, level + top + .3, top + .3)
        ok = (np.abs(l2 - r2 - level) < 1e-5) & (r2 > 1e-6)
        out += (r2[ok] - top).tolist()
    return min(out)


def main(files):
    for x, path in zip(json.loads(DATA.read_text()), files, strict=True):
        st, rep, s = cr.Start(path), np.array(x["representative"]), x["eps"]
        f, root = np.array(x["F"], float), np.array(x["weak_root"], float)
        rule = f, x["colour_factor"], x["weak_factor"], root
        ferm, scal, tach = st.compute(rep, s)
        print("orbit", x["orbit"], "shift", x["index"], "tachyons", tach,
              "equal to the stored ones", ferm == unpack(x["fermions"]),
              scal == unpack(x["scalars"]))
        print("  F.h", round(f @ st.g @ st.h, 6), "F.delta", round(f @ st.g @ rep / 2, 6))
        spec, trace = st.content(ferm, rule)
        print("  Tr 6Y", trace, "families", cr.families(spec), spec)
        print("  safe dimension", cr.safe_dimension(st.edge(rep, s)))
        if "inner_eps" not in x:
            continue
        m, start = st.model, (st.model.gl, st.model.gr)
        m.gl, m.gr = inner = cr.boosted(m, np.array(x["inner_eps"]).reshape(8, 2))
        ferm, scal, tach = st.compute(rep, s)
        spec, trace = st.content(ferm, rule)
        q = np.array(list(ferm), float) / 6
        bad = cr.eo.anomaly(q, np.array(list(ferm.values())), st.gi)[1]
        print("  inner point: tachyons", tach, "equal to the stored ones",
              ferm == unpack(x["inner_fermions"]), scal == unpack(x["inner_scalars"]),
              "margin", round(margin(m), 4), "anomaly violation", f"{bad:.0e}")
        print("  Tr 6Y", trace, "families", cr.families(spec), spec)
        print("  massless roots of the vectors", sum(
            any(q) and r[0] == 6 for q, r in m.states(0, 0)))
        rng, found = np.random.default_rng(0), []
        for _ in range(8):
            m.gl, m.gr = inner
            d = rng.normal(size=16)
            m.gl, m.gr = cr.boosted(m, .02 * (d / np.linalg.norm(d)).reshape(8, 2))
            found.append(sum(sum(m.states(a, 1, below=True).values()) for a in range(4)))
        m.gl, m.gr = start
        print("  tachyons after random steps of 0.02:", found)


if __name__ == "__main__":
    main(sys.argv[1:3])
