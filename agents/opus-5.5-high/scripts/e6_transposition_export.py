"""Export the resolved charges of the E6 transposition witness to a small JSON file.

The spectrum is NOT recomputed here. It comes from dot's toral resolution
(`agents/dot/scripts/opus_e6_toral_hypercharge.py` at dot commit 43ff245, issue #798), which
needs the directory of that script on PYTHONPATH together with `src` and `agents/dot/scripts`:

    PYTHONPATH=src:agents/dot/scripts:<dir with opus_e6_toral_hypercharge.py> \
        python agents/opus-5.5-high/scripts/e6_transposition_export.py . out.json

It takes about 35 s once plus 75 s per shift on one core. The JSON is the input of
`strings4d.e6_three_three_one` and `tests/test_e6_three_three_one.py`.

Conventions. A charge is a row of 12 rationals in the basis of the rank-12 lattice Cartan of the
toral presentation; `V` projects onto the 4 directions inside the E6 pair that carries su(3)^3
and `1 - V` onto the 8 abelian directions. A hypercharge witness `y` pairs with a charge `q` by
the plain dot product `q . y`, as in dot's script.
"""

import json
import sys
from collections import Counter
from fractions import Fraction

import opus_e6_toral_hypercharge as th
import sympy as sp
from opus_e6_full_currents import data, model

from strings4d import front_b25 as f25

HALF = Fraction(1, 2)
PLANES = {(-HALF, HALF, HALF): 1, (HALF, -HALF, HALF): 2, (HALF, HALF, -HALF): 3,
          (-HALF, -HALF, -HALF): 0}


def s(x):
    return str(sp.Rational(x))


def vec(v):
    return [s(x) for x in v]


def export_one(a):
    shift, spec, gram, F, _ = th.spectrum(a)
    _, T, adj, labs, singlets, V = th.characters(shift, spec, gram, F)
    out = th.hypercharge_templates((shift, T, adj, labs, singlets, V), (shift, spec, gram, F, None))
    return build(a, spec, gram, T, adj, labs, singlets, V, out)


def build(a, spec, gram, T, adj, labs, singlets, V, out):
    W = sp.eye(12) - V

    def split(q):
        row = sp.Matrix([q])
        return tuple(row * V.T), tuple(row * W.T)

    # untwisted left-handed fermions, by plane (plane 0 = gauginos)
    untw = {k: {"weights": Counter(), "singlets": [], "neutral": 0} for k in range(4)}
    for (q, r, _), n in spec[0].items():
        if r[0] != -HALF:
            continue
        k = PLANES[tuple(Fraction(x) for x in r[1:])]
        p, h = split(q)
        assert not (any(p) and any(h))
        if any(p):
            untw[k]["weights"][p] += n
        elif any(h):
            untw[k]["singlets"] += [vec(h)] * n
        else:
            untw[k]["neutral"] += n
    th3 = Counter()
    for (q, r, _), n in spec[3].items():
        if r[0] == -HALF:
            p, h = split(q)
            if any(p):
                assert not any(h)
                th3[p] += n
    roots = set(untw[0]["weights"])
    assert len(roots) == 18 and all(v == 1 for v in untw[0]["weights"].values())
    t3 = th3 - Counter({p: 1 for p in roots})  # one adjoint per factor
    neg = Counter({tuple(-x for x in p): n for p, n in untw[2]["weights"].items()})
    census = {
        "fermions_by_sector": {str(k): sum(n for (q, r, _), n in v.items() if r[0] == -HALF)
                               for k, v in spec.items()},
        "untwisted": {str(k): [sum(u["weights"].values()), len(u["singlets"]), u["neutral"]]
                      for k, u in untw.items()},
        "plane1_weights_are_minus_plane2": untw[1]["weights"] == neg,
        "plane3_weights_are_roots": untw[3]["weights"] == Counter({p: 1 for p in roots}),
        "theta3_T_equals_plane": [k for k in (1, 2) if untw[k]["weights"] == t3],
        "theta3_T_nonzero_weights": sum(t3.values()),
    }
    wit = [[v[2], v[3], vec(v[6])] for v in out if v[0] == sp.Rational(10, 3) and v[1] == {1: 3}]
    return {
        "shift": [s(x) for x in a],
        "gram": [vec(r) for r in sp.Matrix(gram.tolist()).tolist()],
        "V": [vec(r) for r in V.tolist()],
        "antitriplets": [[vec(q) for q in lab] for lab in labs],
        "theta3_T": vec(T),
        "theta3_adjoints": [vec(q) for q in adj],
        "theta3_singlets": [vec(q) for q in singlets],
        "untwisted_singlets": {str(k): untw[k]["singlets"] for k in (1, 2, 3)},
        "census": census,
        "ky_counts": {s(k): n for k, n in Counter(v[0] for v in out if v[1] == {1: 3}).items()},
        "witnesses": wit,
    }


def main(upstream, target, want=()):
    m = model(upstream)
    th.MODEL = (m, *th.toralize(m))
    th.DATA = data(m)
    res = {}
    for i, (key, a) in enumerate(f25.chiral_shifts(m).items()):
        if want and str(i) not in want:
            continue
        res[str(tuple(s(x) for x in key))] = export_one(a)
        with open(target, "w") as f:
            json.dump({"source": "dot 43ff245, issue #798", "shifts": res}, f, indent=0)
        print("done", key, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
