# ruff: noqa: E501, E741
r"""Exact massless spectrum with all momenta of the one-turn strings, and the exact cubic rules  (task z4r-build)

The programs a2cubed_check_engine.py and a2cubed_rules.py (Z6 x Z3) with the group cut to the powers of theta: 6 elements instead of 18, no torsion.
fields(lat, h) -> a2cubed_rules.Fields with sectors (k, 0).   control(...) compares with the index of z4r_build_index.py.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def _patched(name, subs):
    src = (HERE / f"{name}.py").read_text()
    for a, b in subs:
        assert src.count(a), (name, a)
        src = src.replace(a, b)
    spec = importlib.util.spec_from_loader(name, loader=None)
    mod = importlib.util.module_from_spec(spec)
    mod.__file__ = str(HERE / f"{name}.py")
    sys.modules[name] = mod
    exec(compile(src, mod.__file__, "exec"), mod.__dict__)
    return mod


ce = _patched("a2cubed_check_engine", [("G18 = [(a, b) for a in range(6) for b in range(3)]", "G18 = [(a, 0) for a in range(6)]"), ("assert len(sols) == 3", "assert len(sols) == 1"), (")) / 18", ")) / 6")])
import a2cubed_check_models as cm  # noqa: E402

ru = _patched("a2cubed_rules", [(")) / 18", ")) / 6"), ("for g in range(2):", "for g in range(1):")])
from a2cubed_check_left import Left  # noqa: E402

LEFT = {}


def left(lat):
    k = id(lat)
    if k not in LEFT:
        LEFT[k] = Left(lat.kinds, lat.code, lat.perm, lat.sign)
        assert np.array_equal(LEFT[k].nu, lat.nu) and np.allclose(LEFT[k].gram, lat.gram)
    return LEFT[k]


def model(lat, h, lift=0):
    l2 = left(lat)
    R = cm.glue_vectors(l2)
    return ce.Model(l2, ce.a2cubed_right(), R, np.array(h, float) + lift * R[2], np.zeros(22), 0)


def fields(lat, h, lift=0):
    return ru.Fields(0, model(lat, h, lift), None)


def control(lat, h, lift=0):
    """Difference with the index, charge by charge (net numbers), and the number of fields."""
    import a2cubed_index as ai
    from z4r_build_index import One
    fl = fields(lat, h, lift)
    q = np.array([f.charge for f in fl.f], float) / 432
    a = ai.merged(lat, q, np.ones(len(q)))
    p, n, _ = One(lat, h).net()
    b = ai.merged(lat, p, n)
    return min(sum(abs(a.get(k, 0) - s * b.get(k, 0)) for k in {*a, *b}) for s in (1, -1)), len(fl.f), fl


if __name__ == "__main__":
    import json

    import a2cubed_lattices as al
    lats = list(al.cases().values())
    rng = np.random.default_rng(5)
    for d in json.load(open(sys.argv[1])):
        lat = lats[d["case"]]
        for k in rng.choice(len(d["rows"]), 2):
            h = np.array(d["rows"][k]["h"]) / 144
            r = []
            for lift in range(3):
                x, n, fl = control(lat, h, lift)
                r.append((x, n))
            print(d["case"], k, "difference engine - index, fields, for the three lifts:", r, "cubic terms", len(ru.cubic(fl)), flush=True)
