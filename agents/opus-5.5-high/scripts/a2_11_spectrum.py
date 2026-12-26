# ruff: noqa: E501
"""Engine run and reading of one model of a2_11_build.py (task a2-11-build).

run(code, right, shift): lift, modular closure of the 36 pairs, massless states of the six sectors
(integrality and positivity are asserted by the engine), level-matched states below zero mass.
Stored in /tmp/a2-11-build/model_CODE_RIGHT[_SHIFT].pkl; `read` turns the store into the tables of
the report (gauge group, representations by sector, anomalies).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python a2_11_build.py model CODE RIGHT [SHIFT]
"""

import pickle
import time
from collections import defaultdict
from fractions import Fraction as Fr

import a2_11_build as ab

from strings4d import front_a3 as fa


def below(orb):
    """Level-matched states below zero mass after the projection: {sector: {key: number}}."""
    out = {}
    for a in range(orb.N):
        acc = defaultdict(complex)
        for b in range(orb.N):
            for key, c in orb.expand(a, b, below=True).items():
                acc[key] += c / orb.N
        got = {}
        for key, c in acc.items():
            if abs(c) > 1e-6:
                assert abs(c.imag) < 1e-6 and abs(c.real - round(c.real)) < 1e-6, (a, key, c)
                got[key] = round(c.real)
        if got:
            out[a] = got
    return out


def run(ci, right, shift=None):
    t0 = time.time()
    codes = ab.all_codes()
    orb = ab.orbifold(codes[ci], right, name=f"A2^11 code {ci} | {right}")
    if isinstance(orb, str):
        print(orb)
        return
    mu = None if shift is None else [int(x) for x in shift.split(",")]
    orb, m = ab.with_lift(orb, mu)
    print("lift obstruction (I coordinates of lam):", m, "characters:", dict(orb.lift_z), flush=True)
    print("shift h:", orb.h, flush=True)
    res = {"code": codes[ci], "right": right, "shift": mu, "obstruction": m,
           "I": orb.I.basis * orb.ambient, "lats": {d: (lt.r, lt.det, lt.signature) for d, lt in orb.lats.items()}}
    name = ab.TMP / f"model_{ci}_{right}{'' if shift is None else '_' + shift.replace(',', '')}.pkl"
    try:
        res["closure"] = orb.closure_defect()
    except AssertionError as err:
        res["closure"] = f"failed: {err!r}"
    print("closure defect of the 36 pairs:", res["closure"], f"[{time.time() - t0:.0f} s]", flush=True)
    name.write_bytes(pickle.dumps(res))
    spec = {}
    for a in range(6):
        try:
            spec[a] = orb.sector(a)
        except AssertionError as err:
            spec[a] = f"failed: {err!r}"[:400]
        n = spec[a] if isinstance(spec[a], str) else sum(spec[a].values())
        print("sector", a, "massless states:", n, f"[{time.time() - t0:.0f} s]", flush=True)
    res["spec"] = spec
    name.write_bytes(pickle.dumps(res))
    try:
        res["below"] = below(orb)
    except AssertionError as err:
        res["below"] = f"failed: {err!r}"[:400]
    print("below zero mass:", res["below"] if isinstance(res["below"], str)
          else {a: sum(v.values()) for a, v in res["below"].items()}, f"[{time.time() - t0:.0f} s]", flush=True)
    name.write_bytes(pickle.dumps(res))
    if all(not isinstance(s, str) for s in spec.values()):
        print("supersymmetries:", fa.supersymmetries(orb, spec), "vectors by sector:",
              {a: sum(c.values()) for a, c in fa.gauge_bosons(spec).items()})


HALF = Fr(1, 2)
