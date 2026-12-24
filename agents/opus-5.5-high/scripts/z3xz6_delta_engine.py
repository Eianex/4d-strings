# ruff: noqa: E501
"""Exact modular engine (z3xz6_engine.py) on a hit of z3xz6_delta_scan.py whose delta has order 2, 3 or 6,
against the index with delta (task z3xz6-delta): net charges of the three torsions, N, tachyons, vectors.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE z3xz6_delta.json FINGERPRINT TYPE
"""

import json
import sys

import e6_z6i_models as em
import numpy as np
import z3xz6_delta_fast as fa
import z3xz6_delta_model as dm
import z3xz6_engine as en
import z3xz6_index as zx


def main(path, fp, number):
    rows = json.load(open(path, encoding="utf8"))["hits"]
    r = next(x for x in rows if x["fp"] == int(fp) and x["type"] == int(number))
    fr = dm.Frame(r["type"], "B" if r["type"] == 0 else None)
    h = fr.shift(r["c"], fa.TwoParts(fr).rows[r["d"]]) + (0, 1, -1)[r["lift"]] * fr.w
    s, d = fr.shift(r["x"]), fr.delta.ravel()
    for x in (h, s, d):
        assert np.abs(216 * x - np.round(216 * x)).max() < 1e-6, "not in units of 1/216"
    quotient, index = em.Quotient, zx.Model
    em.Quotient = lambda m, v, _: quotient(m, v, fr.m)  # the engine passes order 2
    names = {fr.case}
    zx.Model = lambda case, h, s, kappa, d: dm.Model(fr, h, s, kappa) if case in names else index
    old = zx.basis
    zx.basis = lambda case: old(fr.name)  # charges of both programs in the basis of I'
    print(r["group"], "kappa of the hit", r["kappa"], flush=True)
    en.report(
        {
            "case": fr.case,
            "216 h": (216 * h).tolist(),
            "216 s": (216 * s).tolist(),
            "216 delta": (216 * d).tolist(),
        }
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
