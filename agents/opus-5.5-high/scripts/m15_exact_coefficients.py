# ruff: noqa: E501
r"""Coefficients of W of M15 = 3D9BBDB6B447 in the F of its 51 vevs of class 0 (task m15-exact), with m4_exact_coefficients.py (zeros of coefficient_rule_pictures, closed values to degree 6, integrals to degree 7, at most two twist fields).

The file data/m15_exact_coefficients.json starts from data/degree6_audit_m15.json and grows; rows are never replaced.
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json TOP SAMPLES SECONDS
"""

import json
import sys
import tempfile

import m1_m4_vacuum as mv
import m4_exact_zero as ez
import m12_higher
import relations4_exact as rx

FILE = rx.DATA / "m15_exact_coefficients.json"


def register():
    rx.register()
    ez.coefficients = lambda key: FILE
    mv.Exact = getattr(mv, "PLAIN", mv.Exact)


def names():
    return next(o["on"] for o in json.loads((rx.DATA / "relations4_full.json").read_text()) if o["key"] == rx.KEY)


if __name__ == "__main__":
    register()
    sys.modules["m12_ref"] = m12_higher
    import m4_exact_coefficients as mc

    with tempfile.NamedTemporaryFile("w", suffix=".json") as f:
        json.dump({"names": names()}, f)
        f.flush()
        mc.main(*sys.argv[1:4], f.name, *sys.argv[4:7])
