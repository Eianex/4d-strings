"""Registers the model A8 of z3xz6-siblings under the name "A8" for the programs of the tasks
z3xz6-couplings and z3xz6-yukawas (task a8-vacua). The key is A8-2-1.

Hypercharge and frame come from z3xz6_siblings.json, h and s from the same file. The only changes to
the imported programs: the pair (3, 2) with 6Y = 2 joins the fractional types.
"""

import json

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_spectrum as z
import z3xz6_vacua as vc

KEY = "A8-2-1"
_old, _d = z.stored, json.loads((z.HERE / "data/z3xz6_siblings.json").read_text(encoding="utf8"))
_r = next(r for r in _d["rows"] if r["model"] == ["A8", 2, 1])
_h = _d["h, s"]["A8"]
ROW = {
    "case": _h["case"], "216 h": _h["216 h"], "216 s": _h["216 s"], "216 delta": None,
    "Y": _r["Y"], "a, b, w": [(np.array(c) / 2).tolist() for c in _r["co"]],
}  # fmt: skip


def stored(name):
    return {"row": ROW} if name.startswith("A8") else _old(name)


z.stored = stored
ct.CHOICE["A8"] = (2, 1)
_frac = vc.fractional


def fractional(m):
    return _frac(m) | {"Q2": (m.t.get((1, 0, 1, 2), []), m.t.get((-1, 0, -1, -2), []))}


vc.fractional = fractional
