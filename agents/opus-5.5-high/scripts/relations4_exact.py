# ruff: noqa: E501
r"""Calculated coefficients of W of M15 = 3D9BBDB6B447 (task relations-4, part 4), with the programs of higher-couplings, twist-phase, coefficient-rule and m4-exact.

fields DEF.json FIELDS.pkl           the content in the format of real_w.py fields; also writes data/a2cubed_KEY_fields.json (charge and rotations of every component)
quartic FIELDS.pkl                   every cubic and quartic with its sign, generators and controls (chosen_551d_couplings.quartic) -> data/relations4_KEY_quartic.json
high LABELS.pkl FIELDS.pkl CACHE.json SET.json TOP SAMPLES [SECONDS]     degree 5 to TOP in the F of the set (m4_exact_coefficients) -> data/relations4_KEY_coefficients.json
"""

import json
import pickle
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
KEY = "3D9BBDB6B447"


def fields(one, out):
    import allorders_labels as lb
    import real_w

    x = json.load(open(one))
    assert x["models"][0]["key"] == KEY

    def defs(m, d):
        p = Path(d) / "defs.json"
        p.write_text(json.dumps({"cases": x["cases"], "models": [m] * 21}), encoding="utf8")
        return str(p)

    lb.model, lb.defs = lambda _: x["models"][0], defs
    real_w.fields(KEY, out)
    d = pickle.load(open(out, "rb"))
    d["number"] = list(range(len(d["f"])))
    pickle.dump(d, open(out, "wb"))
    row = [{"charge": [int(v) for v in f[1]], "r": [int(v) for v in f[5]]} for f in d["f"]]
    (DATA / f"a2cubed_{KEY}_fields.json").write_text(json.dumps({"note": f"{KEY}: charge (times 432) and rotations of every component, in the order of plane_exchange_all.build", "fields": row}, separators=(",", ":")) + "\n")


def register():
    """The files of this content for m1_m4_vacuum.Exact and m4_exact_coefficients."""
    import m1_m4_vacuum as mv
    import m4_exact_zero as ez

    mv.QUARTIC[KEY] = f"relations4_{KEY}_quartic.json"
    old = ez.coefficients
    ez.coefficients = lambda key: DATA / f"relations4_{KEY}_coefficients.json" if key == KEY else old(key)


def quartic(path):
    import chosen_551d_couplings as cc

    out = DATA / f"relations4_{KEY}_quartic.json"
    cc.quartic(path, out)
    out.write_text(out.read_text().replace("551D40AD725A", KEY))


def high(*a):
    register()
    import m12_higher

    sys.modules["m12_ref"] = m12_higher                                    # its name on the branch of m12-higher
    import m4_exact_coefficients as mc

    mc.main(*a)
    reject()


def reject():
    """The closed values of degree 6 (coefficient_rule_value) are taken out: two of them, F of 11.0 and of 114.0, break the hidden symmetry that links them to the Monte Carlo values of the same block
    (2.745 against 0.06; relations of the three components of each multiplet).  The Monte Carlo values agree with it where three of them are linked."""
    out = DATA / f"relations4_{KEY}_coefficients.json"
    d = json.loads(out.read_text())
    d["note"] = f"{KEY}: d^k W / Lambda^(k-3) with g_st^(k-3) taken out, as m4_exact_coefficients.json; closed values of degree 6 not used (see relations4_exact.reject)"
    for r in d["rows"]:
        if r["degree"] == 6 and r["how"].startswith("closed") and r["r"] is not None:
            r["r not used"], r["r"] = r["r"], None
    out.write_text(json.dumps(d, indent=0) + "\n")


if __name__ == "__main__":
    {"fields": fields, "quartic": quartic, "high": high}[sys.argv[1]](*sys.argv[2:])
