# ruff: noqa: E501
"""Hidden groups, levels and matter of B8CDD4279DA2 (task b8-hidden), with the programme of a2cubed-dilaton.

`defs` writes a definitions file (row 0) in the format of a2cubed_definitions.json (the model repeated, row 0) from a2cubed_wide.json.
Run: python FILE defs a2cubed_wide.json a2cubed_definitions.json DEFS.json | python FILE hidden DEFS.json OUT.json
"""

import json
import sys

import a2cubed_check_models as cm
import a2cubed_dilaton_hidden as hd

KEY = "B8CDD4279DA2"


def write(wide, old, out):
    with open(wide, encoding="utf8") as fo:
        d = json.load(fo)
    with open(old, encoding="utf8") as fo:
        cases = json.load(fo)["cases"]
    m = next(x for x in d["models"] if x["key"] == KEY)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump({"cases": cases, "models": [m] * 21}, fo)
    print({k: v for k, v in m.items() if "432" not in k})


def model(defs):
    with open(defs, encoding="utf8") as fo:
        o, t = json.load(fo)["models"][0]["engine (order of planes, torsion)"]
    _, _, mod, fr = next(iter(cm.models(defs, 0, (o,), (t,), (0,))))
    return mod, fr


def hidden(defs, out):
    mod, fr = model(defs)
    sp = cm.Spectrum(mod)
    res = {"N": str(sp.susy), "factors (roots, rank, level, short)": cm.factors(sp)[0], "rank": sp.gauge[(0,) * 22],
           "content": {str(k): n for k, n in sorted(cm.content(sp, fr).items(), key=str)}, "anomalies": cm.anomalies(sp, fr)[0], **hd.analyse(sp, fr)}
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1, default=str)
        fo.write("\n")
    print(json.dumps(res, indent=1, default=str))
    print(round(cm.memory()), "MB")


if __name__ == "__main__":
    {"defs": write, "hidden": hidden}[sys.argv[1]](*sys.argv[2:])
