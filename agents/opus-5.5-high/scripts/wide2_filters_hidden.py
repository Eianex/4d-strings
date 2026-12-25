# ruff: noqa: E501
"""Hidden groups, matter, b and possible races of two condensates of the models of wide-2 (task wide2-filters, point 4).

Uses analyse() of a2cubed_dilaton_hidden.py: every product H of simple subgroups (regular, principal, diagonal) of the hidden group; H can stay with all its matter massive and the
Standard Model whole only if that matter is vector-like under SM x H. Exponents: one pure factor gives exp(-8 pi^2 k S / C) with C = 2, 3, 4, 3 for A1, A2, A3, C2, so a race
needs two factors with different k / C. The symmetry that protects the proton and D = 0 are not used here: `no race` holds with or without them.
Run: python wide2_filters_run.py run TREE wide2_filters_hidden OUT.jsonl DEFINITIONS.json KEYS     (DEFINITIONS: any a2cubed_definitions.json, for its list of cases)
"""

import json
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_dilaton_hidden as hd
import a2cubed_filters_all as al
import numpy as np

C = {"A1": 2, "A2": 3, "A3": 4, "C2": 3}


def pairs(sp, fr):
    """Every product H with at least two factors, two of them with different exponents, that can keep only massive matter; same tables as in analyse()."""
    lat, (a, b, w, f) = sp.lat, fr
    y = f - (4 * a + 2 * b) / 3 - w
    roots = np.array([q for q in sp.gauge if any(q)])
    dot = np.abs(np.stack([lat.ip(roots / cm.U, v) for v in (a, b, w, y)])).max(0)
    comp = hd.simple_system(lat, roots[dot < 1e-6])
    q, num = np.array(list(sp.chiral), float), list(sp.chiral.values())
    sm = np.hstack([hd.labels(lat, q, np.array([np.round(v * cm.U).astype(int) for v in (a, b, w)])), np.round(6 * lat.ip(q, y) / cm.U).astype(int)[:, None]])
    hid = [hd.labels(lat, q, s) for _, s in comp]
    level = [round(2 * cm.U**2 / float(lat.ip(s[0].astype(float), s[0].astype(float)))) for _, s in comp]
    return [[[k, lv, [[i, m.tolist()] for i, m in e]] for k, lv, e in h] for h in hd.subgroups([k for k, _ in comp], level)
            if len(h) > 1 and len({Fr(lv, C[k]) for k, lv, _ in h}) > 1 and hd.gappable(h, sm, hid, num)]


def main(out, old, keys):
    data = Path(al.__file__).resolve().parents[1] / "data"
    wide = {m["key"]: m for m in json.loads((data / "a2cubed_wide.json").read_text(encoding="utf8"))["models"]}
    cases = json.loads(Path(old).read_text(encoding="utf8"))["cases"]
    tmp = Path(out).with_suffix(".defs.json")
    for key in keys.split(","):
        m = wide[key]
        tmp.write_text(json.dumps({"cases": cases, "models": [m] * 21}), encoding="utf8")
        o, t = m["engine (order of planes, torsion)"]
        _, _, mod, fr = next(iter(cm.models(str(tmp), 0, (o,), (t,), (0,))))
        sp = cm.Spectrum(mod)
        x = hd.analyse(sp, fr)
        races = pairs(sp, fr)
        ex = [[Fr(lv, C[k]) for k, lv, _ in h] for h in x["examples"]]
        x = {"key": key, "rank": sp.gauge[(0,) * 22], "anomaly controls": all(g["Green-Schwarz exact"] and g["even number of doublets"] for g in x["factors"]),
             "products with the most condensates and different exponents": sum(len(set(e)) > 1 for e in ex), "number of products with the most condensates": len(ex),
             "every product of two factors or more with different exponents": races, **x}
        x["examples"] = [h for h, e in zip(x["examples"], ex, strict=True) if len(set(e)) > 1][:40] or x["examples"][:4]
        print(key, " + ".join(x["hidden"]), "| b", [f"{g['b all']} -> {g['b best']}{' ok' if g['gappable alone'] else ''}" for g in x["factors"]], "| controls", x["anomaly controls"], "| condensates", x["most condensates"],
              "products", len(ex), "with different exponents", x["products with the most condensates and different exponents"], "tried", x["subgroups tried"], "| all races", dict(Counter(" + ".join(f"{k}_{lv}" for k, lv, _ in h) for h in races)), f"{cm.memory():.0f} MB", flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as fo:
            fo.write(json.dumps(x, separators=(",", ":"), default=str) + "\n")
    tmp.unlink()
