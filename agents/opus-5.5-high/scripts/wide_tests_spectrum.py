# ruff: noqa: E501
"""Exact spectra of the best contents of a2cubed-wide against its list (task wide-tests, test 0).

Writes the selected models in the format of a2cubed_check_models.load, then compares. The three asked for come first, the rest by rank.
Run: python FILE a2cubed_wide.json DEFINITIONS_OUT.json OUT.jsonl [skip=OLD_DEFINITIONS.json] [KEY ...]
"""

import json
import sys
import time
from collections import Counter

import a2cubed_check_models as cm

FIRST = ["B5D572C08D8E", "DEE022226ED3", "D6119D648693"]


def select(wide, skip=None):
    """The models that pass the filters and the force rule; with skip (an earlier DEFINITIONS file), the earlier ones, then the new ones by number of pairs."""
    with open(wide, encoding="utf8") as fo:
        d = json.load(fo)
    ok = [m for m in d["models"] if all(m["passes [P<=18, F3, F4, F5]"]) and m["force rule leaves it open"]]
    ok.sort(key=lambda m: (FIRST.index(m["key"]) if m["key"] in FIRST else 9, m["rank"]))
    if skip:
        with open(skip, encoding="utf8") as fo:
            first = json.load(fo)["models"]
        old = {m["key"] for m in first}
        ok = first + sorted((m for m in ok if m["key"] not in old), key=lambda m: (m["P"], m["rank"]))
    cases = {k: v | {"432 chi": [0] * 22} for k, v in d["cases"].items()}  # chi is not used by the engine
    return {"cases": cases, "models": ok}


def pairs(cont):
    out = Counter()
    for k, n in cont.items():
        kb = (k[1], k[0], k[2], -k[3])
        if not any(k):
            continue
        if k == kb:
            out[k] += n
        elif k in cm.FAM or (kb not in cm.FAM and k > kb):
            out[k] += min(n, cont.get(kb, 0)) - (k == (0, 0, 1, -3))
    return {str(k): n for k, n in out.items() if n}


def main(wide, defs, out, *keys):
    skip = next((k[5:] for k in keys if k.startswith("skip=")), None)
    keys = [k for k in keys if "=" not in k]
    d = select(wide, skip)
    with open(defs, "w", encoding="utf8") as fo:
        json.dump(d, fo)
    print(len(d["models"]), "models")
    known = len(json.load(open(skip, encoding="utf8"))["models"]) if skip else 0
    for row, m in enumerate(d["models"]):
        if row < known or (keys and m["key"] not in keys):
            continue
        t0 = time.time()
        o, tor = m["engine (order of planes, torsion)"]
        _, _, mod, fr = next(iter(cm.models(defs, row, (o,), (tor,), (0,))))
        sp = cm.Spectrum(mod)
        r = cm.report(sp, fr)
        group = " ".join(sorted(f"{a}/{round(lev)}/{s}" for a, _, lev, s in r["factors (roots, rank, level, short)"]))
        mine = pairs(cm.content(sp, fr))
        test = {
            "N = 1": r["N"] == "1",
            "three net families": r["net"] in (dict.fromkeys("QudLe", 3), dict.fromkeys("QudLe", -3)),  # -3: names of 3 and 3bar exchanged
            "no tachyon": r["tachyons"] == 0,
            "integral charges": r["electric charges integral"],
            "Green-Schwarz": r["anomalies"]["Green-Schwarz"],
            "levels": r["levels"] == [2, 2, round(10 / 3, 6)],
            "extra pairs as listed": mine == m["extra pairs (l1, l2, 2T, 6Y)"],
            "group as listed": group == " ".join(sorted(m["gauge group [roots/level/short roots]"].split())),
            "rank as listed": r["rank"] == m["total rank"] == r["rank of I"],
            "extra roots as listed": r["roots with some Standard Model charge"] - 8 == m["roots with SM charge beyond the SM"],
        }
        rec = {"row": row, "key": m["key"], "case": m["case"], "engine (order, torsion)": [o, tor], "P": sum(mine.values()), "test 0": all(test.values()), "failed": [k for k, v in test.items() if not v],
               "chiral components": sum(sp.chiral.values()), "group": group, "rank": r["rank"], "pairs": mine, "negative right energies": r["negative right energies"], "anomalies": r["anomalies"]}  # fmt: skip
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(rec, default=str) + "\n")
        print(row, m["key"], rec["test 0"], rec["failed"], "P", rec["P"], m["P"], group, f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
