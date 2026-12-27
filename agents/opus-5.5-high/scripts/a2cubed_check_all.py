# ruff: noqa: E501
"""All 78 a2cubed three-family models through the independent engine, three torsions and both orders of the planes.

Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE DEFINITIONS.json OUT.jsonl
"""

import ast
import json
import sys
from collections import Counter

import a2cubed_check_models as cm


def compare(sp, fr, row):
    """Net number by charge and sector (what an index sees: a field of charge q in g cancels one of charge
    -q in the inverse sector) against the author's table, for one of the two chiralities."""
    if "content [left, conjugate]" not in row:
        return False
    want = Counter()
    for k, (n, nb) in row["content [left, conjugate]"].items():
        p, q, t, y = ast.literal_eval(k)
        want[p, q, t, y] += n
        if (q, p, t, -y) != (p, q, t, y):
            want[q, p, t, -y] += nb
    seen = Counter()
    for g, st in sp.sector_of.items():
        inv = sp.sector_of.get((-g[0] % 6, -g[1] % 3), {})
        seen += Counter(st) - Counter({tuple(-x for x in q): n for q, n in inv.items()})
    cont = cm.content(sp, fr, seen)
    mine = Counter({k: v for k, v in cont.items() if any(k)})
    conj = Counter({(q, p, t, -y): v for (p, q, t, y), v in mine.items()})
    return want in (mine, conj)


def tests(r, arg):
    fam = r["net"]
    r["massive states integral"] = arg["F in I"] and all(
        abs(x - round(x)) < 1e-6 for x in arg["F.h, F.s, F.chi"]
    )
    r["three families"] = (
        sorted(fam) == sorted("QudLe")
        and set(map(abs, fam.values())) == {3}
        and len(set(fam.values())) == 1
    )
    r["passes"] = bool(
        r["three families"]
        and r["N"] == "1"
        and r["tachyons"] == 0
        and r["rank"] == r["rank of I"]
        and r["roots in the span of the Standard Model"] == 8
        and r["electric charges integral"]
        and r["massive states integral"]
        and r["anomalies"]["Green-Schwarz"]
        and abs(r["anomalies"]["Tr Y"]) < 1e-6
        and r["levels"] == [2.0, 2.0, 3.333333]
    )
    r["Standard Model a factor of the group"] = r["roots with some Standard Model charge"] == 8


def main(path, out, only=None):
    d = json.load(open(path, encoding="utf8"))
    rows = next(v for v in d.values() if isinstance(v, list) and len(v) > 20)
    good, fact = 0, 0
    open(out, "w").close()
    for i, row in enumerate(rows):
        if only and str(i) not in only.split(","):
            continue
        item = {"row": i, "case": row["case"], "models": []}
        for order in (0, 1):
            for tag, m, mod, fr in cm.models(path, i, orders=(order,), lifts=(0,)):
                sp = cm.Spectrum(mod)
                eq = compare(sp, fr, m)
                net = cm.net(cm.content(sp, fr))
                three = {cm.FAM.get(k) for k in net} == set("QudLe") and set(net.values()) in (
                    {3},
                    {-3},
                )
                if not three:
                    assert not eq
                    continue
                r = {"order": tag[0], "torsion": tag[1], "equal to the author's index": eq}
                r |= cm.report(sp, fr)
                tests(r, cm.lattice_argument(mod.lat, mod.chi, mod.W[0][:22], mod.W[1][:22], fr[3]))
                item["models"].append(r)
            if any(r["equal to the author's index"] for r in item["models"]):
                break
        ok = [r for r in item["models"] if r["passes"]]
        eq = [r for r in ok if r["equal to the author's index"]]
        item["confirmed"] = bool(eq) or ("content [left, conjugate]" not in row and bool(ok))
        good += item["confirmed"]
        f = item["confirmed"] and (eq or ok)[0]["Standard Model a factor of the group"]
        fact += bool(f)
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(item) + "\n")
        print(
            i,
            row["case"],
            "confirmed",
            item["confirmed"],
            "SM a factor",
            bool(f),
            "passing (order, torsion)",
            [(r["order"], r["torsion"]) for r in ok],
            "equal",
            [(r["order"], r["torsion"]) for r in eq],
            round(cm.memory()),
            "MB",
            flush=True,
        )
    print("confirmed", good, "of", len(rows), "with the Standard Model a factor", fact)


if __name__ == "__main__":
    main(*sys.argv[1:])
